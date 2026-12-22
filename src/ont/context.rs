//! Streaming ONT deduplication, mirroring the Illumina `DedupContext`.
//!
//! Reads arrive one at a time. Each read is compared only against cluster
//! leaders whose seeds match it at both ends. It joins the first leader
//! it matches; otherwise it starts a new cluster and becomes that cluster's
//! leader. Leaders never change, so cluster membership is decided against a
//! fixed sequence, and clusters never merge. The best read of each cluster
//! (by quality, then length) is tracked and resolved in `finalize()`.

use super::compare::{
    OntDedupParams, Rejection, check_ends, compatible_offset_range, end_windows,
    lengths_compatible, pair_budget, quality_summary, whole_read_cap,
};
use super::leaders::LeaderStore;
use super::reverse_complement_into;
use super::seeds::{EndSeeds, OntMinimizerParams, end_seeds};
use ahash::AHashSet;
use rustc_hash::FxHashMap;
use smallvec::SmallVec;
use std::cell::OnceCell;

/// Most seeds belong to a single leader, so a bucket holds one posting
/// inline and allocates only when it grows.
type Bucket = SmallVec<[Posting; 1]>;

/// A leader's entry in a seed's bucket: which end of the leader the seed
/// came from, and its offset from that end (see `Seed`).
#[derive(Debug, Clone, Copy)]
struct Posting {
    cluster: u32,
    offset: u16,
    at_end: bool,
}

// Evidence bits for a candidate leader: which end of the read matched a seed
// from which end of the leader. Same orientation needs START_START and
// END_END; reverse complement needs START_END and END_START.
const START_START: u8 = 1;
const END_END: u8 = 2;
const START_END: u8 = 4;
const END_START: u8 = 8;
const SAME_STRAND: u8 = START_START | END_END;
const OPPOSITE_STRAND: u8 = START_END | END_START;
// Set once a leader has been aligned in that orientation.
const TRIED_SAME: u8 = 16;
const TRIED_OPPOSITE: u8 = 32;

#[derive(Debug, Clone)]
struct Cluster {
    /// Input position of the leader (the cluster's first read).
    leader_read_idx: u32,
    best_read_idx: u32,
    best_score: Score,
}

/// Per-leader evidence bits for the current read: a dense array indexed by
/// cluster id. In dense groups a read can touch thousands of postings, and
/// this is measurably faster than a hash map. Entries from earlier reads are
/// recognized by their stamp, so nothing needs clearing between reads.
#[derive(Default)]
struct Evidence {
    stamp: u32,
    entries: Vec<(u32, u8)>,
}

impl Evidence {
    fn start_read(&mut self, clusters: usize) {
        self.entries.resize(clusters, (0, 0));
        self.stamp = self.stamp.wrapping_add(1);
        if self.stamp == 0 {
            // Wrapped: stale entries could now look current, so reset them.
            self.entries.fill((0, 0));
            self.stamp = 1;
        }
    }

    /// Evidence bits for `cluster` (zero if untouched for this read).
    fn bits(&mut self, cluster: u32) -> &mut u8 {
        let entry = &mut self.entries[cluster as usize];
        if entry.0 != self.stamp {
            *entry = (self.stamp, 0);
        }
        &mut entry.1
    }
}

/// Buffers for unpacking a leader during comparison.
#[derive(Default)]
struct LeaderScratch {
    start: Vec<u8>,
    end: Vec<u8>,
    full: Vec<u8>,
}

/// A read that matched a leader: their edit distance and the pair budget it
/// fit within.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct LeaderMatch {
    distance: usize,
    budget: usize,
}

/// Match a packed leader, unpacking its ends first and its full sequence
/// only after the endpoint and budget checks pass. A successful match carries
/// the exact edit distance; a failure says which stage rejected the pair.
fn matches_leader(
    read: &[u8],
    errors: (f32, f32),
    budget: &OnceCell<Option<usize>>,
    leaders: &LeaderStore,
    id: u32,
    scratch: &mut LeaderScratch,
    params: &OntDedupParams,
) -> Result<LeaderMatch, Rejection> {
    let len = leaders.len(id);
    let cap = whole_read_cap(read.len(), len, params);
    if read.len().abs_diff(len) > cap {
        return Err(Rejection::LengthCap { cap });
    }
    let (start, end) = end_windows(len, params);
    leaders.unpack_into(id, start, &mut scratch.start);
    leaders.unpack_into(id, end, &mut scratch.end);
    check_ends(read, &scratch.start, &scratch.end, params)?;
    // The same candidate may be tried in both orientations. Its summary and
    // cutoff are invariant, including rejection, so calculate the cutoff once.
    let budget = budget
        .get_or_init(|| pair_budget(read.len(), len, errors.0, errors.1, params))
        .ok_or(Rejection::NoBudget)?;
    if !lengths_compatible(read.len(), len, budget) {
        return Err(Rejection::LengthBudget { budget });
    }
    leaders.unpack_into(id, 0..len, &mut scratch.full);
    editdistancek::edit_distance_bounded(read, &scratch.full, budget)
        .map(|distance| LeaderMatch { distance, budget })
        .ok_or(Rejection::EditDistance { budget })
}

/// The postings in an offset-sorted bucket whose offsets are compatible with
/// `offset`.
fn compatible_postings<'a>(
    bucket: &'a [Posting],
    offset: u16,
    params: &OntDedupParams,
) -> &'a [Posting] {
    let (lo, hi) = compatible_offset_range(offset, params);
    let first = bucket.partition_point(|p| p.offset < lo);
    let last = bucket.partition_point(|p| p.offset <= hi);
    &bucket[first..last]
}

/// Exemplar ranking: mean Phred quality first, then length, compared
/// lexicographically. The arithmetic mean of Phred scores deliberately
/// matches the Illumina path (issue #6 discusses better quality summaries).
type Score = (f64, usize);

fn score(len: usize, quality_len: usize, phred_sum: u64) -> Score {
    let mean_q = if quality_len == 0 {
        0.0
    } else {
        phred_sum as f64 / quality_len as f64
    };
    (mean_q, len)
}

/// Counters describing the work done, for tuning and diagnostics.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct OntDedupStats {
    /// Reads processed.
    pub reads: usize,
    /// Clusters created (one per leader).
    pub clusters: usize,
    /// Reads without seeds at both ends (too short or no valid k-mers);
    /// each becomes a singleton cluster.
    pub unseeded_reads: usize,
    /// Reads with empty or exactly constant qualities (assumed-rate path).
    pub unavailable_quality_reads: usize,
    /// Candidate comparisons (as counted in `candidates_compared`) where the
    /// read or the leader had no usable qualities.
    pub assumed_rate_comparisons: usize,
    /// Bucket entries examined, summed over reads.
    pub postings_visited: usize,
    /// Alignments against leaders with seed evidence at both ends (one per
    /// orientation tried), summed over reads.
    pub candidates_compared: usize,
}

/// How a read joined an existing cluster: the comparison with the cluster's
/// leader that accepted it. Recorded only after `record_matches`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct OntReadMatch {
    /// Input position of the leader the read matched.
    pub leader_idx: usize,
    /// Edit distance between the read and the leader.
    pub distance: usize,
    /// Pair budget the distance had to fit within.
    pub budget: usize,
    /// Length of the leader.
    pub leader_len: usize,
    /// Whether the read matched the leader's reverse complement.
    pub reverse: bool,
}

/// `OntReadMatch`, stored compactly.
#[derive(Debug, Clone, Copy)]
struct StoredMatch {
    leader_idx: u32,
    distance: u32,
    budget: u32,
    leader_len: u32,
    reverse: bool,
}

/// Streaming deduplicator for single-end ONT reads; see the module docs and
/// `docs/ont-design.md`. Feed reads with `process_read_by_index`, call
/// `finalize`, then query exemplars.
pub struct OntDedupContext {
    dedup_params: OntDedupParams,
    minimizer_params: OntMinimizerParams,

    /// Seed hash -> leaders with that seed at either end, sorted by offset
    /// (then insertion order) so a lookup can visit just the compatible
    /// offset range. Dense groups make some buckets very large.
    buckets: FxHashMap<u64, Bucket>,
    /// Leader sequences, indexed by cluster id.
    leaders: LeaderStore,
    /// Raw expected errors for each immutable leader (-1 means unavailable).
    leader_errors: Vec<f32>,

    /// Indexed by cluster id (the order clusters were created).
    clusters: Vec<Cluster>,
    /// Read index -> cluster id while streaming; read index -> exemplar read
    /// index after `finalize()`.
    results: Vec<u32>,

    stats: OntDedupStats,
    finalized: bool,
    /// Per-read match details, indexed by read index, when enabled by
    /// `record_matches`. None for leaders.
    matches: Option<Vec<Option<StoredMatch>>>,

    // Per-read scratch space, kept to avoid reallocating.
    hash_scratch: Vec<u64>,
    read_scratch: Vec<u8>,
    rc_scratch: Vec<u8>,
    leader_scratch: LeaderScratch,
    /// Evidence bits per leader for the current read, and leaders ready to
    /// align.
    evidence: Evidence,
    candidates: Vec<u32>,

    #[cfg(feature = "debug-log")]
    debug_log: Option<super::debug_log::DebugLog>,
}

impl OntDedupContext {
    /// Panics if minimizer or duplicate-matching parameters are invalid.
    pub fn new(dedup_params: OntDedupParams, minimizer_params: OntMinimizerParams) -> Self {
        let p = &minimizer_params;
        if let Err(e) = OntMinimizerParams::new(p.kmer_len, p.window_len, p.num_windows) {
            panic!("invalid OntMinimizerParams: {e}");
        }
        if let Err(e) = dedup_params.validate() {
            panic!("invalid OntDedupParams: {e}");
        }
        Self {
            dedup_params,
            minimizer_params,
            buckets: FxHashMap::default(),
            leaders: LeaderStore::default(),
            leader_errors: Vec::new(),
            clusters: Vec::new(),
            results: Vec::new(),
            stats: OntDedupStats::default(),
            finalized: false,
            matches: None,
            hash_scratch: Vec::new(),
            read_scratch: Vec::new(),
            rc_scratch: Vec::new(),
            leader_scratch: LeaderScratch::default(),
            evidence: Evidence::default(),
            candidates: Vec::new(),
            #[cfg(feature = "debug-log")]
            debug_log: None,
        }
    }

    /// Record, for each read that joins an existing cluster, the leader it
    /// matched and their edit distance (see `read_match`). Call before
    /// processing reads. Costs 20 bytes per read.
    pub fn record_matches(&mut self) {
        assert!(
            self.results.is_empty(),
            "record_matches must be called before processing reads"
        );
        self.matches = Some(Vec::new());
    }

    /// Log every comparison, and every read that starts a cluster, to `out`
    /// as TSV (format in `src/ont/debug_log.rs`). Call before processing
    /// reads, and `finish_debug_log` when done.
    #[cfg(feature = "debug-log")]
    pub fn set_debug_log(&mut self, out: Box<dyn std::io::Write>) {
        self.debug_log = Some(super::debug_log::DebugLog::new(out));
    }

    /// Flush and close the debug log, reporting the first write error.
    #[cfg(feature = "debug-log")]
    pub fn finish_debug_log(&mut self) -> std::io::Result<()> {
        self.debug_log.take().map_or(Ok(()), |log| log.finish())
    }

    /// Process one read. `idx` must be the read's position in the input:
    /// indices start at 0, each is used once, and they should be contiguous.
    /// (As in the Illumina path, an index that is skipped is still counted by
    /// `stats` and reports cluster 0's exemplar.) Quality is Phred+33.
    ///
    /// A nonempty quality slice must match sequence length and contain only
    /// valid Phred+33 bytes (33..=126); otherwise this method panics. Empty or
    /// exactly constant qualities use `assumed_error_rate`, including genuine
    /// constant qualities. Varied placeholders cannot reliably be detected.
    ///
    /// Returns the cluster id the read was assigned to.
    pub fn process_read_by_index(&mut self, idx: usize, seq: &[u8], qual: &[u8]) -> u32 {
        assert!(
            !self.finalized,
            "process_read_by_index called after finalize()"
        );
        let read_idx = u32::try_from(idx).expect("read index must fit in u32");
        let summary = quality_summary(seq.len(), qual);
        let errors = summary.errors;
        let score = score(seq.len(), qual.len(), summary.phred_sum);
        if errors < 0.0 {
            self.stats.unavailable_quality_reads += 1;
        }
        self.stats.reads += 1;

        // Comparisons are case-sensitive, so normalize case once.
        let mut read = std::mem::take(&mut self.read_scratch);
        read.clear();
        read.extend(seq.iter().map(u8::to_ascii_uppercase));

        let seeds = end_seeds(&read, &self.minimizer_params, &mut self.hash_scratch);
        // A leader needs seeds at both ends to ever be found.
        let indexable = !seeds.start.is_empty() && !seeds.end.is_empty();
        if !indexable {
            self.stats.unseeded_reads += 1;
        }
        #[cfg(feature = "debug-log")]
        let compared_before = self.stats.candidates_compared;
        let matched = self.find_matching_cluster(read_idx, &read, errors, &seeds);
        if let Some(matches) = &mut self.matches {
            if matches.len() <= idx {
                matches.resize(idx + 1, None);
            }
            let narrow = |n: usize| u32::try_from(n).unwrap_or(u32::MAX);
            matches[idx] = matched.map(|(cluster, m, reverse)| StoredMatch {
                leader_idx: self.clusters[cluster as usize].leader_read_idx,
                distance: narrow(m.distance),
                budget: narrow(m.budget),
                leader_len: narrow(self.leaders.len(cluster)),
                reverse,
            });
        }
        #[cfg(feature = "debug-log")]
        if matched.is_none()
            && let Some(log) = &mut self.debug_log
        {
            let compared = self.stats.candidates_compared - compared_before;
            log.new_cluster(
                read_idx,
                read.len(),
                compared,
                (seeds.start.len(), seeds.end.len()),
            );
        }

        let cluster_id = match matched.map(|(cluster, ..)| cluster) {
            Some(cluster_id) => {
                let cluster = &mut self.clusters[cluster_id as usize];
                if score > cluster.best_score {
                    cluster.best_read_idx = read_idx;
                    cluster.best_score = score;
                }
                cluster_id
            }
            None => {
                let cluster_id = u32::try_from(self.clusters.len()).expect("too many clusters");
                self.clusters.push(Cluster {
                    leader_read_idx: read_idx,
                    best_read_idx: read_idx,
                    best_score: score,
                });
                // An unindexed leader is never compared, so store an empty
                // placeholder to keep cluster ids aligned with leader ids
                // without keeping its sequence.
                self.leaders.push(if indexable { &read } else { &[] });
                self.leader_errors.push(errors);
                if indexable {
                    for (at_end, end) in [(false, &seeds.start), (true, &seeds.end)] {
                        for seed in end {
                            let bucket = self.buckets.entry(seed.hash).or_default();
                            let pos = bucket.partition_point(|p| p.offset <= seed.offset);
                            let posting = Posting {
                                cluster: cluster_id,
                                offset: seed.offset,
                                at_end,
                            };
                            bucket.insert(pos, posting);
                        }
                    }
                }
                cluster_id
            }
        };
        self.read_scratch = read;

        if self.results.len() <= idx {
            self.results.resize(idx + 1, 0);
        }
        self.results[idx] = cluster_id;
        cluster_id
    }

    /// First leader that `read` duplicates in an allowed orientation, with
    /// the match and whether it was against the leader's reverse complement.
    ///
    /// Seeds are consulted from the read ends inward, one window per end at
    /// a time. Each leader posting with a compatible offset adds evidence
    /// for the (read end, leader end) pair it links. As soon as a leader has
    /// evidence at both ends in a consistent orientation it is aligned, and
    /// the search stops at the first match. Seeds near the ends are the most
    /// precise, and in dense groups most reads match early, which avoids
    /// scanning the large buckets of inner seeds.
    fn find_matching_cluster(
        &mut self,
        read_idx: u32,
        read: &[u8],
        errors: f32,
        seeds: &EndSeeds,
    ) -> Option<(u32, LeaderMatch, bool)> {
        self.evidence.start_read(self.clusters.len());
        let mut rc_ready = false;
        for window in 0..seeds.start.len().max(seeds.end.len()) {
            self.collect_evidence(seeds, window);
            if let Some(found) = self.align_ready(read_idx, read, errors, &mut rc_ready) {
                return Some(found);
            }
        }
        None
    }

    /// Add evidence from both ends' seeds in `window`, queueing leaders that
    /// just gained two-end evidence in some orientation.
    fn collect_evidence(&mut self, seeds: &EndSeeds, window: usize) {
        let params = &self.dedup_params;
        let evidence = &mut self.evidence;
        let ready = &mut self.candidates;
        ready.clear();
        for (read_at_end, end) in [(false, &seeds.start), (true, &seeds.end)] {
            let Some(seed) = end.get(window) else {
                continue;
            };
            let Some(bucket) = self.buckets.get(&seed.hash) else {
                continue;
            };
            let in_range = compatible_postings(bucket, seed.offset, params);
            self.stats.postings_visited += in_range.len();
            for posting in in_range {
                let bit = match (read_at_end, posting.at_end) {
                    (false, false) => START_START,
                    (true, true) => END_END,
                    (false, true) => START_END,
                    (true, false) => END_START,
                };
                let bits = evidence.bits(posting.cluster);
                let before = *bits;
                *bits |= bit;
                let completed = |b: u8, mask: u8| b & mask != mask && *bits & mask == mask;
                // Either pattern queues the leader, even without RC tolerance:
                // misleading seeds can produce crossed evidence for a forward
                // duplicate, and `align_ready` applies the strand restriction.
                if completed(before, SAME_STRAND) || completed(before, OPPOSITE_STRAND) {
                    ready.push(posting.cluster);
                }
            }
        }
    }

    /// Align `read` against the queued leaders, in queue order; returns the
    /// first match. Seed evidence picks the orientation to try first, but
    /// the other allowed orientation is tried too: in terminal inverted
    /// repeats, seeds from one end can match the other end's sequence and
    /// point the wrong way. Each orientation is tried at most once per
    /// leader.
    fn align_ready(
        &mut self,
        read_idx: u32,
        read: &[u8],
        errors: f32,
        rc_ready: &mut bool,
    ) -> Option<(u32, LeaderMatch, bool)> {
        let _ = read_idx; // used only by the debug log
        let params = &self.dedup_params;
        for &cluster in self.candidates.iter() {
            let budget = OnceCell::new();
            let bits = self.evidence.bits(cluster);
            let order = if *bits & SAME_STRAND == SAME_STRAND {
                [(false, TRIED_SAME), (true, TRIED_OPPOSITE)]
            } else {
                [(true, TRIED_OPPOSITE), (false, TRIED_SAME)]
            };
            for (reverse, tried) in order {
                let bits = self.evidence.bits(cluster);
                if *bits & tried != 0 || (reverse && !params.rc_tolerant) {
                    continue;
                }
                *bits |= tried;
                self.stats.candidates_compared += 1;
                let oriented = if reverse {
                    // Computed once per read, and only if needed.
                    if !*rc_ready {
                        reverse_complement_into(read, &mut self.rc_scratch);
                        *rc_ready = true;
                    }
                    &self.rc_scratch[..]
                } else {
                    read
                };
                let leader_errors = self.leader_errors[cluster as usize];
                if errors < 0.0 || leader_errors < 0.0 {
                    self.stats.assumed_rate_comparisons += 1;
                }
                let scratch = &mut self.leader_scratch;
                let outcome = matches_leader(
                    oriented,
                    (errors, leader_errors),
                    &budget,
                    &self.leaders,
                    cluster,
                    scratch,
                    params,
                );
                #[cfg(feature = "debug-log")]
                if let Some(log) = &mut self.debug_log {
                    log.comparison(
                        read_idx,
                        self.clusters[cluster as usize].leader_read_idx,
                        reverse,
                        (read.len(), self.leaders.len(cluster)),
                        &outcome.map(|m| (m.distance, m.budget)),
                    );
                }
                if let Ok(found) = outcome {
                    return Some((cluster, found, reverse));
                }
            }
        }
        None
    }

    /// Resolve every read to its cluster's best read. Must be called before
    /// querying exemplars; frees the seed index, leaders, and scratch buffers.
    pub fn finalize(&mut self) {
        if self.finalized {
            return;
        }
        for result in &mut self.results {
            *result = self.clusters[*result as usize].best_read_idx;
        }
        self.finalized = true;
        self.buckets = FxHashMap::default();
        self.leaders = LeaderStore::default();
        self.leader_errors = Vec::new();
        self.evidence = Evidence::default();
        self.candidates = Vec::new();
        self.hash_scratch = Vec::new();
        self.read_scratch = Vec::new();
        self.rc_scratch = Vec::new();
        self.leader_scratch = LeaderScratch::default();
    }

    /// (total reads, clusters), as in the Illumina `DedupContext::stats`.
    pub fn stats(&self) -> (usize, usize) {
        (self.results.len(), self.clusters.len())
    }

    /// Work counters for tuning and diagnostics.
    pub fn detailed_stats(&self) -> OntDedupStats {
        OntDedupStats {
            clusters: self.clusters.len(),
            ..self.stats.clone()
        }
    }

    /// Indices of all exemplar reads (the best read in each cluster).
    /// Must be called after `finalize()`.
    pub fn get_exemplar_indices(&self) -> AHashSet<usize> {
        assert!(
            self.finalized,
            "get_exemplar_indices must be called after finalize()"
        );
        self.clusters
            .iter()
            .map(|c| c.best_read_idx as usize)
            .collect()
    }

    /// Exemplar read index for a read. Must be called after `finalize()`.
    pub fn get_exemplar_index(&self, read_idx: usize) -> usize {
        assert!(
            self.finalized,
            "get_exemplar_index must be called after finalize()"
        );
        self.results[read_idx] as usize
    }

    /// How a read joined its cluster, or None if it is a leader (or was not
    /// processed). Requires `record_matches`.
    pub fn read_match(&self, read_idx: usize) -> Option<OntReadMatch> {
        let matches = self
            .matches
            .as_ref()
            .expect("read_match requires record_matches()");
        let m = matches.get(read_idx).copied().flatten()?;
        Some(OntReadMatch {
            leader_idx: m.leader_idx as usize,
            distance: m.distance as usize,
            budget: m.budget as usize,
            leader_len: m.leader_len as usize,
            reverse: m.reverse,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ont::compare::offsets_compatible;
    use crate::ont::test_util::{random_seq, substitute};

    #[test]
    fn packed_leader_staged_checks() {
        use rand::{SeedableRng, rngs::StdRng};

        let mut rng = StdRng::seed_from_u64(145);
        let params = OntDedupParams::default();
        for verbatim in [false, true] {
            let mut leader = random_seq(600, &mut rng);
            if verbatim {
                leader[100] = b'N';
            }
            let mut inserted = leader.clone();
            inserted.splice(200..200, *b"ACG");
            let mut divergent = leader.clone();
            for pos in 200..240 {
                substitute(&mut divergent, pos);
            }
            // None means a match; otherwise the stage that rejects the pair.
            let reads = [
                (leader.clone(), None),
                (Vec::new(), Some("length_cap")),
                (leader[2..].to_vec(), None),
                (inserted, None),
                (leader[3..].to_vec(), Some("start_displaced")),
                (leader[..597].to_vec(), Some("end_displaced")),
                (leader[..500].to_vec(), Some("length_cap")),
                (
                    [&leader[..200], &leader[220..]].concat(),
                    Some("length_budget"),
                ),
                (divergent, Some("edit_distance")),
            ];
            let mut leaders = LeaderStore::default();
            let id = leaders.push(&leader);
            let mut scratch = LeaderScratch::default();
            for (read, expected) in reads {
                for swapped in [false, true] {
                    let (a, b) = if swapped {
                        (&leader, &read)
                    } else {
                        (&read, &leader)
                    };
                    let mut reverse_store = LeaderStore::default();
                    let (store, id) = if swapped {
                        let reverse_id = reverse_store.push(b);
                        (&reverse_store, reverse_id)
                    } else {
                        (&leaders, id)
                    };
                    let cached = OnceCell::new();
                    // Repeated attempts also check the production budget cache.
                    for _ in 0..2 {
                        let production = matches_leader(
                            a,
                            (-1.0, -1.0),
                            &cached,
                            store,
                            id,
                            &mut scratch,
                            &params,
                        )
                        .err()
                        .map(|r| r.stage());
                        assert_eq!(
                            production,
                            expected,
                            "verbatim={verbatim} swapped={swapped} len={}",
                            a.len()
                        );
                    }
                }
            }
        }
        // A short identical pair has a negative statistical budget.
        let seq = random_seq(50, &mut rng);
        let mut leaders = LeaderStore::default();
        let id = leaders.push(&seq);
        assert_eq!(
            matches_leader(
                &seq,
                (-1.0, -1.0),
                &OnceCell::new(),
                &leaders,
                id,
                &mut LeaderScratch::default(),
                &params,
            ),
            Err(Rejection::NoBudget)
        );
    }

    #[test]
    fn unindexed_leaders_store_no_sequence() {
        use rand::{SeedableRng, rngs::StdRng};
        let mut rng = StdRng::seed_from_u64(145);
        let seq = random_seq(1200, &mut rng);
        // Masked ends leave no valid seeds; the N would otherwise force
        // verbatim storage.
        let mut masked = seq.clone();
        masked[..300].fill(b'N');
        let reads = [
            seq.clone(),
            masked.clone(),
            vec![b'A'; 800],
            masked,
            seq.clone(),
        ];
        let mut ctx =
            OntDedupContext::new(OntDedupParams::default(), OntMinimizerParams::default());
        ctx.record_matches();
        for (idx, read) in reads.iter().enumerate() {
            ctx.process_read_by_index(idx, read, &vec![b'5'; read.len()]);
        }
        assert_eq!(ctx.detailed_stats().unseeded_reads, 3);
        // Clusters 1-3 are the unseeded reads; only cluster 0 holds bases.
        assert_eq!(ctx.leaders.len(0), 1200);
        for cluster in 1..4 {
            assert_eq!(ctx.leaders.len(cluster), 0);
        }
        // 1200 bases at 4 per byte; nothing verbatim.
        assert_eq!(ctx.leaders.sequence_bytes(), 300);
        ctx.finalize();
        assert_eq!(
            (0..5)
                .map(|i| ctx.get_exemplar_index(i))
                .collect::<Vec<_>>(),
            [0, 1, 2, 3, 0]
        );
        for idx in 1..4 {
            assert!(ctx.read_match(idx).is_none());
        }
        let m = ctx.read_match(4).unwrap();
        assert_eq!((m.leader_idx, m.leader_len, m.distance), (0, 1200, 0));
    }

    #[test]
    fn finalize_releases_comparison_buffers_and_preserves_exemplars() {
        use rand::{SeedableRng, rngs::StdRng};
        let mut rng = StdRng::seed_from_u64(144);
        let seq = random_seq(1200, &mut rng);
        let mut ctx =
            OntDedupContext::new(OntDedupParams::default(), OntMinimizerParams::default());
        ctx.process_read_by_index(0, &seq, &vec![b'5'; seq.len()]);
        ctx.process_read_by_index(
            1,
            &crate::ont::reverse_complement(&seq),
            &vec![b'?'; seq.len()],
        );
        assert!(!ctx.leader_scratch.full.is_empty());
        assert!(!ctx.evidence.entries.is_empty());
        ctx.finalize();
        for capacity in [
            ctx.evidence.entries.capacity(),
            ctx.candidates.capacity(),
            ctx.hash_scratch.capacity(),
            ctx.read_scratch.capacity(),
            ctx.rc_scratch.capacity(),
            ctx.leader_scratch.start.capacity(),
            ctx.leader_scratch.end.capacity(),
            ctx.leader_scratch.full.capacity(),
        ] {
            assert_eq!(capacity, 0);
        }
        ctx.finalize();
        assert_eq!(ctx.stats(), (2, 1));
        assert_eq!(ctx.get_exemplar_index(0), 1);
        assert_eq!(ctx.get_exemplar_index(1), 1);
    }

    #[test]
    fn offset_allowance_grows_with_distance_from_the_end() {
        let params = OntDedupParams::default();
        // Near the end: 2 + 3 + ceil(0.04 * 10) = 6 bases.
        assert!(offsets_compatible(10, 4, &params));
        assert!(!offsets_compatible(10, 3, &params));
        // 250 bases in: plus ceil(0.04 * 250) = 10 bases of indel drift.
        assert!(offsets_compatible(250, 235, &params));
        assert!(!offsets_compatible(250, 234, &params));
        assert!(offsets_compatible(235, 250, &params));
    }

    #[test]
    fn offset_range_is_exactly_the_compatible_offsets() {
        for max_end_offset in [0, 2, 10] {
            let params = OntDedupParams {
                max_end_offset,
                ..Default::default()
            };
            for a in (0..2000).step_by(7).chain([u16::MAX - 10, u16::MAX]) {
                let (lo, hi) = compatible_offset_range(a, &params);
                for b in (0..2600).chain(u16::MAX - 20..=u16::MAX) {
                    assert_eq!(
                        (lo..=hi).contains(&b),
                        offsets_compatible(a, b, &params),
                        "a={a} b={b}"
                    );
                }
            }
        }
    }

    #[test]
    fn misleading_seed_orientation_falls_back_to_the_other_strand() {
        // Leader = P + M + rc(Q) and read = Q + M + rc(P), where Q is P with
        // one base changed inside each of P's start minimizers. The two are
        // forward duplicates (a few substitutions at each end), but no start
        // seed is shared in the forward orientation, while the read's start
        // (Q) matches the leader's end (rc(Q)) exactly. So all seed
        // evidence points to the reverse complement.
        use crate::ont::reverse_complement;
        use rand::SeedableRng;
        use rand::rngs::StdRng;
        let mut rng = StdRng::seed_from_u64(1);
        let minimizer_params = OntMinimizerParams::default();
        let p = random_seq(256, &mut rng);
        let m = random_seq(1500, &mut rng);
        let mut q = p.clone();
        for seed in &end_seeds(&p, &minimizer_params, &mut Vec::new()).start {
            let pos = usize::from(seed.offset) + 7;
            substitute(&mut q, pos);
        }
        let leader = [&p[..], &m, &reverse_complement(&q)].concat();
        let read = [&q[..], &m, &reverse_complement(&p)].concat();
        for rc_tolerant in [true, false] {
            let params = OntDedupParams {
                rc_tolerant,
                ..Default::default()
            };
            let mut ctx = OntDedupContext::new(params, minimizer_params.clone());
            let qual = vec![b'5'; leader.len()];
            ctx.process_read_by_index(0, &leader, &qual);
            ctx.process_read_by_index(1, &read, &qual);
            ctx.finalize();
            // Found via reverse-complement evidence, matched forward, with
            // or without RC tolerance.
            assert_eq!(ctx.stats(), (2, 1), "rc_tolerant={rc_tolerant}");
        }
    }

    #[test]
    fn bucket_lookup_returns_exactly_the_compatible_postings() {
        let params = OntDedupParams::default();
        let posting = |offset| Posting {
            cluster: u32::from(offset),
            offset,
            at_end: false,
        };
        let bucket: Vec<Posting> = (0..400).map(posting).collect();
        for a in [0, 1, 50, 200, 399] {
            let found: Vec<u16> = compatible_postings(&bucket, a, &params)
                .iter()
                .map(|p| p.offset)
                .collect();
            let expected: Vec<u16> = (0..400)
                .filter(|&b| offsets_compatible(a, b, &params))
                .collect();
            assert_eq!(found, expected, "a={a}");
        }
    }

    #[test]
    fn evidence_resets_when_its_stamp_wraps() {
        let mut evidence = Evidence::default();
        evidence.start_read(2);
        *evidence.bits(0) = START_START;
        // Force the stamp to wrap on the next read, then again after a cycle.
        evidence.stamp = u32::MAX;
        evidence.entries[1] = (1, END_END); // would look current after a naive wrap
        evidence.start_read(2);
        assert_eq!(evidence.stamp, 1);
        assert_eq!(*evidence.bits(0), 0);
        assert_eq!(*evidence.bits(1), 0);
    }

    #[test]
    #[should_panic(expected = "invalid OntDedupParams")]
    fn new_rejects_invalid_params() {
        OntDedupContext::new(
            OntDedupParams {
                protect_divergence: 0.0,
                ..Default::default()
            },
            OntMinimizerParams::default(),
        );
    }
}
