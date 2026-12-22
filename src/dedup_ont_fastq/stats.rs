//! Per-read statistics: each read's cluster, and its similarity to its
//! cluster's leader (the read it was compared with) and exemplar (the read
//! kept).

use nao_dedup::ont::{OntDedupContext, reverse_complement};
use std::io::{self, Write};

pub const HEADER: &str = "read_idx\tread_id\tread_len\tmean_quality\tcluster_size\t\
leader_idx\texemplar_idx\tstrand_to_leader\tdistance_to_leader\tbudget_to_leader\t\
identity_to_leader\tstrand_to_exemplar\tdistance_to_exemplar\tidentity_to_exemplar";

/// Uppercase, as the library compares reads.
pub fn normalize(seq: &[u8]) -> Vec<u8> {
    seq.to_ascii_uppercase()
}

/// 1 - distance / longer length: the fraction of the longer read's length not
/// accounted for by edits.
fn identity(distance: usize, a_len: usize, b_len: usize) -> f64 {
    let longer = a_len.max(b_len);
    if longer == 0 {
        1.0
    } else {
        1.0 - distance as f64 / longer as f64
    }
}

fn strand(reverse: bool) -> &'static str {
    if reverse { "opposite" } else { "same" }
}

/// Running summary of one similarity column, over reads other than the
/// target itself.
#[derive(Default)]
struct Summary {
    identities: Vec<f64>,
}

/// Mean, minimum, 5th percentile and median of `values` (sorted in place),
/// or None if empty.
///
/// Quantiles are nearest-rank, so each is an observed identity rather than
/// an interpolation: the value at sorted index `round((n - 1) * q)`, with
/// halves rounded up. For an even count the median is therefore the upper
/// of the two middle values.
fn summarize(values: &mut [f64]) -> Option<(f64, f64, f64, f64)> {
    if values.is_empty() {
        return None;
    }
    values.sort_by(f64::total_cmp);
    let mean = values.iter().sum::<f64>() / values.len() as f64;
    let quantile = |q: f64| values[((values.len() - 1) as f64 * q).round() as usize];
    Some((mean, values[0], quantile(0.05), quantile(0.5)))
}

impl Summary {
    fn report(&mut self, label: &str) {
        let n = self.identities.len();
        match summarize(&mut self.identities) {
            None => eprintln!("  Identity to {label}: no reads besides the {label}s"),
            Some((mean, min, p5, median)) => eprintln!(
                "  Identity to {label} ({n} reads): mean {mean:.4}, min {min:.4}, 5th percentile {p5:.4}, median {median:.4}"
            ),
        }
    }
}

/// Writes one stats row per read and summarizes identities.
pub struct StatsWriter<'a> {
    ctx: &'a OntDedupContext,
    group_sizes: &'a [u32],
    to_leader: Summary,
    to_exemplar: Summary,
}

impl<'a> StatsWriter<'a> {
    pub fn new(ctx: &'a OntDedupContext, group_sizes: &'a [u32]) -> Self {
        Self {
            ctx,
            group_sizes,
            to_leader: Summary::default(),
            to_exemplar: Summary::default(),
        }
    }

    /// Write the row for read `idx`. `exemplar_seq` is the exemplar's
    /// normalized sequence (needed unless the read is its own exemplar).
    pub fn write_row(
        &mut self,
        out: &mut dyn Write,
        idx: usize,
        id: &[u8],
        seq: &[u8],
        qual: &[u8],
        exemplar_seq: Option<&[u8]>,
    ) -> io::Result<()> {
        let ctx = self.ctx;
        let exemplar = ctx.get_exemplar_index(idx);
        let mean_quality = if qual.is_empty() {
            "NA".to_string()
        } else {
            let sum: u64 = qual.iter().map(|&q| u64::from(q - 33)).sum();
            format!("{:.2}", sum as f64 / qual.len() as f64)
        };
        out.write_all(format!("{idx}\t").as_bytes())?;
        out.write_all(id)?;
        write!(
            out,
            "\t{}\t{mean_quality}\t{}\t",
            seq.len(),
            self.group_sizes[exemplar]
        )?;
        let joined = ctx.read_match(idx);
        match joined {
            None => write!(out, "{idx}\t{exemplar}\tsame\t0\tNA\t1.0000\t")?,
            Some(m) => {
                let leader_identity = identity(m.distance, seq.len(), m.leader_len);
                self.to_leader.identities.push(leader_identity);
                write!(
                    out,
                    "{}\t{exemplar}\t{}\t{}\t{}\t{leader_identity:.4}\t",
                    m.leader_idx,
                    strand(m.reverse),
                    m.distance,
                    m.budget,
                )?
            }
        }
        if exemplar == idx {
            return writeln!(out, "same\t0\t1.0000");
        }
        let exemplar_seq = exemplar_seq.expect("exemplar sequence for a non-exemplar read");
        // Both reads were compared with the same leader, so their relative
        // strand is known, and by the triangle inequality their distance is
        // at most the sum of their distances to the leader.
        let exemplar_match = ctx.read_match(exemplar);
        let reverse =
            joined.is_some_and(|m| m.reverse) != exemplar_match.is_some_and(|m| m.reverse);
        let bound = joined.map_or(0, |m| m.distance) + exemplar_match.map_or(0, |m| m.distance);
        let seq = normalize(seq);
        let oriented = if reverse {
            reverse_complement(&seq)
        } else {
            seq
        };
        let distance = editdistancek::edit_distance_bounded(&oriented, exemplar_seq, bound)
            .or_else(|| {
                // Unreachable if the triangle inequality holds; never fail.
                let longer = oriented.len().max(exemplar_seq.len());
                editdistancek::edit_distance_bounded(&oriented, exemplar_seq, longer)
            })
            .expect("edit distance is at most the longer length");
        let exemplar_identity = identity(distance, oriented.len(), exemplar_seq.len());
        self.to_exemplar.identities.push(exemplar_identity);
        writeln!(
            out,
            "{}\t{distance}\t{exemplar_identity:.4}",
            strand(reverse)
        )
    }

    /// Print identity summaries to stderr.
    pub fn report(mut self) {
        eprintln!("Similarity statistics:");
        self.to_leader.report("leader");
        self.to_exemplar.report("exemplar");
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn summaries_use_nearest_rank_quantiles() {
        assert_eq!(summarize(&mut []), None);
        // Even count with distinct middles: the median is the upper middle.
        let (mean, min, p5, median) = summarize(&mut [0.4, 0.1, 0.3, 0.2]).unwrap();
        assert!((mean - 0.25).abs() < 1e-12);
        assert_eq!((min, p5, median), (0.1, 0.1, 0.3));
        // Odd count: the middle value; 5th percentile at index round(0.2) = 0.
        let (_, _, p5, median) = summarize(&mut [0.9, 0.5, 0.7, 0.6, 0.8]).unwrap();
        assert_eq!((p5, median), (0.5, 0.7));
        // With 21 values the 5th percentile is index 1, not the minimum.
        let mut values: Vec<f64> = (0..21).map(f64::from).collect();
        let (_, min, p5, median) = summarize(&mut values).unwrap();
        assert_eq!((min, p5, median), (0.0, 1.0, 10.0));
    }

    #[test]
    fn identity_is_relative_to_the_longer_read() {
        assert_eq!(identity(0, 0, 0), 1.0);
        assert_eq!(identity(10, 100, 90), 0.9);
        assert_eq!(identity(10, 90, 100), 0.9);
    }
}
