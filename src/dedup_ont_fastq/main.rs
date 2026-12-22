//! Deduplicate single-end ONT reads from TSV or FASTQ.
//!
//! Stream reads into clusters, then optionally reread to write every row
//! annotated with its exemplar (TSV) or exemplar records only (FASTQ).
//!
//! The interface follows the Illumina similarity tool,
//! `mark_duplicates_similarity`, which the pipeline runs on the same kind of
//! table: named `-i/--input` and `-o/--output` instead of positional paths,
//! TSV input by default, and the same `sim_dup_exemplar` and
//! `sim_dup_group_size` output columns. Keeping the two in line lets the ONT
//! and short-read pipeline steps call their tools the same way. FASTQ input,
//! which the Illumina similarity tool lacks, is opt-in with `--fastq`.

mod input;
mod output;
mod stats;

use clap::Parser;
use input::{TsvColumns, invalid, open_input, with_path};
use nao_dedup::ont::{OntDedupContext, OntDedupParams, OntMinimizerParams};
use output::Output;
use stats::StatsWriter;
use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};

#[derive(Parser)]
#[command(name = "dedup_ont_fastq")]
#[command(about = "Deduplicate single-end ONT reads (TSV, or FASTQ with --fastq)", long_about = None)]
struct Cli {
    // -i/--input and -o/--output are named, not positional, to match the
    // Illumina similarity tool (mark_duplicates_similarity); see the module
    // docs.
    /// Input TSV, or FASTQ with --fastq (plain or gzip), or - for stdin.
    /// --output and --stats require a regular file; streams require
    /// --assignments alone
    #[arg(short, long, value_name = "PATH")]
    input: PathBuf,

    /// Output file; gzip-compressed if it ends in .gz. TSV input writes every
    /// row plus sim_dup_exemplar and sim_dup_group_size columns; FASTQ input
    /// writes exemplars only. Optional with --assignments or --stats
    #[arg(short, long, value_name = "PATH")]
    output: Option<PathBuf>,

    /// Write each read's exemplar as TSV (read_idx, exemplar_idx;
    /// 0-based positions in the input)
    #[arg(long, value_name = "PATH")]
    assignments: Option<PathBuf>,

    /// Read FASTQ instead of the default TSV. TSV is the default to match the
    /// Illumina similarity tool, which reads only TSV
    #[arg(long)]
    fastq: bool,

    /// TSV column holding the read ID
    #[arg(
        long,
        value_name = "NAME",
        default_value = "seq_id",
        conflicts_with = "fastq"
    )]
    id_column: String,

    /// TSV column holding the read sequence
    #[arg(
        long,
        value_name = "NAME",
        default_value = "query_seq",
        conflicts_with = "fastq"
    )]
    seq_column: String,

    /// TSV column holding the Phred+33 quality string (may be empty)
    #[arg(
        long,
        value_name = "NAME",
        default_value = "query_qual",
        conflicts_with = "fastq"
    )]
    qual_column: String,

    /// Write per-read statistics as TSV (gzip if it ends in .gz): each read's
    /// cluster, leader and exemplar, and its edit distance and identity to
    /// both. Requires a regular file --input
    #[arg(long, value_name = "PATH")]
    stats: Option<PathBuf>,

    /// Endpoint displacement (bases) allowed at each end; plus --max-end-errors,
    /// must be less than --end-window-len
    #[arg(long, value_name = "N", default_value_t = OntDedupParams::default().max_end_offset)]
    max_end_offset: usize,

    /// Strain divergence against which to protect
    #[arg(long, value_name = "FRAC", default_value_t = OntDedupParams::default().protect_divergence)]
    protect_divergence: f64,
    /// Expected error rate for empty or exactly constant qualities
    #[arg(long, value_name = "FRAC", default_value_t = OntDedupParams::default().assumed_error_rate)]
    assumed_error_rate: f64,

    /// Only match reads in the same orientation (for directional libraries)
    #[arg(long)]
    no_rc: bool,

    /// Bases inward from each read end aligned by the endpoint check
    #[arg(long, help_heading = "Tuning", value_name = "N", default_value_t = OntDedupParams::default().end_window_len)]
    end_window_len: usize,

    /// Edits allowed within each endpoint window
    #[arg(long, help_heading = "Tuning", value_name = "N", default_value_t = OntDedupParams::default().max_end_errors)]
    max_end_errors: usize,

    /// Cap on whole-read edit distance, as a fraction of the longer read
    #[arg(long, help_heading = "Tuning", value_name = "FRAC", default_value_t = OntDedupParams::default().max_error_frac)]
    max_error_frac: f64,

    /// Multiplier on quality-predicted expected errors
    #[arg(long, help_heading = "Tuning", value_name = "X", default_value_t = OntDedupParams::default().quality_calibration)]
    quality_calibration: f64,

    /// Additive errors per base for reads with usable qualities
    #[arg(long, help_heading = "Tuning", value_name = "FRAC", default_value_t = OntDedupParams::default().quality_error_floor)]
    quality_error_floor: f64,

    /// Relative uncertainty in predicted pair noise (pair budget dispersion)
    #[arg(long, help_heading = "Tuning", value_name = "X", default_value_t = OntDedupParams::default().pair_distance_cv)]
    pair_distance_cv: f64,

    /// Lower-tail probability that defines the pair budget
    #[arg(long, help_heading = "Tuning", value_name = "FRAC", default_value_t = OntDedupParams::default().pair_tail_probability)]
    pair_tail_probability: f64,

    /// Seed offset drift allowed per base of distance from the read end
    #[arg(long, help_heading = "Tuning", value_name = "FRAC", default_value_t = OntDedupParams::default().seed_drift_frac)]
    seed_drift_frac: f64,

    /// Seed k-mer length
    #[arg(long, help_heading = "Tuning", value_name = "N", default_value_t = OntMinimizerParams::default().kmer_len)]
    kmer_len: usize,

    /// Length of each seed window
    #[arg(long, help_heading = "Tuning", value_name = "N", default_value_t = OntMinimizerParams::default().window_len)]
    window_len: usize,

    /// Seed windows at each read end
    #[arg(long, help_heading = "Tuning", value_name = "N", default_value_t = OntMinimizerParams::default().num_windows)]
    num_windows: usize,

    /// Write a TSV line for every comparison, with the stage that rejected
    /// it, and for every read that starts a cluster (debug-log builds only)
    #[cfg(feature = "debug-log")]
    #[arg(long, value_name = "PATH")]
    debug_log: Option<PathBuf>,
}

/// Columns appended to TSV output, as in the Illumina similarity tool.
const ANNOTATION_COLUMNS: [&str; 2] = ["sim_dup_exemplar", "sim_dup_group_size"];

impl Cli {
    fn tsv_columns(&self) -> Option<TsvColumns> {
        (!self.fastq).then(|| TsvColumns {
            id: self.id_column.clone(),
            seq: self.seq_column.clone(),
            qual: self.qual_column.clone(),
        })
    }
}

/// Refuse to run if an output would overwrite the input or another output,
/// which would corrupt the second pass or lose results. Existing files of
/// any kind (including /dev/stdout or a pipe) are compared by device and
/// inode, which catches symlinks, hard links, and two outputs sharing one
/// stream. Outputs that don't exist yet are compared by path, with their
/// parent directory resolved. A dangling symlink is followed to the path it
/// would create, since writing through it creates its target.
fn check_distinct_paths(cli: &Cli) -> io::Result<()> {
    use std::os::unix::fs::MetadataExt;

    #[derive(PartialEq)]
    enum Identity {
        Existing(u64, u64),
        New(PathBuf),
    }
    let identify = |path: &Path| -> io::Result<Identity> {
        match std::fs::metadata(path) {
            Ok(m) => Ok(Identity::Existing(m.dev(), m.ino())),
            Err(e) if e.kind() == io::ErrorKind::NotFound => {
                let parent_of = |p: &Path| match p.parent() {
                    Some(p) if !p.as_os_str().is_empty() => p.to_path_buf(),
                    _ => PathBuf::from("."),
                };
                // Follow dangling symlinks to the file a write would create.
                let mut target = path.to_path_buf();
                let mut hops = 0;
                while std::fs::symlink_metadata(&target).is_ok_and(|m| m.is_symlink()) {
                    hops += 1;
                    if hops > 40 {
                        return Err(with_path(
                            io::Error::other("too many levels of symbolic links"),
                            path,
                        ));
                    }
                    let link = std::fs::read_link(&target).map_err(|e| with_path(e, &target))?;
                    // Relative link targets are relative to the link's directory.
                    target = parent_of(&target).join(link);
                }
                let parent = parent_of(&target);
                let parent = parent.canonicalize().map_err(|e| with_path(e, &parent))?;
                Ok(Identity::New(
                    parent.join(target.file_name().unwrap_or_default()),
                ))
            }
            Err(e) => Err(with_path(e, path)),
        }
    };
    let input = if cli.input == Path::new("-") {
        Path::new("/dev/stdin")
    } else {
        cli.input.as_path()
    };
    let mut paths = vec![input];
    paths.extend(cli.output.as_deref());
    paths.extend(cli.assignments.as_deref());
    paths.extend(cli.stats.as_deref());
    #[cfg(feature = "debug-log")]
    paths.extend(cli.debug_log.as_deref());
    let ids = paths
        .iter()
        .map(|p| identify(p))
        .collect::<io::Result<Vec<_>>>()?;
    for (i, id) in ids.iter().enumerate() {
        if ids[i + 1..].contains(id) {
            return Err(invalid(&format!(
                "input, output, and assignments must be different files ({})",
                paths[i].display()
            )));
        }
    }
    Ok(())
}

fn main() -> std::process::ExitCode {
    match run(Cli::parse()) {
        Ok(()) => std::process::ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("Error: {e}");
            std::process::ExitCode::FAILURE
        }
    }
}

fn run(cli: Cli) -> Result<(), Box<dyn std::error::Error>> {
    let dedup_params = OntDedupParams {
        max_end_offset: cli.max_end_offset,
        protect_divergence: cli.protect_divergence,
        assumed_error_rate: cli.assumed_error_rate,
        rc_tolerant: !cli.no_rc,
        end_window_len: cli.end_window_len,
        max_end_errors: cli.max_end_errors,
        max_error_frac: cli.max_error_frac,
        quality_calibration: cli.quality_calibration,
        quality_error_floor: cli.quality_error_floor,
        pair_distance_cv: cli.pair_distance_cv,
        pair_tail_probability: cli.pair_tail_probability,
        seed_drift_frac: cli.seed_drift_frac,
    };
    dedup_params.validate()?;
    let minimizer_params = OntMinimizerParams::new(cli.kmer_len, cli.window_len, cli.num_windows)?;
    let rereads = cli.output.is_some() || cli.stats.is_some();
    if cli.input == Path::new("-") && (rereads || cli.assignments.is_none()) {
        return Err("stdin requires --assignments without --output or --stats".into());
    }
    if !rereads && cli.assignments.is_none() {
        return Err("provide --output, --assignments or --stats".into());
    }
    // `-` means stdin only; write outputs to a path such as /dev/stdout.
    #[cfg(feature = "debug-log")]
    let outputs = [&cli.output, &cli.assignments, &cli.stats, &cli.debug_log];
    #[cfg(not(feature = "debug-log"))]
    let outputs = [&cli.output, &cli.assignments, &cli.stats];
    if outputs.iter().any(|p| p.as_deref() == Some(Path::new("-"))) {
        return Err("outputs need a path; use /dev/stdout instead of -".into());
    }
    if rereads
        && !std::fs::metadata(&cli.input)
            .map_err(|e| with_path(e, &cli.input))?
            .is_file()
    {
        return Err(format!("{}: --output and --stats require a regular file input; use --assignments alone for streams", cli.input.display()).into());
    }
    check_distinct_paths(&cli)?;
    let tsv = cli.tsv_columns();
    let mut reader = open_input(&cli.input, tsv.as_ref())?;
    // Appending a second copy of the annotation columns would leave
    // downstream readers to pick one, possibly the stale one, so refuse.
    if let (Some(header), Some(_)) = (reader.tsv_header(), &cli.output) {
        for name in ANNOTATION_COLUMNS {
            if header.split(|&b| b == b'\t').any(|f| f == name.as_bytes()) {
                return Err(format!(
                    "{}: input already has a {name} column; remove the existing annotation columns before rerunning",
                    cli.input.display()
                )
                .into());
            }
        }
    }

    eprintln!("Pass 1: Building deduplication index...");
    let mut ctx = OntDedupContext::new(dedup_params, minimizer_params);
    if cli.stats.is_some() {
        ctx.record_matches();
    }
    #[cfg(feature = "debug-log")]
    if let Some(path) = &cli.debug_log {
        let file = File::create(path).map_err(|e| with_path(e, path))?;
        ctx.set_debug_log(Box::new(BufWriter::new(file)));
    }
    let mut n_reads = 0;
    while reader.next_record().map_err(|e| with_path(e, &cli.input))? {
        ctx.process_read_by_index(n_reads, reader.seq(), reader.qual());
        n_reads += 1;
        if n_reads % 100_000 == 0 {
            eprintln!("  Processed {n_reads} reads...");
        }
    }
    ctx.finalize();
    #[cfg(feature = "debug-log")]
    if let Some(path) = &cli.debug_log {
        ctx.finish_debug_log().map_err(|e| with_path(e, path))?;
    }
    let (total, clusters) = ctx.stats();
    let stats = ctx.detailed_stats();
    eprintln!("  Total reads: {total}");
    eprintln!("  Unique clusters: {clusters}");
    eprintln!("  Reads without seeds: {}", stats.unseeded_reads);
    eprintln!("  Postings visited: {}", stats.postings_visited);
    eprintln!("  Candidate comparisons: {}", stats.candidates_compared);
    eprintln!(
        "  Reads without usable qualities: {}",
        stats.unavailable_quality_reads
    );
    eprintln!(
        "  Comparisons using assumed error rate: {}",
        stats.assumed_rate_comparisons
    );
    if total > 0 {
        eprintln!(
            "  Deduplication rate: {:.2}%",
            (1.0 - clusters as f64 / total as f64) * 100.0
        );
    } else {
        eprintln!("Warning: No reads found in input file");
    }

    if let Some(path) = &cli.assignments {
        let write = || -> io::Result<()> {
            let mut out = BufWriter::new(File::create(path)?);
            writeln!(out, "read_idx\texemplar_idx")?;
            for idx in 0..total {
                writeln!(out, "{idx}\t{}", ctx.get_exemplar_index(idx))?;
            }
            out.flush()
        };
        write().map_err(|e| with_path(e, path))?;
    }

    if cli.output.is_none() && cli.stats.is_none() {
        eprintln!("Done!");
        return Ok(());
    }
    // TSV rows name their exemplar by ID and carry group sizes, and stats
    // compare reads with their exemplar's sequence, so collect those first.
    // FASTQ output alone needs neither.
    let need_ids = tsv.is_some() && cli.output.is_some();
    let (group_sizes, exemplars) = if need_ids || cli.stats.is_some() {
        let mut group_sizes = vec![0u32; total];
        for idx in 0..total {
            group_sizes[ctx.get_exemplar_index(idx)] += 1;
        }
        eprintln!("Collecting exemplars...");
        let exemplars = collect_exemplars(&cli, &ctx, &group_sizes, need_ids)?;
        (group_sizes, exemplars)
    } else {
        (Vec::new(), HashMap::new())
    };

    eprintln!("Pass 2: Writing output...");
    let mut reader = open_input(&cli.input, tsv.as_ref())?;
    reader.check_quality = false;
    let mut output = match &cli.output {
        Some(path) => Some(Output::create(path).map_err(|e| with_path(e, path))?),
        None => None,
    };
    let mut stats_output = match &cli.stats {
        Some(path) => Some(Output::create(path).map_err(|e| with_path(e, path))?),
        None => None,
    };
    let output_err = |e| with_path(e, cli.output.as_deref().unwrap_or(Path::new("")));
    let stats_err = |e| with_path(e, cli.stats.as_deref().unwrap_or(Path::new("")));
    if let (Some(output), Some(header)) = (&mut output, reader.tsv_header()) {
        let writer = output.writer();
        writer
            .write_all(header)
            .and_then(|()| writeln!(writer, "\t{}", ANNOTATION_COLUMNS.join("\t")))
            .map_err(output_err)?;
    }
    if let Some(out) = &mut stats_output {
        writeln!(out.writer(), "{}", stats::HEADER).map_err(stats_err)?;
    }
    let mut stats_writer = StatsWriter::new(&ctx, &group_sizes);
    let (mut idx, mut written) = (0, 0);
    let mut extra = Vec::new();
    while reader.next_record().map_err(|e| with_path(e, &cli.input))? {
        if idx >= total {
            idx += 1;
            continue;
        }
        let exemplar = ctx.get_exemplar_index(idx);
        let is_exemplar = exemplar == idx;
        if let Some(output) = &mut output
            && (tsv.is_some() || is_exemplar)
        {
            extra.clear();
            if tsv.is_some() {
                extra.push(b'\t');
                extra.extend_from_slice(&exemplars[&exemplar].id);
                if is_exemplar {
                    write!(extra, "\t{}", group_sizes[idx])?;
                } else {
                    extra.extend_from_slice(b"\tNA");
                }
            }
            reader
                .write_record(output.writer(), &extra)
                .map_err(output_err)?;
            written += 1;
        }
        if let Some(out) = &mut stats_output {
            let exemplar_seq = exemplars.get(&exemplar).and_then(|e| e.seq.as_deref());
            stats_writer
                .write_row(
                    out.writer(),
                    idx,
                    reader.id(),
                    reader.seq(),
                    reader.qual(),
                    exemplar_seq,
                )
                .map_err(stats_err)?;
        }
        idx += 1;
    }
    if idx != n_reads {
        return Err(format!("input changed between passes ({n_reads} then {idx} reads)").into());
    }
    if let Some(output) = output {
        output.finish().map_err(output_err)?;
        if tsv.is_some() {
            eprintln!("  Wrote {written} rows");
        } else {
            eprintln!("  Wrote {written} exemplar reads");
        }
    }
    if let Some(out) = stats_output {
        out.finish().map_err(stats_err)?;
        stats_writer.report();
    }
    eprintln!("Done!");
    Ok(())
}

/// What later passes need to know about an exemplar read.
#[derive(Default)]
struct Exemplar {
    /// Read ID, if requested.
    id: Vec<u8>,
    /// Normalized sequence, for exemplars of clusters with other members
    /// when writing stats.
    seq: Option<Vec<u8>>,
}

/// Refuse exemplars that share an ID, since `sim_dup_exemplar` would then
/// merge their groups for anything grouping rows by it.
fn check_unique_ids(exemplars: &HashMap<usize, Exemplar>) -> io::Result<()> {
    let mut by_id: Vec<(&[u8], usize)> = exemplars
        .iter()
        .map(|(&idx, exemplar)| (exemplar.id.as_slice(), idx))
        .collect();
    by_id.sort_unstable();
    match by_id.windows(2).find(|pair| pair[0].0 == pair[1].0) {
        Some(pair) => Err(invalid(&format!(
            "TSV lines {} and {}: exemplars of different groups share the ID '{}', \
             so sim_dup_exemplar could not tell the groups apart",
            pair[0].1 + 2,
            pair[1].1 + 2,
            String::from_utf8_lossy(pair[0].0)
        ))),
        None => Ok(()),
    }
}

/// Reread the input to collect exemplar IDs (if `ids`) and, for stats, the
/// sequences of exemplars of clusters with more than one read.
fn collect_exemplars(
    cli: &Cli,
    ctx: &OntDedupContext,
    group_sizes: &[u32],
    ids: bool,
) -> io::Result<HashMap<usize, Exemplar>> {
    let total = group_sizes.len();
    let mut reader = open_input(&cli.input, cli.tsv_columns().as_ref())?;
    reader.check_quality = false;
    let mut exemplars = HashMap::new();
    let mut idx = 0;
    while idx < total && reader.next_record().map_err(|e| with_path(e, &cli.input))? {
        if ctx.get_exemplar_index(idx) == idx {
            let seq = (cli.stats.is_some() && group_sizes[idx] > 1)
                .then(|| stats::normalize(reader.seq()));
            if ids || seq.is_some() {
                let id = if ids {
                    if reader.id().is_empty() {
                        return Err(invalid(&format!(
                            "TSV line {}: exemplar has an empty ID, so \
                             sim_dup_exemplar could not name its group",
                            idx + 2
                        )));
                    }
                    reader.id().to_vec()
                } else {
                    Vec::new()
                };
                exemplars.insert(idx, Exemplar { id, seq });
            }
        }
        idx += 1;
    }
    if idx != total {
        return Err(invalid(&format!(
            "input changed between passes ({total} then {idx} reads)"
        )));
    }
    if ids {
        check_unique_ids(&exemplars)?;
    }
    Ok(exemplars)
}
