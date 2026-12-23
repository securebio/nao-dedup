//! Deduplicate single-end ONT FASTQ files.
//!
//! Stream reads into clusters, then reread the input to write the exemplar
//! records. Input and output are positional, as in `dedup_interleaved_fastq`.

mod input;
mod output;
mod stats;

use clap::Parser;
use input::{invalid, open_input, with_path};
use nao_dedup::ont::{OntDedupContext, OntDedupParams, OntMinimizerParams};
use output::Output;
use stats::StatsWriter;
use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};

#[derive(Parser)]
#[command(name = "dedup_ont_fastq")]
#[command(about = "Deduplicate single-end ONT FASTQ files", long_about = None)]
struct Cli {
    /// Input FASTQ file (plain or gzip). Must be a regular file, not a
    /// stream, because it is read more than once
    #[arg(value_name = "INPUT")]
    input: PathBuf,

    /// Output FASTQ file (exemplars only); gzip-compressed if it ends in .gz
    #[arg(value_name = "OUTPUT")]
    output: PathBuf,

    /// Write each read's exemplar as TSV (read_idx, exemplar_idx;
    /// 0-based positions in the input)
    #[arg(long, value_name = "PATH")]
    assignments: Option<PathBuf>,

    /// Write per-read statistics as TSV (gzip if it ends in .gz): each read's
    /// cluster, leader and exemplar, and its edit distance and identity to
    /// both
    #[arg(long, value_name = "PATH")]
    stats: Option<PathBuf>,

    /// Endpoint displacement (bases) allowed at each end; plus --max-end-errors,
    /// must be less than --end-window-len
    #[arg(long, value_name = "N", default_value_t = OntDedupParams::default().max_end_offset)]
    max_end_offset: usize,

    /// Strain divergence against which to protect
    #[arg(long, value_name = "FRAC", default_value_t = OntDedupParams::default().protect_divergence)]
    protect_divergence: f64,
    /// Expected error rate for reads whose qualities are all the same value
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
    let mut paths = vec![cli.input.as_path(), cli.output.as_path()];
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
    // Refuse `-` rather than create a file with that name.
    let outputs = [
        Some(&cli.output),
        cli.assignments.as_ref(),
        cli.stats.as_ref(),
        #[cfg(feature = "debug-log")]
        cli.debug_log.as_ref(),
    ];
    if outputs.into_iter().flatten().any(|p| p == Path::new("-")) {
        return Err("outputs need a path; use /dev/stdout instead of -".into());
    }
    if !std::fs::metadata(&cli.input)
        .map_err(|e| with_path(e, &cli.input))?
        .is_file()
    {
        return Err(format!(
            "{}: input must be a regular file, because it is read more than once",
            cli.input.display()
        )
        .into());
    }
    check_distinct_paths(&cli)?;
    let mut reader = open_input(&cli.input)?;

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

    // Stats compare reads with their exemplar's sequence, so collect those
    // first.
    let (group_sizes, exemplar_seqs) = if cli.stats.is_some() {
        let mut group_sizes = vec![0u32; total];
        for idx in 0..total {
            group_sizes[ctx.get_exemplar_index(idx)] += 1;
        }
        eprintln!("Collecting exemplars...");
        let seqs = collect_exemplar_seqs(&cli.input, &group_sizes)?;
        (group_sizes, seqs)
    } else {
        (Vec::new(), HashMap::new())
    };

    eprintln!("Pass 2: Writing exemplars to output...");
    let mut reader = open_input(&cli.input)?;
    reader.check_quality = false;
    let output_err = |e| with_path(e, &cli.output);
    let stats_err = |e| with_path(e, cli.stats.as_deref().unwrap_or(Path::new("")));
    let mut output = Output::create(&cli.output).map_err(output_err)?;
    let mut stats_output = match &cli.stats {
        Some(path) => Some(Output::create(path).map_err(stats_err)?),
        None => None,
    };
    if let Some(out) = &mut stats_output {
        writeln!(out.writer(), "{}", stats::HEADER).map_err(stats_err)?;
    }
    let mut stats_writer = StatsWriter::new(&ctx, &group_sizes);
    let (mut idx, mut written) = (0, 0);
    while reader.next_record().map_err(|e| with_path(e, &cli.input))? {
        if idx >= total {
            idx += 1;
            continue;
        }
        let exemplar = ctx.get_exemplar_index(idx);
        if exemplar == idx {
            reader.write_record(output.writer()).map_err(output_err)?;
            written += 1;
        }
        if let Some(out) = &mut stats_output {
            stats_writer
                .write_row(
                    out.writer(),
                    idx,
                    reader.id(),
                    reader.seq(),
                    reader.qual(),
                    exemplar_seqs.get(&exemplar).map(Vec::as_slice),
                )
                .map_err(stats_err)?;
        }
        idx += 1;
    }
    if idx != n_reads {
        return Err(format!("input changed between passes ({n_reads} then {idx} reads)").into());
    }
    output.finish().map_err(output_err)?;
    eprintln!("  Wrote {written} exemplar reads");
    if let Some(out) = stats_output {
        out.finish().map_err(stats_err)?;
        stats_writer.report();
    }
    eprintln!("Done!");
    Ok(())
}

/// Reread the input to collect the normalized sequences of exemplars of
/// clusters with more than one read.
fn collect_exemplar_seqs(input: &Path, group_sizes: &[u32]) -> io::Result<HashMap<usize, Vec<u8>>> {
    let total = group_sizes.len();
    let mut reader = open_input(input)?;
    reader.check_quality = false;
    let mut seqs = HashMap::new();
    let mut idx = 0;
    while idx < total && reader.next_record().map_err(|e| with_path(e, input))? {
        // Only exemplars have a nonzero group size.
        if group_sizes[idx] > 1 {
            seqs.insert(idx, stats::normalize(reader.seq()));
        }
        idx += 1;
    }
    if idx != total {
        return Err(invalid(&format!(
            "input changed between passes ({total} then {idx} reads)"
        )));
    }
    Ok(seqs)
}
