//! Deduplicate single-end ONT reads from FASTQ or TSV.
//!
//! Stream reads into clusters, then optionally reread to write exemplar
//! records (FASTQ) or every row annotated with its exemplar (TSV).

mod input;
mod output;

use clap::Parser;
use input::{TsvColumns, invalid, open_input, with_path};
use nao_dedup::ont::{OntDedupContext, OntDedupParams, OntMinimizerParams};
use output::Output;
use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};

#[derive(Parser)]
#[command(name = "dedup_ont_fastq")]
#[command(about = "Deduplicate single-end ONT reads (FASTQ or TSV)", long_about = None)]
struct Cli {
    /// Input FASTQ, or TSV with --tsv (plain or gzip), or - for stdin. OUTPUT
    /// requires a regular file; streams require --assignments without OUTPUT
    #[arg(value_name = "INPUT")]
    input: PathBuf,

    /// Output file; gzip-compressed if it ends in .gz. FASTQ input writes
    /// exemplars only; TSV input writes every row plus sim_dup_exemplar and
    /// sim_dup_group_size columns. Omit for assignments only
    #[arg(value_name = "OUTPUT")]
    output: Option<PathBuf>,

    /// Write each read's exemplar as TSV (read_idx, exemplar_idx;
    /// 0-based positions in the input)
    #[arg(long, value_name = "PATH")]
    assignments: Option<PathBuf>,

    /// Read a tab-separated table with a header row instead of FASTQ
    #[arg(long)]
    tsv: bool,

    /// TSV column holding the read ID
    #[arg(long, default_value = "seq_id", requires = "tsv")]
    id_column: String,

    /// TSV column holding the read sequence
    #[arg(long, default_value = "query_seq", requires = "tsv")]
    seq_column: String,

    /// TSV column holding the Phred+33 quality string (may be empty)
    #[arg(long, default_value = "query_qual", requires = "tsv")]
    qual_column: String,

    /// Endpoint displacement (bases) allowed at each end (at most 32)
    #[arg(long, default_value_t = OntDedupParams::default().max_end_offset)]
    max_end_offset: usize,

    /// Strain divergence against which to protect
    #[arg(long, default_value_t = OntDedupParams::default().protect_divergence)]
    protect_divergence: f64,
    /// Expected error rate for empty or exactly constant qualities
    #[arg(long, default_value_t = OntDedupParams::default().assumed_error_rate)]
    assumed_error_rate: f64,

    /// Only match reads in the same orientation (for directional libraries)
    #[arg(long)]
    no_rc: bool,

    /// Write a TSV line for every comparison, with the stage that rejected
    /// it, and for every read that starts a cluster (debug-log builds only)
    #[cfg(feature = "debug-log")]
    #[arg(long, value_name = "PATH")]
    debug_log: Option<PathBuf>,
}

impl Cli {
    fn tsv_columns(&self) -> Option<TsvColumns> {
        self.tsv.then(|| TsvColumns {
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
/// parent directory resolved.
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
                let parent = match path.parent() {
                    Some(p) if !p.as_os_str().is_empty() => p,
                    _ => Path::new("."),
                };
                let parent = parent.canonicalize().map_err(|e| with_path(e, parent))?;
                Ok(Identity::New(
                    parent.join(path.file_name().unwrap_or_default()),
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
    };
    dedup_params.validate()?;
    let minimizer_params = OntMinimizerParams::default();
    if cli.input == Path::new("-") && (cli.output.is_some() || cli.assignments.is_none()) {
        return Err("stdin requires --assignments without OUTPUT".into());
    }
    if cli.output.is_none() && cli.assignments.is_none() {
        return Err("provide OUTPUT or --assignments".into());
    }
    // `-` means stdin only; write outputs to a path such as /dev/stdout.
    #[cfg(feature = "debug-log")]
    let outputs = [&cli.output, &cli.assignments, &cli.debug_log];
    #[cfg(not(feature = "debug-log"))]
    let outputs = [&cli.output, &cli.assignments];
    if outputs.iter().any(|p| p.as_deref() == Some(Path::new("-"))) {
        return Err("outputs need a path; use /dev/stdout instead of -".into());
    }
    if cli.output.is_some()
        && !std::fs::metadata(&cli.input)
            .map_err(|e| with_path(e, &cli.input))?
            .is_file()
    {
        return Err(format!("{}: OUTPUT requires a regular file input; use --assignments without OUTPUT for streams", cli.input.display()).into());
    }
    check_distinct_paths(&cli)?;
    let tsv = cli.tsv_columns();
    let mut reader = open_input(&cli.input, tsv.as_ref())?;

    eprintln!("Pass 1: Building deduplication index...");
    let mut ctx = OntDedupContext::new(dedup_params, minimizer_params);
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

    let Some(output_path) = &cli.output else {
        eprintln!("Done!");
        return Ok(());
    };
    // TSV rows name their exemplar by ID, so collect exemplar IDs first.
    let exemplar_ids = match &tsv {
        Some(_) => {
            eprintln!("Collecting exemplar IDs...");
            exemplar_ids(&cli, &ctx, total)?
        }
        None => HashMap::new(),
    };
    let mut group_sizes = vec![0u32; total];
    for idx in 0..total {
        group_sizes[ctx.get_exemplar_index(idx)] += 1;
    }

    eprintln!("Pass 2: Writing output...");
    let mut reader = open_input(&cli.input, tsv.as_ref())?;
    reader.check_quality = false;
    let mut output = Output::create(output_path).map_err(|e| with_path(e, output_path))?;
    let writer = output.writer();
    if let Some(header) = reader.tsv_header() {
        writer
            .write_all(header)
            .and_then(|()| writer.write_all(b"\tsim_dup_exemplar\tsim_dup_group_size\n"))
            .map_err(|e| with_path(e, output_path))?;
    }
    let (mut idx, mut written) = (0, 0);
    let mut extra = Vec::new();
    while reader.next_record().map_err(|e| with_path(e, &cli.input))? {
        let exemplar = (idx < total).then(|| ctx.get_exemplar_index(idx));
        let is_exemplar = exemplar == Some(idx);
        if tsv.is_some() || is_exemplar {
            extra.clear();
            if let Some(exemplar) = exemplar.filter(|_| tsv.is_some()) {
                extra.push(b'\t');
                extra.extend_from_slice(&exemplar_ids[&exemplar]);
                if is_exemplar {
                    write!(extra, "\t{}", group_sizes[idx])?;
                } else {
                    extra.extend_from_slice(b"\tNA");
                }
            }
            reader
                .write_record(writer, &extra)
                .map_err(|e| with_path(e, output_path))?;
            written += 1;
        }
        idx += 1;
    }
    if idx != n_reads {
        return Err(format!("input changed between passes ({n_reads} then {idx} reads)").into());
    }
    output.finish().map_err(|e| with_path(e, output_path))?;
    if tsv.is_some() {
        eprintln!("  Wrote {written} rows");
    } else {
        eprintln!("  Wrote {written} exemplar reads");
    }
    eprintln!("Done!");
    Ok(())
}

/// Reread the input to find the ID of each exemplar read.
fn exemplar_ids(
    cli: &Cli,
    ctx: &OntDedupContext,
    total: usize,
) -> io::Result<HashMap<usize, Vec<u8>>> {
    let mut reader = open_input(&cli.input, cli.tsv_columns().as_ref())?;
    reader.check_quality = false;
    let mut ids = HashMap::new();
    let mut idx = 0;
    while idx < total && reader.next_record().map_err(|e| with_path(e, &cli.input))? {
        if ctx.get_exemplar_index(idx) == idx {
            ids.insert(idx, reader.id().to_vec());
        }
        idx += 1;
    }
    if idx != total {
        return Err(invalid(&format!(
            "input changed between passes ({total} then {idx} reads)"
        )));
    }
    Ok(ids)
}
