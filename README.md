# nao-dedup

Sequencing read deduplication with error-tolerant matching.

This repository provides two things:

1. **Command-line tools**: `dedup_interleaved_fastq` deduplicates Illumina
   interleaved FASTQ.gz files, and `dedup_ont_fastq` deduplicates single-end
   Oxford Nanopore reads (see [ONT (Nanopore) Deduplication](#ont-nanopore-deduplication))
2. **Rust library**: For integrating deduplication into other Rust programs

Both use minimizer-based bucketing for efficiency and tolerate small alignment
shifts and sequencing errors. The sections below describe the Illumina path
unless they say otherwise.

## Features

- **Error-tolerant matching**: Identifies duplicates even with sequencing errors
- **Alignment shift tolerance**: Handles reads that are slightly offset
- **Efficient bucketing**: Uses minimizers to avoid O(n²) comparisons
- **Quality-based selection**: Keeps the highest quality read from each cluster
- **Mate-pair swap handling**: Detects duplicates regardless of orientation

---

## Command-Line Tool

The quickest way to deduplicate your FASTQ files.

### Building

```bash
cargo build --release --bin dedup_interleaved_fastq
```

The binary will be at `target/release/dedup_interleaved_fastq`.

### Usage

Basic usage:

```bash
./target/release/dedup_interleaved_fastq input.fastq.gz output.fastq.gz
```

With custom parameters:

```bash
./target/release/dedup_interleaved_fastq \
  --max-offset 2 \
  --max-error-frac 0.02 \
  --kmer-len 15 \
  --window-len 25 \
  --num-windows 4 \
  input.fastq.gz output.fastq.gz
```

View all options:

```bash
./target/release/dedup_interleaved_fastq --help
```

### Input Format

Expects interleaved paired-end FASTQ files where R1 and R2 reads alternate
(R1, R2, R1, R2, ...). The input file must be gzip-compressed.

The input file must not be streamed, because we process it in two passes. So
you can't do:

```bash
./target/release/dedup_interleaved_fastq \
    <(aws s3 cp s3://.../input.fastq.gz -) output.fastq.gz
```

### Output

The output file contains only the exemplar read pairs (one representative per
duplicate cluster), maintaining the interleaved format.

### Parameters

- `--max-offset`: Maximum alignment offset in bases (default: 1)
- `--max-error-frac`: Maximum error fraction allowed (default: 0.01)
- `--kmer-len`: K-mer length for minimizers (default: 15)
- `--window-len`: Window length for minimizers (default: 25)
- `--num-windows`: Number of windows per read (default: 4)

### Performance

**Large file (685K reads, 456K alignment-unique)**:
- Time: 127 seconds
- Memory: 1.37 GB peak

Single-threaded; we parallelize by running multiple files concurrently.

---

## ONT (Nanopore) Deduplication

`dedup_ont_fastq` deduplicates single-end ONT reads. Copies of a fragment must
share both endpoints and match within an indel-aware edit budget. Opposite
strands match by default. Read ends should be fragment ends, so trim adapters,
barcodes and primers first. See [docs/ont-design.md](docs/ont-design.md).

The interface follows the Illumina similarity tool used by the pipeline,
`mark_duplicates_similarity`: input and output are named (`-i/--input`,
`-o/--output`), input is a TSV by default, and the output adds the same
`sim_dup_exemplar` and `sim_dup_group_size` columns. Keeping them in line lets
the ONT and short-read pipeline steps call their tools the same way. FASTQ
input is opt-in with `--fastq`.

```bash
cargo build --release --bin dedup_ont_fastq
# TSV (default): every row, annotated with its exemplar
./target/release/dedup_ont_fastq -i hits.tsv.gz -o hits_dedup.tsv.gz
# FASTQ: exemplar reads only
./target/release/dedup_ont_fastq --fastq -i input.fastq.gz -o output.fastq.gz \
  --assignments assignments.tsv
```

### Command-line reference

Run `dedup_ont_fastq --help` for the same list. At least one of `--output`,
`--assignments` or `--stats` is required.

**Input and output**

| Argument | Default | Description |
|---|---|---|
| `--input PATH` (`-i`) | required | Input reads: a TSV, or FASTQ with `--fastq`. Plain or gzip, detected by content. `-` reads stdin. |
| `--output PATH` (`-o`) | none | Output file, gzip-compressed if it ends in `.gz`. TSV input writes every row with `sim_dup_exemplar` and `sim_dup_group_size` appended; FASTQ input writes one exemplar per group. |
| `--assignments PATH` | none | Write `read_idx`/`exemplar_idx` for every read, using 0-based input positions. |
| `--stats PATH` | none | Write per-read similarity to the leader and exemplar (see [Stats output](#stats-output)). Gzip if it ends in `.gz`. |
| `--fastq` | off | Read FASTQ instead of the default TSV (see [TSV input](#tsv-input)). |
| `--id-column NAME` | `seq_id` | TSV column holding the read ID. Not with `--fastq`. |
| `--seq-column NAME` | `query_seq` | TSV column holding the read sequence. Not with `--fastq`. |
| `--qual-column NAME` | `query_qual` | TSV column holding the Phred+33 quality string, which may be empty. Not with `--fastq`. |

**Matching**

| Argument | Default | Description |
|---|---|---|
| `--protect-divergence FRAC` | 0.015 | Strain divergence against which to protect. Each pair gets a cutoff based on expected sequencing noise and this divergence; short or noisy reads can remain unmerged when the evidence is insufficient. Lower values protect closer strains and merge less; higher values merge more. Greater than 0, at most 1. |
| `--no-rc` | off | Only match reads in the same orientation (for directional libraries). |
| `--max-end-offset N` | 2 | Endpoint displacement (bases) allowed at each end at no cost. `--max-end-offset` + `--max-end-errors` must be less than `--end-window-len`, so the displacement check can't skip the whole window. |
| `--assumed-error-rate FRAC` | 0.01 | 0 to 1. Per-base noise for reads with empty or exactly constant qualities; the quality calibration and floor do not apply to these reads. The CLI reports how many reads and comparisons used it. |

**Tuning.** These expose the remaining matching constants and seed settings
so other settings can be tested without rebuilding. The defaults are the
tuned values; see the constants at the top of `src/ont/compare.rs` and
`src/ont/seeds.rs`.

| Argument | Default | Description |
|---|---|---|
| `--end-window-len N` | 32 | Bases inward from each read end aligned by the endpoint check. Must exceed `--max-end-offset` + `--max-end-errors`. |
| `--max-end-errors N` | 3 | Edits allowed within each endpoint window. |
| `--max-error-frac FRAC` | 0.12 | Cap on whole-read edit distance, as a fraction of the longer read. 0 to 1. |
| `--quality-calibration X` | 1.2 | Multiplier on quality-predicted expected errors. At least 0. |
| `--quality-error-floor FRAC` | 0.002 | Additive errors per base for reads with usable qualities. 0 to 1. |
| `--pair-distance-cv X` | 0.25 | Relative uncertainty in predicted pair noise (pair budget dispersion). At least 0. |
| `--pair-tail-probability FRAC` | 0.05 | Lower-tail probability that defines the pair budget. Between 0 and 1, exclusive. |
| `--seed-drift-frac FRAC` | 0.04 | Seed offset drift allowed per base of distance from the read end. At least 0, less than 1. |
| `--kmer-len N` | 15 | Seed k-mer length, 2 to 32, at most `--window-len`. |
| `--window-len N` | 32 | Length of each seed window. |
| `--num-windows N` | 8 | Seed windows at each read end. At least 1; `--num-windows` × `--window-len` at most 65535. |

**Debug builds only**

| Argument | Default | Description |
|---|---|---|
| `--debug-log PATH` | none | Write a TSV line for every comparison and for every read that starts a cluster (see [Debug build](#debug-build-why-comparisons-were-rejected)). |

### Input and output details

- **`--input`** streams directly into clustering. `--output` and `--stats`
  reread it, so it must then be a regular file. Streams (including `-` for
  stdin and named pipes) require `--assignments` alone; invalid combinations
  are rejected before input is read.
- **`--output`** for FASTQ input preserves record text except for normalizing
  line endings to `\n`. Plain output can go to `/dev/stdout` for a parallel
  compressor.

#### TSV input

By default, input is a tab-separated table with a header row, as produced by the
viral identification workflow. Reads come from the `seq_id`, `query_seq` and
`query_qual` columns (rename with `--id-column`, `--seq-column` and
`--qual-column`), which must be three different columns, each named once in the
header; other columns are carried through. Every row must have as many
tab-separated fields as the header, so the appended columns line up; other rows
are an error naming the line. An empty quality uses `--assumed-error-rate`.
`--output` then contains every input row, with two columns appended as in the
short-read `mark_duplicates_similarity` tool: `sim_dup_exemplar` (the exemplar's
ID) and `sim_dup_group_size` (the group's read count on the exemplar's row, `NA`
on other rows). Exemplar IDs must be non-empty and differ between groups, or
`--output` is refused, since `sim_dup_exemplar` would not identify the group.
Input that already has either column is refused when writing `--output`, rather
than gaining a second copy, so run the tool before any step that pads those
columns.

Each invocation is one deduplication group: every row is clustered with every
other, and columns such as sample or library are carried through but not used
to partition. Run the tool once per sample (or library) so a read is never
assigned to an exemplar from another one.

#### Stats output

`--stats PATH` writes one TSV row per read describing its cluster and how
similar it is to the cluster's leader (the read it was compared with) and
exemplar (the read kept): `read_idx`, `read_id`, `read_len`, `mean_quality`,
`cluster_size`, `leader_idx`, `exemplar_idx`, then for the leader
`strand_to_leader`, `distance_to_leader` (edit distance), `budget_to_leader`
(the pair budget it fit, `NA` for leaders) and `identity_to_leader`, and for
the exemplar `strand_to_exemplar`, `distance_to_exemplar` and
`identity_to_exemplar`. Identity is `1 - distance / longer length`. A summary
of identities (mean, minimum, 5th percentile and median over reads other than
the leader or exemplar) is printed to stderr. Percentiles are nearest-rank
observed values, the value at sorted index `round((n - 1) * q)`, so with an
even count the median is the upper middle value. Without `--stats`, none of
this work is done.

#### Debug build: why comparisons were rejected

Builds with the `debug-log` feature add `--debug-log PATH`, which writes a TSV
line for every candidate comparison and for every read that starts a new
cluster. The feature is off by default, so production builds carry none of
this code.

```bash
cargo build --release --features debug-log --bin dedup_ont_fastq
./target/release/dedup_ont_fastq -i hits.tsv.gz --assignments a.tsv \
  --debug-log debug.tsv
```

Columns are `read_idx`, `leader_idx` (0-based input positions), `strand`
(`same`/`opposite`), `read_len`, `leader_len`, `result` and `detail`. `result`
is `match`, `new_cluster`, or the stage that rejected the pair, in the order
the stages run:

| `result` | Meaning | `detail` |
|---|---|---|
| `length_cap` | Length difference exceeds the whole-read cap (`--max-error-frac`, default 12%) | `length_diff`, `cap` |
| `start_errors` / `end_errors` | More than `--max-end-errors` (3) edits in the end window (`--end-window-len`, 32 bases), even with free displacement up to `--max-end-offset` | |
| `start_displaced` / `end_displaced` | A larger endpoint displacement aligns strictly more cheaply: the endpoints differ | `cost`, `displaced_cost` |
| `no_budget` | Reads too short or noisy for any pair budget | |
| `length_budget` | Length difference exceeds the pair budget | `length_diff`, `budget` |
| `edit_distance` | Whole-read edit distance exceeds the pair budget | `budget` |
| `match` | Read joins the leader's cluster | `distance`, `budget` |
| `new_cluster` | No candidate matched; the read becomes a leader | `candidates` compared, seeds found at each end |

A read is compared only with leaders that share seeds at both ends, so a
`new_cluster` line with `candidates=0` means no leader got that far.

For a single pass from plain or gzip stdin, write assignments only:

```bash
cat hits.tsv.gz | ./target/release/dedup_ont_fastq -i - --assignments assignments.tsv
```

The CLI targets Unix-like systems. For use from Rust, see
[ONT library](#ont-library).

---

## Rust Library

For integrating deduplication into your own Rust programs.

### Building

```bash
cargo build --release
```

### API Overview

#### Requirements

- **Contiguous indices**: Pass reads with indices 0, 1, 2, ... for memory
  efficiency. Sparse indices work but waste memory.
- **Unique indices**: Each index must be used exactly once.
- **Finalize before querying**: You must call `finalize()` before calling
  `get_exemplar_index()` or `get_exemplar_indices()`.

Sequences can be upper or lowercase (both are handled).

#### Usage

```rust
use nao_dedup::{DedupContext, DedupParams, MinimizerParams};

// Create context with default or custom parameters
let dedup_params = DedupParams::default();
let minimizer_params = MinimizerParams::default();
let mut ctx = DedupContext::new(dedup_params, minimizer_params);

// Process each read pair by index
ctx.process_read_by_index(
    0,                        // read index
    "ACGTACGT".to_string(),   // forward sequence
    "TGCATGCA".to_string(),   // reverse sequence
    "IIIIIIII".to_string(),   // forward quality (Phred+33)
    "IIIIIIII".to_string(),   // reverse quality (Phred+33)
);
ctx.process_read_by_index(
    1,
    "ACGTACGT".to_string(),   // duplicate of read 0
    "TGCATGCA".to_string(),
    "IIIIIIII".to_string(),
    "IIIIIIII".to_string(),
);

// Finalize before querying
ctx.finalize();

// Query results
let exemplar_idx = ctx.get_exemplar_index(0);  // Returns 0 (itself)
let exemplar_idx = ctx.get_exemplar_index(1);  // Returns 0 (clustered with read 0)

// Get set of all exemplar indices (for filtering output)
let exemplar_indices = ctx.get_exemplar_indices();

// Get statistics
let (total_processed, unique_clusters) = ctx.stats();
```

### Integration Example

See `src/dedup_interleaved_fastq.rs` for a complete example of how to integrate
this library with file I/O.

### ONT library

From Rust, use `nao_dedup::ont::OntDedupContext`: feed sequence/quality slices
with `process_read_by_index`, then `finalize` and query `get_exemplar_index`.
Call `record_matches` before processing to query `read_match`: the leader
each read matched, their edit distance, the pair budget and the strand.
The matching parameters are `max_end_offset`, `protect_divergence`,
`assumed_error_rate` and `rc_tolerant`, with the same defaults as the CLI.
`OntDedupParams` also holds the tuning constants (endpoint window and error
allowance, whole-read cap, quality calibration and floor, pair-distance CV,
tail probability and seed drift), defaulting to the tuned values, and
`OntMinimizerParams` holds the seed settings.
The library panics on invalid parameters, malformed nonempty Phred+33
qualities, or nonempty quality/sequence length mismatches. The CLI reports
these as errors.
`ont::validate_quality` checks the byte range without panicking, and
`ont::reverse_complement` applies the orientation rule used in matching.

See `src/dedup_ont_fastq/main.rs` for an example with file I/O.

---

## How It Works

### Two-Pass Architecture

The library processes input in two passes:

**Pass 1 (Clustering)**: Reads stream in one at a time. Each read is compared
against existing cluster exemplars using minimizer-based bucketing. If it
matches an existing cluster, it joins that cluster; otherwise it starts a new
cluster. The library tracks the best read (by quality) seen so far in each
cluster, but during this pass each read's result points to its *cluster leader*
(the first read that started the cluster), not the current best.

**Pass 2 (Finalization)**: After all reads are processed, the library resolves
each read's assignment from the cluster leader to the cluster's *best exemplar*.
This second pass is necessary because the best read in a cluster can change as
new reads arrive, and we can't update previously-processed reads during
streaming.

Reads are tracked by their linear position (index) rather than by sequence ID,
avoiding string allocation and hash lookups.

### 1. Minimizer Extraction

Each read is divided into windows, and the lexicographically smallest k-mer
(minimizer) is extracted from each window. This creates a signature for each
read pair.

#### K-mer Encoding

K-mers are encoded using a 2-bit DNA encoding (A=0, C=1, G=2, T=3) that
represents each base with exactly 2 bits. This provides several advantages when
used as a hash key:

- **Fast**: Just bit shifts and ORs, much faster than CRC32 or polynomial hashing
- **No collisions**: Bijective mapping for k-mers up to length 32 (fits in 64 bits)
- **Consistent**: Deterministic encoding produces identical hash values
- **DNA-aware**: Leverages the 4-base structure of DNA sequences

K-mers containing non-ACGT bases (primarily N) return a sentinel value,
ensuring they won't be selected as minimizers.

#### Window Placement

Windows are placed adjacently starting from the beginning of each read
(positions 0, window_len, 2× window_len, etc.). This strategy:
- Focuses on the most stable region of reads (the beginning)
- Avoids the tail region, which is most likely to be trimmed or contain
  sequencing errors

For example, with 3 windows of 25bp on a 150bp read:
- Window 0: positions [0, 25)
- Window 1: positions [25, 50)
- Window 2: positions [50, 75)
- Positions [75, 150) are not examined for minimizers

### 2. Bucketing

Read pairs with matching minimizers are assigned to the same buckets. This
dramatically reduces the number of pairwise comparisons needed.

- Reads are processed one at a time
- Uses individual minimizer hashes as keys
- Generates 2n keys per read (the minimizers from forward and reverse reads)
- Only stores unique exemplars, not all reads

### 3. Pairwise Comparison

Within each bucket, read pairs are compared to determine if they're
duplicates. Comparison allows for:
- Small alignment offsets (configurable via `max_offset`)
- Sequencing errors (configurable via `max_error_frac`)
- Mate-pair orientation swaps (always enabled)

### 4. Clustering

- No graph construction - purely streaming approach
- First read in a cluster identifies that cluster (becomes the cluster leader)
- As reads are processed, the best read (by quality and length) becomes the
  exemplar
- Subsequent reads matching the cluster are compared against the current
  exemplar
- If a better read is found, it replaces the previous exemplar

### 5. Exemplar Selection

Exemplars are selected based on:
1. Mean quality score (higher is better)
2. Total read length (longer is better)
3. First read in cluster serves as tie-breaker

## Development Setup

### Rust Toolchain

On macOS with Homebrew:
```bash
brew install rust
```

On Linux:
```bash
# Ubuntu/Debian
sudo apt install rustc cargo

# Redhat derived distributions (Fedora, Amazon Linux 2023, etc)
sudo dnf install rust cargo
```

Verify installation:
```bash
cargo --version
```

## Testing

Run all tests:

```bash
cargo test
```

The test suite includes:

- **Unit tests**: Located in `src/lib.rs` (inline tests), testing helper
  functions, minimizer extraction, sequence matching, and parameter validation
- **Integration tests**: Located in `tests/dedup_tests.rs`, testing the public
  API with various deduplication scenarios including edge cases with N's,
  offsets, and errors
- **CLI tests**: Located in `tests/cli_tests.rs`, testing the command-line
  binary with gzipped FASTQ files
- **ONT tests**: `tests/ont_tests.rs` and `tests/ont_cli_tests.rs`, plus inline
  tests in `src/ont/`. Dataset tests use a small deterministic read generator
  in `tests/common/sim.rs` with explicit illustrative error parameters

To run specific test suites:
```bash
cargo test --lib           # Unit tests only
cargo test --test dedup_tests  # Integration tests
cargo test --test cli_tests    # CLI tests
cargo test --test ont_tests --test ont_cli_tests  # ONT library and CLI
```
