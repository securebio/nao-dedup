mod common;

use assert_cmd::{Command, assert::Assert};
use flate2::Compression;
use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use rand::SeedableRng;
use rand::rngs::StdRng;
use std::borrow::Cow;
use std::fs;
use std::io::{Read, Write};
use std::path::Path;
use tempfile::TempDir;

fn random_seq(len: usize, rng: &mut StdRng) -> String {
    String::from_utf8(common::random_seq(len, rng)).unwrap()
}

fn reverse_complement(seq: &str) -> String {
    String::from_utf8(common::sim::reverse_complement(seq.as_bytes())).unwrap()
}

fn stderr_of(result: &Assert) -> Cow<'_, str> {
    String::from_utf8_lossy(&result.get_output().stderr)
}

fn gzip(bytes: &[u8]) -> Vec<u8> {
    let mut gz = GzEncoder::new(Vec::new(), Compression::default());
    gz.write_all(bytes).unwrap();
    gz.finish().unwrap()
}

/// (name, sequence, quality character) records as FASTQ text.
fn fastq(records: &[(&str, &str, char)]) -> String {
    records
        .iter()
        .map(|(name, seq, q)| format!("@{name}\n{seq}\n+\n{}\n", q.to_string().repeat(seq.len())))
        .collect()
}

fn ont_cli() -> Command {
    Command::cargo_bin("dedup_ont_fastq").unwrap()
}

/// Decode a file that must be gzip-compressed (for outputs named `.gz`).
fn read_gz(path: &Path) -> String {
    let bytes = fs::read(path).unwrap();
    assert!(
        bytes.starts_with(&[0x1f, 0x8b]),
        "{} is not gzip",
        path.display()
    );
    let mut text = String::new();
    MultiGzDecoder::new(&bytes[..])
        .read_to_string(&mut text)
        .unwrap();
    text
}

fn read_maybe_gz(path: &Path) -> String {
    let bytes = fs::read(path).unwrap();
    if bytes.starts_with(&[0x1f, 0x8b]) {
        let mut text = String::new();
        MultiGzDecoder::new(&bytes[..])
            .read_to_string(&mut text)
            .unwrap();
        text
    } else {
        String::from_utf8(bytes).unwrap()
    }
}

#[test]
fn deduplicates_gzipped_fastq_and_writes_assignments() {
    let mut rng = StdRng::seed_from_u64(1);
    let (a, b) = (random_seq(1500, &mut rng), random_seq(1200, &mut rng));
    let a_rc = reverse_complement(&a);
    let input = fastq(&[
        ("r0", &a, '5'),
        ("r1", &b, '5'),
        ("r2", &a_rc, '?'), // best copy of `a`, opposite strand
        ("r3", &a, '+'),
    ]);
    let dir = TempDir::new().unwrap();
    let (in_path, out_path, assign_path) = (
        dir.path().join("in.fastq.gz"),
        dir.path().join("out.fastq.gz"),
        dir.path().join("assign.tsv"),
    );
    fs::write(&in_path, gzip(input.as_bytes())).unwrap();

    ont_cli()
        .arg(&in_path)
        .arg(&out_path)
        .arg("--assignments")
        .arg(&assign_path)
        .assert()
        .success();

    let output = read_gz(&out_path);
    let names: Vec<_> = output.lines().step_by(4).collect();
    assert_eq!(names, ["@r1", "@r2"]);
    assert_eq!(
        fs::read_to_string(&assign_path).unwrap(),
        "read_idx\texemplar_idx\n0\t2\n1\t1\n2\t2\n3\t2\n"
    );
}

#[test]
fn no_rc_keeps_opposite_strands_apart_and_plain_output() {
    let mut rng = StdRng::seed_from_u64(2);
    let a = random_seq(1000, &mut rng);
    let input = fastq(&[("r0", &a, '5'), ("r1", &reverse_complement(&a), '5')]);
    let dir = TempDir::new().unwrap();
    let (in_path, out_path) = (dir.path().join("in.fastq"), dir.path().join("out.fastq"));
    fs::write(&in_path, input).unwrap();

    ont_cli()
        .arg(&in_path)
        .arg(&out_path)
        .arg("--no-rc")
        .assert()
        .success();
    assert_eq!(read_maybe_gz(&out_path).lines().count(), 8);
}

fn run_on(input: &str, extra: &[&str]) -> (assert_cmd::assert::Assert, TempDir) {
    let dir = TempDir::new().unwrap();
    let in_path = dir.path().join("in.fastq");
    fs::write(&in_path, input).unwrap();
    let assert = ont_cli()
        .current_dir(dir.path())
        .arg(&in_path)
        .arg(dir.path().join("out.fastq"))
        .args(extra)
        .assert();
    (assert, dir)
}

#[test]
fn rejects_malformed_fastq() {
    for (input, message) in [
        ("@r0\nACGT\n+\nII\n", "lengths differ"),
        ("r0\nACGT\n+\nIIII\n", "must start with '@'"),
        ("@r0\nACGT\n-\nIIII\n", "must start with '+'"),
        ("@r0\nACGT\n+\nII I\n", "valid Phred+33"),
        ("@r0\nACGT\n+\n", "incomplete FASTQ record"),
        ("@r0\nACGT\n", "incomplete FASTQ record"),
    ] {
        run_on(input, &[])
            .0
            .failure()
            .stderr(predicates::str::contains(message));
    }
}

#[test]
fn accepts_crlf_missing_final_newline_and_empty_input() {
    let (assert, dir) = run_on("@r0 note\r\nACGT\r\n+r0 note\r\nIIII", &[]);
    assert.success();
    // Records are written unchanged apart from line endings.
    assert_eq!(
        fs::read_to_string(dir.path().join("out.fastq")).unwrap(),
        "@r0 note\nACGT\n+r0 note\nIIII\n"
    );
    let (assert, dir) = run_on("", &[]);
    assert.success();
    assert_eq!(
        fs::read_to_string(dir.path().join("out.fastq")).unwrap(),
        ""
    );
}

#[test]
fn gz_output_is_compressed() {
    let mut rng = StdRng::seed_from_u64(3);
    let dir = TempDir::new().unwrap();
    let (in_path, out_path) = (dir.path().join("in.fastq"), dir.path().join("out.fastq.gz"));
    fs::write(&in_path, fastq(&[("r0", &random_seq(500, &mut rng), '5')])).unwrap();
    ont_cli().arg(&in_path).arg(&out_path).assert().success();
    assert!(read_gz(&out_path).starts_with("@r0\n"));
}

#[test]
fn cli_exposes_user_decisions() {
    let help = Command::cargo_bin("dedup_ont_fastq")
        .unwrap()
        .arg("--help")
        .assert()
        .success();
    let text = String::from_utf8_lossy(&help.get_output().stdout);
    for flag in [
        "--assignments",
        "--protect-divergence",
        "--no-rc",
        "--max-end-offset",
        "--assumed-error-rate",
        "--end-window-len",
        "--max-end-errors",
        "--max-error-frac",
        "--quality-calibration",
        "--quality-error-floor",
        "--pair-distance-cv",
        "--pair-tail-probability",
        "--seed-drift-frac",
        "--kmer-len",
        "--window-len",
        "--num-windows",
    ] {
        assert!(text.contains(flag), "{text}");
    }
    assert!(text.contains("regular file"), "{text}");
}

#[test]
fn rejects_outputs_that_overwrite_the_input() {
    let dir = TempDir::new().unwrap();
    let in_path = dir.path().join("in.fastq");
    fs::write(&in_path, "@r0\nACGT\n+\nIIII\n").unwrap();
    let out_path = dir.path().join("out.fastq");
    for (output, assignments) in [
        (in_path.clone(), None),
        (out_path.clone(), Some(in_path.clone())),
        (out_path.clone(), Some(out_path.clone())),
    ] {
        let mut cmd = ont_cli();
        cmd.arg(&in_path).arg(&output);
        if let Some(assignments) = assignments {
            cmd.arg("--assignments").arg(assignments);
        }
        cmd.assert().failure();
    }
    assert_eq!(
        fs::read_to_string(&in_path).unwrap(),
        "@r0\nACGT\n+\nIIII\n"
    );
}

#[test]
fn plain_output_can_go_to_stdout() {
    let mut rng = StdRng::seed_from_u64(4);
    let seq = random_seq(600, &mut rng);
    let dir = TempDir::new().unwrap();
    let in_path = dir.path().join("in.fastq");
    fs::write(&in_path, fastq(&[("r0", &seq, '5'), ("r1", &seq, '5')])).unwrap();
    let output = ont_cli().arg(&in_path).arg("/dev/stdout").output().unwrap();
    assert!(output.status.success());
    assert_eq!(String::from_utf8(output.stdout).unwrap().lines().count(), 4);
}

#[test]
fn rejects_output_hard_linked_to_input() {
    let dir = TempDir::new().unwrap();
    let in_path = dir.path().join("in.fastq");
    fs::write(&in_path, "@r0\nACGT\n+\nIIII\n").unwrap();
    let link = dir.path().join("link.fastq");
    fs::hard_link(&in_path, &link).unwrap();
    ont_cli().arg(&in_path).arg(&link).assert().failure();
    assert_eq!(
        fs::read_to_string(&in_path).unwrap(),
        "@r0\nACGT\n+\nIIII\n"
    );
}

#[test]
fn detects_gzip_by_content_and_respects_endpoint_tolerance() {
    // Two reads whose starts differ by 20 bases: separate by default,
    // merged once the endpoint tolerance covers the shift. The input is
    // gzip-compressed despite its plain .fastq name.
    let mut rng = StdRng::seed_from_u64(5);
    let genome = random_seq(2200, &mut rng);
    let input = fastq(&[
        ("r0", &genome[100..2100], '5'),
        ("r1", &genome[120..2100], '5'),
    ]);
    let dir = TempDir::new().unwrap();
    let in_path = dir.path().join("in.fastq");
    fs::write(&in_path, gzip(input.as_bytes())).unwrap();
    let count = |extra: &[&str]| {
        let out = dir.path().join("out.fastq");
        ont_cli()
            .arg(&in_path)
            .arg(&out)
            .args(extra)
            .assert()
            .success();
        read_maybe_gz(&out).lines().count() / 4
    };
    assert_eq!(count(&[]), 2);
    assert_eq!(count(&["--max-end-offset", "25"]), 1);
}

#[test]
fn names_bad_records() {
    let (assert, _dir) = run_on("@r0\nACGT\n+\nIIII\n@r1\nACGT\n+\nII\n", &[]);
    let stderr = stderr_of(&assert.failure()).into_owned();
    assert!(stderr.contains("FASTQ record 2"), "{stderr}");
    assert!(stderr.contains("in.fastq"), "{stderr}");
}

#[test]
fn rejects_aliased_new_outputs_and_shared_streams() {
    let dir = TempDir::new().unwrap();
    let in_path = dir.path().join("in.fastq");
    fs::write(&in_path, "@r0\nACGT\n+\nIIII\n").unwrap();
    fs::create_dir(dir.path().join("sub")).unwrap();
    let cases = [
        // Same new file reached through `sub/..`.
        (
            dir.path().join("out.fastq"),
            dir.path().join("sub/../out.fastq"),
        ),
        // Both outputs on one stream.
        ("/dev/stdout".into(), "/proc/self/fd/1".into()),
    ];
    for (out, assignments) in cases {
        ont_cli()
            .arg(&in_path)
            .arg(&out)
            .arg("--assignments")
            .arg(&assignments)
            .assert()
            .failure();
    }
}

#[test]
fn rejects_dangling_symlink_to_another_output() {
    let dir = TempDir::new().unwrap();
    let in_path = dir.path().join("in.fastq");
    fs::write(&in_path, "@r0\nACGT\n+\nIIII\n").unwrap();
    fs::create_dir(dir.path().join("sub")).unwrap();
    // Dangling links to the new output file: absolute, relative to the
    // link's own directory, and through a second link.
    let out = dir.path().join("results.fastq");
    let links = [
        (dir.path().join("abs.tsv"), out.clone()),
        (dir.path().join("sub/rel.tsv"), "../results.fastq".into()),
        (dir.path().join("chain.tsv"), dir.path().join("abs.tsv")),
    ];
    for (link, target) in &links {
        std::os::unix::fs::symlink(target, link).unwrap();
    }
    for (link, _) in &links {
        let result = ont_cli()
            .arg(&in_path)
            .arg(&out)
            .arg("--assignments")
            .arg(link)
            .assert()
            .failure();
        assert!(
            stderr_of(&result).contains("must be different files"),
            "{link:?}"
        );
        assert!(!out.exists());
    }
    // A dangling link to an unrelated path is still a usable output.
    let other = dir.path().join("other.tsv");
    std::os::unix::fs::symlink(dir.path().join("elsewhere.tsv"), &other).unwrap();
    ont_cli()
        .arg(&in_path)
        .arg(&out)
        .arg("--assignments")
        .arg(&other)
        .assert()
        .success();
    assert!(dir.path().join("elsewhere.tsv").exists());
}

#[test]
fn unreadable_input_error_names_the_path() {
    let dir = TempDir::new().unwrap();
    let assert = ont_cli()
        .arg(dir.path())
        .arg(dir.path().join("out.fastq"))
        .assert()
        .failure();
    let stderr = stderr_of(&assert);
    assert!(
        stderr.contains(&dir.path().display().to_string()),
        "{stderr}"
    );
}

#[test]
fn validates_statistical_parameters_and_phred_bytes() {
    for (flag, bad, message) in [
        ("--protect-divergence", "NaN", "protect_divergence"),
        ("--protect-divergence", "inf", "protect_divergence"),
        ("--protect-divergence", "0", "protect_divergence"),
        ("--protect-divergence", "1.1", "protect_divergence"),
        ("--assumed-error-rate", "NaN", "assumed_error_rate"),
        ("--assumed-error-rate", "inf", "assumed_error_rate"),
        ("--assumed-error-rate", "1.1", "assumed_error_rate"),
        (
            "--max-end-offset",
            "33",
            "max_end_offset must be at most 32",
        ),
        ("--assignments", "-", "use /dev/stdout"),
        ("--end-window-len", "0", "end_window_len must be at least 1"),
        ("--max-error-frac", "1.5", "max_error_frac"),
        ("--quality-calibration", "-1", "quality_calibration"),
        ("--quality-error-floor", "2", "quality_error_floor"),
        ("--pair-distance-cv", "inf", "pair_distance_cv"),
        ("--pair-tail-probability", "0", "pair_tail_probability"),
        ("--pair-tail-probability", "1", "pair_tail_probability"),
        ("--seed-drift-frac", "1", "seed_drift_frac"),
        ("--kmer-len", "40", "k-mer length"),
        ("--window-len", "10", "must be <= window_len"),
        ("--num-windows", "0", "num_windows"),
    ] {
        run_on("", &[&format!("{flag}={bad}")])
            .0
            .failure()
            .stderr(predicates::str::contains(message));
    }
    for flag in ["--protect-divergence", "--assumed-error-rate"] {
        run_on("", &[&format!("{flag}=-0.1")]).0.failure();
    }
    // Constant invalid qualities are input errors, not unavailable placeholders.
    run_on("@r0\nACGT\n+\n    \n", &[])
        .0
        .failure()
        .stderr(predicates::str::contains("valid Phred+33"));
    run_on("", &["--assumed-error-rate", "0"]).0.success();
}

#[test]
fn takes_positional_input_and_output_like_the_interleaved_tool() {
    let dir = TempDir::new().unwrap();
    fs::write(dir.path().join("in.fastq"), "@r0\nACGT\n+\nIIII\n").unwrap();
    let run = |args: &[&str]| ont_cli().current_dir(dir.path()).args(args).assert();
    run(&["in.fastq", "out.fastq"]).success();
    // Both are required, even when another output is requested.
    for args in [
        &[][..],
        &["in.fastq"],
        &["in.fastq", "--assignments", "a.tsv"],
        &["in.fastq", "--stats", "s.tsv"],
    ] {
        let result = run(args).failure();
        assert!(stderr_of(&result).contains("<OUTPUT>"), "{args:?}");
    }
    // The named and TSV options of earlier versions are gone.
    for option in ["-i", "-o", "--input", "--output", "--fastq", "--id-column"] {
        let result = run(&["in.fastq", "out.fastq", option]).failure();
        assert!(
            stderr_of(&result).contains("unexpected argument"),
            "{option}"
        );
    }
}

#[test]
fn rejects_tsv_input() {
    // A table earlier versions read by default is not detected as TSV.
    let (result, dir) = run_on("seq_id\tquery_seq\tquery_qual\nr0\tACGT\tIIII\n", &[]);
    let result = result.failure();
    assert!(
        stderr_of(&result).contains("FASTQ record 1: FASTQ header must start with '@'"),
        "{}",
        stderr_of(&result)
    );
    assert!(!dir.path().join("out.fastq").exists());
}

#[test]
fn rejects_streams_before_writing() {
    let dir = TempDir::new().unwrap();
    let output = dir.path().join("out.fastq");
    let assignments = dir.path().join("a.tsv");
    ont_cli()
        .arg("/dev/stdin")
        .arg(&output)
        .arg("--assignments")
        .arg(&assignments)
        .write_stdin("@r0\nACGT\n+\nIIII\n")
        .assert()
        .failure()
        .stderr(predicates::str::contains("must be a regular file"));
    assert!(!output.exists());
    assert!(!assignments.exists());
}

#[cfg(feature = "debug-log")]
#[test]
fn debug_log_explains_each_comparison() {
    let mut rng = StdRng::seed_from_u64(40);
    let (a, b) = (random_seq(1500, &mut rng), random_seq(1200, &mut rng));
    let input = fastq(&[
        ("r0", &a, '5'),
        ("r1", &a[3..], '5'), // start displaced by 3 > max_end_offset
        ("r2", &a, '5'),
        ("r3", &b, '5'),
    ]);
    let (result, dir) = run_on(&input, &["--debug-log", "debug.tsv"]);
    result.success();
    let log = fs::read_to_string(dir.path().join("debug.tsv")).unwrap();
    let lines: Vec<Vec<&str>> = log.lines().map(|l| l.split('\t').collect()).collect();
    assert_eq!(
        lines[0],
        [
            "read_idx",
            "leader_idx",
            "strand",
            "read_len",
            "leader_len",
            "result",
            "detail"
        ]
    );
    let events: Vec<_> = lines[1..]
        .iter()
        .map(|l| (l[0], l[1], l[2], l[5]))
        .collect();
    assert_eq!(events[0], ("0", "NA", "NA", "new_cluster"));
    assert_eq!(events[1], ("1", "0", "same", "start_displaced"));
    assert_eq!(lines[2][6], "cost=1;displaced_cost=0");
    // r1 starts its own cluster after its comparisons; r2 matches r0 exactly.
    let r1_new = lines
        .iter()
        .find(|l| l[0] == "1" && l[5] == "new_cluster")
        .unwrap();
    assert!(r1_new[6].starts_with("candidates="), "{r1_new:?}");
    let r2: Vec<_> = lines.iter().filter(|l| l[0] == "2").collect();
    assert_eq!(r2.len(), 1);
    assert_eq!((r2[0][1], r2[0][5]), ("0", "match"));
    assert!(r2[0][6].starts_with("distance=0;budget="), "{:?}", r2[0]);
    let r3 = lines.iter().find(|l| l[0] == "3").unwrap();
    assert_eq!(
        (r3[5], r3[6]),
        ("new_cluster", "candidates=0;start_seeds=8;end_seeds=8")
    );
}

#[cfg(not(feature = "debug-log"))]
#[test]
fn debug_log_needs_the_debug_log_feature() {
    let (result, _dir) = run_on("", &["--debug-log", "debug.tsv"]);
    assert!(stderr_of(&result.failure()).contains("--debug-log"));
}

fn substituted(seq: &str, positions: &[usize]) -> String {
    let mut bytes = seq.as_bytes().to_vec();
    for &p in positions {
        bytes[p] = if bytes[p] == b'A' { b'C' } else { b'A' };
    }
    String::from_utf8(bytes).unwrap()
}

#[test]
fn stats_report_similarity_to_leader_and_exemplar() {
    let mut rng = StdRng::seed_from_u64(50);
    let (a, b) = (random_seq(1500, &mut rng), random_seq(1200, &mut rng));
    let input = fastq(&[
        ("r0 desc", &a, '5'),                                       // leader
        ("r1", &substituted(&a, &[500, 600]), '5'),                 // 2 edits from r0
        ("r2", &reverse_complement(&substituted(&a, &[900])), '?'), // exemplar
        ("r3", &b, '5'),
    ]);
    let (result, dir) = run_on(&input, &["--stats", "stats.tsv.gz"]);
    let result = result.success();
    let stderr = stderr_of(&result);
    // Leader identities 1 - 2/1500 and 1 - 1/1500; exemplar identities
    // 1 - 3/1500 and 1 - 1/1500. With two values the median is the upper one.
    assert!(
        stderr.contains(
            "Identity to leader (2 reads): mean 0.9990, min 0.9987, 5th percentile 0.9987, median 0.9993"
        ),
        "{stderr}"
    );
    assert!(
        stderr.contains(
            "Identity to exemplar (2 reads): mean 0.9987, min 0.9980, 5th percentile 0.9980, median 0.9993"
        ),
        "{stderr}"
    );
    let stats = read_gz(&dir.path().join("stats.tsv.gz"));
    let rows: Vec<Vec<&str>> = stats.lines().map(|l| l.split('\t').collect()).collect();
    assert_eq!(
        rows[0],
        [
            "read_idx",
            "read_id",
            "read_len",
            "mean_quality",
            "cluster_size",
            "leader_idx",
            "exemplar_idx",
            "strand_to_leader",
            "distance_to_leader",
            "budget_to_leader",
            "identity_to_leader",
            "strand_to_exemplar",
            "distance_to_exemplar",
            "identity_to_exemplar",
        ]
    );
    let row = |i: usize| {
        let r = &rows[i + 1];
        // Skip the budget, which depends on the quality model.
        [&r[..9], &r[10..]].concat()
    };
    let expected: [&[&str]; 4] = [
        &[
            "0", "r0", "1500", "20.00", "3", "0", "2", "same", "0", "1.0000", "opposite", "1",
            "0.9993",
        ],
        &[
            "1", "r1", "1500", "20.00", "3", "0", "2", "same", "2", "0.9987", "opposite", "3",
            "0.9980",
        ],
        &[
            "2", "r2", "1500", "30.00", "3", "0", "2", "opposite", "1", "0.9993", "same", "0",
            "1.0000",
        ],
        &[
            "3", "r3", "1200", "20.00", "1", "3", "3", "same", "0", "1.0000", "same", "0", "1.0000",
        ],
    ];
    for (i, want) in expected.iter().enumerate() {
        assert_eq!(row(i), *want, "row {i}");
    }
    assert_eq!(rows[1][9], "NA"); // leaders have no budget
    assert_ne!(rows[2][9], "NA");
}

#[test]
fn tuning_flags_change_decisions() {
    let mut rng = StdRng::seed_from_u64(70);
    let a = random_seq(1500, &mut rng);
    let input = fastq(&[("r0", &a, '5'), ("r1", &substituted(&a, &[700]), '5')]);
    let exemplars = |extra: &[&str]| {
        let mut args = vec!["--assignments", "a.tsv"];
        args.extend(extra);
        let (result, dir) = run_on(&input, &args);
        result.success();
        fs::read_to_string(dir.path().join("a.tsv")).unwrap()
    };
    assert_eq!(exemplars(&[]), "read_idx\texemplar_idx\n0\t0\n1\t0\n");
    // A zero cap leaves no room for the substitution.
    assert_eq!(
        exemplars(&["--max-error-frac", "0"]),
        "read_idx\texemplar_idx\n0\t0\n1\t1\n"
    );
}

#[test]
fn readme_documents_every_cli_argument() {
    let readme = fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/README.md")).unwrap();
    let help = Command::cargo_bin("dedup_ont_fastq")
        .unwrap()
        .arg("--help")
        .assert()
        .success();
    let text = String::from_utf8_lossy(&help.get_output().stdout).into_owned();
    let flags: Vec<&str> = text
        .split_whitespace()
        .filter(|w| w.starts_with("--") && w.len() > 2)
        .map(|w| w.trim_end_matches(|c: char| !c.is_ascii_alphanumeric()))
        .filter(|w| *w != "--help")
        .collect();
    assert!(flags.len() > 15, "{flags:?}");
    // The positional arguments and the feature-gated flag are documented too.
    let others = ["INPUT`", "OUTPUT`", "--debug-log"];
    for flag in flags.iter().copied().chain(others) {
        assert!(
            readme.contains(&format!("| `{flag}")),
            "{flag} is missing from the README argument tables"
        );
    }
}
