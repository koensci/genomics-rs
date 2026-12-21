#![forbid(unsafe_code)]

use flate2::write::GzEncoder;
use flate2::Compression;
use genomics_qc::fastq_qc::builtin_kmer_qc_probes;
use genomics_qc::fingerprint::{builtin_depmap_panel, FingerprintPanel};
use genomics_qc::vector_cassettes::BUILTIN_VECTOR_CASSETTES;
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Write};
use std::path::Path;
use std::process::{Command, Stdio};

fn decode_kmer(km: u64, k: usize) -> Vec<u8> {
    const BASES: [u8; 4] = *b"ACGT";
    let mut out = vec![0u8; k];
    for (i, b) in out.iter_mut().enumerate() {
        let shift = 2 * (k - 1 - i);
        *b = BASES[((km >> shift) & 3) as usize];
    }
    out
}

fn write_gz(path: &Path, raw: &[u8]) {
    let f = File::create(path).unwrap();
    let mut enc = GzEncoder::new(f, Compression::fast());
    enc.write_all(raw).unwrap();
    enc.finish().unwrap();
}

/// Build realistic paired-end FASTQ bytes containing K-562 SNP probes, vector cassette hits,
/// `+header` comment lines on line 3, and enough reads to exceed typical pipe buffers (> 256 KiB).
fn build_synthetic_pe_fastq(n_pairs: usize) -> (Vec<u8>, Vec<u8>, Vec<u8>) {
    let probes = builtin_kmer_qc_probes();
    let panel = builtin_depmap_panel();
    let k562_idx = (0..panel.num_cell_lines())
        .find(|&i| panel.cell_line_info(i).name == "K-562")
        .expect("K-562 in built-in panel");

    let mut snp_seqs: Vec<Vec<u8>> = Vec::new();
    let mut seen_snps = vec![false; panel.num_snps()];
    for p in &probes.snp_probes {
        let si = p.snp_idx as usize;
        if seen_snps[si] {
            continue;
        }
        let Some(dosage) = panel.cell_line_genotype(k562_idx, si).dosage() else {
            continue;
        };
        let want_alt = dosage >= 0.9;
        if p.is_alt == want_alt {
            seen_snps[si] = true;
            snp_seqs.push(decode_kmer(p.canon_kmer, 25));
            if snp_seqs.len() >= 120 {
                break;
            }
        }
    }

    let cas = BUILTIN_VECTOR_CASSETTES[0].2;
    let pad = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
    let mut r1_raw = Vec::with_capacity(n_pairs * 260);
    let mut r2_raw = Vec::with_capacity(n_pairs * 260);
    let mut il_raw = Vec::with_capacity(n_pairs * 520);

    for i in 0..n_pairs {
        let mut s1 = Vec::with_capacity(100);
        let mut s2 = Vec::with_capacity(100);
        if i % 20 == 0 {
            // Embed a 60 bp vector cassette segment in BOTH mates
            s1.extend_from_slice(&cas[50..110]);
            s1.extend_from_slice(&pad[..40]);
            s2.extend_from_slice(&cas[120..180]);
            s2.extend_from_slice(&pad[..40]);
        } else {
            let probe1 = &snp_seqs[i % snp_seqs.len()];
            let probe2 = &snp_seqs[(i + 17) % snp_seqs.len()];
            s1.extend_from_slice(&pad[..20]);
            s1.extend_from_slice(probe1);
            s1.extend_from_slice(&pad[..55]);
            s2.extend_from_slice(&pad[..25]);
            s2.extend_from_slice(probe2);
            s2.extend_from_slice(&pad[..50]);
        }
        let q = vec![b'I'; s1.len()];
        let s1_str = std::str::from_utf8(&s1).unwrap();
        let s2_str = std::str::from_utf8(&s2).unwrap();
        let q_str = std::str::from_utf8(&q).unwrap();

        // Include repeated `+` header comment on alternating reads to verify verbatim preservation!
        let rec1 = if i % 2 == 0 {
            format!("@READ_{i:06}/1 comment_r1\n{s1_str}\n+READ_{i:06}/1 comment_r1\n{q_str}\n")
        } else {
            format!("@READ_{i:06}/1\n{s1_str}\n+\n{q_str}\n")
        };
        let rec2 = if i % 2 == 0 {
            format!("@READ_{i:06}/2 comment_r2\n{s2_str}\n+READ_{i:06}/2 comment_r2\n{q_str}\n")
        } else {
            format!("@READ_{i:06}/2\n{s2_str}\n+\n{q_str}\n")
        };

        r1_raw.extend_from_slice(rec1.as_bytes());
        r2_raw.extend_from_slice(rec2.as_bytes());
        il_raw.extend_from_slice(rec1.as_bytes());
        il_raw.extend_from_slice(rec2.as_bytes());
    }

    (r1_raw, r2_raw, il_raw)
}

#[test]
fn test_passthrough_interleaved_roundtrip_above_max_reads_and_exact_qc_parity() {
    let dir = tempfile::tempdir().unwrap();
    let (r1_raw, r2_raw, il_expected) = build_synthetic_pe_fastq(500);

    let r1_gz = dir.path().join("sample_R1.fq.gz");
    let r2_gz = dir.path().join("sample_R2.fq.gz");
    write_gz(&r1_gz, &r1_raw);
    write_gz(&r2_gz, &r2_raw);

    let bin = env!("CARGO_BIN_EXE_genomics-qc");
    let out_standalone = dir.path().join("standalone/sample");
    let out_pt_t1 = dir.path().join("pt_t1/sample");
    let out_pt_t4 = dir.path().join("pt_t4/sample");

    // 1. Standalone baseline with --max-reads 100
    let st = Command::new(bin)
        .args([
            "-1",
            r1_gz.to_str().unwrap(),
            "-2",
            r2_gz.to_str().unwrap(),
            "--max-reads",
            "100",
            "-t",
            "4",
            "--sample-name",
            "S_PARITY",
            "-o",
            out_standalone.to_str().unwrap(),
        ])
        .output()
        .expect("run standalone genomics-qc");
    assert!(
        st.status.success(),
        "standalone failed: {}",
        String::from_utf8_lossy(&st.stderr)
    );
    assert!(
        st.stdout.is_empty(),
        "standalone mode must not write to stdout"
    );

    // 2. --passthrough-interleaved at -t 4 WITH --json (verify --json writes file, never stdout!)
    let pt4 = Command::new(bin)
        .args([
            "-1",
            r1_gz.to_str().unwrap(),
            "-2",
            r2_gz.to_str().unwrap(),
            "--passthrough-interleaved",
            "--json",
            "--max-reads",
            "100",
            "-t",
            "4",
            "--sample-name",
            "S_PARITY",
            "-o",
            out_pt_t4.to_str().unwrap(),
        ])
        .output()
        .expect("run passthrough-interleaved -t 4");
    assert!(
        pt4.status.success(),
        "passthrough-interleaved -t 4 failed: {}",
        String::from_utf8_lossy(&pt4.stderr)
    );
    assert_eq!(
        pt4.stdout, il_expected,
        "passthrough-interleaved stdout must emit ALL 500 pairs verbatim even when --max-reads 100"
    );
    assert!(
        Path::new(&format!("{}.qc.json", out_pt_t4.display())).exists(),
        "--json must emit <out>.qc.json without colliding with stdout"
    );

    // 3. --passthrough-interleaved at -t 1 (determinism across thread counts)
    let pt1 = Command::new(bin)
        .args([
            "-1",
            r1_gz.to_str().unwrap(),
            "-2",
            r2_gz.to_str().unwrap(),
            "--passthrough-interleaved",
            "--max-reads",
            "100",
            "-t",
            "1",
            "--sample-name",
            "S_PARITY",
            "-o",
            out_pt_t1.to_str().unwrap(),
        ])
        .output()
        .expect("run passthrough-interleaved -t 1");
    assert!(pt1.status.success());
    assert_eq!(pt1.stdout, il_expected);

    // 4. Exact byte-for-byte parity of .qc.tsv, .fingerprint.tsv, and .microbial.tsv
    for ext in [".qc.tsv", ".fingerprint.tsv", ".microbial.tsv"] {
        let base_bytes = std::fs::read(format!("{}{ext}", out_standalone.display())).unwrap();
        let pt4_bytes = std::fs::read(format!("{}{ext}", out_pt_t4.display())).unwrap();
        let pt1_bytes = std::fs::read(format!("{}{ext}", out_pt_t1.display())).unwrap();
        assert_eq!(
            pt4_bytes, base_bytes,
            "passthrough-interleaved -t 4 {ext} must be bit-identical to standalone"
        );
        assert_eq!(
            pt1_bytes, base_bytes,
            "passthrough-interleaved -t 1 {ext} must be bit-identical to standalone"
        );
    }

    // Confirm QC scanned exactly 100 pairs while passthrough forwarded all 500 pairs
    let qc_txt = std::fs::read_to_string(format!("{}.qc.tsv", out_pt_t4.display())).unwrap();
    let row: Vec<&str> = qc_txt.lines().nth(1).unwrap().split('\t').collect();
    assert_eq!(row[1], "100", "Total_Fragments / Reads_Scanned must be 100");
}

#[test]
fn test_passthrough_stdout_multilane_se_plain_and_gz_above_max_reads() {
    let dir = tempfile::tempdir().unwrap();
    let (r1_raw, _, _) = build_synthetic_pe_fastq(500);
    // Split 500 records into two lanes (200 in lane 1 .fq.gz, 300 in lane 2 plain .fq)
    let split_pos = r1_raw
        .windows(1)
        .enumerate()
        .filter(|(_, w)| w[0] == b'\n')
        .nth(200 * 4 - 1)
        .map(|(idx, _)| idx + 1)
        .unwrap();
    let lane1_gz = dir.path().join("L1.fq.gz");
    let lane2_fq = dir.path().join("L2.fq");
    write_gz(&lane1_gz, &r1_raw[..split_pos]);
    std::fs::write(&lane2_fq, &r1_raw[split_pos..]).unwrap();

    let multi = format!("{},{}", lane1_gz.display(), lane2_fq.display());
    let out_pt = dir.path().join("se_multi/sample");
    let bin = env!("CARGO_BIN_EXE_genomics-qc");

    let out = Command::new(bin)
        .args([
            "-1",
            &multi,
            "--passthrough-stdout",
            "--max-reads",
            "100",
            "-t",
            "2",
            "-o",
            out_pt.to_str().unwrap(),
        ])
        .output()
        .expect("run multi-lane SE passthrough-stdout");
    assert!(
        out.status.success(),
        "multi-lane SE passthrough failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_eq!(
        out.stdout, r1_raw,
        "multi-lane SE passthrough must concatenate L1.fq.gz + L2.fq verbatim past --max-reads"
    );

    let qc_txt = std::fs::read_to_string(format!("{}.qc.tsv", out_pt.display())).unwrap();
    let row: Vec<&str> = qc_txt.lines().nth(1).unwrap().split('\t').collect();
    assert_eq!(row[1], "100");
}

#[cfg(unix)]
#[test]
fn test_passthrough_split_two_fifos_sequential_drain_zero_deadlock() {
    let dir = tempfile::tempdir().unwrap();
    // 2,000 pairs (~520 KiB per mate, > 8× typical OS FIFO buffer) so a lockstep implementation
    // would GUARANTEED deadlock when the consumer drains 100% of P1 before opening P2!
    let (r1_raw, r2_raw, _) = build_synthetic_pe_fastq(2_000);
    assert!(
        r1_raw.len() > 262_144 && r2_raw.len() > 262_144,
        "test payload must exceed 256 KiB OS pipe capacity"
    );

    let r1_gz = dir.path().join("fifo_R1.fq.gz");
    let r2_gz = dir.path().join("fifo_R2.fq.gz");
    write_gz(&r1_gz, &r1_raw);
    write_gz(&r2_gz, &r2_raw);

    let p1 = dir.path().join("P1.fq");
    let p2 = dir.path().join("P2.fq");
    for p in [&p1, &p2] {
        let mk = Command::new("mkfifo").arg(p).status().expect("run mkfifo");
        assert!(mk.success(), "mkfifo failed for {}", p.display());
    }

    let bin = env!("CARGO_BIN_EXE_genomics-qc");
    let out_split = dir.path().join("split_fifo/sample");
    let out_ref = dir.path().join("ref_pe/sample");

    // Standalone reference on the same --max-reads 400
    let st_ref = Command::new(bin)
        .args([
            "-1",
            r1_gz.to_str().unwrap(),
            "-2",
            r2_gz.to_str().unwrap(),
            "--max-reads",
            "400",
            "-t",
            "4",
            "--sample-name",
            "FIFO_SAMPLE",
            "-o",
            out_ref.to_str().unwrap(),
        ])
        .output()
        .expect("run standalone ref");
    assert!(st_ref.status.success());

    // Spawn split-FIFO passthrough
    let child = Command::new(bin)
        .args([
            "-1",
            r1_gz.to_str().unwrap(),
            "-2",
            r2_gz.to_str().unwrap(),
            "--passthrough-r1",
            p1.to_str().unwrap(),
            "--passthrough-r2",
            p2.to_str().unwrap(),
            "--max-reads",
            "400",
            "-t",
            "4",
            "--sample-name",
            "FIFO_SAMPLE",
            "-o",
            out_split.to_str().unwrap(),
        ])
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn split-FIFO genomics-qc");

    // Consumer strictly drains 100% of P1 to EOF BEFORE opening P2!
    let mut got_r1 = Vec::with_capacity(r1_raw.len());
    {
        let mut f1 = File::open(&p1).expect("open P1 FIFO for reading");
        f1.read_to_end(&mut got_r1).expect("drain 100% of P1");
    }
    let mut got_r2 = Vec::with_capacity(r2_raw.len());
    {
        let mut f2 = File::open(&p2).expect("open P2 FIFO AFTER draining P1");
        f2.read_to_end(&mut got_r2).expect("drain 100% of P2");
    }

    let output = child.wait_with_output().expect("wait for split-FIFO child");
    assert!(
        output.status.success(),
        "split-FIFO genomics-qc failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(output.stdout.is_empty());
    assert_eq!(got_r1, r1_raw, "P1 FIFO bytes must match R1 verbatim");
    assert_eq!(got_r2, r2_raw, "P2 FIFO bytes must match R2 verbatim");

    // Compare .qc.tsv: Reads_Scanned == 400, same FP_TopMatch, and no 2x vector RPM inflation
    let qc_ref = std::fs::read_to_string(format!("{}.qc.tsv", out_ref.display())).unwrap();
    let qc_split = std::fs::read_to_string(format!("{}.qc.tsv", out_split.display())).unwrap();
    let row_ref: Vec<&str> = qc_ref.lines().nth(1).unwrap().split('\t').collect();
    let row_split: Vec<&str> = qc_split.lines().nth(1).unwrap().split('\t').collect();

    assert_eq!(row_split[1], "400", "split mode Reads_Scanned must be 400 (pairs, not 800)");
    assert_eq!(row_split[8], row_ref[8], "FP_TopMatch must match standalone");
    assert_eq!(row_split[22], row_ref[22], "Vector_Status must match standalone");
    assert_eq!(
        row_split[23], row_ref[23],
        "Vector_TopHit RPM must stay consistent (not inflated 2x)"
    );
}

#[test]
fn test_passthrough_graceful_broken_pipe_no_panic() {
    let dir = tempfile::tempdir().unwrap();
    // Large enough (> 1 MiB) that closing after 10 lines guarantees BrokenPipe on write!
    let (r1_raw, r2_raw, _) = build_synthetic_pe_fastq(4_000);
    let r1_gz = dir.path().join("bp_R1.fq.gz");
    let r2_gz = dir.path().join("bp_R2.fq.gz");
    write_gz(&r1_gz, &r1_raw);
    write_gz(&r2_gz, &r2_raw);

    let bin = env!("CARGO_BIN_EXE_genomics-qc");
    let out_bp = dir.path().join("bp_out/sample");

    let mut child = Command::new(bin)
        .args([
            "-1",
            r1_gz.to_str().unwrap(),
            "-2",
            r2_gz.to_str().unwrap(),
            "--passthrough-interleaved",
            "-t",
            "2",
            "-o",
            out_bp.to_str().unwrap(),
        ])
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn broken-pipe genomics-qc");

    // Read only 10 lines then close stdout pipe immediately
    {
        let stdout = child.stdout.take().unwrap();
        let mut br = BufReader::new(stdout);
        let mut line = String::new();
        for _ in 0..10 {
            line.clear();
            let n = br.read_line(&mut line).expect("read line from pipe");
            assert!(n > 0);
        }
        // `br` and `stdout` drop here, closing the read end of the pipe!
    }

    let output = child.wait_with_output().expect("wait after broken pipe");
    let stderr_str = String::from_utf8_lossy(&output.stderr);
    assert!(
        output.status.success(),
        "BrokenPipe should exit cleanly without error; stderr:\n{stderr_str}"
    );
    assert!(
        !stderr_str.contains("panicked"),
        "BrokenPipe must never panic; stderr:\n{stderr_str}"
    );
    assert!(
        stderr_str.contains("broken_pipe=true"),
        "stderr should note broken_pipe=true; stderr:\n{stderr_str}"
    );
}

#[test]
fn test_passthrough_invalid_flag_combinations_rejected() {
    let dir = tempfile::tempdir().unwrap();
    let fq = dir.path().join("a.fq");
    std::fs::write(&fq, "@R1\nACGTACGTACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIII\n")
        .unwrap();
    let out = dir.path().join("out");
    let bin = env!("CARGO_BIN_EXE_genomics-qc");

    let cases: &[&[&str]] = &[
        // --passthrough-r2 without --passthrough-r1
        &[
            "-1",
            fq.to_str().unwrap(),
            "-2",
            fq.to_str().unwrap(),
            "--passthrough-r2",
            "/dev/null",
            "-o",
            out.to_str().unwrap(),
        ],
        // --passthrough-r2 without -2
        &[
            "-1",
            fq.to_str().unwrap(),
            "--passthrough-r1",
            "/dev/null",
            "--passthrough-r2",
            "/dev/null",
            "-o",
            out.to_str().unwrap(),
        ],
        // --passthrough-r2 with --interleaved
        &[
            "-1",
            fq.to_str().unwrap(),
            "--interleaved",
            "--passthrough-r1",
            "/dev/null",
            "--passthrough-r2",
            "/dev/null",
            "-o",
            out.to_str().unwrap(),
        ],
        // --passthrough-interleaved with --passthrough-r1
        &[
            "-1",
            fq.to_str().unwrap(),
            "--passthrough-interleaved",
            "--passthrough-r1",
            "/dev/null",
            "-o",
            out.to_str().unwrap(),
        ],
        // --passthrough-interleaved with --passthrough-stdout
        &[
            "-1",
            fq.to_str().unwrap(),
            "--passthrough-interleaved",
            "--passthrough-stdout",
            "-o",
            out.to_str().unwrap(),
        ],
    ];

    for args in cases {
        let res = Command::new(bin).args(*args).output().unwrap();
        assert!(
            !res.status.success(),
            "expected CLI rejection for args {args:?}, got success"
        );
    }
}
