#![forbid(unsafe_code)]

use genomics_qc::cohort::{run_cohort_qc, CohortQcConfig};
use genomics_qc::fingerprint::{
    builtin_depmap_panel, write_fp_sites_tsv_gz, CellLineGenotype, FingerprintPanel, SiteCounts,
};
use std::path::PathBuf;
use std::process::Command;

#[test]
fn test_cli_cohort_mode_matches_library_and_detects_swap() {
    let dir = tempfile::tempdir().unwrap();
    let in_dir = dir.path().join("samples");
    std::fs::create_dir_all(&in_dir).unwrap();

    let panel = builtin_depmap_panel();
    let norm = |s: &str| {
        s.chars()
            .filter(|c| c.is_ascii_alphanumeric())
            .map(|c| c.to_ascii_uppercase())
            .collect::<String>()
    };
    let k562 = panel
        .cell_lines()
        .iter()
        .position(|c| norm(&c.name) == "K562")
        .expect("K562 in built-in panel");
    let a549 = panel
        .cell_lines()
        .iter()
        .position(|c| norm(&c.name) == "A549")
        .expect("A549 in built-in panel");

    let write_sample = |stem: &str, assay: &str, top: &str, cl_idx: usize, n_sites: usize| {
        let qc_path = in_dir.join(format!("{stem}.qc.tsv"));
        std::fs::write(
            &qc_path,
            format!(
                "Sample\tAssay_Inferred\tTotal_Fragments\tMapped_Pct\tDuplicate_Pct\tInferred_Sex\tContam_Alpha\tContam_Status\tFP_Status\tFP_TopMatch\tMycoplasma_Status\n\
                 {stem}\t{assay}\t5000000\tNA\tNA\tFemale\t0.0000\tClean\tConfirmed_Match\t{top}\tClean\n"
            ),
        )
        .unwrap();

        let counts: Vec<SiteCounts> = (0..panel.num_snps())
            .map(|si| {
                if si >= n_sites {
                    return SiteCounts::default();
                }
                match panel.cell_line_genotype(cl_idx, si) {
                    CellLineGenotype::HomRef => SiteCounts::from_ref_alt(30, 0),
                    CellLineGenotype::Het => SiteCounts::from_ref_alt(15, 15),
                    CellLineGenotype::HomAlt => SiteCounts::from_ref_alt(0, 30),
                    CellLineGenotype::Missing => SiteCounts::default(),
                }
            })
            .collect();
        write_fp_sites_tsv_gz(
            &in_dir.join(format!("{stem}.fp_sites.tsv.gz")),
            panel,
            &counts,
            1,
        )
        .unwrap();
    };

    // Same-donor cross-assay swap (K562 RNA vs K562 WES) + distinct unrelated line (A549 RNA)
    write_sample("K562_RNA", "RNA", "K-562", k562, 180);
    write_sample("K562_WES", "DNA_WES", "K-562", k562, 240);
    write_sample("A549_RNA", "RNA", "A549", a549, 200);

    let bin = env!("CARGO_BIN_EXE_genomics-qc");
    let cli_out_t1 = dir.path().join("cli_t1/cohort");
    let cli_out_t4 = dir.path().join("cli_t4/cohort");
    let lib_out = dir.path().join("lib/cohort");

    for (out, threads) in [(&cli_out_t1, "1"), (&cli_out_t4, "4")] {
        let status = Command::new(bin)
            .arg("--cohort")
            .arg(&in_dir)
            .arg("--kinship-min-dp")
            .arg("10")
            .arg("--min-shared-sites")
            .arg("15")
            .arg("-t")
            .arg(threads)
            .arg("-o")
            .arg(out)
            .status()
            .expect("spawn genomics-qc --cohort");
        assert!(status.success(), "genomics-qc --cohort -t {threads} failed");
    }

    let lib_stats = run_cohort_qc(
        &[PathBuf::from(&in_dir)],
        &lib_out,
        &CohortQcConfig {
            min_dp: 10,
            min_shared_sites: 15,
            ..CohortQcConfig::default()
        },
    )
    .unwrap();
    assert_eq!(lib_stats.num_samples, 3);
    assert_eq!(lib_stats.num_fp_samples, 3);
    assert_eq!(lib_stats.num_same_donor_pairs, 1);
    assert_eq!(lib_stats.num_flagged_swaps, 1);

    // Confirm exact byte-for-byte parity across library, CLI -t 1, and CLI -t 4
    for suffix in [".cohort_qc.tsv", ".cohort_kinship.tsv", ".cohort_swaps.tsv"] {
        let mut p_lib = lib_out.as_os_str().to_owned();
        p_lib.push(suffix);
        let mut p_t1 = cli_out_t1.as_os_str().to_owned();
        p_t1.push(suffix);
        let mut p_t4 = cli_out_t4.as_os_str().to_owned();
        p_t4.push(suffix);

        let b_lib = std::fs::read(&p_lib).unwrap();
        let b_t1 = std::fs::read(&p_t1).unwrap();
        let b_t4 = std::fs::read(&p_t4).unwrap();
        assert_eq!(b_t1, b_lib, "CLI -t 1 mismatch on {suffix}");
        assert_eq!(b_t4, b_lib, "CLI -t 4 mismatch on {suffix}");
    }

    let kin_txt =
        std::fs::read_to_string(format!("{}.cohort_kinship.tsv", cli_out_t1.display())).unwrap();
    assert!(kin_txt.contains("K562_RNA\tK562_WES\t") && kin_txt.contains("Same_Donor_or_CellLine"));
    assert!(kin_txt.contains("A549_RNA\tK562_RNA\t") && kin_txt.contains("Distinct"));
    assert!(kin_txt.contains("A549_RNA\tK562_WES\t") && kin_txt.contains("Distinct"));

    let swaps_txt =
        std::fs::read_to_string(format!("{}.cohort_swaps.tsv", cli_out_t1.display())).unwrap();
    assert!(swaps_txt.contains("K562_RNA\tK562_WES\t"));
    assert!(!swaps_txt.contains("A549_RNA"));

    let clusters_txt =
        std::fs::read_to_string(format!("{}.cohort_clusters.tsv", cli_out_t1.display())).unwrap();
    assert!(clusters_txt.contains("C0001\t2\tK562_RNA,K562_WES\t.\tNA\n"));
    assert!(clusters_txt.contains("C0002\t1\tA549_RNA\t.\tNA\n"));
}

#[test]
fn test_cli_batch_json_expect_fail_on_hold_stdin_gz_and_ref_bank() {
    use flate2::write::GzEncoder;
    use flate2::Compression;
    use std::io::Write;
    use std::process::Stdio;

    let dir = tempfile::tempdir().unwrap();
    let bin = env!("CARGO_BIN_EXE_genomics-qc");

    // 1. Create a tiny gzipped FASTQ file and verify both regular file + gzipped stdin (`-1 -`)
    let fq_gz = dir.path().join("tiny_R1.fq.gz");
    {
        let mut gz = GzEncoder::new(std::fs::File::create(&fq_gz).unwrap(), Compression::fast());
        for i in 0..32 {
            writeln!(
                gz,
                "@READ_{i}\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII"
            )
            .unwrap();
        }
        gz.finish().unwrap();
    }
    let out_file = dir.path().join("single/s1");
    let out_stdin = dir.path().join("stdin/s1");

    let st_file = Command::new(bin)
        .args([
            "-1",
            fq_gz.to_str().unwrap(),
            "-o",
            out_file.to_str().unwrap(),
            "-t",
            "2",
            "--json",
        ])
        .status()
        .unwrap();
    assert!(st_file.success());

    let gz_bytes = std::fs::read(&fq_gz).unwrap();
    let mut child = Command::new(bin)
        .args([
            "-1",
            "-",
            "-o",
            out_stdin.to_str().unwrap(),
            "-t",
            "2",
            "--json",
        ])
        .stdin(Stdio::piped())
        .spawn()
        .unwrap();
    child.stdin.take().unwrap().write_all(&gz_bytes).unwrap();
    let st_stdin = child.wait().unwrap();
    assert!(st_stdin.success());

    // Confirm exact parity between file and gzipped stdin, plus valid JSON output with 8k/1069 panel
    assert_eq!(
        std::fs::read(format!("{}.qc.tsv", out_file.display())).unwrap(),
        std::fs::read(format!("{}.qc.tsv", out_stdin.display())).unwrap()
    );
    let json_txt = std::fs::read_to_string(format!("{}.qc.json", out_file.display())).unwrap();
    assert!(json_txt.contains("\"num_snps\": 8000"));
    assert!(json_txt.contains("\"num_cell_lines\": 1069"));

    // 2. Generate a synthetic K-562 FASTQ from built-in SNP probes and verify
    //    `--expect-line` + `--fail-on-hold` (exit code 0 on match, exit code 2 on mismatch) + `--json`
    let panel = builtin_depmap_panel();
    let probes = genomics_qc::fastq_qc::builtin_kmer_qc_probes();
    let norm = |s: &str| {
        s.chars()
            .filter(|c| c.is_ascii_alphanumeric())
            .map(|c| c.to_ascii_uppercase())
            .collect::<String>()
    };
    let k562 = panel
        .cell_lines()
        .iter()
        .position(|c| norm(&c.name) == "K562")
        .unwrap();
    let decode_25mer = |code: u64| -> String {
        let bases = *b"ACGT";
        let mut s = String::with_capacity(25);
        for i in 0..25 {
            let shift = 2 * (24 - i);
            s.push(bases[((code >> shift) & 3) as usize] as char);
        }
        s
    };
    let k562_fq = dir.path().join("k562_synth.fq");
    {
        let mut f = std::fs::File::create(&k562_fq).unwrap();
        let mut rid = 0usize;
        let mut emitted_snps = std::collections::HashSet::new();
        for p in &probes.snp_probes {
            let si = p.snp_idx as usize;
            if si >= 400 || emitted_snps.contains(&si) {
                continue;
            }
            let gt = panel.cell_line_genotype(k562, si);
            if gt == CellLineGenotype::Missing {
                continue;
            }
            let want = match gt {
                CellLineGenotype::HomRef => !p.is_alt,
                CellLineGenotype::HomAlt => p.is_alt,
                CellLineGenotype::Het => true,
                CellLineGenotype::Missing => false,
            };
            if !want {
                continue;
            }
            let seq = decode_25mer(p.canon_kmer);
            let reps = if gt == CellLineGenotype::Het { 8 } else { 16 };
            for _ in 0..reps {
                writeln!(f, "@K562_{rid}\n{seq}\n+\nIIIIIIIIIIIIIIIIIIIIIIIII").unwrap();
                rid += 1;
            }
            if gt != CellLineGenotype::Het {
                emitted_snps.insert(si);
            }
        }
    }

    let out_pass = dir.path().join("exp_pass/k562");
    let st_pass = Command::new(bin)
        .args([
            "-1",
            k562_fq.to_str().unwrap(),
            "-o",
            out_pass.to_str().unwrap(),
            "--expect-line",
            "K-562",
            "--fail-on-hold",
            "--json",
            "-t",
            "2",
        ])
        .status()
        .unwrap();
    assert!(
        st_pass.success(),
        "expected exit 0 on matching --expect-line K-562"
    );

    let out_hold = dir.path().join("exp_hold/k562");
    let st_hold = Command::new(bin)
        .args([
            "-1",
            k562_fq.to_str().unwrap(),
            "-o",
            out_hold.to_str().unwrap(),
            "--expect-line",
            "A549",
            "--fail-on-hold",
            "--json",
            "-t",
            "2",
        ])
        .status()
        .unwrap();
    assert_eq!(
        st_hold.code(),
        Some(2),
        "expected exit code 2 on mismatched --expect-line with --fail-on-hold"
    );
    let hold_json = std::fs::read_to_string(format!("{}.qc.json", out_hold.display())).unwrap();
    assert!(hold_json.contains("\"verdict\": \"HOLD\""));

    let fp_k562 = PathBuf::from(format!("{}.fp_sites.tsv.gz", out_pass.display()));
    assert!(fp_k562.exists());

    // 3. Test `--batch <manifest.tsv>` with shared scanner + `--json`
    let batch_manifest = dir.path().join("batch.tsv");
    let b_out1 = dir.path().join("batch/s1");
    let b_out2 = dir.path().join("batch/s2");
    std::fs::write(
        &batch_manifest,
        format!(
            "Sample\tR1\tR2\tOutPrefix\nS1\t{}\t\t{}\nS2\t{}\t\t{}\n",
            fq_gz.display(),
            b_out1.display(),
            fq_gz.display(),
            b_out2.display()
        ),
    )
    .unwrap();
    let batch_out = dir.path().join("batch/summary");
    let st_batch = Command::new(bin)
        .args([
            "--batch",
            batch_manifest.to_str().unwrap(),
            "-o",
            batch_out.to_str().unwrap(),
            "-t",
            "2",
            "--json",
        ])
        .status()
        .unwrap();
    assert!(st_batch.success());
    assert!(PathBuf::from(format!("{}.qc.json", b_out1.display())).exists());
    assert!(PathBuf::from(format!("{}.qc.json", b_out2.display())).exists());

    // 4. Test `--cohort` with `--expected-donors` + `--ref-bank`
    let ref_dir = dir.path().join("ref_bank");
    let query_dir = dir.path().join("query");
    std::fs::create_dir_all(&ref_dir).unwrap();
    std::fs::create_dir_all(&query_dir).unwrap();
    std::fs::copy(&fp_k562, ref_dir.join("REF_K562.fp_sites.tsv.gz")).unwrap();
    std::fs::copy(&fp_k562, query_dir.join("Q1_K562.fp_sites.tsv.gz")).unwrap();
    let exp_donors = dir.path().join("expected_donors.tsv");
    std::fs::write(&exp_donors, "Sample\tDonor\nQ1_K562\tDONOR_K562\nREF_K562\tDONOR_K562\n").unwrap();

    let rb_out = dir.path().join("rb_cohort/out");
    let st_rb = Command::new(bin)
        .args([
            "--cohort",
            query_dir.to_str().unwrap(),
            "--ref-bank",
            ref_dir.to_str().unwrap(),
            "--expected-donors",
            exp_donors.to_str().unwrap(),
            "-o",
            rb_out.to_str().unwrap(),
            "-t",
            "2",
        ])
        .status()
        .unwrap();
    assert!(st_rb.success());
    let rb_kin = std::fs::read_to_string(format!("{}.cohort_kinship.tsv", rb_out.display())).unwrap();
    assert!(rb_kin.contains("Same_Donor_or_CellLine"));
    let rb_swaps = std::fs::read_to_string(format!("{}.cohort_swaps.tsv", rb_out.display())).unwrap();
    // Same expected donor -> 0 swaps flagged!
    assert_eq!(rb_swaps.lines().count(), 1);
}

#[test]
fn test_audit_cli_cohort_json_fail_on_hold_and_expect_sex_validation() {
    let dir = tempfile::tempdir().unwrap();
    let bin = env!("CARGO_BIN_EXE_genomics-qc");

    // 1. Unrecognized --expect-sex must be rejected cleanly with non-zero exit code
    let fq = dir.path().join("s.fq");
    std::fs::write(&fq, "@R1\nACGTACGTACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIII\n")
        .unwrap();
    let bad_sex = Command::new(bin)
        .args([
            "-1",
            fq.to_str().unwrap(),
            "-o",
            dir.path().join("bad_sex").to_str().unwrap(),
            "--expect-sex",
            "Martian",
        ])
        .output()
        .unwrap();
    assert!(!bad_sex.status.success());
    assert!(String::from_utf8_lossy(&bad_sex.stderr).contains("invalid --expect-sex"));

    // 2. --cohort with --json and --fail-on-hold emits <out>.cohort.json and exits 2 on swaps / 0 on clean
    let panel = builtin_depmap_panel();
    let norm = |s: &str| {
        s.chars()
            .filter(|c| c.is_ascii_alphanumeric())
            .map(|c| c.to_ascii_uppercase())
            .collect::<String>()
    };
    let k562 = panel
        .cell_lines()
        .iter()
        .position(|c| norm(&c.name) == "K562")
        .unwrap();
    let a549 = panel
        .cell_lines()
        .iter()
        .position(|c| norm(&c.name) == "A549")
        .unwrap();

    let cdir = dir.path().join("cohort_in");
    std::fs::create_dir_all(&cdir).unwrap();
    for (stem, cl) in [("K1", k562), ("A1", a549)] {
        let counts: Vec<SiteCounts> = (0..panel.num_snps())
            .map(|si| {
                if si >= 80 {
                    return SiteCounts::default();
                }
                match panel.cell_line_genotype(cl, si) {
                    CellLineGenotype::HomRef => SiteCounts::from_ref_alt(30, 0),
                    CellLineGenotype::Het => SiteCounts::from_ref_alt(15, 15),
                    CellLineGenotype::HomAlt => SiteCounts::from_ref_alt(0, 30),
                    CellLineGenotype::Missing => SiteCounts::default(),
                }
            })
            .collect();
        write_fp_sites_tsv_gz(&cdir.join(format!("{stem}.fp_sites.tsv.gz")), panel, &counts, 1)
            .unwrap();
    }

    // Expect both K1 and A1 to be the SAME donor -> 1 swap flagged -> exit 2 + verdict=HOLD in .cohort.json!
    let swap_donors = dir.path().join("swap_donors.tsv");
    std::fs::write(&swap_donors, "Sample\tDonor\nK1\tSAME_DONOR\nA1\tSAME_DONOR\n").unwrap();
    let swap_out = dir.path().join("swap_out/c");
    let st_swap = Command::new(bin)
        .args([
            "--cohort",
            cdir.to_str().unwrap(),
            "--expected-donors",
            swap_donors.to_str().unwrap(),
            "--json",
            "--fail-on-hold",
            "-o",
            swap_out.to_str().unwrap(),
            "-t",
            "2",
        ])
        .output()
        .unwrap();
    assert_eq!(st_swap.status.code(), Some(2));
    let j_swap = std::fs::read_to_string(format!("{}.cohort.json", swap_out.display())).unwrap();
    assert!(j_swap.contains("\"verdict\": \"HOLD\""));
    assert!(j_swap.contains("\"num_flagged_swaps\": 1"));

    // Distinct expected donors -> 0 swaps flagged -> exit 0 + verdict=PASS!
    let ok_donors = dir.path().join("ok_donors.tsv");
    std::fs::write(&ok_donors, "Sample\tDonor\nK1\tD_K\nA1\tD_A\n").unwrap();
    let ok_out = dir.path().join("ok_out/c");
    let st_ok = Command::new(bin)
        .args([
            "--cohort",
            cdir.to_str().unwrap(),
            "--expected-donors",
            ok_donors.to_str().unwrap(),
            "--json",
            "--fail-on-hold",
            "-o",
            ok_out.to_str().unwrap(),
            "-t",
            "2",
        ])
        .output()
        .unwrap();
    assert_eq!(st_ok.status.code(), Some(0));
    let j_ok = std::fs::read_to_string(format!("{}.cohort.json", ok_out.display())).unwrap();
    assert!(j_ok.contains("\"verdict\": \"PASS\""));
    assert!(j_ok.contains("\"num_flagged_swaps\": 0"));

    // 3. --cohort combined with --expect-sex must be rejected by clap
    let bad_combo = Command::new(bin)
        .args([
            "--cohort",
            cdir.to_str().unwrap(),
            "--expect-sex",
            "Female",
            "-o",
            dir.path().join("bad_combo").to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(!bad_combo.status.success());
}

#[test]
fn test_round3_fp_sites_flag_conflicts_and_commented_headers() {
    let dir = tempfile::tempdir().unwrap();
    let bin = env!("CARGO_BIN_EXE_genomics-qc");

    // 1. GR2-P2-2: --fp-sites must reject --json, --fail-on-hold, --expect-line, --expect-sex
    let fp = dir.path().join("s1.fp_sites.tsv");
    std::fs::write(&fp, "Chrom\tPos\tGT\tVAF\tDP\nchr1\t10000\t0\t0.0\t40\n").unwrap();
    for extra in [
        &["--json"][..],
        &["--fail-on-hold"][..],
        &["--expect-line", "K562"][..],
        &["--expect-sex", "Female"][..],
    ] {
        let mut cmd = Command::new(bin);
        cmd.args([
            "--fp-sites",
            fp.to_str().unwrap(),
            "-o",
            dir.path().join("rescore_bad").to_str().unwrap(),
        ]);
        cmd.args(extra);
        let out = cmd.output().unwrap();
        assert!(
            !out.status.success(),
            "--fp-sites + {extra:?} must be rejected, got exit {:?}",
            out.status.code()
        );
    }

    // 2. GR2-P2-3: --batch manifest with leading # comment and blank line before header must succeed
    let fq = dir.path().join("s1.fq");
    std::fs::write(&fq, "@R1\nACGTACGTACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIII\n")
        .unwrap();
    let batch_tsv = dir.path().join("batch_comment.tsv");
    std::fs::write(
        &batch_tsv,
        format!("# leading comment\n\nsample\tr1\nS1\t{}\n", fq.display()),
    )
    .unwrap();
    let bout = dir.path().join("bout");
    let st_b = Command::new(bin)
        .args([
            "--batch",
            batch_tsv.to_str().unwrap(),
            "-o",
            bout.to_str().unwrap(),
            "-t",
            "2",
        ])
        .output()
        .unwrap();
    assert!(
        st_b.status.success(),
        "--batch with leading comment failed: {}",
        String::from_utf8_lossy(&st_b.stderr)
    );

    // 3. GR2-P2-3: parse_expected_donors_tsv with leading # comment and blank line skips header
    let donors_tsv = dir.path().join("donors_comment.tsv");
    std::fs::write(
        &donors_tsv,
        "# generated by pipeline\n\nSample\tDonor\nS1\tD1\nS2\tD2\n",
    )
    .unwrap();
    let parsed = genomics_qc::cohort::parse_expected_donors_tsv(&donors_tsv).unwrap();
    assert_eq!(parsed.len(), 2);
    assert!(!parsed.contains_key("Sample"));
    assert_eq!(parsed.get("S1").map(String::as_str), Some("D1"));
    assert_eq!(parsed.get("S2").map(String::as_str), Some("D2"));

    // 4. GR4-P2-1: UTF-8 BOM on sibling discover_cohort_samples & --fp-sites manifests
    let cohort_bom_manifest = dir.path().join("cohort_bom.tsv");
    std::fs::write(
        &cohort_bom_manifest,
        format!("\u{feff}# comment\nSample\tPrefix\nS1\t{}\n", fp.display()),
    )
    .unwrap();
    let disc = genomics_qc::cohort::discover_cohort_samples(&[cohort_bom_manifest]).unwrap();
    assert_eq!(disc.len(), 1);
    assert_eq!(disc[0].sample_name, "S1");

    let fp_bom_manifest = dir.path().join("fp_bom.tsv");
    std::fs::write(
        &fp_bom_manifest,
        format!("\u{feff}Sample\tPath\nS1\t{}\n", fp.display()),
    )
    .unwrap();
    let st_fp_bom = Command::new(bin)
        .args([
            "--fp-sites",
            fp_bom_manifest.to_str().unwrap(),
            "-o",
            dir.path().join("fp_bom_out").to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        st_fp_bom.status.success(),
        "--fp-sites BOM manifest failed: {}",
        String::from_utf8_lossy(&st_fp_bom.stderr)
    );
}
