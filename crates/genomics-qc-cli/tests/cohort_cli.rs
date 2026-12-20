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
