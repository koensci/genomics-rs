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
}
