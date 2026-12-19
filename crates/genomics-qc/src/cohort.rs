//! Unified cross-assay cohort QC & pairwise donor-identity / sample-swap engine shared across
//! **Loris** (RNA-seq), **Spurfowl** (WES / DNA panel), and **Drongo** (ATAC / CUT&RUN / CUT&Tag /
//! ChIP / Hi-C).
//!
//! Ingests any combination of directories, sample output prefixes, explicit `.qc.tsv` /
//! `.fp_sites.tsv.gz` files, and newline/tab manifest files; transparently parses both the
//! unified 2-line horizontal `.qc.tsv` schema and legacy vertical `Metric\tValue` files;
//! computes cross-assay pairwise kinship with IBS rate and KING-robust `Kinship_Phi`; and
//! writes deterministic `<out_prefix>.cohort_qc.tsv`, `<out_prefix>.cohort_kinship.tsv`, and
//! `<out_prefix>.cohort_swaps.tsv`.

use crate::error::{QcError, Result};
use crate::fingerprint::{
    compute_cohort_pairwise_kinship_with_min_sites, evaluate_low_depth_kinship,
    read_fp_sites_tsv_gz, PairwiseKinshipRow, SampleGenotypeVector,
};
use genomics_core::types::CellLineGenotype;
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

/// The 10 canonical leading columns emitted in `<out_prefix>.cohort_qc.tsv` across all assays.
pub const CANONICAL_QC_COLUMNS: [&str; 10] = [
    "Sample",
    "Total_Fragments",
    "Mapped_Pct",
    "Duplicate_Pct",
    "Inferred_Sex",
    "Contam_Alpha",
    "Contam_Status",
    "FP_Status",
    "FP_TopMatch",
    "Mycoplasma_Status",
];

/// One discovered sample input (across RNA-seq, WES, or Chromatin/Hi-C).
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct CohortSampleInput {
    pub sample_name: String,
    pub prefix: PathBuf,
    pub qc_tsv: Option<PathBuf>,
    pub fp_sites_tsv_gz: Option<PathBuf>,
}

/// Configuration for [`run_cohort_qc`].
#[derive(Clone, Debug)]
pub struct CohortQcConfig {
    /// Minimum read depth to retain a site from `.fp_sites.tsv.gz` (default `10`).
    pub min_dp: u32,
    /// Minimum shared sites required to classify a sample pair (default `15`).
    pub min_shared_sites: usize,
    /// Minimum IBS rate required for `Same_Donor_or_CellLine` classification (default `0.85`).
    pub same_donor_ibs_thresh: f64,
    /// Optional expected donor ID mapping (`sample_name -> donor_id`).
    ///
    /// - When `None` (default), `<out_prefix>.cohort_swaps.tsv` flags every pair classified as
    ///   `Same_Donor_or_CellLine` or `Related_or_Contaminated` (unsupervised cross-assay identity
    ///   & swap/contamination discovery).
    /// - When `Some(map)`, flags pairs where genetic identity disagrees with expected donor IDs
    ///   (unexpected same-donor/related pair across different donors, or `Distinct` pair sharing
    ///   the same expected donor ID).
    pub expected_donor_map: Option<BTreeMap<String, String>>,
    /// Enable Beta-Binomial genotype-likelihood LLR fallback when high-depth overlap
    /// (`dp >= min_dp`, `shared >= min_shared_sites`) is insufficient (default `true`).
    pub enable_low_depth_kinship: bool,
    /// Minimum read depth on both samples for low-depth kinship inclusion (default `2`; sites
    /// with `(dp_a >= 1 && dp_b >= 5)` or `(dp_a >= 5 && dp_b >= 1)` are also included).
    pub low_dp_min: u32,
}

impl Default for CohortQcConfig {
    fn default() -> Self {
        Self {
            min_dp: 10,
            min_shared_sites: 15,
            same_donor_ibs_thresh: 0.85,
            expected_donor_map: None,
            enable_low_depth_kinship: true,
            low_dp_min: 2,
        }
    }
}

/// Summary statistics returned by [`run_cohort_qc`].
#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub struct CohortQcStats {
    pub num_samples: usize,
    pub num_fp_samples: usize,
    pub num_pairs_tested: usize,
    pub num_same_donor_pairs: usize,
    pub num_flagged_swaps: usize,
}

/// Enriched cross-assay pairwise kinship row emitted in `<out_prefix>.cohort_kinship.tsv`.
#[derive(Clone, Debug)]
pub struct CohortKinshipRow {
    pub sample_a: String,
    pub sample_b: String,
    pub shared_sites: usize,
    pub discordant_hom: usize,
    pub concordant_sites: usize,
    pub ibs_rate: f64,
    pub kinship_phi: f64,
    pub relationship: &'static str,
}

/// Parse a `.qc.tsv` (or `.chromatin_qc.tsv` / `.hic_qc.tsv` / `#Key\tValue` header block)
/// into a deterministic `BTreeMap<String, String>`.
///
/// Transparently handles **both**:
/// - Unified 2-line horizontal `.qc.tsv` (header row + 1 data row, emitted by Loris, Spurfowl,
///   and Drongo), and
/// - Legacy vertical 2-column `Metric\tValue` (or `#Key\tValue`) TSV files.
pub fn parse_qc_tsv(path: &Path) -> Result<BTreeMap<String, String>> {
    let f = File::open(path).map_err(|e| QcError::io_path(path, e))?;
    let mut map = BTreeMap::new();
    let mut non_comment_lines: Vec<String> = Vec::new();
    let mut comment_kv_lines: Vec<String> = Vec::new();

    for (li, line_res) in BufReader::new(f).lines().enumerate() {
        let raw = line_res.map_err(|e| QcError::io_path(path, e))?;
        let trimmed_end = raw.trim_end_matches(['\r', '\n']);
        let s = if li == 0 {
            trimmed_end.strip_prefix('\u{feff}').unwrap_or(trimmed_end)
        } else {
            trimmed_end
        };
        let t = s.trim();
        if t.is_empty() {
            continue;
        }
        if let Some(rest) = t.strip_prefix('#') {
            if rest.contains('\t') {
                comment_kv_lines.push(rest.to_owned());
            }
            continue;
        }
        non_comment_lines.push(s.to_owned());
    }

    // Seed with `#Key\tValue` header metadata (e.g. `.fingerprint.tsv`) before tabular rows.
    for line in &comment_kv_lines {
        if let Some((k, v)) = line.split_once('\t') {
            let kt = k.trim();
            if !kt.is_empty() {
                map.insert(kt.to_owned(), v.trim().to_owned());
            }
        }
    }

    if non_comment_lines.is_empty() {
        return Ok(map);
    }

    let first_cols: Vec<&str> = non_comment_lines[0].split('\t').collect();
    let is_kv_header = first_cols.len() == 2
        && matches!(
            first_cols[0].trim().to_ascii_lowercase().as_str(),
            "metric" | "key" | "field" | "stat" | "name"
        );
    let all_two_col_vertical = non_comment_lines.len() >= 3
        && non_comment_lines
            .iter()
            .all(|l| l.split('\t').count() == 2);

    if is_kv_header || all_two_col_vertical {
        let start = usize::from(is_kv_header);
        for line in &non_comment_lines[start..] {
            if let Some((k, v)) = line.split_once('\t') {
                let kt = k.trim();
                if !kt.is_empty() {
                    map.insert(kt.to_owned(), v.trim().to_owned());
                }
            }
        }
    } else if non_comment_lines.len() >= 2 {
        let vals: Vec<&str> = non_comment_lines[1].split('\t').collect();
        for (k, v) in first_cols.iter().zip(vals.iter()) {
            let kt = k.trim();
            if !kt.is_empty() {
                map.insert(kt.to_owned(), v.trim().to_owned());
            }
        }
    } else if first_cols.len() == 2 {
        let kt = first_cols[0].trim();
        if !kt.is_empty() {
            map.insert(kt.to_owned(), first_cols[1].trim().to_owned());
        }
    }

    Ok(map)
}

/// Resolve one of [`CANONICAL_QC_COLUMNS`] from a parsed `.qc.tsv` map with clean legacy key
/// fallbacks across Loris, Spurfowl, and Drongo.
pub fn resolve_canonical_qc_value<'a>(
    kv: &'a BTreeMap<String, String>,
    col: &str,
    fallback_sample: &'a str,
) -> &'a str {
    let (keys, default): (&[&str], &str) = match col {
        "Sample" => (&["Sample", "Sample_Name", "Sample_ID"], fallback_sample),
        "Total_Fragments" => (
            &["Total_Fragments", "Total_Reads", "Total_Pairs", "Raw_Reads"],
            "NA",
        ),
        "Mapped_Pct" => (&["Mapped_Pct", "Aligned_Pct"], "NA"),
        "Duplicate_Pct" => (&["Duplicate_Pct", "Dup_Pct"], "NA"),
        "Inferred_Sex" => (&["Inferred_Sex", "Sex", "Genetic_Sex"], "NA"),
        "Contam_Alpha" => (&["Contam_Alpha", "RefFree_Contam_Alpha"], "NA"),
        "Contam_Status" => (&["Contam_Status"], "NA"),
        "FP_Status" => (
            &["FP_Status", "Fingerprint_Status", "Cell_Line_Status", "Status"],
            "NA",
        ),
        "FP_TopMatch" => (
            &["FP_TopMatch", "FP_Top_Match", "Top_Cell_Line", "Top_Match"],
            ".",
        ),
        "Mycoplasma_Status" => (&["Mycoplasma_Status", "Mycoplasma"], "NA"),
        other => {
            return kv
                .get(other)
                .map(String::as_str)
                .filter(|v| !v.is_empty())
                .unwrap_or("NA");
        }
    };
    for &k in keys {
        if let Some(v) = kv.get(k) {
            if !v.is_empty() {
                return v.as_str();
            }
        }
    }
    default
}

/// Discover cohort samples from any mix of directories, sample output prefixes, explicit
/// `.qc.tsv` / `.fp_sites.tsv.gz` files, and newline/tab manifest files.
///
/// Deduplicates by canonicalized prefix path and returns samples in deterministic sorted order.
pub fn discover_cohort_samples(inputs: &[PathBuf]) -> Result<Vec<CohortSampleInput>> {
    let mut raw_prefixes: Vec<(PathBuf, Option<String>)> = Vec::new();
    let mut seen_canon: FxHashSet<PathBuf> = FxHashSet::default();

    for inp in inputs {
        collect_input_prefixes(inp, None, &mut raw_prefixes, &mut seen_canon)?;
    }

    raw_prefixes.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)));

    let mut out = Vec::with_capacity(raw_prefixes.len());
    let mut seen_names: FxHashMap<String, usize> = FxHashMap::default();

    for (prefix, explicit_name) in raw_prefixes {
        let stem = prefix
            .file_name()
            .and_then(|s| s.to_str())
            .unwrap_or("SAMPLE")
            .to_owned();

        let qc_tsv = find_qc_tsv(&prefix);
        let fp_sites_tsv_gz = find_fp_sites(&prefix);

        let base_name = if let Some(nm) = explicit_name.filter(|s| !s.is_empty()) {
            nm
        } else if let Some(ref qp) = qc_tsv {
            parse_qc_tsv(qp)
                .ok()
                .map(|kv| resolve_canonical_qc_value(&kv, "Sample", &stem).to_owned())
                .unwrap_or_else(|| stem.clone())
        } else {
            stem
        };

        let cnt = seen_names.entry(base_name.clone()).or_insert(0);
        *cnt += 1;
        let sample_name = if *cnt == 1 {
            base_name
        } else {
            format!("{base_name}_{cnt}")
        };

        out.push(CohortSampleInput {
            sample_name,
            prefix,
            qc_tsv,
            fp_sites_tsv_gz,
        });
    }

    Ok(out)
}

/// Run unified cross-assay cohort QC & pairwise sample-swap kinship across any mix of RNA-seq
/// (Loris), WES/DNA (Spurfowl), and Chromatin/Hi-C (Drongo) sample outputs.
///
/// Emits three deterministic TSV reports:
/// - `<out_prefix>.cohort_qc.tsv` (10 [`CANONICAL_QC_COLUMNS`] + `Assay` + `FP_Sites_Loaded`)
/// - `<out_prefix>.cohort_kinship.tsv` (`Sample_A`, `Sample_B`, `Shared_Sites`, `Discordant_Hom`,
///   `Concordant_Sites`, `IBS_Rate`, `Kinship_Phi`, `Relationship`)
/// - `<out_prefix>.cohort_swaps.tsv` (flagged identity matches / swap alerts with `Flag_Reason`)
pub fn run_cohort_qc(
    inputs: &[PathBuf],
    out_prefix: &Path,
    cfg: &CohortQcConfig,
) -> Result<CohortQcStats> {
    if let Some(parent) = out_prefix.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent).map_err(|e| QcError::io_path(parent, e))?;
        }
    }

    let discovered = discover_cohort_samples(inputs)?;
    if discovered.is_empty() {
        return Err(QcError::InvalidParam(
            "cohort-qc found no *.qc.tsv or *.fp_sites.tsv.gz sample inputs".to_owned(),
        ));
    }

    let mut chrom_intern: FxHashMap<String, u32> = FxHashMap::default();
    let mut gt_vecs: Vec<SampleGenotypeVector> = Vec::with_capacity(discovered.len());
    let mut all_dp_vecs: Vec<SampleGenotypeVector> = Vec::with_capacity(discovered.len());
    let mut qc_rows: Vec<(String, String, BTreeMap<String, String>, usize)> =
        Vec::with_capacity(discovered.len());

    for sample in &discovered {
        let mut kv = match &sample.qc_tsv {
            Some(qp) => parse_qc_tsv(qp)?,
            None => BTreeMap::new(),
        };
        // Enrich missing fingerprint/sex fields from sibling `.fingerprint.tsv` if present.
        let fp_meta_path = append_path_suffix(&sample.prefix, ".fingerprint.tsv");
        if fp_meta_path.exists() {
            if let Ok(fp_kv) = parse_qc_tsv(&fp_meta_path) {
                for (k, v) in fp_kv {
                    kv.entry(k).or_insert(v);
                }
            }
        }
        let assay = infer_assay_hint(&sample.prefix, &kv);

        let fp_loaded = if let Some(ref fp_path) = sample.fp_sites_tsv_gz {
            let load_min_dp = if cfg.enable_low_depth_kinship {
                1
            } else {
                cfg.min_dp
            };
            let gv_all = read_fp_sites_tsv_gz(
                fp_path,
                &sample.sample_name,
                &assay,
                &mut chrom_intern,
                load_min_dp,
            )?;
            let gv_hi = if load_min_dp < cfg.min_dp {
                SampleGenotypeVector {
                    sample_name: gv_all.sample_name.clone(),
                    assay_hint: gv_all.assay_hint.clone(),
                    calls: gv_all
                        .calls
                        .iter()
                        .filter(|&(_, &(_, _, dp))| dp >= cfg.min_dp)
                        .map(|(&k, &v)| (k, v))
                        .collect(),
                }
            } else {
                gv_all.clone()
            };
            let n = gv_hi.calls.len();
            gt_vecs.push(gv_hi);
            all_dp_vecs.push(gv_all);
            n
        } else {
            0
        };

        qc_rows.push((sample.sample_name.clone(), assay, kv, fp_loaded));
    }

    // 1. Emit `<out_prefix>.cohort_qc.tsv`
    let qc_out = append_path_suffix(out_prefix, ".cohort_qc.tsv");
    {
        let f = File::create(&qc_out).map_err(|e| QcError::io_path(&qc_out, e))?;
        let mut w = BufWriter::new(f);
        for (i, col) in CANONICAL_QC_COLUMNS.iter().enumerate() {
            if i > 0 {
                w.write_all(b"\t")?;
            }
            w.write_all(col.as_bytes())?;
        }
        writeln!(w, "\tAssay\tFP_Sites_Loaded")?;

        for (sname, assay, kv, fp_loaded) in &qc_rows {
            for (i, &col) in CANONICAL_QC_COLUMNS.iter().enumerate() {
                if i > 0 {
                    w.write_all(b"\t")?;
                }
                let val = if col == "Sample" {
                    sname.as_str()
                } else {
                    resolve_canonical_qc_value(kv, col, sname)
                };
                w.write_all(val.as_bytes())?;
            }
            writeln!(w, "\t{assay}\t{fp_loaded}")?;
        }
        w.flush()?;
    }

    // 2. Compute pairwise kinship via `fingerprint::compute_cohort_pairwise_kinship_with_min_sites`,
    //    enrich with IBS_Rate and KING-robust Kinship_Phi, and apply low-depth Beta-Binomial LLR
    //    fallback when high-depth overlap is insufficient.
    let base_rows = compute_cohort_pairwise_kinship_with_min_sites(&gt_vecs, cfg.min_shared_sites);
    let enriched_rows = enrich_kinship_rows(&gt_vecs, &all_dp_vecs, &base_rows, cfg);

    // 3. Emit `<out_prefix>.cohort_kinship.tsv`
    let kin_out = append_path_suffix(out_prefix, ".cohort_kinship.tsv");
    write_cohort_kinship_tsv(&kin_out, &enriched_rows)?;

    // 4. Emit `<out_prefix>.cohort_swaps.tsv`
    let swaps_out = append_path_suffix(out_prefix, ".cohort_swaps.tsv");
    let flagged = select_flagged_swaps(&enriched_rows, cfg.expected_donor_map.as_ref());
    write_cohort_swaps_tsv(&swaps_out, &flagged)?;

    let num_same_donor_pairs = enriched_rows
        .iter()
        .filter(|r| r.relationship == "Same_Donor_or_CellLine")
        .count();

    Ok(CohortQcStats {
        num_samples: qc_rows.len(),
        num_fp_samples: gt_vecs.len(),
        num_pairs_tested: enriched_rows.len(),
        num_same_donor_pairs,
        num_flagged_swaps: flagged.len(),
    })
}

fn enrich_kinship_rows(
    samples: &[SampleGenotypeVector],
    all_dp_samples: &[SampleGenotypeVector],
    base_rows: &[PairwiseKinshipRow],
    cfg: &CohortQcConfig,
) -> Vec<CohortKinshipRow> {
    let n = samples.len();
    let mut row_offsets = Vec::with_capacity(n);
    let mut off = 0usize;
    for i in 0..n {
        row_offsets.push(off);
        off += n.saturating_sub(i + 1);
    }

    // Per-sample mean site depth across all loaded sites (used to detect ultra-shallow
    // chromatin/Hi-C libraries where hard genotype calls suffer heterozygous allelic dropout).
    let sample_mean_dp: Vec<f64> = all_dp_samples
        .iter()
        .map(|s| {
            if s.calls.is_empty() {
                0.0
            } else {
                let sum: u64 = s.calls.values().map(|&(_, _, dp)| dp as u64).sum();
                (sum as f64) / (s.calls.len() as f64)
            }
        })
        .collect();

    (0..n)
        .into_par_iter()
        .map(|i| {
            let a = &samples[i];
            let base_start = row_offsets[i];
            let mut local = Vec::with_capacity(n.saturating_sub(i + 1));
            for (j_rel, b) in samples[i + 1..].iter().enumerate() {
                let j = i + 1 + j_rel;
                let base = &base_rows[base_start + j_rel];

                let (small, large) = if a.calls.len() <= b.calls.len() {
                    (&a.calls, &b.calls)
                } else {
                    (&b.calls, &a.calls)
                };

                // Compute median shared-site min-depth for the base hard-call overlap so shallow
                // pairs (e.g. chromatin-chromatin at FP_Mean_DP 1.4-2.6x or `--kinship-min-dp 2`)
                // are routed through the depth-aware Beta-Binomial LLR scorer rather than
                // hard-call KING-robust `Kinship_Phi`.
                let mut shared_min_dps: Vec<u32> = Vec::new();
                if base.relationship != "Insufficient_Overlap" {
                    shared_min_dps.reserve(base.shared_sites);
                    for (&k, &(ga, _, dp_a)) in small {
                        let Some(&(gb, _, dp_b)) = large.get(&k) else {
                            continue;
                        };
                        if ga != CellLineGenotype::Missing && gb != CellLineGenotype::Missing {
                            shared_min_dps.push(dp_a.min(dp_b));
                        }
                    }
                }
                let median_shared_dp = if shared_min_dps.is_empty() {
                    0u32
                } else {
                    let mid = shared_min_dps.len() / 2;
                    let (_, med, _) = shared_min_dps.select_nth_unstable(mid);
                    *med
                };

                let is_shallow_pair = (sample_mean_dp[i] > 0.0 && sample_mean_dp[i] < 3.5)
                    || (sample_mean_dp[j] > 0.0 && sample_mean_dp[j] < 3.5)
                    || (base.relationship != "Insufficient_Overlap" && median_shared_dp < 5);

                if cfg.enable_low_depth_kinship
                    && (base.relationship == "Insufficient_Overlap" || is_shallow_pair)
                {
                    let ld = evaluate_low_depth_kinship(
                        &all_dp_samples[i],
                        &all_dp_samples[j],
                        cfg.low_dp_min,
                    );
                    if ld.relationship != "Insufficient_Overlap" || is_shallow_pair {
                        let disc_hom = if ld.hom_both_dp5 > 0 {
                            ld.disc_hom_dp5
                        } else {
                            ld.disc_allele_dp2
                        };
                        local.push(CohortKinshipRow {
                            sample_a: base.sample_a.clone(),
                            sample_b: base.sample_b.clone(),
                            shared_sites: ld.shared_sites,
                            discordant_hom: disc_hom,
                            concordant_sites: ld.concordant_sites,
                            ibs_rate: ld.ibs_rate,
                            kinship_phi: ld.kinship_phi,
                            relationship: ld.relationship,
                        });
                        continue;
                    }
                }

                let mut n_shared = 0usize;
                let mut n_ibs2 = 0usize;
                let mut n_ibs0 = 0usize;
                let mut n_het_both = 0usize;
                let mut n_het_a = 0usize;
                let mut n_het_b = 0usize;

                for (&k, &(ga, _, _)) in small {
                    let Some(&(gb, _, _)) = large.get(&k) else {
                        continue;
                    };
                    if ga == CellLineGenotype::Missing || gb == CellLineGenotype::Missing {
                        continue;
                    }
                    n_shared += 1;
                    if ga == gb {
                        n_ibs2 += 1;
                    } else if matches!(ga, CellLineGenotype::HomRef | CellLineGenotype::HomAlt)
                        && matches!(gb, CellLineGenotype::HomRef | CellLineGenotype::HomAlt)
                    {
                        n_ibs0 += 1;
                    }
                    let ha = ga == CellLineGenotype::Het;
                    let hb = gb == CellLineGenotype::Het;
                    if ha {
                        n_het_a += 1;
                    }
                    if hb {
                        n_het_b += 1;
                    }
                    if ha && hb {
                        n_het_both += 1;
                    }
                }

                let n_ibs1 = n_shared.saturating_sub(n_ibs2 + n_ibs0);
                let ibs_rate = if n_shared > 0 {
                    ((2 * n_ibs2 + n_ibs1) as f64) / ((2 * n_shared) as f64)
                } else {
                    0.0
                };
                // KING-robust kinship estimator phi = (N_11 - 2 * N_02) / (N_1. + N_.1),
                // with hom-only fallback when neither sample has shared heterozygous calls.
                let het_denom = n_het_a + n_het_b;
                let kinship_phi = if het_denom > 0 {
                    ((n_het_both as f64) - 2.0 * (n_ibs0 as f64)) / (het_denom as f64)
                } else if n_shared > 0 {
                    0.5 - (n_ibs0 as f64) / (n_shared as f64)
                } else {
                    0.0
                };

                let relationship = if base.relationship == "Same_Donor_or_CellLine"
                    && ibs_rate < cfg.same_donor_ibs_thresh
                {
                    "Related_or_Contaminated"
                } else {
                    base.relationship
                };

                local.push(CohortKinshipRow {
                    sample_a: base.sample_a.clone(),
                    sample_b: base.sample_b.clone(),
                    shared_sites: base.shared_sites,
                    discordant_hom: base.opp_hom_count,
                    concordant_sites: base.concordant_sites,
                    ibs_rate,
                    kinship_phi,
                    relationship,
                });
            }
            local
        })
        .collect::<Vec<Vec<CohortKinshipRow>>>()
        .into_iter()
        .flatten()
        .collect()
}

fn select_flagged_swaps<'a>(
    rows: &'a [CohortKinshipRow],
    expected_donor_map: Option<&BTreeMap<String, String>>,
) -> Vec<(&'a CohortKinshipRow, &'static str)> {
    let mut flagged = Vec::new();
    for r in rows {
        if let Some(dmap) = expected_donor_map {
            let da = dmap.get(&r.sample_a);
            let db = dmap.get(&r.sample_b);
            match (da, db) {
                (Some(a), Some(b)) if a == b => {
                    if r.relationship == "Distinct" {
                        flagged.push((r, "Expected_Same_Donor_Mismatch"));
                    }
                }
                _ => {
                    if r.relationship == "Same_Donor_or_CellLine" {
                        flagged.push((r, "Unexpected_Same_Donor"));
                    } else if r.relationship == "Related_or_Contaminated" {
                        flagged.push((r, "Related_or_Contaminated"));
                    }
                }
            }
        } else if r.relationship == "Same_Donor_or_CellLine" {
            flagged.push((r, "Same_Donor_or_CellLine"));
        } else if r.relationship == "Related_or_Contaminated" {
            flagged.push((r, "Related_or_Contaminated"));
        }
    }
    flagged
}

fn write_cohort_kinship_tsv(path: &Path, rows: &[CohortKinshipRow]) -> Result<()> {
    let f = File::create(path).map_err(|e| QcError::io_path(path, e))?;
    let mut w = BufWriter::new(f);
    writeln!(
        w,
        "Sample_A\tSample_B\tShared_Sites\tDiscordant_Hom\tConcordant_Sites\tIBS_Rate\tKinship_Phi\tRelationship"
    )?;
    for r in rows {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{}",
            r.sample_a,
            r.sample_b,
            r.shared_sites,
            r.discordant_hom,
            r.concordant_sites,
            r.ibs_rate,
            r.kinship_phi,
            r.relationship
        )?;
    }
    w.flush()?;
    Ok(())
}

fn write_cohort_swaps_tsv(path: &Path, rows: &[(&CohortKinshipRow, &str)]) -> Result<()> {
    let f = File::create(path).map_err(|e| QcError::io_path(path, e))?;
    let mut w = BufWriter::new(f);
    writeln!(
        w,
        "Sample_A\tSample_B\tShared_Sites\tDiscordant_Hom\tConcordant_Sites\tIBS_Rate\tKinship_Phi\tRelationship\tFlag_Reason"
    )?;
    for &(r, reason) in rows {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{}\t{}",
            r.sample_a,
            r.sample_b,
            r.shared_sites,
            r.discordant_hom,
            r.concordant_sites,
            r.ibs_rate,
            r.kinship_phi,
            r.relationship,
            reason
        )?;
    }
    w.flush()?;
    Ok(())
}

fn append_path_suffix(prefix: &Path, suffix: &str) -> PathBuf {
    let mut s = prefix.as_os_str().to_os_string();
    s.push(suffix);
    PathBuf::from(s)
}

fn strip_known_sample_suffix(path: &Path) -> Option<PathBuf> {
    let fname = path.file_name()?.to_str()?;
    // Never ingest previously generated cohort merge outputs when scanning a directory.
    if fname.ends_with(".cohort_qc.tsv")
        || fname.ends_with(".cohort_kinship.tsv")
        || fname.ends_with(".cohort_swaps.tsv")
        || fname.ends_with(".cohort_summary.tsv")
    {
        return None;
    }
    let stem = fname
        .strip_suffix(".fp_sites.tsv.gz")
        .or_else(|| fname.strip_suffix(".fp_sites.tsv"))
        .or_else(|| fname.strip_suffix(".qc.tsv"))
        .or_else(|| fname.strip_suffix(".chromatin_qc.tsv"))
        .or_else(|| fname.strip_suffix(".hic_qc.tsv"))?;
    let parent = path.parent().unwrap_or_else(|| Path::new("."));
    Some(parent.join(stem))
}

fn find_qc_tsv(prefix: &Path) -> Option<PathBuf> {
    for suffix in [".qc.tsv", ".chromatin_qc.tsv", ".hic_qc.tsv"] {
        let p = append_path_suffix(prefix, suffix);
        if p.exists() {
            return Some(p);
        }
    }
    None
}

fn find_fp_sites(prefix: &Path) -> Option<PathBuf> {
    for suffix in [".fp_sites.tsv.gz", ".fp_sites.tsv"] {
        let p = append_path_suffix(prefix, suffix);
        if p.exists() {
            return Some(p);
        }
    }
    None
}

fn prefix_has_sample_files(prefix: &Path) -> bool {
    find_qc_tsv(prefix).is_some() || find_fp_sites(prefix).is_some()
}

fn canonical_prefix_key(prefix: &Path) -> PathBuf {
    let parent = prefix.parent().unwrap_or_else(|| Path::new("."));
    let norm_parent = if parent.as_os_str().is_empty() {
        std::fs::canonicalize(".").unwrap_or_else(|_| PathBuf::from("."))
    } else {
        std::fs::canonicalize(parent).unwrap_or_else(|_| parent.to_path_buf())
    };
    match prefix.file_name() {
        Some(f) => norm_parent.join(f),
        None => norm_parent,
    }
}

fn collect_input_prefixes(
    inp: &Path,
    explicit_name: Option<String>,
    out: &mut Vec<(PathBuf, Option<String>)>,
    seen_canon: &mut FxHashSet<PathBuf>,
) -> Result<()> {
    let mut push_prefix = |p: PathBuf, name: Option<String>| {
        let key = canonical_prefix_key(&p);
        if seen_canon.insert(key) {
            out.push((p, name));
        }
    };

    if inp.is_dir() {
        let mut entries: Vec<PathBuf> = std::fs::read_dir(inp)
            .map_err(|e| QcError::io_path(inp, e))?
            .filter_map(|e| e.ok().map(|x| x.path()))
            .collect();
        entries.sort();
        for p in entries {
            if let Some(pref) = strip_known_sample_suffix(&p) {
                push_prefix(pref, None);
            }
        }
        return Ok(());
    }

    if let Some(pref) = strip_known_sample_suffix(inp) {
        if inp.exists() || prefix_has_sample_files(&pref) {
            push_prefix(pref, explicit_name);
            return Ok(());
        }
    }

    if prefix_has_sample_files(inp) {
        push_prefix(inp.to_path_buf(), explicit_name);
        return Ok(());
    }

    if inp.is_file() {
        let f = File::open(inp).map_err(|e| QcError::io_path(inp, e))?;
        let base_dir = inp.parent().unwrap_or_else(|| Path::new("."));
        let mut first_non_empty = true;
        for line_res in BufReader::new(f).lines() {
            let line = line_res.map_err(|e| QcError::io_path(inp, e))?;
            let s = line.trim();
            if s.is_empty() || s.starts_with('#') {
                continue;
            }
            let cols: Vec<&str> = s.split('\t').collect();
            if first_non_empty {
                first_non_empty = false;
                let c0 = cols[0].trim().to_ascii_lowercase();
                if matches!(
                    c0.as_str(),
                    "sample" | "sample_name" | "sample_id" | "prefix" | "path" | "input"
                ) {
                    continue;
                }
            }
            let (name_opt, raw) = if cols.len() >= 2 {
                (Some(cols[0].trim().to_owned()), cols[1].trim())
            } else {
                (None, cols[0].trim())
            };
            if raw.is_empty() {
                continue;
            }
            let cand = PathBuf::from(raw);
            let resolved =
                if cand.is_absolute() || cand.exists() || prefix_has_sample_files(&cand) {
                    cand
                } else {
                    base_dir.join(&cand)
                };
            collect_input_prefixes(&resolved, name_opt, out, seen_canon)?;
        }
        return Ok(());
    }

    Err(QcError::InvalidParam(format!(
        "cohort-qc input '{}' does not exist and has no matching .qc.tsv or .fp_sites.tsv.gz",
        inp.display()
    )))
}

fn infer_assay_hint(prefix: &Path, qc_kv: &BTreeMap<String, String>) -> String {
    if let Some(a) = qc_kv
        .get("Assay")
        .filter(|v| !v.is_empty() && v.as_str() != "NA")
    {
        return a.clone();
    }
    if let Some(a) = qc_kv
        .get("Assay_Inferred")
        .filter(|v| !v.is_empty() && v.as_str() != "NA")
    {
        return match a.trim().to_ascii_uppercase().as_str() {
            "RNA" | "RNA-SEQ" | "RNASEQ" => "RNA".to_owned(),
            "DNA_WES" | "WES" => "DNA_WES".to_owned(),
            "DNA" | "WGS" => "DNA".to_owned(),
            _ => a.trim().to_owned(),
        };
    }
    let cqc_path = append_path_suffix(prefix, ".chromatin_qc.tsv");
    if cqc_path.exists() {
        if let Ok(ckv) = parse_qc_tsv(&cqc_path) {
            if let Some(a) = ckv
                .get("Assay")
                .filter(|v| !v.is_empty() && v.as_str() != "NA")
            {
                return a.clone();
            }
        }
        return "Chromatin".to_owned();
    }
    let hqc_path = append_path_suffix(prefix, ".hic_qc.tsv");
    if hqc_path.exists() {
        if let Ok(hkv) = parse_qc_tsv(&hqc_path) {
            if let Some(a) = hkv
                .get("Assay")
                .filter(|v| !v.is_empty() && v.as_str() != "NA")
            {
                return a.clone();
            }
        }
        return "Hi-C".to_owned();
    }
    if qc_kv.contains_key("TSS_Enrichment") || qc_kv.contains_key("FRiP") {
        return "Chromatin".to_owned();
    }
    if append_path_suffix(prefix, ".gene.tpm.tsv.gz").exists()
        || qc_kv.contains_key("Resolved_Strand")
        || qc_kv.contains_key("Strandedness")
        || qc_kv.contains_key("Library_Strand")
        || qc_kv.contains_key("Expressed_Genes")
        || qc_kv.contains_key("PASS_Fusions")
    {
        return "RNA-seq".to_owned();
    }
    if append_path_suffix(prefix, ".cnv.segments.tsv").exists()
        || qc_kv.contains_key("OnTarget_Pct")
        || qc_kv.contains_key("On_Target_Pct")
        || qc_kv.contains_key("Mean_Target_Cov")
        || qc_kv.contains_key("Fold80")
    {
        return "WES".to_owned();
    }
    "Unknown".to_owned()
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::Compression;
    use genomics_core::io::bgzf::BgzfWriter;

    fn write_synthetic_fp_sites(path: &Path, chrom_prefix: &str, gts: &[u8]) {
        let f = File::create(path).unwrap();
        let mut w = BgzfWriter::new(BufWriter::new(f), Compression::fast());
        writeln!(w, "Chrom\tPos\tGT\tVAF\tDP").unwrap();
        for (i, &gt) in gts.iter().enumerate() {
            let vaf = match gt {
                0 => 0.01,
                1 => 0.50,
                _ => 0.99,
            };
            writeln!(
                w,
                "{chrom_prefix}1\t{}\t{gt}\t{vaf:.4}\t40",
                10_000 + (i as u32) * 100
            )
            .unwrap();
        }
        w.finish().unwrap();
    }

    #[test]
    fn test_cohort_qc_3way_mixed_assays_and_legacy_qc_formats() {
        let dir = tempfile::tempdir().unwrap();
        let samples_dir = dir.path().join("samples");
        std::fs::create_dir_all(&samples_dir).unwrap();

        // 30 SNP sites: Donor A (RNA-seq + WES same donor!) vs Donor B (Chromatin distinct donor)
        let donor_a: Vec<u8> = (0..30).map(|i| (i % 3) as u8).collect();
        let donor_b: Vec<u8> = (0..30)
            .map(|i| match i % 3 {
                0 => 2,
                1 => 1,
                _ => 0,
            })
            .collect();

        // 1. RNA-seq sample (Loris) — unified 2-line horizontal `.qc.tsv`, Ensembl bare chroms ("1")
        std::fs::write(
            samples_dir.join("S1_RNA.qc.tsv"),
            "Sample\tTotal_Fragments\tMapped_Pct\tDuplicate_Pct\tInferred_Sex\tContam_Alpha\tContam_Status\tFP_Status\tFP_TopMatch\tMycoplasma_Status\tResolved_Strand\n\
             S1_RNA\t5000000\t94.2\t12.5\tXX\t0.0010\tPASS\tConfirmed\tA375\tNegative\tRF\n",
        )
        .unwrap();
        write_synthetic_fp_sites(&samples_dir.join("S1_RNA.fp_sites.tsv.gz"), "", &donor_a);

        // 2. WES sample (Spurfowl) — legacy vertical `Metric\tValue` `.qc.tsv`, UCSC chroms ("chr1")
        std::fs::write(
            samples_dir.join("S1_WES.qc.tsv"),
            "Metric\tValue\n\
             Sample_Name\tS1_WES\n\
             Total_Reads\t25000000\n\
             Mapped_Pct\t99.1\n\
             Dup_Pct\t8.4\n\
             Inferred_Sex\tXX\n\
             RefFree_Contam_Alpha\t0.0025\n\
             Contam_Status\tPASS\n\
             Fingerprint_Status\tConfirmed\n\
             Top_Cell_Line\tA375\n\
             Mycoplasma\tNegative\n\
             On_Target_Pct\t84.5\n",
        )
        .unwrap();
        write_synthetic_fp_sites(&samples_dir.join("S1_WES.fp_sites.tsv.gz"), "chr", &donor_a);

        // 3. Chromatin sample (Drongo) — unified 2-line horizontal `.qc.tsv`, distinct donor B
        std::fs::write(
            samples_dir.join("S2_ATAC.qc.tsv"),
            "Sample\tTotal_Fragments\tMapped_Pct\tDuplicate_Pct\tInferred_Sex\tContam_Alpha\tContam_Status\tFP_Status\tFP_TopMatch\tMycoplasma_Status\tTSS_Enrichment\n\
             S2_ATAC\t8000000\t96.0\t18.0\tXY\t0.0005\tPASS\tConfirmed\tK562\tNegative\t12.4\n",
        )
        .unwrap();
        write_synthetic_fp_sites(
            &samples_dir.join("S2_ATAC.fp_sites.tsv.gz"),
            "chr",
            &donor_b,
        );

        let out1 = dir.path().join("out1/cohort");
        let out2 = dir.path().join("out2/cohort");
        let cfg = CohortQcConfig::default();

        let stats1 = run_cohort_qc(std::slice::from_ref(&samples_dir), &out1, &cfg).unwrap();
        let stats2 = run_cohort_qc(std::slice::from_ref(&samples_dir), &out2, &cfg).unwrap();
        assert_eq!(stats1, stats2);
        assert_eq!(stats1.num_samples, 3);
        assert_eq!(stats1.num_fp_samples, 3);
        assert_eq!(stats1.num_pairs_tested, 3);
        assert_eq!(stats1.num_same_donor_pairs, 1); // S1_RNA == S1_WES!
        assert_eq!(stats1.num_flagged_swaps, 1);

        // Bitwise determinism across repeated runs
        for ext in [".cohort_qc.tsv", ".cohort_kinship.tsv", ".cohort_swaps.tsv"] {
            assert_eq!(
                std::fs::read(append_path_suffix(&out1, ext)).unwrap(),
                std::fs::read(append_path_suffix(&out2, ext)).unwrap()
            );
        }

        let qc_txt = std::fs::read_to_string(append_path_suffix(&out1, ".cohort_qc.tsv")).unwrap();
        assert!(qc_txt.starts_with(
            "Sample\tTotal_Fragments\tMapped_Pct\tDuplicate_Pct\tInferred_Sex\tContam_Alpha\tContam_Status\tFP_Status\tFP_TopMatch\tMycoplasma_Status\tAssay\tFP_Sites_Loaded\n"
        ));
        assert!(qc_txt.contains("S1_RNA\t5000000\t94.2\t12.5\tXX\t0.0010\tPASS\tConfirmed\tA375\tNegative\tRNA-seq\t30\n"));
        assert!(qc_txt.contains("S1_WES\t25000000\t99.1\t8.4\tXX\t0.0025\tPASS\tConfirmed\tA375\tNegative\tWES\t30\n"));
        assert!(qc_txt.contains("S2_ATAC\t8000000\t96.0\t18.0\tXY\t0.0005\tPASS\tConfirmed\tK562\tNegative\tChromatin\t30\n"));

        let kin_txt =
            std::fs::read_to_string(append_path_suffix(&out1, ".cohort_kinship.tsv")).unwrap();
        assert!(kin_txt.contains("S1_RNA\tS1_WES\t30\t0\t30\t1.0000\t0.5000\tSame_Donor_or_CellLine"));
        assert!(kin_txt.contains("S1_RNA\tS2_ATAC\t30\t20\t10\t0.3333\t-1.5000\tDistinct"));

        let swaps_txt =
            std::fs::read_to_string(append_path_suffix(&out1, ".cohort_swaps.tsv")).unwrap();
        assert!(swaps_txt.contains("S1_RNA\tS1_WES\t30\t0\t30\t1.0000\t0.5000\tSame_Donor_or_CellLine\tSame_Donor_or_CellLine"));
        assert!(!swaps_txt.contains("Distinct"));
    }

    #[test]
    fn test_discover_mixed_dir_prefix_file_and_manifest_dedup() {
        let dir = tempfile::tempdir().unwrap();
        let d_sub = dir.path().join("subdir");
        std::fs::create_dir_all(&d_sub).unwrap();

        std::fs::write(d_sub.join("A.qc.tsv"), "Sample\tMapped_Pct\nA\t95.0\n").unwrap();
        std::fs::write(dir.path().join("B.qc.tsv"), "Metric\tValue\nSample\tB\nMapped_Pct\t92.0\n")
            .unwrap();
        std::fs::write(dir.path().join("C.qc.tsv"), "Sample\tMapped_Pct\nC\t90.0\n").unwrap();
        std::fs::write(dir.path().join("D.qc.tsv"), "Sample\tMapped_Pct\nD\t88.0\n").unwrap();
        // Existing cohort output in `d_sub` must be ignored by directory scan.
        std::fs::write(d_sub.join("prev.cohort_qc.tsv"), "Sample\tMapped_Pct\nX\t0\n").unwrap();

        let manifest = dir.path().join("manifest.tsv");
        std::fs::write(&manifest, "Sample\tPrefix\nCustomD\tD\nA\tsubdir/A.qc.tsv\n").unwrap();

        let inputs = vec![
            d_sub.clone(),                   // directory -> discovers A
            dir.path().join("B"),            // prefix -> discovers B
            dir.path().join("C.qc.tsv"),     // explicit file -> discovers C
            manifest,                        // manifest -> discovers D (and dedups A!)
        ];
        let found = discover_cohort_samples(&inputs).unwrap();
        assert_eq!(found.len(), 4);
        let names: Vec<&str> = found.iter().map(|s| s.sample_name.as_str()).collect();
        assert_eq!(names, vec!["B", "C", "CustomD", "A"]);

        // Test expected_donor_map swap detection: flag Distinct pair expected to be same donor!
        let gts1: Vec<u8> = (0..25).map(|i| (i % 3) as u8).collect();
        let gts2: Vec<u8> = (0..25).map(|i| 2 - (i % 3) as u8).collect();
        write_synthetic_fp_sites(&dir.path().join("B.fp_sites.tsv.gz"), "chr", &gts1);
        write_synthetic_fp_sites(&dir.path().join("C.fp_sites.tsv.gz"), "chr", &gts2);

        let mut expected = BTreeMap::new();
        expected.insert("B".to_owned(), "DONOR_1".to_owned());
        expected.insert("C".to_owned(), "DONOR_1".to_owned());

        let out_swap = dir.path().join("swap_check/run");
        let stats = run_cohort_qc(
            &[dir.path().join("B"), dir.path().join("C")],
            &out_swap,
            &CohortQcConfig {
                expected_donor_map: Some(expected),
                ..CohortQcConfig::default()
            },
        )
        .unwrap();
        assert_eq!(stats.num_flagged_swaps, 1);
        let sw =
            std::fs::read_to_string(append_path_suffix(&out_swap, ".cohort_swaps.tsv")).unwrap();
        assert!(sw.contains("Expected_Same_Donor_Mismatch"));
    }

    #[test]
    fn test_assay_inferred_parsing_and_low_depth_cohort_kinship() {
        use crate::fingerprint::{builtin_depmap_panel, FingerprintPanel};
        use genomics_core::seq::mix64;

        let panel = builtin_depmap_panel();
        let dir = tempfile::tempdir().unwrap();
        let in_dir = dir.path().join("samples");
        std::fs::create_dir_all(&in_dir).unwrap();

        let write_qc = |stem: &str, assay_inf: &str| {
            let p = in_dir.join(format!("{stem}.qc.tsv"));
            let body = format!(
                "Sample\tTotal_Fragments\tMapped_Pct\tDuplicate_Pct\tInferred_Sex\tContam_Alpha\tContam_Status\tFP_Status\tFP_TopMatch\tMycoplasma_Status\tAssay_Inferred\n\
                 {stem}\t5000000\tNA\tNA\tXX\t0.0050\tClean\tConfirmed_Match\tK-562\tClean\t{assay_inf}\n"
            );
            std::fs::write(p, body).unwrap();
        };

        let write_sparse_fp = |stem: &str, ci: usize, sites_and_dp: &[(usize, u32)], seed: u64| {
            let p = in_dir.join(format!("{stem}.fp_sites.tsv.gz"));
            let f = File::create(&p).unwrap();
            let mut w = BgzfWriter::new(BufWriter::new(f), Compression::fast());
            writeln!(w, "Chrom\tPos\tGT\tVAF\tDP").unwrap();
            let mut rng = seed;
            for &(si, dp) in sites_and_dp {
                let Some(dosage) = panel.cell_line_genotype(ci, si).dosage() else {
                    continue;
                };
                let mut alt = 0u32;
                let p_alt = dosage * 0.997 + (1.0 - dosage) * 0.003;
                for _ in 0..dp {
                    rng = mix64(rng);
                    let u = ((rng >> 11) as f64) * (1.0 / ((1u64 << 53) as f64));
                    if u < p_alt {
                        alt += 1;
                    }
                }
                let vaf = (alt as f64) / (dp as f64);
                let gt: u8 = if vaf <= 0.10 {
                    0
                } else if (0.20..=0.80).contains(&vaf) {
                    1
                } else if vaf >= 0.85 {
                    2
                } else {
                    continue;
                };
                let (chrom, pos) = panel.snp_chrom_pos(si);
                writeln!(w, "{chrom}\t{pos}\t{gt}\t{vaf:.4}\t{dp}").unwrap();
            }
            w.finish().unwrap();
        };

        // Pick K-562 and an unrelated DepMap line (A549)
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

        write_qc("K562_RNA", "RNA");
        write_qc("K562_WES", "DNA_WES");
        write_qc("K562_ATAC", "DNA");
        write_qc("K562_H3K27ac", "DNA");
        write_qc("K562_HiC", "DNA");
        write_qc("A549_HiC", "DNA");

        let wes_sites: Vec<(usize, u32)> = (0..160).map(|i| (i, 55)).collect();
        let rna_sites: Vec<(usize, u32)> = (0..120).map(|i| (i, 15)).collect();
        let atac_sites: Vec<(usize, u32)> = (0..11).map(|i| (i, 12)).collect();
        let h3k_sites: Vec<(usize, u32)> = (0..13).map(|i| (i, 14)).collect();
        let hic_sites: Vec<(usize, u32)> = (0..93).map(|i| (i, 1 + (i % 4) as u32)).collect();

        write_sparse_fp("K562_WES", k562, &wes_sites, 0x101);
        write_sparse_fp("K562_RNA", k562, &rna_sites, 0x202);
        write_sparse_fp("K562_ATAC", k562, &atac_sites, 0x303);
        write_sparse_fp("K562_H3K27ac", k562, &h3k_sites, 0x404);
        write_sparse_fp("K562_HiC", k562, &hic_sites, 0x505);
        write_sparse_fp("A549_HiC", a549, &hic_sites, 0x606);

        let out = dir.path().join("out/cohort");
        let stats = run_cohort_qc(&[in_dir], &out, &CohortQcConfig::default()).unwrap();
        assert_eq!(stats.num_samples, 6);
        assert_eq!(stats.num_fp_samples, 6);

        // 1. Verify Assay_Inferred parsing (no "Unknown"!)
        let qc_txt =
            std::fs::read_to_string(append_path_suffix(&out, ".cohort_qc.tsv")).unwrap();
        assert!(!qc_txt.contains("\tUnknown\t"), "unexpected Unknown assay:\n{qc_txt}");
        assert!(qc_txt.contains("K562_RNA\t") && qc_txt.contains("\tRNA\t"));
        assert!(qc_txt.contains("K562_WES\t") && qc_txt.contains("\tDNA_WES\t"));
        assert!(qc_txt.contains("K562_HiC\t") && qc_txt.contains("\tDNA\t"));

        // 2. Verify low-depth kinship rescues ATAC/H3K27ac/Hi-C same-donor pairs and marks A549 Distinct
        let kin_txt =
            std::fs::read_to_string(append_path_suffix(&out, ".cohort_kinship.tsv")).unwrap();
        let find_rel = |a: &str, b: &str| -> String {
            for line in kin_txt.lines().skip(1) {
                let cols: Vec<&str> = line.split('\t').collect();
                if (cols[0] == a && cols[1] == b) || (cols[0] == b && cols[1] == a) {
                    return cols[7].to_owned();
                }
            }
            panic!("missing pair ({a}, {b}) in:\n{kin_txt}");
        };

        assert_eq!(find_rel("K562_WES", "K562_RNA"), "Same_Donor_or_CellLine");
        assert_eq!(find_rel("K562_ATAC", "K562_H3K27ac"), "Same_Donor_or_CellLine");
        assert_eq!(find_rel("K562_H3K27ac", "K562_WES"), "Same_Donor_or_CellLine");
        assert_eq!(find_rel("K562_ATAC", "K562_WES"), "Same_Donor_or_CellLine");
        assert_eq!(find_rel("K562_HiC", "K562_WES"), "Same_Donor_or_CellLine");
        assert_eq!(find_rel("K562_HiC", "K562_RNA"), "Same_Donor_or_CellLine");
        assert_eq!(find_rel("A549_HiC", "K562_WES"), "Distinct");
        assert_eq!(find_rel("A549_HiC", "K562_RNA"), "Distinct");
    }

    #[test]
    fn test_cohort_qc_backward_compat_180_vs_2k_fp_sites() {
        use crate::fingerprint::{builtin_depmap_panel, write_fp_sites_tsv_gz, CellLineGenotype, FingerprintPanel, SiteCounts};

        let dir = tempfile::tempdir().unwrap();
        let in_dir = dir.path().join("compat");
        std::fs::create_dir_all(&in_dir).unwrap();
        let panel = builtin_depmap_panel();
        assert_eq!(panel.num_snps(), 2000);

        let norm = |s: &str| {
            s.chars()
                .filter(|c| c.is_ascii_alphanumeric())
                .map(|c| c.to_ascii_uppercase())
                .collect::<String>()
        };
        let k562 = panel.cell_lines().iter().position(|c| norm(&c.name) == "K562").unwrap();
        let a549 = panel.cell_lines().iter().position(|c| norm(&c.name) == "A549").unwrap();

        let make_counts = |cl_idx: usize, max_snps: usize| -> Vec<SiteCounts> {
            (0..panel.num_snps())
                .map(|si| {
                    if si >= max_snps {
                        return SiteCounts::default();
                    }
                    match panel.cell_line_genotype(cl_idx, si) {
                        CellLineGenotype::HomRef => SiteCounts::from_ref_alt(30, 0),
                        CellLineGenotype::Het => SiteCounts::from_ref_alt(15, 15),
                        CellLineGenotype::HomAlt => SiteCounts::from_ref_alt(0, 30),
                        CellLineGenotype::Missing => SiteCounts::default(),
                    }
                })
                .collect()
        };

        // Legacy 180-SNP file (slots 0..180 only) vs new 2,000-SNP file (slots 0..2000)
        write_fp_sites_tsv_gz(&in_dir.join("K562_v017_180.fp_sites.tsv.gz"), panel, &make_counts(k562, 180), 1).unwrap();
        write_fp_sites_tsv_gz(&in_dir.join("K562_v020_2k.fp_sites.tsv.gz"), panel, &make_counts(k562, 2000), 1).unwrap();
        write_fp_sites_tsv_gz(&in_dir.join("A549_v020_2k.fp_sites.tsv.gz"), panel, &make_counts(a549, 2000), 1).unwrap();

        let out = dir.path().join("out/compat");
        let stats = run_cohort_qc(&[in_dir], &out, &CohortQcConfig::default()).unwrap();
        assert_eq!(stats.num_fp_samples, 3);
        let kin_txt = std::fs::read_to_string(append_path_suffix(&out, ".cohort_kinship.tsv")).unwrap();
        let find_rel = |a: &str, b: &str| -> String {
            for line in kin_txt.lines().skip(1) {
                let cols: Vec<&str> = line.split('\t').collect();
                if (cols[0] == a && cols[1] == b) || (cols[0] == b && cols[1] == a) {
                    return cols[7].to_owned();
                }
            }
            panic!("missing pair ({a}, {b}) in:\n{kin_txt}");
        };
        assert_eq!(find_rel("K562_v017_180", "K562_v020_2k"), "Same_Donor_or_CellLine");
        assert_eq!(find_rel("K562_v017_180", "A549_v020_2k"), "Distinct");
        assert_eq!(find_rel("K562_v020_2k", "A549_v020_2k"), "Distinct");
    }

    #[test]
    fn test_shallow_chromatin_allelic_dropout_never_calls_false_distinct() {
        use crate::fingerprint::{
            builtin_depmap_panel, write_fp_sites_tsv_gz, CellLineGenotype, FingerprintPanel,
            SiteCounts,
        };
        use genomics_core::seq::mix64;

        let dir = tempfile::tempdir().unwrap();
        let in_dir = dir.path().join("shallow_chrom");
        std::fs::create_dir_all(&in_dir).unwrap();
        let panel = builtin_depmap_panel();

        let norm = |s: &str| {
            s.chars()
                .filter(|c| c.is_ascii_alphanumeric())
                .map(|c| c.to_ascii_uppercase())
                .collect::<String>()
        };
        let find_cl = |want: &str| {
            panel
                .cell_lines()
                .iter()
                .position(|c| norm(&c.name) == want)
                .unwrap_or_else(|| panic!("missing {want}"))
        };
        let k562 = find_cl("K562");
        let mcf7 = find_cl("MCF7");
        let thp1 = find_cl("THP1");

        // Simulate ultra-shallow chromatin (mean DP ~ 1.8x, sharing 25-250 sites at DP >= 2)
        // with realistic heterozygous allelic dropout / ASCA bias across 2 replicates per line,
        // and verify BOTH default (`min_dp=10`) and low (`min_dp=2`) CohortQcConfig produce
        // ZERO false `Distinct` calls on same-donor pairs while preserving 100% `Distinct` on
        // distinct-donor pairs.
        let write_shallow = |name: &str, cl_idx: usize, n_sites: usize, seed: u64| {
            let mut rng = seed;
            let mut counts = vec![SiteCounts::default(); panel.num_snps()];
            for (si, slot) in counts.iter_mut().enumerate().take(n_sites) {
                let gt = panel.cell_line_genotype(cl_idx, si);
                if gt == CellLineGenotype::Missing {
                    continue;
                }
                rng = mix64(rng ^ (si as u64));
                let dp = match rng % 10 {
                    0..=4 => 1u32,
                    5..=7 => 2u32,
                    8 => 3u32,
                    _ => 4u32,
                };
                // Realistic chromatin Het allelic dropout + 1% sequencing noise
                let p_alt = match gt {
                    CellLineGenotype::HomRef => 0.01,
                    CellLineGenotype::HomAlt => 0.99,
                    CellLineGenotype::Het => {
                        let bias_r = (mix64(rng ^ 0xA5A5) % 100) as f64;
                        if bias_r < 8.0 {
                            0.10 // ASCA ref-biased peak
                        } else if bias_r < 16.0 {
                            0.90 // ASCA alt-biased peak
                        } else {
                            0.50
                        }
                    }
                    CellLineGenotype::Missing => continue,
                };
                let mut alt = 0u32;
                for r in 0..dp {
                    rng = mix64(rng ^ ((r as u64 + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15)));
                    let u = ((rng >> 11) as f64) * (1.0 / ((1u64 << 53) as f64));
                    if u < p_alt {
                        alt += 1;
                    }
                }
                *slot = SiteCounts::from_ref_alt(dp - alt, alt);
            }
            write_fp_sites_tsv_gz(
                &in_dir.join(format!("{name}.fp_sites.tsv.gz")),
                panel,
                &counts,
                1,
            )
            .unwrap();
        };

        write_shallow("K562_ATAC_A", k562, 600, 0x1111);
        write_shallow("K562_ChIP_B", k562, 600, 0x2222);
        write_shallow("MCF7_ATAC_A", mcf7, 120, 0x3333);
        write_shallow("MCF7_CUTTag_B", mcf7, 120, 0x4444);
        write_shallow("THP1_ChIP_A", thp1, 500, 0x5555);
        write_shallow("THP1_ATAC_B", thp1, 500, 0x6666);

        for min_dp in [10u32, 2u32] {
            let out = dir.path().join(format!("out_dp{min_dp}/cohort"));
            let cfg = CohortQcConfig {
                min_dp,
                min_shared_sites: 15,
                ..CohortQcConfig::default()
            };
            let _ = run_cohort_qc(std::slice::from_ref(&in_dir), &out, &cfg).unwrap();
            let kin_txt =
                std::fs::read_to_string(append_path_suffix(&out, ".cohort_kinship.tsv")).unwrap();

            let find_rel = |a: &str, b: &str| -> String {
                for line in kin_txt.lines().skip(1) {
                    let cols: Vec<&str> = line.split('\t').collect();
                    if (cols[0] == a && cols[1] == b) || (cols[0] == b && cols[1] == a) {
                        return cols[7].to_owned();
                    }
                }
                panic!("missing pair ({a}, {b}) in:\n{kin_txt}");
            };

            // Same-donor shallow chromatin pairs must NEVER be called Distinct!
            for (a, b) in [
                ("K562_ATAC_A", "K562_ChIP_B"),
                ("MCF7_ATAC_A", "MCF7_CUTTag_B"),
                ("THP1_ChIP_A", "THP1_ATAC_B"),
            ] {
                let rel = find_rel(a, b);
                assert_ne!(
                    rel, "Distinct",
                    "min_dp={min_dp}: shallow same-donor pair ({a}, {b}) falsely called Distinct!\n{kin_txt}"
                );
            }
            // High-overlap same-donor pairs should be rescued as Same_Donor_or_CellLine
            assert_eq!(find_rel("K562_ATAC_A", "K562_ChIP_B"), "Same_Donor_or_CellLine");
            assert_eq!(find_rel("THP1_ChIP_A", "THP1_ATAC_B"), "Same_Donor_or_CellLine");

            // Distinct-donor pairs must still be called Distinct!
            assert_eq!(find_rel("K562_ATAC_A", "THP1_ChIP_A"), "Distinct");
            assert_eq!(find_rel("K562_ChIP_B", "THP1_ATAC_B"), "Distinct");
        }
    }
}
