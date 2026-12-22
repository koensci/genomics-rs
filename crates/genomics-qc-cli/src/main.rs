//! Standalone zero-index, alignment-free forensic QC CLI (`genomics-qc`).

#![forbid(unsafe_code)]

use clap::Parser;
use genomics_anno::ann::MmapAnn;
use genomics_core::types::{CellLineGenotype, MicrobialCategory};
use genomics_qc::cohort::{
    parse_expected_donors_tsv, parse_qc_tsv, run_cohort_qc, CohortQcConfig,
};
use genomics_qc::fastq_qc::{
    builtin_kmer_qc_probes, scan_fastq_qc_passthrough_with_scanner, scan_fastq_qc_with_scanner,
    write_fastq_qc_outputs, FastqPassthroughMode, FastqQcConfig, FastqQcExternalPanels,
    FastqQcInput, FastqQcReport, FastqQcScanner, QcAssayMode,
};
use genomics_qc::fingerprint::{
    authenticate_sample, build_panel_snp_pos_index, builtin_depmap_panel,
    read_fp_sites_counts_with_index, AssayProfile, CellLineInfo, FingerprintConfig,
    FingerprintPanel, FingerprintStatus,
};
use genomics_qc::microbial::{
    builtin_microbial_screen, MicrobialPanelView, MicrobialScreenIndex, MicrobialTaxonInfo,
};
use rayon::prelude::*;
use std::collections::BTreeSet;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::time::Instant;

/// Fast, alignment-free, zero-index forensic QC for raw FASTQ/FASTA streams, batch manifests
/// (`--batch`), offline `.fp_sites.tsv.gz` re-scoring (`--fp-sites`), and cross-assay cohort
/// kinship (`--cohort`).
#[derive(Parser, Debug)]
#[command(name = "genomics-qc", version, about)]
struct Cli {
    /// Input R1 (or single-end / interleaved) FASTQ/FASTA file (`.gz`/BGZF or `-` for stdin).
    #[arg(
        short = '1',
        long = "r1",
        required_unless_present_any = ["fp_sites", "cohort", "batch"],
        conflicts_with_all = ["fp_sites", "cohort", "batch"]
    )]
    r1: Option<PathBuf>,

    /// Optional input R2 FASTQ/FASTA file for paired-end libraries.
    #[arg(
        short = '2',
        long = "r2",
        conflicts_with_all = ["interleaved", "fp_sites", "cohort", "batch"]
    )]
    r2: Option<PathBuf>,

    /// Treat `-1/--r1` (or single-column `--batch` entries) as interleaved paired-end streams.
    #[arg(
        long = "interleaved",
        default_value_t = false,
        conflicts_with_all = ["fp_sites", "cohort"]
    )]
    interleaved: bool,

    /// Stream uncompressed FASTQ records in lockstep interleaved order (`R1, R2, ...`, or SE when
    /// `-2` is omitted) to `stdout` via a 256 KiB buffer while scanning up to `--max-reads`.
    #[arg(
        long = "passthrough-interleaved",
        default_value_t = false,
        conflicts_with_all = [
            "passthrough_stdout",
            "passthrough_r1",
            "passthrough_r2",
            "fp_sites",
            "cohort",
            "batch"
        ]
    )]
    passthrough_interleaved: bool,

    /// Stream uncompressed FASTQ records to `stdout` via a 256 KiB buffer (SE when `-2` is omitted,
    /// lockstep interleaved when `-2` or `--interleaved` is given) while scanning up to `--max-reads`.
    #[arg(
        long = "passthrough-stdout",
        default_value_t = false,
        conflicts_with_all = [
            "passthrough_interleaved",
            "passthrough_r1",
            "passthrough_r2",
            "fp_sites",
            "cohort",
            "batch"
        ]
    )]
    passthrough_stdout: bool,

    /// Stream uncompressed R1 (or SE / interleaved) FASTQ records to a file or UNIX FIFO on an
    /// independent decompression→writer thread (zero inter-mate blocking).
    #[arg(
        long = "passthrough-r1",
        value_name = "PATH",
        conflicts_with_all = [
            "passthrough_interleaved",
            "passthrough_stdout",
            "fp_sites",
            "cohort",
            "batch"
        ]
    )]
    passthrough_r1: Option<PathBuf>,

    /// Stream uncompressed R2 FASTQ records to a file or UNIX FIFO on a second independent
    /// decompression→writer thread (requires `--passthrough-r1` and `-2/--r2`).
    #[arg(
        long = "passthrough-r2",
        value_name = "PATH",
        requires_all = ["passthrough_r1", "r2"],
        conflicts_with_all = [
            "passthrough_interleaved",
            "passthrough_stdout",
            "interleaved",
            "fp_sites",
            "cohort",
            "batch"
        ]
    )]
    passthrough_r2: Option<PathBuf>,

    /// Batch FASTQ/FASTA manifest TSV (`sample\tr1[\tr2[\tout_prefix[\texpect_line[\texpect_sex]]]]`);
    /// loads embedded panels and Bloom filter once across all N samples.
    #[arg(
        long = "batch",
        value_name = "MANIFEST_TSV",
        conflicts_with_all = ["r1", "r2", "fp_sites", "cohort"]
    )]
    batch: Option<PathBuf>,

    /// Offline batch re-scoring mode: one or more `.fp_sites.tsv.gz` files, directories containing
    /// `.fp_sites.tsv.gz`, or newline/tab manifest files of `.fp_sites.tsv.gz` paths.
    #[arg(
        long = "fp-sites",
        num_args = 1..,
        value_name = "PATH",
        conflicts_with_all = ["cohort", "batch", "json", "fail_on_hold", "expect_line", "expect_sex"]
    )]
    fp_sites: Option<Vec<PathBuf>>,

    /// Cross-assay cohort QC & pairwise sample-swap kinship mode: one or more directories,
    /// sample prefixes, `.qc.tsv`, `.fp_sites.tsv.gz`, or manifest files (emits
    /// `<out>.cohort_qc.tsv`, `<out>.cohort_kinship.tsv`, `<out>.cohort_swaps.tsv`, `<out>.cohort_clusters.tsv`).
    #[arg(
        long = "cohort",
        num_args = 1..,
        value_name = "PATH",
        conflicts_with_all = ["r1", "r2", "interleaved", "fp_sites", "batch", "expect_line", "expect_sex"]
    )]
    cohort: Option<Vec<PathBuf>>,

    /// Optional 2-column expected donor mapping TSV (`Sample\tDonor`) for `--cohort` swap verification.
    #[arg(long = "expected-donors", value_name = "TSV")]
    expected_donors: Option<PathBuf>,

    /// Optional reference-bank directory of `.fp_sites.tsv.gz` / `.qc.tsv` profiles to include in `--cohort`.
    #[arg(long = "ref-bank", value_name = "DIR")]
    ref_bank: Option<Vec<PathBuf>>,

    /// Minimum site depth for pairwise kinship SNPs in `--cohort` mode (default 10).
    #[arg(long = "kinship-min-dp", default_value_t = 10)]
    kinship_min_dp: u32,

    /// Minimum shared sites required to classify a sample pair in `--cohort` mode (default 15).
    #[arg(long = "min-shared-sites", default_value_t = 15)]
    min_shared_sites: usize,

    /// Assay profile preset for `--fp-sites` offline re-scoring (`auto`, `rna`, `dna`, `wes`, `chromatin`).
    #[arg(long = "rescore-profile", default_value = "auto")]
    rescore_profile: String,

    /// Optional `.gann` / `.lann` companion annotation DB (built-in DepMap + Mycoplasma/viral/vector panels used when omitted).
    #[arg(short = 'd', long = "db")]
    db: Option<PathBuf>,

    /// Output file prefix (or output directory prefix in `--batch` mode).
    #[arg(short = 'o', long = "out", required = true)]
    out: PathBuf,

    /// Sample name emitted in output tables (defaults to basename of `-o/--out`).
    #[arg(long = "sample-name")]
    sample_name: Option<String>,

    /// Expected cell line name, ModelID, or Cellosaurus CVCL accession (triggers HOLD on mismatch).
    #[arg(long = "expect-line", value_name = "NAME|CVCL")]
    expect_line: Option<String>,

    /// Expected genetic sex (`Female` or `Male`; triggers HOLD on mismatch).
    #[arg(long = "expect-sex", value_name = "Female|Male")]
    expect_sex: Option<String>,

    /// Emit structured JSON provenance & QC verdict (`<out>.qc.json` or `<out>.batch.json`).
    #[arg(long = "json", default_value_t = false)]
    json: bool,

    /// Exit with code `2` if any sample verdict is `HOLD` (exit code `1` remains reserved for I/O / CLI errors).
    #[arg(long = "fail-on-hold", default_value_t = false)]
    fail_on_hold: bool,

    /// Maximum reads (SE) or read pairs (PE/interleaved) to scan (`0` = unlimited).
    #[arg(long = "max-reads", default_value_t = 5_000_000)]
    max_reads: usize,

    /// Assay classification mode (`auto`, `rna`, or `dna`).
    #[arg(long = "assay", default_value = "auto")]
    assay: String,

    /// Minimum Phred base quality at the SNP base position (ignored for FASTA).
    #[arg(long = "min-bq", default_value_t = 20)]
    min_bq: u8,

    /// Number of worker threads (`-t 1 == -t 4 == -t 8` bit-identical outputs).
    #[arg(short = 't', long = "threads", default_value_t = 4)]
    threads: usize,
}

/// Thin zero-copy [`FingerprintPanel`] adapter over [`MmapAnn`] (`.gann` / `.lann` / `.sann`).
struct AnnFpAdapter<'a>(&'a MmapAnn);

impl FingerprintPanel for AnnFpAdapter<'_> {
    #[inline]
    fn num_snps(&self) -> usize {
        self.0.fp_snps().len()
    }

    #[inline]
    fn snp_maf(&self, snp_idx: usize) -> f32 {
        self.0.fp_snps()[snp_idx].maf
    }

    #[inline]
    fn snp_is_chrx(&self, snp_idx: usize) -> bool {
        self.0.fp_snps()[snp_idx].is_chrx()
    }

    #[inline]
    fn snp_chrom_pos(&self, snp_idx: usize) -> (&str, u32) {
        let s = &self.0.fp_snps()[snp_idx];
        let name = self
            .0
            .chrom_names()
            .get(s.chrom_id as usize)
            .map(String::as_str)
            .unwrap_or("");
        (name, s.pos)
    }

    #[inline]
    fn snp_ref_alt_bases(&self, snp_idx: usize) -> Option<(u8, u8)> {
        let s = &self.0.fp_snps()[snp_idx];
        Some((s.ref_base(), s.alt_base()))
    }

    #[inline]
    fn num_cell_lines(&self) -> usize {
        self.0.cell_lines().len()
    }

    #[inline]
    fn cell_line_info(&self, cl_idx: usize) -> CellLineInfo<'_> {
        let cl = &self.0.cell_lines()[cl_idx];
        CellLineInfo {
            model_id: self.0.get_str(cl.model_id),
            name: self.0.get_str(cl.name),
            patient_id: self.0.get_str(cl.patient_id),
            lineage: self.0.get_str(cl.lineage),
            synonyms: self.0.get_str(cl.synonyms),
        }
    }

    #[inline]
    fn cell_line_genotype(&self, cl_idx: usize, snp_idx: usize) -> CellLineGenotype {
        self.0.cell_line_genotype(cl_idx, snp_idx)
    }
}

#[derive(Copy, Clone, Debug, Eq, PartialEq)]
enum RescoreProfileMode {
    Auto,
    Fixed(AssayProfile),
}

impl RescoreProfileMode {
    fn parse(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "auto" => Some(Self::Auto),
            "rna" | "rnaseq" | "rna-seq" => Some(Self::Fixed(AssayProfile::RnaSeq)),
            "wes" | "dna_wes" | "dna-wes" => Some(Self::Fixed(AssayProfile::DnaWes)),
            "dna" | "chromatin" | "atac" | "chip" | "hic" | "hi-c" => {
                Some(Self::Fixed(AssayProfile::Chromatin))
            }
            _ => None,
        }
    }
}

fn assay_profile_label(p: AssayProfile) -> &'static str {
    match p {
        AssayProfile::RnaSeq => "RNA",
        AssayProfile::DnaWes => "DNA_WES",
        AssayProfile::Chromatin => "DNA",
    }
}

#[derive(Clone, Debug)]
struct RescoreItem {
    sample_name: String,
    path: PathBuf,
}

fn is_fp_sites_path(path: &Path) -> bool {
    let s = path.to_string_lossy();
    s.ends_with(".fp_sites.tsv.gz") || s.ends_with(".fp_sites.tsv")
}

fn strip_fp_sites_prefix(path: &Path) -> Option<String> {
    let s = path.to_string_lossy();
    s.strip_suffix(".fp_sites.tsv.gz")
        .or_else(|| s.strip_suffix(".fp_sites.tsv"))
        .map(ToOwned::to_owned)
}

fn sample_name_from_fp_sites_path(path: &Path) -> String {
    let fname = path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("SAMPLE");
    fname
        .strip_suffix(".fp_sites.tsv.gz")
        .or_else(|| fname.strip_suffix(".fp_sites.tsv"))
        .or_else(|| fname.strip_suffix(".tsv.gz"))
        .or_else(|| fname.strip_suffix(".tsv"))
        .filter(|s| !s.is_empty())
        .unwrap_or("SAMPLE")
        .to_owned()
}

fn discover_fp_sites_inputs(inputs: &[PathBuf]) -> Result<Vec<RescoreItem>, Box<dyn std::error::Error>> {
    let mut items: Vec<RescoreItem> = Vec::new();
    let mut seen: BTreeSet<PathBuf> = BTreeSet::new();

    let mut push_item = |sample_override: Option<String>, raw_path: PathBuf| {
        let key = std::fs::canonicalize(&raw_path).unwrap_or_else(|_| raw_path.clone());
        if seen.insert(key) {
            let sample_name = sample_override
                .filter(|s| !s.trim().is_empty())
                .unwrap_or_else(|| sample_name_from_fp_sites_path(&raw_path));
            items.push(RescoreItem {
                sample_name,
                path: raw_path,
            });
        }
    };

    for inp in inputs {
        if inp.is_dir() {
            let mut entries: Vec<PathBuf> = std::fs::read_dir(inp)?
                .filter_map(|e| e.ok().map(|de| de.path()))
                .filter(|p| p.is_file() && is_fp_sites_path(p))
                .collect();
            entries.sort();
            for p in entries {
                push_item(None, p);
            }
        } else if is_fp_sites_path(inp) {
            push_item(None, inp.clone());
        } else {
            // Treat as a newline/tab-delimited manifest file (`<path>` or `<sample>\t<path>`)
            let f = File::open(inp)
                .map_err(|e| format!("failed to open --fp-sites input {}: {e}", inp.display()))?;
            let br = BufReader::new(f);
            let manifest_dir = inp.parent().unwrap_or_else(|| Path::new(""));
            for (li, line_res) in br.lines().enumerate() {
                let line = line_res?;
                let trimmed = line.trim();
                let s = if li == 0 {
                    trimmed.strip_prefix('\u{feff}').unwrap_or(trimmed).trim()
                } else {
                    trimmed
                };
                if s.is_empty() || s.starts_with('#') {
                    continue;
                }
                let cols: Vec<&str> = s.split('\t').map(str::trim).collect();
                let (sample_opt, path_str) = if cols.len() >= 2 {
                    // Skip common header rows
                    let c0 = cols[0].to_ascii_lowercase();
                    let c1 = cols[1].to_ascii_lowercase();
                    if (c0 == "sample" || c0 == "sample_name" || c0 == "id")
                        && (c1 == "path" || c1 == "fp_sites" || c1 == "input_path" || c1 == "file")
                    {
                        continue;
                    }
                    if is_fp_sites_path(Path::new(cols[1])) || !is_fp_sites_path(Path::new(cols[0]))
                    {
                        (Some(cols[0].to_owned()), cols[1])
                    } else {
                        (Some(cols[1].to_owned()), cols[0])
                    }
                } else {
                    let c0 = cols[0].to_ascii_lowercase();
                    if c0 == "path" || c0 == "fp_sites" || c0 == "input_path" || c0 == "file" {
                        continue;
                    }
                    (None, cols[0])
                };
                let mut p = PathBuf::from(path_str);
                if p.is_relative() && !p.exists() && !manifest_dir.as_os_str().is_empty() {
                    let joined = manifest_dir.join(&p);
                    if joined.exists() {
                        p = joined;
                    }
                }
                push_item(sample_opt, p);
            }
        }
    }

    items.sort_by(|a, b| a.sample_name.cmp(&b.sample_name).then_with(|| a.path.cmp(&b.path)));
    Ok(items)
}

fn resolve_rescore_profile(item_path: &Path, mode: RescoreProfileMode) -> AssayProfile {
    if let RescoreProfileMode::Fixed(p) = mode {
        return p;
    }
    if let Some(prefix) = strip_fp_sites_prefix(item_path) {
        let qc_path = PathBuf::from(format!("{prefix}.qc.tsv"));
        if qc_path.is_file() {
            if let Ok(kv) = parse_qc_tsv(&qc_path) {
                let raw = kv
                    .get("Assay_Inferred")
                    .or_else(|| kv.get("Assay"))
                    .map(String::as_str)
                    .unwrap_or("");
                let u = raw.trim().to_ascii_uppercase();
                if u == "RNA" || u.contains("RNA") {
                    return AssayProfile::RnaSeq;
                }
                if u == "DNA_WES" || u == "WES" {
                    return AssayProfile::DnaWes;
                }
                if u == "DNA"
                    || u.contains("ATAC")
                    || u.contains("CHIP")
                    || u.contains("CUT")
                    || u.contains("HI-C")
                    || u.contains("HIC")
                    || u.contains("CHROMATIN")
                {
                    return AssayProfile::Chromatin;
                }
            }
        }
    }
    AssayProfile::RnaSeq
}

fn rescore_out_path(out: &Path) -> PathBuf {
    let s = out.to_string_lossy();
    if s.to_ascii_lowercase().ends_with(".tsv") {
        out.to_path_buf()
    } else {
        PathBuf::from(format!("{s}.rescore.tsv"))
    }
}

struct RescoreRow {
    sample: String,
    input_path: String,
    assay_profile: &'static str,
    covered_snps: usize,
    mean_dp: f64,
    fp_status: &'static str,
    fp_top_match: String,
    fp_top_model_id: String,
    fp_top_lod: String,
    fp_runner_up: String,
    fp_runner_up_lod: String,
    fp_delta_lod: String,
    fp_mixture_lines: String,
    contam_alpha: f64,
    contam_status: &'static str,
    contam_sites: usize,
}

fn run_rescore_fp_sites(
    fp_sites_inputs: &[PathBuf],
    out: &Path,
    sample_name_override: Option<&str>,
    profile_mode: RescoreProfileMode,
    threads: usize,
    panel: &(dyn FingerprintPanel + Sync),
) -> Result<(PathBuf, usize), Box<dyn std::error::Error>> {
    let mut items = discover_fp_sites_inputs(fp_sites_inputs)?;
    if items.is_empty() {
        return Err("no .fp_sites.tsv.gz files discovered from --fp-sites inputs".into());
    }
    if items.len() == 1 {
        if let Some(sname) = sample_name_override {
            items[0].sample_name = sname.to_owned();
        }
    }

    let pos_index = build_panel_snp_pos_index(panel);
    let num_snps = panel.num_snps();

    let score_one = |item: &RescoreItem| -> Result<RescoreRow, String> {
        let counts = read_fp_sites_counts_with_index(&item.path, &pos_index, num_snps, 1)
            .map_err(|e| format!("{}: {e}", item.path.display()))?;
        let mut covered_snps = 0usize;
        let mut total_dp = 0u64;
        for sc in &counts {
            let dp = sc.depth();
            if dp > 0 {
                covered_snps += 1;
                total_dp += dp as u64;
            }
        }
        let mean_dp = if covered_snps > 0 {
            (total_dp as f64) / (covered_snps as f64)
        } else {
            0.0
        };
        let mut profile = resolve_rescore_profile(&item.path, profile_mode);
        let mut fp_cfg = FingerprintConfig::for_profile(profile);
        if profile_mode == RescoreProfileMode::Auto && profile == AssayProfile::DnaWes {
            let dp5_sites = counts.iter().filter(|c| c.depth() >= fp_cfg.min_dp).count();
            if dp5_sites < fp_cfg.min_sites_for_call.max(30) || (covered_snps > 0 && mean_dp < 4.0)
            {
                profile = AssayProfile::Chromatin;
                fp_cfg = FingerprintConfig::for_profile(profile);
            }
        }
        let rep = authenticate_sample(panel, &counts, &fp_cfg, None);

        let top = rep.top_matches.first();
        let runner = rep.top_matches.get(1);
        let fp_top_match = top.map(|m| m.name.clone()).unwrap_or_else(|| "None".to_owned());
        let fp_top_model_id = top
            .map(|m| m.model_id.clone())
            .unwrap_or_else(|| "None".to_owned());
        let fp_top_lod = top
            .map(|m| format!("{:.2}", m.lod_score))
            .unwrap_or_else(|| "NA".to_owned());
        let fp_runner_up = runner
            .map(|m| m.name.clone())
            .unwrap_or_else(|| "None".to_owned());
        let fp_runner_up_lod = runner
            .map(|m| format!("{:.2}", m.lod_score))
            .unwrap_or_else(|| "NA".to_owned());
        let fp_delta_lod = match (top, runner) {
            (Some(t), Some(r)) => format!("{:.2}", t.lod_score - r.lod_score),
            _ => "NA".to_owned(),
        };
        let fp_mixture_lines = rep
            .mixture
            .as_ref()
            .map(|m| {
                format!(
                    "{}+{}({:.1}%)",
                    m.primary_name,
                    m.contaminant_name,
                    m.alpha * 100.0
                )
            })
            .unwrap_or_else(|| "None".to_owned());

        let contam = &rep.ref_free_contam;
        let contam_status = contam.status;

        Ok(RescoreRow {
            sample: item.sample_name.clone(),
            input_path: item.path.display().to_string(),
            assay_profile: assay_profile_label(profile),
            covered_snps,
            mean_dp,
            fp_status: rep.status.as_str(),
            fp_top_match,
            fp_top_model_id,
            fp_top_lod,
            fp_runner_up,
            fp_runner_up_lod,
            fp_delta_lod,
            fp_mixture_lines,
            contam_alpha: contam.estimated_alpha,
            contam_status,
            contam_sites: contam.hom_sites_tested,
        })
    };

    let rows: Vec<RescoreRow> = if threads > 1 && items.len() > 1 {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()?;
        let results: Vec<Result<RescoreRow, String>> =
            pool.install(|| items.par_iter().map(score_one).collect());
        results.into_iter().collect::<Result<Vec<_>, _>>()?
    } else {
        items
            .iter()
            .map(score_one)
            .collect::<Result<Vec<_>, _>>()?
    };

    let out_path = rescore_out_path(out);
    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)?;
        }
    }
    let f = File::create(&out_path)?;
    let mut w = BufWriter::new(f);
    writeln!(
        w,
        "Sample\tInput_Path\tAssay_Profile\tCovered_SNPs\tMean_DP\tFP_Status\tFP_TopMatch\tFP_TopModelID\tFP_TopLOD\tFP_RunnerUp\tFP_RunnerUpLOD\tFP_DeltaLOD\tFP_Mixture_Lines\tContam_Alpha\tContam_Status\tContam_Sites"
    )?;
    for row in &rows {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{:.2}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{}\t{}",
            row.sample,
            row.input_path,
            row.assay_profile,
            row.covered_snps,
            row.mean_dp,
            row.fp_status,
            row.fp_top_match,
            row.fp_top_model_id,
            row.fp_top_lod,
            row.fp_runner_up,
            row.fp_runner_up_lod,
            row.fp_delta_lod,
            row.fp_mixture_lines,
            row.contam_alpha,
            row.contam_status,
            row.contam_sites,
        )?;
    }
    w.flush()?;

    Ok((out_path, rows.len()))
}

#[derive(Clone, Debug)]
struct VerdictSummary {
    verdict: &'static str,
    holds: Vec<String>,
    disclosures: Vec<String>,
}

fn norm_line_token(s: &str) -> String {
    s.chars()
        .filter(|c| c.is_ascii_alphanumeric())
        .map(|c| c.to_ascii_uppercase())
        .collect()
}

fn line_matches_expected(expected: &str, name: &str, model_id: &str, synonyms: &str) -> bool {
    let exp = norm_line_token(expected);
    if exp.is_empty() {
        return true;
    }
    if norm_line_token(name) == exp || norm_line_token(model_id) == exp {
        return true;
    }
    for syn in synonyms.split([';', ',', '|']) {
        if !syn.trim().is_empty() && norm_line_token(syn) == exp {
            return true;
        }
    }
    false
}

fn norm_sex_token(s: &str) -> Option<&'static str> {
    match s.trim().to_ascii_lowercase().as_str() {
        "f" | "female" | "xx" | "xx_female" => Some("Female"),
        "m" | "male" | "xy" | "xy_male" => Some("Male"),
        _ => None,
    }
}

fn is_ambiguous_or_mixed_sex(obs_sex: &str) -> bool {
    matches!(
        obs_sex,
        "Ambiguous_XX_XY" | "XXY_or_Mixed_Sex" | "Mixed_Sex_or_ChrY_Loss"
    )
}

fn evaluate_verdict(
    report: &FastqQcReport,
    expect_line: Option<&str>,
    expect_sex: Option<&str>,
) -> VerdictSummary {
    let mut holds: Vec<String> = Vec::new();
    let mut disclosures: Vec<String> = Vec::new();

    if report.microbial.mycoplasma_status == "Contaminated" {
        holds.push(format!(
            "mycoplasma_contaminated:{}({:.1}RPM)",
            report.microbial.top_mycoplasma_species, report.microbial.mycoplasma_rpm
        ));
    } else if report.microbial.mycoplasma_status == "Low_Trace" {
        disclosures.push(format!(
            "mycoplasma_low_trace:{}({:.1}RPM)",
            report.microbial.top_mycoplasma_species, report.microbial.mycoplasma_rpm
        ));
    }

    if report.fingerprint.status == FingerprintStatus::CrossContaminated {
        let mix = report
            .fingerprint
            .mixture
            .as_ref()
            .map(|m| {
                format!(
                    "{}+{}({:.1}%)",
                    m.primary_name,
                    m.contaminant_name,
                    m.alpha * 100.0
                )
            })
            .unwrap_or_else(|| "Cross_Contaminated".to_owned());
        holds.push(format!("cross_contaminated:{mix}"));
    }
    if report.contam_status == "Contaminated" {
        holds.push(format!(
            "ref_free_contaminated:alpha={:.4}",
            report.fingerprint.ref_free_contam.estimated_alpha
        ));
    } else if report.contam_status == "Low_Trace" {
        disclosures.push(format!(
            "ref_free_low_trace:alpha={:.4}",
            report.fingerprint.ref_free_contam.estimated_alpha
        ));
    }

    for t in &report.microbial.all_detected {
        if t.role == "CrossSpecies" && t.status == "Contaminated" {
            holds.push(format!("cross_species_contaminated:{}({:.1}RPM)", t.name, t.rpm));
        } else if t.role == "CrossSpecies" && t.status == "Low_Trace" {
            disclosures.push(format!("cross_species_low_trace:{}({:.1}RPM)", t.name, t.rpm));
        } else if t.role == "Virus" && t.status == "Detected" {
            disclosures.push(format!("viral_hit:{}({:.1}RPM)", t.name, t.rpm));
        } else if t.role == "Immortalization_Vector" && t.status == "Detected" {
            disclosures.push(format!("immortalization_vector:{}({:.1}RPM)", t.name, t.rpm));
        } else if t.role == "Vector" && t.status == "Detected" {
            disclosures.push(format!("vector_cassette:{}({:.1}RPM)", t.name, t.rpm));
        } else if (t.role == "Bacteria" || t.role == "Fungi") && t.status == "Detected" {
            disclosures.push(format!("microbial_contaminant:{}({:.1}RPM)", t.name, t.rpm));
        }
    }

    if let Some(exp_line) = expect_line.filter(|s| !s.trim().is_empty()) {
        match report.fingerprint.status {
            FingerprintStatus::ConfirmedMatch
            | FingerprintStatus::SameDonorSubline
            | FingerprintStatus::CrossContaminated => {
                if let Some(top) = report.fingerprint.top_matches.first() {
                    if !line_matches_expected(exp_line, &top.name, &top.model_id, &top.synonyms) {
                        holds.push(format!(
                            "expected_line_mismatch:expected={exp_line},observed={}({})",
                            top.name, top.model_id
                        ));
                    }
                }
            }
            FingerprintStatus::NovelOrUnlisted => {
                disclosures.push(format!("expected_line_unlisted:expected={exp_line}"));
            }
            FingerprintStatus::InsufficientCoverage => {
                disclosures.push(format!("expected_line_insufficient_coverage:expected={exp_line}"));
            }
        }
    }

    if let Some(exp_sex_raw) = expect_sex.filter(|s| !s.trim().is_empty()) {
        if let Some(exp_sex) = norm_sex_token(exp_sex_raw) {
            let obs_sex = report.sex.inferred_sex;
            let obs_norm = norm_sex_token(obs_sex);
            if is_ambiguous_or_mixed_sex(obs_sex) {
                holds.push(format!(
                    "expected_sex_mismatch:expected={exp_sex},observed={obs_sex}"
                ));
            } else if let Some(on) = obs_norm {
                if on != exp_sex {
                    holds.push(format!(
                        "expected_sex_mismatch:expected={exp_sex},observed={obs_sex}"
                    ));
                }
            }
        }
    } else if is_ambiguous_or_mixed_sex(report.sex.inferred_sex) {
        disclosures.push(format!(
            "sex_{}",
            report.sex.inferred_sex.to_ascii_lowercase()
        ));
    }

    let verdict = if !holds.is_empty() {
        "HOLD"
    } else if !disclosures.is_empty() {
        "DISCLOSURE"
    } else {
        "PASS"
    };

    VerdictSummary {
        verdict,
        holds,
        disclosures,
    }
}

fn json_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 2);
    out.push('"');
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => out.push_str(&format!("\\u{:04x}", c as u32)),
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

fn json_str_array(items: &[String]) -> String {
    let inner: Vec<String> = items.iter().map(|s| json_escape(s)).collect();
    format!("[{}]", inner.join(", "))
}

fn format_sample_json(
    report: &FastqQcReport,
    verdict: &VerdictSummary,
    panel_snps: usize,
    panel_lines: usize,
    micro_taxa: usize,
    external_db: Option<&Path>,
) -> String {
    let probes = builtin_kmer_qc_probes();
    let top = report.fingerprint.top_matches.first();
    let runner = report.fingerprint.top_matches.get(1);
    let mix_json = match &report.fingerprint.mixture {
        Some(m) => format!(
            "{{\"primary\":{},\"primary_model_id\":{},\"contaminant\":{},\"contaminant_model_id\":{},\"alpha\":{:.4},\"delta_bic\":{:.2},\"lod\":{:.2},\"supporting_loci\":{},\"informative_loci\":{}}}",
            json_escape(&m.primary_name),
            json_escape(&m.primary_model_id),
            json_escape(&m.contaminant_name),
            json_escape(&m.contaminant_model_id),
            m.alpha,
            m.delta_bic,
            m.mixture_lod,
            m.supporting_loci,
            m.informative_loci,
        ),
        None => "null".to_owned(),
    };
    let db_json = external_db
        .map(|p| json_escape(&p.display().to_string()))
        .unwrap_or_else(|| "null".to_owned());
    let top_name = top.map(|m| m.name.as_str()).unwrap_or("None");
    let top_mid = top.map(|m| m.model_id.as_str()).unwrap_or("None");
    let top_lod = top
        .map(|m| format!("{:.2}", m.lod_score))
        .unwrap_or_else(|| "null".to_owned());
    let runner_name = runner.map(|m| m.name.as_str()).unwrap_or("None");

    format!(
        "{{\n  \"tool\": \"genomics-qc\",\n  \"version\": {},\n  \"panel\": {{\"num_snps\": {}, \"num_cell_lines\": {}, \"num_snp_probes\": {}, \"num_sex_probes\": {}, \"num_microbial_taxa\": {}, \"external_db\": {}}},\n  \"sample\": {},\n  \"verdict\": {},\n  \"holds\": {},\n  \"disclosures\": {},\n  \"assay_inferred\": {},\n  \"reads_scanned\": {},\n  \"fingerprint\": {{\"status\": {}, \"covered_snps\": {}, \"mean_dp\": {:.2}, \"top_match\": {}, \"top_model_id\": {}, \"top_lod\": {}, \"runner_up\": {}, \"mixture\": {}}},\n  \"contamination\": {{\"alpha\": {:.4}, \"status\": {}, \"sites\": {}}},\n  \"sex\": {{\"inferred\": {}, \"xist_rpm\": {:.2}, \"chry_rpm\": {:.2}, \"chrx_auto_ratio\": {:.3}, \"chry_auto_ratio\": {:.3}, \"chrx_het_snps\": {}, \"chrx_covered_snps\": {}}},\n  \"microbial\": {{\"mycoplasma_status\": {}, \"mycoplasma_rpm\": {:.2}, \"top_mycoplasma\": {}, \"viral_hits\": {}, \"immortalization_vectors\": {}, \"cross_species_hits\": {}, \"vector_status\": {}, \"vector_top_hit\": {}, \"microbial_top_hit\": {}, \"mouse_pct\": {:.3}}}\n}}",
        json_escape(env!("CARGO_PKG_VERSION")),
        panel_snps,
        panel_lines,
        probes.snp_probes.len(),
        probes.sex_probes.len(),
        micro_taxa,
        db_json,
        json_escape(&report.sample_name),
        json_escape(verdict.verdict),
        json_str_array(&verdict.holds),
        json_str_array(&verdict.disclosures),
        json_escape(report.assay_inferred.as_str()),
        report.reads_scanned,
        json_escape(report.fingerprint.status.as_str()),
        report.fp_covered_snps,
        report.fp_mean_dp,
        json_escape(top_name),
        json_escape(top_mid),
        top_lod,
        json_escape(runner_name),
        mix_json,
        report.fingerprint.ref_free_contam.estimated_alpha,
        json_escape(report.contam_status),
        report.fingerprint.ref_free_contam.hom_sites_tested,
        json_escape(report.sex.inferred_sex),
        report.sex.xist_rpm,
        report.sex.chry_rpm,
        report.sex.chrx_auto_ratio,
        report.sex.chry_auto_ratio,
        report.sex.chrx_het_snps,
        report.sex.chrx_covered_snps,
        json_escape(report.microbial.mycoplasma_status),
        report.microbial.mycoplasma_rpm,
        json_escape(&report.microbial.top_mycoplasma_species),
        json_escape(&report.microbial.viral_hits_summary),
        json_escape(&report.microbial.immortalization_vector_hits_summary),
        json_escape(&report.microbial.cross_species_hits_summary),
        json_escape(report.vector_status),
        json_escape(&report.vector_top_hit),
        json_escape(&report.microbial_top_hit),
        report.mouse_pct,
    )
}

#[derive(Clone, Debug)]
struct BatchJob {
    sample_name: String,
    input: FastqQcInput,
    out_prefix: PathBuf,
    expect_line: Option<String>,
    expect_sex: Option<String>,
}

fn parse_batch_manifest(
    manifest_path: &Path,
    default_out_base: &Path,
    default_interleaved: bool,
    default_expect_line: Option<&str>,
    default_expect_sex: Option<&str>,
) -> Result<Vec<BatchJob>, Box<dyn std::error::Error>> {
    let f = File::open(manifest_path)
        .map_err(|e| format!("failed to open --batch manifest {}: {e}", manifest_path.display()))?;
    let manifest_dir = manifest_path.parent().unwrap_or_else(|| Path::new(""));
    let mut jobs = Vec::new();

    let resolve_rel = |raw: &str| -> PathBuf {
        let p = PathBuf::from(raw);
        if p.is_relative() && !p.exists() && !manifest_dir.as_os_str().is_empty() {
            let joined = manifest_dir.join(&p);
            if joined.exists() {
                return joined;
            }
        }
        p
    };

    let mut seen_non_comment = false;
    for (li, line_res) in BufReader::new(f).lines().enumerate() {
        let raw = line_res?;
        let trimmed = raw.trim();
        let s = if li == 0 {
            trimmed.strip_prefix('\u{feff}').unwrap_or(trimmed).trim()
        } else {
            trimmed
        };
        if s.is_empty() || s.starts_with('#') {
            continue;
        }
        let is_first_data_or_header = !seen_non_comment;
        seen_non_comment = true;
        let cols: Vec<&str> = s.split('\t').map(str::trim).collect();
        if cols.len() < 2 {
            return Err(format!(
                "invalid --batch manifest row {} (expected at least 2 tab-separated columns: sample\\tr1): {s:?}",
                li + 1
            )
            .into());
        }
        let c0 = cols[0].to_ascii_lowercase();
        let c1 = cols[1].to_ascii_lowercase();
        if is_first_data_or_header
            && (c0 == "sample" || c0 == "sample_name" || c0 == "id")
            && (c1 == "r1" || c1 == "fastq" || c1 == "fastq_1" || c1 == "path" || c1 == "input")
        {
            continue;
        }
        let sample_name = cols[0].to_owned();
        let r1_raw = cols[1];
        let r2_opt = cols
            .get(2)
            .copied()
            .filter(|v| !v.is_empty() && *v != "." && *v != "-");
        let input = if let Some(il) = r1_raw.strip_prefix("interleaved:") {
            FastqQcInput::Interleaved(resolve_rel(il))
        } else if let Some(r2_str) = r2_opt {
            FastqQcInput::PairedEnd {
                r1: resolve_rel(r1_raw),
                r2: resolve_rel(r2_str),
            }
        } else if default_interleaved {
            FastqQcInput::Interleaved(resolve_rel(r1_raw))
        } else {
            FastqQcInput::SingleEnd(resolve_rel(r1_raw))
        };

        let out_prefix = cols
            .get(3)
            .copied()
            .filter(|v| !v.is_empty() && *v != ".")
            .map(PathBuf::from)
            .unwrap_or_else(|| default_out_base.join(&sample_name));
        let expect_line = cols
            .get(4)
            .copied()
            .filter(|v| !v.is_empty() && *v != ".")
            .map(ToOwned::to_owned)
            .or_else(|| default_expect_line.map(ToOwned::to_owned));
        let expect_sex = cols
            .get(5)
            .copied()
            .filter(|v| !v.is_empty() && *v != ".")
            .map(ToOwned::to_owned)
            .or_else(|| default_expect_sex.map(ToOwned::to_owned));
        if let Some(ref es) = expect_sex {
            if norm_sex_token(es).is_none() {
                return Err(format!(
                    "invalid expect_sex {es:?} on --batch manifest row {} (expected Female, Male, F, M, XX, or XY)",
                    li + 1
                )
                .into());
            }
        }

        jobs.push(BatchJob {
            sample_name,
            input,
            out_prefix,
            expect_line,
            expect_sex,
        });
    }
    if jobs.is_empty() {
        return Err("no samples found in --batch manifest".into());
    }
    Ok(jobs)
}

fn run() -> Result<ExitCode, Box<dyn std::error::Error>> {
    let t0 = Instant::now();
    let cli = Cli::parse();
    if let Some(ref exp_sex) = cli.expect_sex {
        if norm_sex_token(exp_sex).is_none() {
            return Err(format!(
                "invalid --expect-sex {exp_sex:?} (expected Female, Male, F, M, XX, or XY)"
            )
            .into());
        }
    }
    let threads = cli.threads.max(1);
    let _ = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build_global();

    // Cross-assay cohort QC & pairwise sample-swap kinship mode (`--cohort`)
    if let Some(cohort_inputs) = &cli.cohort {
        let mut all_inputs = cohort_inputs.clone();
        if let Some(ref_banks) = &cli.ref_bank {
            all_inputs.extend(ref_banks.iter().cloned());
        }
        let expected_donor_map = match &cli.expected_donors {
            Some(p) => Some(parse_expected_donors_tsv(p)?),
            None => None,
        };
        let cfg = CohortQcConfig {
            min_dp: cli.kinship_min_dp,
            min_shared_sites: cli.min_shared_sites,
            expected_donor_map,
            ..CohortQcConfig::default()
        };
        let stats = run_cohort_qc(&all_inputs, &cli.out, &cfg)?;
        let cohort_verdict = if stats.num_flagged_swaps > 0 {
            "HOLD"
        } else {
            "PASS"
        };
        if cli.json {
            let json_path = PathBuf::from(format!("{}.cohort.json", cli.out.display()));
            let jstr = format!(
                "{{\n  \"tool\": \"genomics-qc\",\n  \"version\": \"{}\",\n  \"mode\": \"cohort\",\n  \"verdict\": \"{cohort_verdict}\",\n  \"num_samples\": {},\n  \"num_fp_samples\": {},\n  \"num_pairs_tested\": {},\n  \"num_same_donor_pairs\": {},\n  \"num_flagged_swaps\": {}\n}}\n",
                env!("CARGO_PKG_VERSION"),
                stats.num_samples,
                stats.num_fp_samples,
                stats.num_pairs_tested,
                stats.num_same_donor_pairs,
                stats.num_flagged_swaps,
            );
            std::fs::write(&json_path, jstr)?;
        }
        eprintln!(
            "[genomics-qc] cohort verdict={cohort_verdict} samples={} fp_samples={} pairs={} same_donor={} flagged_swaps={} threads={} elapsed={:.2}s -> {}.cohort_{{qc,kinship,swaps,clusters}}.tsv",
            stats.num_samples,
            stats.num_fp_samples,
            stats.num_pairs_tested,
            stats.num_same_donor_pairs,
            stats.num_flagged_swaps,
            threads,
            t0.elapsed().as_secs_f64(),
            cli.out.display(),
        );
        return Ok(if cli.fail_on_hold && stats.num_flagged_swaps > 0 {
            ExitCode::from(2)
        } else {
            ExitCode::SUCCESS
        });
    }

    // Optionally open external .gann/.lann companion DB
    let ann = match &cli.db {
        Some(path) => Some(MmapAnn::open(path)?),
        None => None,
    };

    let fp_adapter = ann
        .as_ref()
        .filter(|a| a.has_cell_lines() && !a.fp_snps().is_empty())
        .map(AnnFpAdapter);

    // Offline batch `.fp_sites.tsv.gz` re-scoring mode
    if let Some(fp_sites_inputs) = &cli.fp_sites {
        let profile_mode = RescoreProfileMode::parse(&cli.rescore_profile).ok_or_else(|| {
            format!(
                "invalid --rescore-profile {:?} (expected auto, rna, dna, wes, or chromatin)",
                cli.rescore_profile
            )
        })?;
        let panel: &(dyn FingerprintPanel + Sync) = match &fp_adapter {
            Some(a) => a,
            None => builtin_depmap_panel(),
        };
        let (out_path, n) = run_rescore_fp_sites(
            fp_sites_inputs,
            &cli.out,
            cli.sample_name.as_deref(),
            profile_mode,
            threads,
            panel,
        )?;
        eprintln!(
            "[genomics-qc] rescored={} panel_lines={} threads={} elapsed={:.2}s -> {}",
            n,
            panel.num_cell_lines(),
            threads,
            t0.elapsed().as_secs_f64(),
            out_path.display(),
        );
        return Ok(ExitCode::SUCCESS);
    }

    let assay = QcAssayMode::parse(&cli.assay).ok_or_else(|| {
        format!(
            "invalid --assay {:?} (expected auto, rna, or dna)",
            cli.assay
        )
    })?;

    let ext_micro = ann
        .as_ref()
        .filter(|a| a.has_microbial() && !a.microbial_kmers().is_empty())
        .map(|a| {
            let taxa: Vec<MicrobialTaxonInfo> = a
                .microbial_taxa()
                .iter()
                .map(|t| MicrobialTaxonInfo {
                    name: a.get_str(t.name).to_owned(),
                    accession: a.get_str(t.accession).to_owned(),
                    category: MicrobialCategory::from_u32(t.category),
                    indexed_kmers: t.indexed_kmers,
                })
                .collect();
            let view = MicrobialPanelView {
                k: a.microbial_k(),
                stride_shift: a.microbial_stride_shift(),
                taxa,
                kmers: a.microbial_kmers(),
            };
            MicrobialScreenIndex::new(Some(view), |_, _| None)
        });

    let fp_panel_ref: Option<&dyn FingerprintPanel> = fp_adapter
        .as_ref()
        .map(|a| a as &dyn FingerprintPanel);

    let panels = FastqQcExternalPanels {
        fp_panel: fp_panel_ref,
        microbial_index: ext_micro.as_ref(),
    };

    // Construct scanner ONCE (reused across all N samples in `--batch` mode!)
    let scanner = FastqQcScanner::new(panels, cli.min_bq);
    let builtin_fp = builtin_depmap_panel();
    let active_panel_snps = fp_panel_ref
        .filter(|e| e.num_snps() >= builtin_fp.num_snps())
        .map(|e| e.num_snps())
        .unwrap_or_else(|| builtin_fp.num_snps());
    let active_panel_lines = fp_panel_ref
        .filter(|e| e.num_snps() >= builtin_fp.num_snps())
        .map(|e| e.num_cell_lines())
        .unwrap_or_else(|| builtin_fp.num_cell_lines());
    let active_micro_taxa = ext_micro
        .as_ref()
        .map(|m| m.num_taxa())
        .unwrap_or_else(|| builtin_microbial_screen().num_taxa());

    // Batch manifest mode (`--batch <manifest.tsv>`)
    if let Some(manifest_path) = &cli.batch {
        let jobs = parse_batch_manifest(
            manifest_path,
            &cli.out,
            cli.interleaved,
            cli.expect_line.as_deref(),
            cli.expect_sex.as_deref(),
        )?;
        let mut any_hold = false;
        let mut summary_rows: Vec<(String, &'static str, String, String, String)> =
            Vec::with_capacity(jobs.len());
        let mut json_entries: Vec<String> = Vec::new();

        for job in &jobs {
            let ts = Instant::now();
            let cfg = FastqQcConfig {
                sample_name: job.sample_name.clone(),
                max_reads: cli.max_reads,
                threads,
                min_bq: cli.min_bq,
                assay,
                ..FastqQcConfig::default()
            };
            let report = scan_fastq_qc_with_scanner(&scanner, &job.input, &cfg)?;
            let paths = write_fastq_qc_outputs(&job.out_prefix, &report, fp_panel_ref)?;
            let verdict = evaluate_verdict(
                &report,
                job.expect_line.as_deref(),
                job.expect_sex.as_deref(),
            );
            if verdict.verdict == "HOLD" {
                any_hold = true;
            }
            if cli.json {
                let jstr = format_sample_json(
                    &report,
                    &verdict,
                    active_panel_snps,
                    active_panel_lines,
                    active_micro_taxa,
                    cli.db.as_deref(),
                );
                let json_path = PathBuf::from(format!("{}.qc.json", job.out_prefix.display()));
                std::fs::write(&json_path, format!("{jstr}\n"))?;
                json_entries.push(jstr);
            }
            let top_name = report
                .fingerprint
                .top_matches
                .first()
                .map(|m| m.name.clone())
                .unwrap_or_else(|| "None".to_owned());
            summary_rows.push((
                job.sample_name.clone(),
                verdict.verdict,
                verdict.holds.join(";"),
                verdict.disclosures.join(";"),
                paths.qc_tsv.display().to_string(),
            ));
            eprintln!(
                "[genomics-qc] batch sample={} verdict={} fp={} top={} contam={:.4}({}) sex={} myco={} elapsed={:.2}s -> {}",
                report.sample_name,
                verdict.verdict,
                report.fingerprint.status.as_str(),
                top_name,
                report.fingerprint.ref_free_contam.estimated_alpha,
                report.contam_status,
                report.sex.inferred_sex,
                report.microbial.mycoplasma_status,
                ts.elapsed().as_secs_f64(),
                paths.qc_tsv.display(),
            );
        }

        let summary_path = PathBuf::from(format!("{}.batch_summary.tsv", cli.out.display()));
        if let Some(parent) = summary_path.parent() {
            if !parent.as_os_str().is_empty() {
                std::fs::create_dir_all(parent)?;
            }
        }
        {
            let mut w = BufWriter::new(File::create(&summary_path)?);
            writeln!(w, "Sample\tVerdict\tHolds\tDisclosures\tQC_TSV")?;
            for (s, v, h, d, p) in &summary_rows {
                writeln!(
                    w,
                    "{s}\t{v}\t{}\t{}\t{p}",
                    if h.is_empty() { "None" } else { h },
                    if d.is_empty() { "None" } else { d },
                )?;
            }
            w.flush()?;
        }
        if cli.json {
            let batch_json_path = PathBuf::from(format!("{}.batch.json", cli.out.display()));
            std::fs::write(
                &batch_json_path,
                format!("[\n{}\n]\n", json_entries.join(",\n")),
            )?;
        }
        eprintln!(
            "[genomics-qc] batch_done samples={} holds={} elapsed={:.2}s -> {}",
            jobs.len(),
            summary_rows.iter().filter(|r| r.1 == "HOLD").count(),
            t0.elapsed().as_secs_f64(),
            summary_path.display(),
        );
        return Ok(if cli.fail_on_hold && any_hold {
            ExitCode::from(2)
        } else {
            ExitCode::SUCCESS
        });
    }

    // Single-sample FASTQ/FASTA scan mode
    let r1 = cli
        .r1
        .ok_or("one of -1/--r1, --batch, --fp-sites, or --cohort must be provided")?;

    let sample_name = cli.sample_name.unwrap_or_else(|| {
        cli.out
            .file_name()
            .and_then(|s| s.to_str())
            .filter(|s| !s.is_empty())
            .unwrap_or("SAMPLE")
            .to_owned()
    });

    let input = if cli.interleaved {
        FastqQcInput::Interleaved(r1)
    } else if let Some(r2) = cli.r2 {
        FastqQcInput::PairedEnd { r1, r2 }
    } else {
        FastqQcInput::SingleEnd(r1)
    };

    let cfg = FastqQcConfig {
        sample_name,
        max_reads: cli.max_reads,
        threads,
        min_bq: cli.min_bq,
        assay,
        ..FastqQcConfig::default()
    };

    let passthrough_mode = if cli.passthrough_interleaved || cli.passthrough_stdout {
        Some(FastqPassthroughMode::Stdout)
    } else if let Some(r1_out) = cli.passthrough_r1 {
        Some(FastqPassthroughMode::SplitPaths {
            r1_out,
            r2_out: cli.passthrough_r2,
        })
    } else {
        None
    };

    let (report, pt_info) = if let Some(ref mode) = passthrough_mode {
        let outcome = scan_fastq_qc_passthrough_with_scanner(&scanner, &input, &cfg, mode)?;
        (
            outcome.report,
            Some((outcome.bytes_forwarded, outcome.broken_pipe)),
        )
    } else {
        (scan_fastq_qc_with_scanner(&scanner, &input, &cfg)?, None)
    };
    let paths = write_fastq_qc_outputs(&cli.out, &report, fp_panel_ref)?;
    let verdict = evaluate_verdict(
        &report,
        cli.expect_line.as_deref(),
        cli.expect_sex.as_deref(),
    );

    if cli.json {
        let json_path = PathBuf::from(format!("{}.qc.json", cli.out.display()));
        let jstr = format_sample_json(
            &report,
            &verdict,
            active_panel_snps,
            active_panel_lines,
            active_micro_taxa,
            cli.db.as_deref(),
        );
        std::fs::write(&json_path, format!("{jstr}\n"))?;
    }

    let top_match = report
        .fingerprint
        .top_matches
        .first()
        .map(|m| format!("{} (LOD={:.1})", m.name, m.lod_score))
        .unwrap_or_else(|| "None".to_owned());

    if let Some((bytes_forwarded, broken_pipe)) = pt_info {
        eprintln!(
            "[genomics-qc] sample={} verdict={} assay={} scanned={} passthrough_bytes={} broken_pipe={} fp_snps={} (mean_dp={:.1}) fp={} top={} contam={:.4}({}) sex={} myco={} vec={} micro={} elapsed={:.2}s -> {}",
            report.sample_name,
            verdict.verdict,
            report.assay_inferred.as_str(),
            report.reads_scanned,
            bytes_forwarded,
            broken_pipe,
            report.fp_covered_snps,
            report.fp_mean_dp,
            report.fingerprint.status.as_str(),
            top_match,
            report.fingerprint.ref_free_contam.estimated_alpha,
            report.contam_status,
            report.sex.inferred_sex,
            report.microbial.mycoplasma_status,
            report.vector_top_hit,
            report.microbial_top_hit,
            t0.elapsed().as_secs_f64(),
            paths.qc_tsv.display(),
        );
    } else {
        eprintln!(
            "[genomics-qc] sample={} verdict={} assay={} scanned={} resynced={} fp_snps={} (mean_dp={:.1}) fp={} top={} contam={:.4}({}) sex={} myco={} vec={} micro={} elapsed={:.2}s -> {}",
            report.sample_name,
            verdict.verdict,
            report.assay_inferred.as_str(),
            report.reads_scanned,
            report.singletons_resynced,
            report.fp_covered_snps,
            report.fp_mean_dp,
            report.fingerprint.status.as_str(),
            top_match,
            report.fingerprint.ref_free_contam.estimated_alpha,
            report.contam_status,
            report.sex.inferred_sex,
            report.microbial.mycoplasma_status,
            report.vector_top_hit,
            report.microbial_top_hit,
            t0.elapsed().as_secs_f64(),
            paths.qc_tsv.display(),
        );
    }

    Ok(if cli.fail_on_hold && verdict.verdict == "HOLD" {
        ExitCode::from(2)
    } else {
        ExitCode::SUCCESS
    })
}

fn main() -> ExitCode {
    match run() {
        Ok(code) => code,
        Err(e) => {
            eprintln!("error: {e}");
            ExitCode::FAILURE
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use genomics_qc::fastq_qc::{builtin_kmer_qc_probes, scan_fastq_qc};

    fn decode_kmer(km: u64, k: usize) -> Vec<u8> {
        const BASES: [u8; 4] = *b"ACGT";
        let mut out = vec![0u8; k];
        for (i, b) in out.iter_mut().enumerate() {
            let shift = 2 * (k - 1 - i);
            *b = BASES[((km >> shift) & 3) as usize];
        }
        out
    }

    #[test]
    fn test_offline_fp_sites_rescore_reproduces_live_scan_single_and_manifest() {
        let probes = builtin_kmer_qc_probes();
        let panel = builtin_depmap_panel();

        // Pick two well-genotyped distinct cell lines (e.g. K-562 and MCF7)
        let cl_a = (0..panel.num_cell_lines())
            .find(|&i| panel.cell_line_info(i).name == "K-562")
            .unwrap();
        let cl_b = (0..panel.num_cell_lines())
            .find(|&i| panel.cell_line_info(i).name == "MCF7")
            .unwrap();

        let mut snp_ref_alt: Vec<Option<(Vec<u8>, Vec<u8>)>> = vec![None; panel.num_snps()];
        for p in &probes.snp_probes {
            let si = p.snp_idx as usize;
            let entry = snp_ref_alt[si].get_or_insert_with(|| (Vec::new(), Vec::new()));
            if p.is_alt && entry.1.is_empty() {
                entry.1 = decode_kmer(p.canon_kmer, 25);
            } else if !p.is_alt && entry.0.is_empty() {
                entry.0 = decode_kmer(p.canon_kmer, 25);
            }
        }

        let dir = tempfile::tempdir().unwrap();
        let pure_fq = dir.path().join("pure.fq");
        let mix_fq = dir.path().join("mix.fq");
        let q25 = "I".repeat(25);

        let mut fp_pure = BufWriter::new(File::create(&pure_fq).unwrap());
        let mut fp_mix = BufWriter::new(File::create(&mix_fq).unwrap());
        let mut rid = 0usize;
        for (si, pair) in snp_ref_alt.iter().enumerate() {
            let Some((rk, ak)) = pair else {
                continue;
            };
            if rk.is_empty() || ak.is_empty() {
                continue;
            }
            let (Some(da), Some(db)) = (
                panel.cell_line_genotype(cl_a, si).dosage(),
                panel.cell_line_genotype(cl_b, si).dosage(),
            ) else {
                continue;
            };
            let dp = 40usize;
            let pure_alt = ((dp as f64) * da).round() as usize;
            let mix_alt = ((dp as f64) * (0.90 * da + 0.10 * db)).round() as usize;
            let r_str = std::str::from_utf8(rk).unwrap();
            let a_str = std::str::from_utf8(ak).unwrap();
            for k in 0..dp {
                rid += 1;
                let s_pure = if k < pure_alt { a_str } else { r_str };
                writeln!(fp_pure, "@P{rid}\n{s_pure}\n+\n{q25}").unwrap();
                let s_mix = if k < mix_alt { a_str } else { r_str };
                writeln!(fp_mix, "@M{rid}\n{s_mix}\n+\n{q25}").unwrap();
            }
        }
        fp_pure.flush().unwrap();
        fp_mix.flush().unwrap();

        let cfg_pure = FastqQcConfig {
            sample_name: "LIVE_PURE".to_owned(),
            max_reads: 0,
            threads: 2,
            min_bq: 20,
            assay: QcAssayMode::Dna,
            wave_size: 512,
        };
        let cfg_mix = FastqQcConfig {
            sample_name: "LIVE_MIX".to_owned(),
            ..cfg_pure.clone()
        };

        let live_pure = scan_fastq_qc(
            &FastqQcInput::SingleEnd(pure_fq),
            &cfg_pure,
            FastqQcExternalPanels::default(),
        )
        .unwrap();
        let live_mix = scan_fastq_qc(
            &FastqQcInput::SingleEnd(mix_fq),
            &cfg_mix,
            FastqQcExternalPanels::default(),
        )
        .unwrap();

        let pure_paths =
            write_fastq_qc_outputs(&dir.path().join("out/live_pure"), &live_pure, None).unwrap();
        let mix_paths =
            write_fastq_qc_outputs(&dir.path().join("out/live_mix"), &live_mix, None).unwrap();

        // 1. Single-file rescore (--rescore-profile auto reads sibling .qc.tsv Assay_Inferred = DNA)
        let single_out = dir.path().join("rescore_single");
        let (single_tsv, n1) = run_rescore_fp_sites(
            std::slice::from_ref(&pure_paths.fp_sites_tsv_gz),
            &single_out,
            Some("LIVE_PURE"),
            RescoreProfileMode::Auto,
            1,
            panel,
        )
        .unwrap();
        assert_eq!(n1, 1);
        assert!(single_tsv.ends_with("rescore_single.rescore.tsv"));

        // 2. Manifest rescore with 2 samples at -t 1 vs -t 4 (bit-identical)
        let manifest = dir.path().join("manifest.tsv");
        std::fs::write(
            &manifest,
            format!(
                "Sample\tPath\nLIVE_PURE\t{}\nLIVE_MIX\t{}\n",
                pure_paths.fp_sites_tsv_gz.display(),
                mix_paths.fp_sites_tsv_gz.display(),
            ),
        )
        .unwrap();

        let out_t1 = dir.path().join("rescore_t1.tsv");
        let out_t4 = dir.path().join("rescore_t4.tsv");
        let (p1, n_t1) = run_rescore_fp_sites(
            std::slice::from_ref(&manifest),
            &out_t1,
            None,
            RescoreProfileMode::Auto,
            1,
            panel,
        )
        .unwrap();
        let (p4, n_t4) = run_rescore_fp_sites(
            &[manifest],
            &out_t4,
            None,
            RescoreProfileMode::Auto,
            4,
            panel,
        )
        .unwrap();
        assert_eq!(n_t1, 2);
        assert_eq!(n_t4, 2);
        assert_eq!(p1, out_t1);
        let bytes1 = std::fs::read(&p1).unwrap();
        let bytes4 = std::fs::read(&p4).unwrap();
        assert_eq!(bytes1, bytes4, "-t 1 and -t 4 rescore outputs must be bit-identical");

        // Parse and verify exact parity with live_pure and live_mix!
        let text = String::from_utf8(bytes1).unwrap();
        let mut rows = text.lines();
        let header = rows.next().unwrap();
        assert_eq!(
            header,
            "Sample\tInput_Path\tAssay_Profile\tCovered_SNPs\tMean_DP\tFP_Status\tFP_TopMatch\tFP_TopModelID\tFP_TopLOD\tFP_RunnerUp\tFP_RunnerUpLOD\tFP_DeltaLOD\tFP_Mixture_Lines\tContam_Alpha\tContam_Status\tContam_Sites"
        );
        let mut by_sample = std::collections::BTreeMap::new();
        for line in rows {
            let cols: Vec<&str> = line.split('\t').collect();
            assert_eq!(cols.len(), 16);
            by_sample.insert(cols[0].to_owned(), cols);
        }

        let live_mix_str = live_mix
            .fingerprint
            .mixture
            .as_ref()
            .map(|m| {
                format!(
                    "{}+{}({:.1}%)",
                    m.primary_name,
                    m.contaminant_name,
                    m.alpha * 100.0
                )
            })
            .unwrap();

        let rp = &by_sample["LIVE_PURE"];
        assert_eq!(rp[2], "DNA");
        assert_eq!(rp[5], live_pure.fingerprint.status.as_str());
        assert_eq!(rp[6], live_pure.fingerprint.top_matches[0].name);
        assert_eq!(rp[12], "None");
        assert_eq!(
            rp[13],
            format!("{:.4}", live_pure.fingerprint.ref_free_contam.estimated_alpha)
        );

        let rm = &by_sample["LIVE_MIX"];
        assert_eq!(rm[2], "DNA");
        assert_eq!(rm[5], live_mix.fingerprint.status.as_str());
        assert_eq!(rm[6], live_mix.fingerprint.top_matches[0].name);
        assert_eq!(rm[12], live_mix_str);
        assert_eq!(
            rm[13],
            format!("{:.4}", live_mix.fingerprint.ref_free_contam.estimated_alpha)
        );
    }
}
