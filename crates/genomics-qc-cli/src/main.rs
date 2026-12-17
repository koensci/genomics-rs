//! Standalone zero-index, alignment-free forensic QC CLI (`genomics-qc`).

#![forbid(unsafe_code)]

use clap::Parser;
use genomics_anno::ann::MmapAnn;
use genomics_core::types::{CellLineGenotype, MicrobialCategory};
use genomics_qc::fastq_qc::{
    scan_fastq_qc, write_fastq_qc_outputs, FastqQcConfig, FastqQcExternalPanels, FastqQcInput,
    QcAssayMode,
};
use genomics_qc::fingerprint::{CellLineInfo, FingerprintPanel};
use genomics_qc::microbial::{MicrobialPanelView, MicrobialScreenIndex, MicrobialTaxonInfo};
use std::path::PathBuf;
use std::process::ExitCode;
use std::time::Instant;

/// Fast, alignment-free, zero-index forensic QC for raw FASTQ/FASTA streams.
#[derive(Parser, Debug)]
#[command(name = "genomics-qc", version, about)]
struct Cli {
    /// Input R1 (or single-end / interleaved) FASTQ/FASTA file (`.gz`/BGZF or `-` for stdin).
    #[arg(short = '1', long = "r1", required = true)]
    r1: PathBuf,

    /// Optional input R2 FASTQ/FASTA file for paired-end libraries.
    #[arg(short = '2', long = "r2", conflicts_with = "interleaved")]
    r2: Option<PathBuf>,

    /// Treat `-1/--r1` as an interleaved paired-end stream (e.g. from `sracha get ... --split interleaved`).
    #[arg(long = "interleaved", default_value_t = false)]
    interleaved: bool,

    /// Optional `.gann` / `.lann` companion annotation DB (built-in DepMap + Mycoplasma/viral/vector panels used when omitted).
    #[arg(short = 'd', long = "db")]
    db: Option<PathBuf>,

    /// Output file prefix (writes `<out>.qc.tsv`, `<out>.fp_sites.tsv.gz`, `<out>.fingerprint.tsv`, `<out>.microbial.tsv`).
    #[arg(short = 'o', long = "out", required = true)]
    out: PathBuf,

    /// Sample name emitted in output tables (defaults to basename of `-o/--out`).
    #[arg(long = "sample-name")]
    sample_name: Option<String>,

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

fn run() -> Result<(), Box<dyn std::error::Error>> {
    let t0 = Instant::now();
    let cli = Cli::parse();

    let assay = QcAssayMode::parse(&cli.assay).ok_or_else(|| {
        format!(
            "invalid --assay {:?} (expected auto, rna, or dna)",
            cli.assay
        )
    })?;

    let sample_name = cli.sample_name.unwrap_or_else(|| {
        cli.out
            .file_name()
            .and_then(|s| s.to_str())
            .filter(|s| !s.is_empty())
            .unwrap_or("SAMPLE")
            .to_owned()
    });

    let input = if cli.interleaved {
        FastqQcInput::Interleaved(cli.r1)
    } else if let Some(r2) = cli.r2 {
        FastqQcInput::PairedEnd { r1: cli.r1, r2 }
    } else {
        FastqQcInput::SingleEnd(cli.r1)
    };

    let cfg = FastqQcConfig {
        sample_name,
        max_reads: cli.max_reads,
        threads: cli.threads.max(1),
        min_bq: cli.min_bq,
        assay,
        ..FastqQcConfig::default()
    };

    // Optionally open external .gann/.lann companion DB
    let ann = match &cli.db {
        Some(path) => Some(MmapAnn::open(path)?),
        None => None,
    };

    let fp_adapter = ann
        .as_ref()
        .filter(|a| a.has_cell_lines() && !a.fp_snps().is_empty())
        .map(AnnFpAdapter);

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

    let report = scan_fastq_qc(&input, &cfg, panels)?;
    let paths = write_fastq_qc_outputs(&cli.out, &report, fp_panel_ref)?;

    let top_match = report
        .fingerprint
        .top_matches
        .first()
        .map(|m| format!("{} (LOD={:.1})", m.name, m.lod_score))
        .unwrap_or_else(|| "None".to_owned());

    eprintln!(
        "[genomics-qc] sample={} assay={} scanned={} fp_snps={} (mean_dp={:.1}) fp={} top={} contam={:.4}({}) sex={} myco={} vec={} micro={} elapsed={:.2}s -> {}",
        report.sample_name,
        report.assay_inferred.as_str(),
        report.reads_scanned,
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

    Ok(())
}

fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("error: {e}");
            ExitCode::FAILURE
        }
    }
}
