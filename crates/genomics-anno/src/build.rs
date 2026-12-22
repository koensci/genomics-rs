//! Shared pure-Rust compiler (`build_gann_from_files` / `build_gann_from_files_with_hooks`)
//! producing deterministic, 64-byte-aligned canonical **`.gann v1` (`GENANN01`)** companion
//! annotation databases for Loris, Spurfowl, and Drongo.
//!
//! Ingests openly licensed plain or gzipped reference files with zero extra crate dependencies
//! and `#![forbid(unsafe_code)]`:
//! - gnomAD SNPs (VCF or TSV, with per-allele `AF_popmax`/`AF_grpmax`/`AF` fallback)
//! - REDIportal RNA-editing sites (TSV)
//! - ClinVar pathogenic/oncogenic variants (VCF, exact-token `CLNSIG` + `ONC`)
//! - CancerHotspots / CIViC / custom hotspots (TSV)
//! - Panel-of-Normals recurrent artifact sites (VCF or TSV)
//! - Fingerprinting SNP panel (TSV)
//! - DepMap / CCLE cell-line metadata (RFC-4180 CSV or TSV) + Cellosaurus synonyms (TSV)
//! - Multi-sample cell-line genotype matrix (VCF, wide TSV, or wide CSV)
//! - Built-in GRCh38 biological masked regions + custom BED/TSV masks
//! - Pre-extracted `±20 bp` intronic splice flanks ([`RawSpliceFlank`])
//! - Human-subtracted microbial / viral / cross-species / vector k-mer panel (manifest TSV + FASTAs)
//!
//! Tool-specific index interactions (e.g., Loris `.lidx` CSG interval filtering, Spurfowl `.sidx`
//! target filtering, or `.lidx` exonic/junction k-mer subtraction) plug in cleanly via
//! [`BuildGannHooks`] without coupling `genomics-anno` to any tool-specific index crate.

use crate::ann::{
    normalize_vcf_allele, pack_microbial_entry, read_msi_pon_tsv, write_gann, CellLineGenotype,
    CellLineRecord, FpSnpRecord, GannBuffers, GannChromRecord, GnomadIndelRecord, GnomadSnpRecord,
    HotspotRecord, MaskedRegionKind, MaskedRegionRecord, MicrobialCategory, MicrobialTaxonRecord,
    MsiPonRecord, PonSiteRecord, RediSiteRecord, SpliceFlankRecord, CELLLINE_FLAG_MSI_HIGH,
    CELLLINE_SEX_UNKNOWN, CELLLINE_SEX_XX, CELLLINE_SEX_XY, FP_FLAG_3P_ENRICHED, FP_FLAG_CHRX,
    GNOMAD_FLAG_COMMON_BAF, GNOMAD_FLAG_POP_BALANCED, HOTSPOT_FLAG_CANCER_HOTSPOT,
    HOTSPOT_FLAG_CIVIC, HOTSPOT_FLAG_CLINVAR_PATH, HOTSPOT_FLAG_CUSTOM, HOTSPOT_FLAG_INDEL,
    HOTSPOT_FLAG_TSG_NMD_RESCUE, TAXON_SHARED_CROSS_SPECIES, TAXON_SHARED_MYCOPLASMA,
};
use crate::error::{AnnoError, Result};
use flate2::read::MultiGzDecoder;
use genomics_core::container::{align_up, StringPoolBuilder};
use genomics_core::seq::{
    base_to_2bit, canonical_chrom_bare, for_each_sampled_canonical_kmer, is_informative_kmer,
    mix64, ASCII_TO_2BIT,
};
use rustc_hash::{FxHashMap, FxHashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::{Path, PathBuf};

/// Default canonical k-mer length for the microbial contamination panel (`25`-mers).
pub const DEFAULT_MICROBIAL_K: u8 = 25;

/// Default log2 hash-subsampling stride for the microbial contamination panel (`3` => 1/8 = 12.5%).
pub const DEFAULT_MICROBIAL_STRIDE_SHIFT: u8 = 3;

/// Maximum REF or ALT allele length (bp) retained when indexing gnomAD indels / MNVs into section `14`
/// (prevents giant structural variants from bloating the `.gann` string pool).
pub const MAX_GNOMAD_INDEL_ALLELE_LEN: usize = 256;

/// Pre-extracted `±20 bp` intronic splice-flank input passed into [`BuildGannConfig::extra_splice_flanks`].
///
/// Downstream tools with an exon/junction index (such as Loris `.lidx` + genome FASTA) extract
/// outward transcript-sense intronic flank sequences and pass them here so `build_gann_from_files`
/// can pack, remap, sort, deduplicate, and index them into `.gann v1`.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct RawSpliceFlank {
    /// Chromosome name (any UCSC or Ensembl form; canonicalized automatically).
    pub chrom: String,
    /// 1-based genomic coordinate of the first intronic base (`+1` donor or `-1` acceptor).
    pub intron_pos: u32,
    /// `true` for `+`-strand genes, `false` for `-`-strand genes.
    pub is_pos_strand: bool,
    /// `true` for 5' splice donor flank, `false` for 3' splice acceptor flank.
    pub is_donor: bool,
    /// Up to 20 outward transcript-sense ACGT bases (`>= 10` clean bases required to pack).
    pub outward_sense_seq: Vec<u8>,
}

/// Configuration for [`build_gann_from_files`] and [`build_gann_from_files_with_hooks`].
#[derive(Clone, Debug)]
pub struct BuildGannConfig {
    /// Optional human reference genome FASTA (plain or `.fa.gz`) used to subtract human-colliding
    /// k-mers from the microbial contamination panel (viral decoy contigs like `chrEBV` are skipped).
    pub fasta_path: Option<PathBuf>,
    /// Optional human GTF2.2 annotation (plain or `.gtf.gz`) paired with `fasta_path` to subtract
    /// spliced exon–exon junctions, 3'-end poly(A) junctions, and 1-bp Hamming exonic/spliced
    /// human neighbors against `CrossSpecies` taxa (`Mus_musculus`, `Drosophila_melanogaster`).
    pub gtf_path: Option<PathBuf>,
    /// Optional gnomAD SNP VCF or TSV (`chrom pos ref alt af_popmax`), plain or `.gz`.
    pub gnomad_path: Option<PathBuf>,
    /// Minimum allele frequency to retain a gnomAD SNP (default `1e-4`).
    pub min_gnomad_af: f32,
    /// Minimum minor allele frequency to set [`GNOMAD_FLAG_COMMON_BAF`] (default `0.01`).
    pub common_baf_min_af: f32,
    /// Maximum AF for setting [`GNOMAD_FLAG_POP_BALANCED`] (`0.05..=pop_balanced_max_af`, default `0.95`).
    pub pop_balanced_max_af: f32,
    /// Optional REDIportal RNA-editing table TSV (plain or `.gz`).
    pub rediportal_path: Option<PathBuf>,
    /// Optional ClinVar pathogenic/oncogenic VCF (plain or `.gz`).
    pub clinvar_path: Option<PathBuf>,
    /// Optional open-license cancer hotspots TSV (`chrom pos ref alt [gene] [label] [flags]`).
    pub hotspots_path: Option<PathBuf>,
    /// Optional Panel-of-Normals recurrent artifact VCF or TSV (`chrom pos ref alt [count]`).
    pub pon_path: Option<PathBuf>,
    /// Optional per-locus normal MSI Panel-of-Normals TSV or `.tsv.gz` (`SECTION_MSI_PON`,
    /// canonical 16-column schema matching [`crate::ann::MSI_PON_TSV_HEADER`]).
    pub msi_pon_path: Option<PathBuf>,
    /// Optional explicit fingerprinting SNP panel TSV (`chrom pos ref alt [maf] [3p_enriched]`).
    ///
    /// When omitted and `cell_lines_gt_path` is supplied, SNP loci and empirical MAFs are
    /// extracted directly from the genotype matrix.
    pub fp_snps_path: Option<PathBuf>,
    /// Optional DepMap/CCLE cell-line metadata CSV or TSV (`ModelID`, `CellLineName`, `PatientID`,
    /// `OncotreeLineage`, `Sex`, `MSIStatus`, `Synonyms`).
    pub cell_lines_meta_path: Option<PathBuf>,
    /// Optional Cellosaurus synonyms TSV (`cell_line_name \t patient_id \t synonyms`).
    pub cellosaurus_synonyms_path: Option<PathBuf>,
    /// Optional cell-line genotype matrix (multi-sample VCF `#CHROM`, wide TSV, or wide CSV).
    pub cell_lines_gt_path: Option<PathBuf>,
    /// Optional custom masked regions BED or TSV (`chrom start end [label] [kind]`).
    pub masked_regions_path: Option<PathBuf>,
    /// Treat `start` in `masked_regions_path` as 0-based half-open BED (`start + 1..=end`, default `false`).
    pub masked_regions_0based: bool,
    /// Include built-in GRCh38 canonical biological masked regions (HLA, Ig/TCR, imprinted loci; default `true`).
    pub include_builtin_grch38_masks: bool,
    /// Purge any fingerprint SNP that overlaps an ingested REDIportal RNA-editing site (default `true`).
    pub purge_editing_fp_snps: bool,
    /// Optional microbial / viral / cross-species / vector panel manifest TSV
    /// (`Name \t Category \t Accession \t Fasta_Path`).
    pub microbial_manifest_path: Option<PathBuf>,
    /// Canonical k-mer length for the microbial panel (`15..=25`, default `25`).
    pub microbial_k: u8,
    /// Log2 hash-subsampling stride for the microbial panel (`0..=12`, default `3` => stride 8).
    pub microbial_stride_shift: u8,
    /// Require `fasta_path` to be set whenever `microbial_manifest_path` is provided (default `false`).
    pub require_fasta_for_microbial: bool,
    /// Optional extra chromosome names to pre-register in the chromosome directory even if empty.
    pub extra_chroms: Vec<String>,
    /// Optional pre-extracted `±20 bp` intronic splice flanks to include in the `SpliceFlanks` section.
    pub extra_splice_flanks: Vec<RawSpliceFlank>,
}

impl Default for BuildGannConfig {
    fn default() -> Self {
        Self {
            fasta_path: None,
            gtf_path: None,
            gnomad_path: None,
            min_gnomad_af: 1e-4,
            common_baf_min_af: 0.01,
            pop_balanced_max_af: 0.95,
            rediportal_path: None,
            clinvar_path: None,
            hotspots_path: None,
            pon_path: None,
            msi_pon_path: None,
            fp_snps_path: None,
            cell_lines_meta_path: None,
            cellosaurus_synonyms_path: None,
            cell_lines_gt_path: None,
            masked_regions_path: None,
            masked_regions_0based: false,
            include_builtin_grch38_masks: true,
            purge_editing_fp_snps: true,
            microbial_manifest_path: None,
            microbial_k: DEFAULT_MICROBIAL_K,
            microbial_stride_shift: DEFAULT_MICROBIAL_STRIDE_SHIFT,
            require_fasta_for_microbial: false,
            extra_chroms: Vec::new(),
            extra_splice_flanks: Vec::new(),
        }
    }
}

/// Coordinate filter callback `(bare_canonical_chrom, pos_1based) -> bool` used by
/// [`BuildGannHooks::locus_filter`].
pub type LocusFilterFn<'a> = &'a (dyn Fn(&str, u32) -> bool + Sync);

/// Sequence emitter callback streaming extra human DNA slices into microbial human-kmer
/// subtraction via [`BuildGannHooks::extra_human_kmer_seqs`].
pub type ExtraHumanSeqsFn<'a> = &'a mut dyn FnMut(&mut dyn FnMut(&[u8]));

/// Optional tool-specific callbacks passed to [`build_gann_from_files_with_hooks`].
///
/// Allows downstream tools (`Loris`, `Spurfowl`, `Drongo`) to plug in index-specific interval
/// filtering or extra human sequence subtraction without adding index crate dependencies here.
#[derive(Default)]
pub struct BuildGannHooks<'a> {
    /// Optional coordinate filter `(bare_canonical_chrom, pos_1based) -> bool` applied to
    /// gnomAD and REDIportal ingestion (e.g., `.lidx` CSG intervals or `.sidx` target panels).
    pub locus_filter: Option<LocusFilterFn<'a>>,
    /// Optional emitter streaming additional human DNA sequences (e.g., `.lidx` exonic and
    /// annotated exon-exon junction sequences) into microbial human-kmer subtraction.
    pub extra_human_kmer_seqs: Option<ExtraHumanSeqsFn<'a>>,
}

/// Build statistics returned by [`build_gann_from_files`] and [`build_gann_from_files_with_hooks`].
#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub struct BuildGannStats {
    pub num_chroms: usize,
    pub num_gnomad_snps: usize,
    pub num_gnomad_indels: usize,
    pub num_common_baf_snps: usize,
    pub num_redi_sites: usize,
    pub num_hotspots: usize,
    pub num_pon_sites: usize,
    pub num_fp_snps: usize,
    pub num_fp_snps_purged_editing: usize,
    pub num_cell_lines: usize,
    pub num_masked_regions: usize,
    pub num_splice_flanks: usize,
    pub num_microbial_taxa: usize,
    pub num_microbial_kmers: usize,
    pub num_microbial_kmers_subtracted_human: usize,
    pub num_msi_pon_loci: usize,
    pub file_size_bytes: u64,
}

/// Canonical GRCh38 biological monoallelic & highly polymorphic masked regions
/// (`(chrom, start_1based, end_1based, kind, label)`).
pub fn builtin_grch38_masked_regions(
) -> &'static [(&'static str, u32, u32, MaskedRegionKind, &'static str)] {
    &[
        ("chr2", 88_857_361, 90_235_368, MaskedRegionKind::IgTcr, "IGK"),
        (
            "chr6",
            28_510_120,
            33_480_577,
            MaskedRegionKind::Hla,
            "HLA_6p21",
        ),
        (
            "chr6",
            143_900_000,
            144_200_000,
            MaskedRegionKind::Imprinted,
            "PLAGL1_6q24",
        ),
        ("chr7", 38_240_024, 38_368_055, MaskedRegionKind::IgTcr, "TRG"),
        (
            "chr7",
            130_400_000,
            130_700_000,
            MaskedRegionKind::Imprinted,
            "MEST_7q32",
        ),
        (
            "chr7",
            142_299_011,
            142_813_287,
            MaskedRegionKind::IgTcr,
            "TRB",
        ),
        (
            "chr11",
            1_900_000,
            3_000_000,
            MaskedRegionKind::Imprinted,
            "H19_IGF2_KCNQ1_11p15",
        ),
        (
            "chr14",
            21_621_904,
            22_552_132,
            MaskedRegionKind::IgTcr,
            "TRA_TRD",
        ),
        (
            "chr14",
            100_600_000,
            101_200_000,
            MaskedRegionKind::Imprinted,
            "DLK1_MEG3_14q32",
        ),
        (
            "chr14",
            105_586_437,
            106_879_844,
            MaskedRegionKind::IgTcr,
            "IGH",
        ),
        (
            "chr15",
            23_500_000,
            25_800_000,
            MaskedRegionKind::Imprinted,
            "SNRPN_UBE3A_15q11_13",
        ),
        (
            "chr20",
            58_800_000,
            59_000_000,
            MaskedRegionKind::Imprinted,
            "GNAS_20q13",
        ),
        (
            "chr22",
            22_026_076,
            22_922_913,
            MaskedRegionKind::IgTcr,
            "IGL",
        ),
    ]
}

/// Stream records from a plain or gzipped FASTA file one contig at a time.
///
/// Invokes `f(contig_name, seq_bytes)` where `contig_name` is the first whitespace-delimited
/// token following `>` and `seq_bytes` is the concatenated line sequence without line endings.
pub fn for_each_fasta_record(
    path: &Path,
    mut f: impl FnMut(&str, &[u8]) -> Result<()>,
) -> Result<()> {
    let mut rdr = open_text_reader(path)?;
    let mut line = String::new();
    let mut cur_name: Option<String> = None;
    let mut seq_buf: Vec<u8> = Vec::with_capacity(256 * 1024);
    let mut first = true;

    while rdr
        .read_line(&mut line)
        .map_err(|e| AnnoError::io_path(path, e))?
        > 0
    {
        let raw = line.trim_end_matches(['\r', '\n']);
        let s = if first {
            first = false;
            strip_bom(raw)
        } else {
            raw
        };
        if let Some(hdr) = s.strip_prefix('>') {
            if let Some(name) = cur_name.take() {
                f(&name, &seq_buf)?;
                seq_buf.clear();
            }
            let cname = hdr.split_whitespace().next().unwrap_or("").to_owned();
            cur_name = Some(cname);
        } else if cur_name.is_some() {
            let trimmed = s.trim();
            if !trimmed.is_empty() {
                seq_buf.extend_from_slice(trimmed.as_bytes());
            }
        }
        line.clear();
    }

    if let Some(name) = cur_name.take() {
        f(&name, &seq_buf)?;
    }
    Ok(())
}

/// Compile open-license annotation, cell-line fingerprinting, PoN, and microbial screening files
/// into a canonical `.gann v1` (`GENANN01`) database without tool-specific index hooks.
pub fn build_gann_from_files(out_path: &Path, cfg: &BuildGannConfig) -> Result<BuildGannStats> {
    build_gann_from_files_with_hooks(out_path, cfg, BuildGannHooks::default())
}

/// Compile open-license annotation, cell-line fingerprinting, PoN, and microbial screening files
/// into a canonical `.gann v1` (`GENANN01`) database with optional tool-specific [`BuildGannHooks`].
pub fn build_gann_from_files_with_hooks(
    out_path: &Path,
    cfg: &BuildGannConfig,
    hooks: BuildGannHooks<'_>,
) -> Result<BuildGannStats> {
    let mut chroms = ChromRegistry::new();
    for c in &cfg.extra_chroms {
        if !c.trim().is_empty() {
            chroms.get_or_insert(c);
        }
    }

    let mut gnomad_snps: Vec<GnomadSnpRecord> = Vec::new();
    let mut raw_gnomad_indels: Vec<RawGnomadIndel> = Vec::new();
    let mut redi_sites: Vec<RediSiteRecord> = Vec::new();
    let mut raw_hotspots: Vec<RawHotspot> = Vec::new();
    let mut raw_pon: Vec<RawPonSite> = Vec::new();
    let mut msi_pon: Vec<MsiPonRecord> = Vec::new();
    let mut fp_snps: Vec<FpSnpRecord> = Vec::new();
    let mut raw_masks: Vec<RawMaskedRegion> = Vec::new();
    let mut splice_flanks: Vec<SpliceFlankRecord> = Vec::new();

    if let Some(ref p) = cfg.gnomad_path {
        ingest_gnomad(
            p,
            cfg,
            hooks.locus_filter,
            &mut chroms,
            &mut gnomad_snps,
            &mut raw_gnomad_indels,
        )?;
    }
    if let Some(ref p) = cfg.rediportal_path {
        ingest_rediportal(p, hooks.locus_filter, &mut chroms, &mut redi_sites)?;
    }
    if let Some(ref p) = cfg.clinvar_path {
        ingest_clinvar(p, &mut chroms, &mut raw_hotspots)?;
    }
    if let Some(ref p) = cfg.hotspots_path {
        ingest_hotspots_tsv(p, &mut chroms, &mut raw_hotspots)?;
    }
    if let Some(ref p) = cfg.pon_path {
        ingest_pon(p, &mut chroms, &mut raw_pon)?;
    }
    if let Some(ref p) = cfg.msi_pon_path {
        for entry in read_msi_pon_tsv(p)? {
            let cid = chroms.get_or_insert(&entry.chrom);
            msi_pon.push(MsiPonRecord::from_entry(cid, &entry));
        }
    }

    let fp_locked = if let Some(ref p) = cfg.fp_snps_path {
        ingest_fp_snps_tsv(p, &mut chroms, &mut fp_snps)?;
        true
    } else {
        false
    };

    let mut meta_map = if let Some(ref p) = cfg.cell_lines_meta_path {
        ingest_depmap_meta(p)?
    } else {
        FxHashMap::default()
    };
    if let Some(ref p) = cfg.cellosaurus_synonyms_path {
        apply_cellosaurus_synonyms(p, &mut meta_map)?;
    }

    let (sample_ids, mut per_sample_gts) = if let Some(ref p) = cfg.cell_lines_gt_path {
        ingest_cell_line_genotypes(p, &mut chroms, &mut fp_snps, fp_locked)?
    } else {
        (Vec::new(), Vec::new())
    };

    for rf in &cfg.extra_splice_flanks {
        let cid = chroms.get_or_insert(&rf.chrom);
        if let Some(rec) = SpliceFlankRecord::new(
            cid,
            rf.intron_pos,
            rf.is_pos_strand,
            rf.is_donor,
            &rf.outward_sense_seq,
        ) {
            splice_flanks.push(rec);
        }
    }

    if cfg.include_builtin_grch38_masks {
        for &(ch, s, e, kind, lbl) in builtin_grch38_masked_regions() {
            raw_masks.push(RawMaskedRegion {
                chrom_id: chroms.get_or_insert(ch),
                start: s,
                end: e,
                kind: kind.to_gann_u32(),
                label: lbl.to_owned(),
            });
        }
    }
    if let Some(ref p) = cfg.masked_regions_path {
        ingest_masked_regions(p, cfg.masked_regions_0based, &mut chroms, &mut raw_masks)?;
    }

    // Purge any fingerprint SNPs colliding with REDIportal RNA-editing sites.
    let mut purged_editing = 0usize;
    if cfg.purge_editing_fp_snps && !redi_sites.is_empty() && !fp_snps.is_empty() {
        let redi_set: FxHashSet<(u32, u32)> =
            redi_sites.iter().map(|r| (r.chrom_id, r.pos)).collect();
        let mut keep_indices = Vec::with_capacity(fp_snps.len());
        for (i, s) in fp_snps.iter().enumerate() {
            if redi_set.contains(&(s.chrom_id, s.pos)) {
                purged_editing += 1;
            } else {
                keep_indices.push(i);
            }
        }
        if purged_editing > 0 {
            fp_snps = keep_indices.iter().map(|&i| fp_snps[i]).collect();
            for gts in &mut per_sample_gts {
                *gts = keep_indices.iter().map(|&i| gts[i]).collect();
            }
        }
    }

    // Deterministic canonical chromosome ordering (lexicographic by bare canonical name).
    let mut chrom_order: Vec<usize> = (0..chroms.entries.len()).collect();
    chrom_order.sort_by(|&a, &b| chroms.entries[a].1.cmp(&chroms.entries[b].1));
    let mut old_to_new_chrom = vec![0u32; chroms.entries.len()];
    for (new_id, &old_id) in chrom_order.iter().enumerate() {
        old_to_new_chrom[old_id] = new_id as u32;
    }

    for r in &mut gnomad_snps {
        r.chrom_id = old_to_new_chrom[r.chrom_id as usize];
    }
    for r in &mut raw_gnomad_indels {
        r.chrom_id = old_to_new_chrom[r.chrom_id as usize];
    }
    for r in &mut redi_sites {
        r.chrom_id = old_to_new_chrom[r.chrom_id as usize];
    }
    for r in &mut raw_hotspots {
        r.chrom_id = old_to_new_chrom[r.chrom_id as usize];
    }
    for r in &mut raw_pon {
        r.chrom_id = old_to_new_chrom[r.chrom_id as usize];
    }
    for r in &mut fp_snps {
        r.chrom_id = old_to_new_chrom[r.chrom_id as usize];
    }
    for r in &mut raw_masks {
        r.chrom_id = old_to_new_chrom[r.chrom_id as usize];
    }
    for r in &mut splice_flanks {
        r.chrom_id = old_to_new_chrom[r.chrom_id as usize];
    }
    for r in &mut msi_pon {
        r.chrom_id = old_to_new_chrom[r.chrom_id as usize];
    }

    // Sort & deduplicate every chromosome-indexed track deterministically (keeping max AF on ties).
    gnomad_snps.sort_unstable_by(|a, b| {
        (a.chrom_id, a.pos, a.alleles_flags & 0x0F)
            .cmp(&(b.chrom_id, b.pos, b.alleles_flags & 0x0F))
            .then_with(|| b.af_popmax.total_cmp(&a.af_popmax))
    });
    gnomad_snps.dedup_by(|a, b| {
        a.chrom_id == b.chrom_id
            && a.pos == b.pos
            && (a.alleles_flags & 0x0F) == (b.alleles_flags & 0x0F)
    });

    raw_gnomad_indels.sort_by(|a, b| {
        (a.chrom_id, a.pos, &a.ref_seq, &a.alt_seq)
            .cmp(&(b.chrom_id, b.pos, &b.ref_seq, &b.alt_seq))
            .then_with(|| b.af_popmax.total_cmp(&a.af_popmax))
    });
    raw_gnomad_indels.dedup_by(|a, b| {
        a.chrom_id == b.chrom_id
            && a.pos == b.pos
            && a.ref_seq == b.ref_seq
            && a.alt_seq == b.alt_seq
    });

    redi_sites.sort_unstable_by_key(|r| (r.chrom_id, r.pos, r.edit_flags & 0x0F));
    redi_sites.dedup_by(|a, b| {
        a.chrom_id == b.chrom_id
            && a.pos == b.pos
            && (a.edit_flags & 0x0F) == (b.edit_flags & 0x0F)
    });

    raw_hotspots.sort_by(|a, b| {
        (
            a.chrom_id,
            a.pos,
            &a.ref_seq,
            &a.alt_seq,
            a.flags,
            &a.gene_name,
            &a.label,
        )
            .cmp(&(
                b.chrom_id,
                b.pos,
                &b.ref_seq,
                &b.alt_seq,
                b.flags,
                &b.gene_name,
                &b.label,
            ))
    });

    raw_pon.sort_by(|a, b| {
        (a.chrom_id, a.pos, &a.ref_seq, &a.alt_seq)
            .cmp(&(b.chrom_id, b.pos, &b.ref_seq, &b.alt_seq))
            .then_with(|| b.pon_count.cmp(&a.pon_count))
    });
    raw_pon.dedup_by(|a, b| {
        a.chrom_id == b.chrom_id
            && a.pos == b.pos
            && a.ref_seq == b.ref_seq
            && a.alt_seq == b.alt_seq
    });

    // Sort fp_snps while keeping cell-line genotype columns aligned.
    let mut fp_perm: Vec<usize> = (0..fp_snps.len()).collect();
    fp_perm.sort_by_key(|&i| {
        let r = fp_snps[i];
        (r.chrom_id, r.pos, r.alleles_flags & 0x0F)
    });
    let sorted_fp: Vec<FpSnpRecord> = fp_perm.iter().map(|&i| fp_snps[i]).collect();

    raw_masks.sort_by(|a, b| {
        (a.chrom_id, a.start, a.end, a.kind, &a.label)
            .cmp(&(b.chrom_id, b.start, b.end, b.kind, &b.label))
    });

    splice_flanks.sort_unstable_by_key(|r| (r.chrom_id, r.intron_pos, r.meta));
    splice_flanks.dedup_by(|a, b| {
        a.chrom_id == b.chrom_id && a.intron_pos == b.intron_pos && a.meta == b.meta
    });

    msi_pon.sort_unstable_by(|a, b| {
        (a.chrom_id, a.start_1based, a.end_1based)
            .cmp(&(b.chrom_id, b.start_1based, b.end_1based))
            .then_with(|| b.n_normals.cmp(&a.n_normals))
            .then_with(|| {
                (
                    a.motif_len,
                    a.ref_repeats,
                    a.p_ref_mean_q16,
                    a.p_ref_sd_q16,
                    a.p_del1_mean_q16,
                    a.p_del1_sd_q16,
                    a.p_del2_mean_q16,
                    a.p_del2_sd_q16,
                    a.p_del3p_mean_q16,
                    a.p_del3p_sd_q16,
                    a.p_del3p_p95_q16,
                    a.germline_poly_q16,
                )
                    .cmp(&(
                        b.motif_len,
                        b.ref_repeats,
                        b.p_ref_mean_q16,
                        b.p_ref_sd_q16,
                        b.p_del1_mean_q16,
                        b.p_del1_sd_q16,
                        b.p_del2_mean_q16,
                        b.p_del2_sd_q16,
                        b.p_del3p_mean_q16,
                        b.p_del3p_sd_q16,
                        b.p_del3p_p95_q16,
                        b.germline_poly_q16,
                    ))
            })
    });
    msi_pon.dedup_by(|a, b| {
        a.chrom_id == b.chrom_id
            && a.start_1based == b.start_1based
            && a.end_1based == b.end_1based
    });

    // Materialize string pool & records.
    let mut pool = StringPoolBuilder::new();
    let gnomad_indels: Vec<GnomadIndelRecord> = raw_gnomad_indels
        .iter()
        .map(|g| GnomadIndelRecord {
            chrom_id: g.chrom_id,
            pos: g.pos,
            ref_seq: pool.push(&g.ref_seq),
            alt_seq: pool.push(&g.alt_seq),
            af_popmax: g.af_popmax,
            flags: g.flags,
        })
        .collect();

    let hotspots: Vec<HotspotRecord> = raw_hotspots
        .iter()
        .map(|h| HotspotRecord {
            chrom_id: h.chrom_id,
            pos: h.pos,
            ref_seq: pool.push(&h.ref_seq),
            alt_seq: pool.push(&h.alt_seq),
            gene_name: pool.push(&h.gene_name),
            label: pool.push(&h.label),
            flags: h.flags,
            _pad: 0,
        })
        .collect();

    let pon_sites: Vec<PonSiteRecord> = raw_pon
        .iter()
        .map(|p| PonSiteRecord {
            chrom_id: p.chrom_id,
            pos: p.pos,
            ref_seq: pool.push(&p.ref_seq),
            alt_seq: pool.push(&p.alt_seq),
            pon_count: p.pon_count,
            _pad: 0,
        })
        .collect();

    let masked_regions: Vec<MaskedRegionRecord> = raw_masks
        .iter()
        .map(|m| MaskedRegionRecord {
            chrom_id: m.chrom_id,
            start: m.start,
            end: m.end,
            kind: m.kind,
            label: pool.push(&m.label),
        })
        .collect();

    // Pack cell-line 2-bit genotypes (4-byte aligned stride per line).
    let gt_stride_bytes = align_up(sorted_fp.len().div_ceil(4) as u64, 4) as u32;
    let mut cell_lines: Vec<CellLineRecord> = Vec::with_capacity(sample_ids.len());
    let mut cell_line_genotypes: Vec<u8> =
        Vec::with_capacity(sample_ids.len() * (gt_stride_bytes as usize));

    for (si, sid) in sample_ids.iter().enumerate() {
        let meta = meta_map.get(sid).cloned().unwrap_or_else(|| CellLineMeta {
            model_id: sid.clone(),
            name: sid.clone(),
            patient_id: sid.clone(),
            lineage: String::new(),
            synonyms: String::new(),
            flags: CELLLINE_SEX_UNKNOWN,
        });
        let gt_byte_offset = cell_line_genotypes.len() as u32;
        let mut packed = vec![0xFFu8; gt_stride_bytes as usize]; // default Missing (0b11)
        let src_gts = &per_sample_gts[si];
        for (new_idx, &old_idx) in fp_perm.iter().enumerate() {
            let gt = src_gts[old_idx] as u8;
            let byte_i = new_idx >> 2;
            let shift = (new_idx & 3) * 2;
            packed[byte_i] = (packed[byte_i] & !(0x03 << shift)) | ((gt & 0x03) << shift);
        }
        cell_line_genotypes.extend_from_slice(&packed);

        cell_lines.push(CellLineRecord::new_gann(
            pool.push(&meta.model_id),
            pool.push(&meta.name),
            pool.push(&meta.patient_id),
            pool.push(&meta.lineage),
            pool.push(&meta.synonyms),
            gt_byte_offset,
            meta.flags,
        ));
    }

    // Build per-chrom O(1) directory records across all 7 chromosome-sorted sections.
    let mut chrom_recs: Vec<GannChromRecord> = Vec::with_capacity(chrom_order.len());
    for (new_cid, &old_cid) in chrom_order.iter().enumerate() {
        let cid = new_cid as u32;
        let (ref raw_name, ref canon_name) = chroms.entries[old_cid];

        let (g_off, g_cnt) = chrom_range(&gnomad_snps, cid, |r| r.chrom_id);
        let (r_off, r_cnt) = chrom_range(&redi_sites, cid, |r| r.chrom_id);
        let (h_off, h_cnt) = chrom_range(&hotspots, cid, |r| r.chrom_id);
        let (p_off, p_cnt) = chrom_range(&pon_sites, cid, |r| r.chrom_id);
        let (f_off, f_cnt) = chrom_range(&sorted_fp, cid, |r| r.chrom_id);
        let (m_off, m_cnt) = chrom_range(&masked_regions, cid, |r| r.chrom_id);
        let (fl_off, fl_cnt) = chrom_range(&splice_flanks, cid, |r| r.chrom_id);

        chrom_recs.push(GannChromRecord {
            name: pool.push(raw_name),
            canonical_name: pool.push(canon_name),
            gnomad_offset: g_off,
            gnomad_count: g_cnt,
            redi_offset: r_off,
            redi_count: r_cnt,
            hotspot_offset: h_off,
            hotspot_count: h_cnt,
            pon_offset: p_off,
            pon_count: p_cnt,
            fp_offset: f_off,
            fp_count: f_cnt,
            mask_offset: m_off,
            mask_count: m_cnt,
            flank_offset: fl_off,
            flank_count: fl_cnt,
        });
    }

    let num_common_baf = gnomad_snps.iter().filter(|r| r.is_common_baf()).count();

    // Optional microbial / viral / cross-species / vector contamination panel.
    let microbial_k = cfg.microbial_k.clamp(15, 25);
    let microbial_stride_shift = cfg.microbial_stride_shift.min(12);
    let (microbial_taxa, microbial_kmers, microbial_subtracted) =
        if let Some(ref manifest) = cfg.microbial_manifest_path {
            if cfg.require_fasta_for_microbial && cfg.fasta_path.is_none() {
                return Err(AnnoError::InvalidAnn(
                    "reference FASTA is required with microbial manifest for human k-mer subtraction"
                        .to_owned(),
                ));
            }
            build_microbial_section(
                manifest,
                microbial_k,
                microbial_stride_shift,
                cfg.fasta_path.as_deref(),
                cfg.gtf_path.as_deref(),
                hooks.extra_human_kmer_seqs,
                &mut pool,
            )?
        } else {
            (Vec::new(), Vec::new(), 0)
        };

    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent).map_err(|e| AnnoError::io_path(parent, e))?;
        }
    }

    let bufs = GannBuffers {
        flags: 0,
        gt_stride_bytes,
        string_pool: pool.into_bytes(),
        chroms: chrom_recs,
        gnomad_snps,
        gnomad_indels,
        redi_sites,
        hotspots,
        pon_sites,
        fp_snps: sorted_fp,
        cell_lines,
        cell_line_genotypes,
        masked_regions,
        splice_flanks,
        microbial_k,
        microbial_stride_shift,
        microbial_taxa,
        microbial_kmers,
        msi_pon,
    };

    let file_size_bytes = write_gann(out_path, &bufs)?;

    Ok(BuildGannStats {
        num_chroms: bufs.chroms.len(),
        num_gnomad_snps: bufs.gnomad_snps.len(),
        num_gnomad_indels: bufs.gnomad_indels.len(),
        num_common_baf_snps: num_common_baf,
        num_redi_sites: bufs.redi_sites.len(),
        num_hotspots: bufs.hotspots.len(),
        num_pon_sites: bufs.pon_sites.len(),
        num_fp_snps: bufs.fp_snps.len(),
        num_fp_snps_purged_editing: purged_editing,
        num_cell_lines: bufs.cell_lines.len(),
        num_masked_regions: bufs.masked_regions.len(),
        num_splice_flanks: bufs.splice_flanks.len(),
        num_microbial_taxa: bufs.microbial_taxa.len(),
        num_microbial_kmers: bufs.microbial_kmers.len(),
        num_microbial_kmers_subtracted_human: microbial_subtracted,
        num_msi_pon_loci: bufs.msi_pon.len(),
        file_size_bytes,
    })
}

fn open_text_reader(path: &Path) -> Result<Box<dyn BufRead>> {
    let mut f = File::open(path).map_err(|e| AnnoError::io_path(path, e))?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic).map_err(|e| AnnoError::io_path(path, e))?;
    let is_gz = n == 2 && magic == [0x1F, 0x8B];
    drop(f);

    let f2 = File::open(path).map_err(|e| AnnoError::io_path(path, e))?;
    if is_gz {
        Ok(Box::new(BufReader::with_capacity(
            256 * 1024,
            MultiGzDecoder::new(BufReader::with_capacity(256 * 1024, f2)),
        )))
    } else {
        Ok(Box::new(BufReader::with_capacity(256 * 1024, f2)))
    }
}

#[inline]
fn strip_bom(s: &str) -> &str {
    s.strip_prefix('\u{feff}').unwrap_or(s)
}

#[inline]
fn encode_base_2bit_opt(b: u8) -> Option<u8> {
    let v = base_to_2bit(b);
    if v < 4 {
        Some(v)
    } else {
        None
    }
}

struct ChromRegistry {
    canon_to_id: FxHashMap<String, u32>,
    entries: Vec<(String, String)>,
}

impl ChromRegistry {
    fn new() -> Self {
        Self {
            canon_to_id: FxHashMap::default(),
            entries: Vec::new(),
        }
    }

    fn get_or_insert(&mut self, raw: &str) -> u32 {
        let canon = canonical_chrom_bare(raw);
        if let Some(&id) = self.canon_to_id.get(&canon) {
            return id;
        }
        let id = self.entries.len() as u32;
        self.canon_to_id.insert(canon.clone(), id);
        self.entries.push((raw.trim().to_owned(), canon));
        id
    }
}

#[derive(Clone, Debug)]
struct RawGnomadIndel {
    chrom_id: u32,
    pos: u32,
    ref_seq: String,
    alt_seq: String,
    af_popmax: f32,
    flags: u32,
}

#[derive(Clone, Debug)]
struct RawHotspot {
    chrom_id: u32,
    pos: u32,
    ref_seq: String,
    alt_seq: String,
    gene_name: String,
    label: String,
    flags: u32,
}

#[derive(Clone, Debug)]
struct RawPonSite {
    chrom_id: u32,
    pos: u32,
    ref_seq: String,
    alt_seq: String,
    pon_count: u32,
}

#[derive(Clone, Debug)]
struct RawMaskedRegion {
    chrom_id: u32,
    start: u32,
    end: u32,
    kind: u32,
    label: String,
}

#[derive(Clone, Debug, Default)]
struct CellLineMeta {
    model_id: String,
    name: String,
    patient_id: String,
    lineage: String,
    synonyms: String,
    flags: u32,
}

fn parse_info_str<'a>(info: &'a str, key: &str) -> Option<&'a str> {
    for part in info.split(';') {
        if let Some(rest) = part.strip_prefix(key) {
            if let Some(v) = rest.strip_prefix('=') {
                return Some(v);
            }
        }
    }
    None
}

#[inline]
fn is_clean_acgt_allele(seq: &[u8]) -> bool {
    !seq.is_empty() && seq.iter().all(|&b| base_to_2bit(b) < 4)
}

#[allow(clippy::too_many_arguments)]
fn push_gnomad_allele(
    raw_chrom: &str,
    canon_chrom: &str,
    pos: u32,
    ref_s: &str,
    alt_s: &str,
    af: f32,
    cfg: &BuildGannConfig,
    locus_filter: Option<LocusFilterFn<'_>>,
    chroms: &mut ChromRegistry,
    out_snps: &mut Vec<GnomadSnpRecord>,
    out_indels: &mut Vec<RawGnomadIndel>,
) {
    if !af.is_finite() || af < cfg.min_gnomad_af {
        return;
    }
    let Some((npos, nref, nalt)) = normalize_vcf_allele(pos, ref_s.as_bytes(), alt_s.as_bytes())
    else {
        return;
    };
    if !is_clean_acgt_allele(nref) || !is_clean_acgt_allele(nalt) {
        return;
    }
    if let Some(flt) = locus_filter {
        if !flt(canon_chrom, npos) {
            return;
        }
    }
    let mut flags = 0u32;
    if af >= cfg.common_baf_min_af && af <= (1.0 - cfg.common_baf_min_af) {
        flags |= GNOMAD_FLAG_COMMON_BAF;
    }
    if (0.05..=cfg.pop_balanced_max_af).contains(&af) {
        flags |= GNOMAD_FLAG_POP_BALANCED;
    }
    if nref.len() == 1 && nalt.len() == 1 {
        let (Some(ref_2b), Some(alt_2b)) =
            (encode_base_2bit_opt(nref[0]), encode_base_2bit_opt(nalt[0]))
        else {
            return;
        };
        if alt_2b == ref_2b {
            return;
        }
        let cid = chroms.get_or_insert(raw_chrom);
        out_snps.push(GnomadSnpRecord::new(cid, npos, af, ref_2b, alt_2b, flags));
    } else if nref.len() <= MAX_GNOMAD_INDEL_ALLELE_LEN && nalt.len() <= MAX_GNOMAD_INDEL_ALLELE_LEN
    {
        let cid = chroms.get_or_insert(raw_chrom);
        let ref_upper: String = nref
            .iter()
            .map(|&b| (b.to_ascii_uppercase()) as char)
            .collect();
        let alt_upper: String = nalt
            .iter()
            .map(|&b| (b.to_ascii_uppercase()) as char)
            .collect();
        out_indels.push(RawGnomadIndel {
            chrom_id: cid,
            pos: npos,
            ref_seq: ref_upper,
            alt_seq: alt_upper,
            af_popmax: af,
            flags,
        });
    }
}

fn is_iupac_dna_token(s: &str) -> bool {
    !s.is_empty()
        && s.bytes().all(|b| {
            matches!(
                b.to_ascii_uppercase(),
                b'A' | b'C'
                    | b'G'
                    | b'T'
                    | b'N'
                    | b'R'
                    | b'Y'
                    | b'M'
                    | b'K'
                    | b'S'
                    | b'W'
                    | b'B'
                    | b'D'
                    | b'H'
                    | b'V'
            )
        })
}

fn is_vcf_alt_field(s: &str) -> bool {
    if s.is_empty() || s == "." || s.parse::<f64>().is_ok() {
        return false;
    }
    s.split(',').all(|tok| {
        let t = tok.trim();
        !t.is_empty()
            && (is_iupac_dna_token(t)
                || t == "*"
                || (t.len() >= 3 && t.starts_with('<') && t.ends_with('>')))
    })
}

/// Classify a headerless row as VCF (`Some(true)`), TSV (`Some(false)`), or ambiguous (`None` —
/// defer locking `is_vcf` until an unambiguous row arrives).
fn classify_headerless_vcf_or_tsv(cols: &[&str]) -> Option<bool> {
    if cols.len() < 8 {
        return Some(false);
    }
    let col2_is_tsv_ref = is_iupac_dna_token(cols[2]) && !cols[2].eq_ignore_ascii_case("na");
    let col3_is_dna = is_iupac_dna_token(cols[3]);
    let col4_is_vcf_alt = is_vcf_alt_field(cols[4]);
    let col4_is_num = cols[4].parse::<f64>().is_ok();
    if !col2_is_tsv_ref && col3_is_dna && col4_is_vcf_alt {
        Some(true)
    } else if col2_is_tsv_ref && is_vcf_alt_field(cols[3]) && col4_is_num {
        Some(false)
    } else {
        None
    }
}

fn ingest_gnomad(
    path: &Path,
    cfg: &BuildGannConfig,
    locus_filter: Option<LocusFilterFn<'_>>,
    chroms: &mut ChromRegistry,
    out_snps: &mut Vec<GnomadSnpRecord>,
    out_indels: &mut Vec<RawGnomadIndel>,
) -> Result<()> {
    let mut rdr = open_text_reader(path)?;
    let mut line = String::new();
    let mut first = true;
    let mut is_vcf: Option<bool> = None;
    while rdr
        .read_line(&mut line)
        .map_err(|e| AnnoError::io_path(path, e))?
        > 0
    {
        let raw = line.trim_end_matches(['\r', '\n']);
        let s = if first {
            first = false;
            strip_bom(raw)
        } else {
            raw
        };
        if s.is_empty() {
            line.clear();
            continue;
        }
        if s.starts_with('#') {
            if s.starts_with("#CHROM\t") || s.starts_with("##fileformat=VCF") {
                is_vcf = Some(true);
            }
            line.clear();
            continue;
        }
        let cols: Vec<&str> = s.split('\t').collect();
        if cols.len() >= 2 && cols[1].eq_ignore_ascii_case("pos") {
            if is_vcf.is_none() {
                if cols.len() >= 8
                    && cols[3].eq_ignore_ascii_case("ref")
                    && cols[4].eq_ignore_ascii_case("alt")
                {
                    is_vcf = Some(true);
                } else if cols.len() >= 4
                    && cols[2].eq_ignore_ascii_case("ref")
                    && cols[3].eq_ignore_ascii_case("alt")
                {
                    is_vcf = Some(false);
                }
            }
            line.clear();
            continue;
        }
        let row_is_vcf = match is_vcf {
            Some(v) => v,
            None => match classify_headerless_vcf_or_tsv(&cols) {
                Some(detected) => {
                    is_vcf = Some(detected);
                    detected
                }
                None => false,
            },
        };
        if row_is_vcf && cols.len() >= 8 {
            // Standard VCF format: CHROM POS ID REF ALT QUAL FILTER INFO
            let filter = cols[6];
            if filter != "." && filter != "PASS" {
                line.clear();
                continue;
            }
            let Ok(pos) = cols[1].parse::<u32>() else {
                line.clear();
                continue;
            };
            let canon = canonical_chrom_bare(cols[0]);
            let ref_s = cols[3];
            let info = cols[7];
            let popmax_vals: Vec<&str> = parse_info_str(info, "AF_popmax")
                .map(|v| v.split(',').collect())
                .unwrap_or_default();
            let grpmax_vals: Vec<&str> = parse_info_str(info, "AF_grpmax")
                .map(|v| v.split(',').collect())
                .unwrap_or_default();
            let af_vals: Vec<&str> = parse_info_str(info, "AF")
                .map(|v| v.split(',').collect())
                .unwrap_or_default();

            let is_biallelic = !cols[4].contains(',');
            let parse_at = |vals: &[&str], ai: usize| -> Option<f32> {
                let tok = if is_biallelic {
                    vals.get(ai).or_else(|| vals.first())
                } else {
                    vals.get(ai)
                };
                tok.and_then(|v| v.parse::<f32>().ok())
                    .filter(|x| x.is_finite())
            };

            for (ai, alt_s) in cols[4].split(',').enumerate() {
                let af = parse_at(&popmax_vals, ai)
                    .or_else(|| parse_at(&grpmax_vals, ai))
                    .or_else(|| parse_at(&af_vals, ai))
                    .unwrap_or(0.0);
                push_gnomad_allele(
                    cols[0],
                    &canon,
                    pos,
                    ref_s,
                    alt_s,
                    af,
                    cfg,
                    locus_filter,
                    chroms,
                    out_snps,
                    out_indels,
                );
            }
        } else if !row_is_vcf && cols.len() >= 5 {
            // Lightweight TSV: chrom pos ref alt af_popmax [extra columns...]
            let Ok(pos) = cols[1].parse::<u32>() else {
                line.clear();
                continue;
            };
            let af = cols[4].parse::<f32>().unwrap_or(0.0);
            let canon = canonical_chrom_bare(cols[0]);
            push_gnomad_allele(
                cols[0],
                &canon,
                pos,
                cols[2],
                cols[3],
                af,
                cfg,
                locus_filter,
                chroms,
                out_snps,
                out_indels,
            );
        }
        line.clear();
    }
    Ok(())
}

fn ingest_rediportal(
    path: &Path,
    locus_filter: Option<LocusFilterFn<'_>>,
    chroms: &mut ChromRegistry,
    out: &mut Vec<RediSiteRecord>,
) -> Result<()> {
    let mut rdr = open_text_reader(path)?;
    let mut line = String::new();
    let mut first = true;
    while rdr
        .read_line(&mut line)
        .map_err(|e| AnnoError::io_path(path, e))?
        > 0
    {
        let raw = line.trim_end_matches(['\r', '\n']);
        let s = if first {
            first = false;
            strip_bom(raw)
        } else {
            raw
        };
        if s.is_empty() || s.starts_with('#') {
            line.clear();
            continue;
        }
        let cols: Vec<&str> = s.split('\t').collect();
        if cols.len() < 4
            || cols[0].eq_ignore_ascii_case("Region")
            || cols[0].eq_ignore_ascii_case("chrom")
        {
            line.clear();
            continue;
        }
        let Ok(pos) = cols[1].parse::<u32>() else {
            line.clear();
            continue;
        };
        let canon = canonical_chrom_bare(cols[0]);
        if let Some(flt) = locus_filter {
            if !flt(&canon, pos) {
                line.clear();
                continue;
            }
        }
        if cols[2].len() != 1 || cols[3].len() != 1 {
            line.clear();
            continue;
        }
        let (Some(ref_2b), Some(alt_2b)) = (
            encode_base_2bit_opt(cols[2].as_bytes()[0]),
            encode_base_2bit_opt(cols[3].as_bytes()[0]),
        ) else {
            line.clear();
            continue;
        };
        let strand_code = match cols.get(4).copied().unwrap_or("") {
            "+" => RediSiteRecord::STRAND_POS,
            "-" => RediSiteRecord::STRAND_NEG,
            _ => RediSiteRecord::STRAND_UNKNOWN,
        };
        let is_alu = cols.iter().skip(5).any(|c| {
            c.eq_ignore_ascii_case("ALU")
                || c.eq_ignore_ascii_case("true")
                || c.starts_with("Alu")
        });
        let cid = chroms.get_or_insert(cols[0]);
        out.push(RediSiteRecord::new(
            cid,
            pos,
            ref_2b,
            alt_2b,
            strand_code,
            is_alu,
        ));
        line.clear();
    }
    Ok(())
}

fn ingest_clinvar(
    path: &Path,
    chroms: &mut ChromRegistry,
    out: &mut Vec<RawHotspot>,
) -> Result<()> {
    let mut rdr = open_text_reader(path)?;
    let mut line = String::new();
    let mut first = true;
    while rdr
        .read_line(&mut line)
        .map_err(|e| AnnoError::io_path(path, e))?
        > 0
    {
        let raw = line.trim_end_matches(['\r', '\n']);
        let s = if first {
            first = false;
            strip_bom(raw)
        } else {
            raw
        };
        if s.is_empty() || s.starts_with('#') {
            line.clear();
            continue;
        }
        let cols: Vec<&str> = s.split('\t').collect();
        if cols.len() < 8 {
            line.clear();
            continue;
        }
        let Ok(pos) = cols[1].parse::<u32>() else {
            line.clear();
            continue;
        };
        let info = cols[7];
        // Match exact CLNSIG tokens (never falsely matching CLNSIGCONF conflicting-benign entries).
        let clnsig = parse_info_str(info, "CLNSIG").unwrap_or("");
        let is_path = clnsig
            .split(['|', ',', '/'])
            .any(|tok| matches!(tok.trim(), "Pathogenic" | "Likely_pathogenic"));
        let onc = parse_info_str(info, "ONC").unwrap_or("");
        let is_onc = onc
            .split(['|', ',', '/'])
            .any(|tok| matches!(tok.trim(), "Oncogenic" | "Likely_oncogenic"));
        if !is_path && !is_onc {
            line.clear();
            continue;
        }
        let gene = parse_info_str(info, "GENEINFO")
            .and_then(|g| g.split(':').next())
            .unwrap_or(".")
            .to_owned();
        let ref_seq = cols[3].to_ascii_uppercase();
        if ref_seq.is_empty() || ref_seq == "." {
            line.clear();
            continue;
        }
        let label = if is_onc && !is_path {
            onc.to_owned()
        } else {
            clnsig.to_owned()
        };
        let cid = chroms.get_or_insert(cols[0]);
        for alt_raw in cols[4].split(',') {
            let alt_seq = alt_raw.trim().to_ascii_uppercase();
            if alt_seq.is_empty() || alt_seq == "." || alt_seq == "*" {
                continue;
            }
            let mut flags = 0u32;
            if is_path {
                flags |= HOTSPOT_FLAG_CLINVAR_PATH;
            }
            if is_onc {
                flags |= HOTSPOT_FLAG_CANCER_HOTSPOT;
            }
            if ref_seq.len() != alt_seq.len() {
                flags |= HOTSPOT_FLAG_INDEL;
            }
            out.push(RawHotspot {
                chrom_id: cid,
                pos,
                ref_seq: ref_seq.clone(),
                alt_seq,
                gene_name: gene.clone(),
                label: label.clone(),
                flags,
            });
        }
        line.clear();
    }
    Ok(())
}

fn ingest_hotspots_tsv(
    path: &Path,
    chroms: &mut ChromRegistry,
    out: &mut Vec<RawHotspot>,
) -> Result<()> {
    let mut rdr = open_text_reader(path)?;
    let mut line = String::new();
    let mut first = true;
    while rdr
        .read_line(&mut line)
        .map_err(|e| AnnoError::io_path(path, e))?
        > 0
    {
        let raw = line.trim_end_matches(['\r', '\n']);
        let s = if first {
            first = false;
            strip_bom(raw)
        } else {
            raw
        };
        if s.is_empty() || s.starts_with('#') {
            line.clear();
            continue;
        }
        let cols: Vec<&str> = s.split('\t').collect();
        if cols.len() < 4 || cols[1].eq_ignore_ascii_case("pos") {
            line.clear();
            continue;
        }
        let Ok(pos) = cols[1].parse::<u32>() else {
            line.clear();
            continue;
        };
        let ref_seq = cols[2].to_ascii_uppercase();
        let alt_seq = cols[3].to_ascii_uppercase();
        let gene_name = cols.get(4).copied().unwrap_or(".").to_owned();
        let label = cols.get(5).copied().unwrap_or("Hotspot").to_owned();
        let tag_str = cols.get(6).copied().unwrap_or("");
        let mut flags = HOTSPOT_FLAG_CANCER_HOTSPOT;
        if ref_seq.len() != alt_seq.len() {
            flags |= HOTSPOT_FLAG_INDEL;
        }
        for tok in tag_str.split([',', ';', '|']) {
            let lower = tok.trim().to_ascii_lowercase();
            match lower.as_str() {
                "clinvar" => flags |= HOTSPOT_FLAG_CLINVAR_PATH,
                "civic" => flags |= HOTSPOT_FLAG_CIVIC,
                "tsg" | "nmd" | "nmd_rescue" | "tsg_nmd" | "tsg_nmd_rescue" => {
                    flags |= HOTSPOT_FLAG_TSG_NMD_RESCUE
                }
                "custom" => flags |= HOTSPOT_FLAG_CUSTOM,
                _ => {
                    if lower.contains("tsg") || lower.contains("nmd") {
                        flags |= HOTSPOT_FLAG_TSG_NMD_RESCUE;
                    }
                }
            }
        }
        let cid = chroms.get_or_insert(cols[0]);
        out.push(RawHotspot {
            chrom_id: cid,
            pos,
            ref_seq,
            alt_seq,
            gene_name,
            label,
            flags,
        });
        line.clear();
    }
    Ok(())
}

fn ingest_pon(path: &Path, chroms: &mut ChromRegistry, out: &mut Vec<RawPonSite>) -> Result<()> {
    let mut rdr = open_text_reader(path)?;
    let mut line = String::new();
    let mut first = true;
    let mut is_vcf: Option<bool> = None;
    while rdr
        .read_line(&mut line)
        .map_err(|e| AnnoError::io_path(path, e))?
        > 0
    {
        let raw = line.trim_end_matches(['\r', '\n']);
        let s = if first {
            first = false;
            strip_bom(raw)
        } else {
            raw
        };
        if s.is_empty() {
            line.clear();
            continue;
        }
        if s.starts_with('#') {
            if s.starts_with("#CHROM\t") || s.starts_with("##fileformat=VCF") {
                is_vcf = Some(true);
            }
            line.clear();
            continue;
        }
        let cols: Vec<&str> = s.split('\t').collect();
        if cols.len() < 4 || cols[1].eq_ignore_ascii_case("pos") {
            if is_vcf.is_none() && cols.len() >= 2 && cols[1].eq_ignore_ascii_case("pos") {
                if cols.len() >= 8
                    && cols[3].eq_ignore_ascii_case("ref")
                    && cols[4].eq_ignore_ascii_case("alt")
                {
                    is_vcf = Some(true);
                } else if cols.len() >= 4
                    && cols[2].eq_ignore_ascii_case("ref")
                    && cols[3].eq_ignore_ascii_case("alt")
                {
                    is_vcf = Some(false);
                }
            }
            line.clear();
            continue;
        }
        let row_is_vcf = match is_vcf {
            Some(v) => v,
            None => match classify_headerless_vcf_or_tsv(&cols) {
                Some(detected) => {
                    is_vcf = Some(detected);
                    detected
                }
                None => false,
            },
        };
        if row_is_vcf && cols.len() >= 8 {
            let Ok(pos) = cols[1].parse::<u32>() else {
                line.clear();
                continue;
            };
            let ref_seq = cols[3].to_ascii_uppercase();
            if !is_iupac_dna_token(&ref_seq) {
                line.clear();
                continue;
            }
            let pon_vals: Vec<&str> = parse_info_str(cols[7], "PON_COUNT")
                .map(|v| v.split(',').collect())
                .unwrap_or_default();
            let ac_vals: Vec<&str> = parse_info_str(cols[7], "AC")
                .map(|v| v.split(',').collect())
                .unwrap_or_default();
            let is_biallelic = !cols[4].contains(',');
            let parse_cnt = |vals: &[&str], ai: usize| -> Option<u32> {
                let tok = if is_biallelic {
                    vals.get(ai).or_else(|| vals.first())
                } else {
                    vals.get(ai)
                };
                tok.and_then(|v| v.parse::<u32>().ok())
            };
            let cid = chroms.get_or_insert(cols[0]);
            for (ai, alt_raw) in cols[4].split(',').enumerate() {
                let alt_seq = alt_raw.trim().to_ascii_uppercase();
                if !is_iupac_dna_token(&alt_seq) {
                    continue;
                }
                let pon_count = parse_cnt(&pon_vals, ai)
                    .or_else(|| parse_cnt(&ac_vals, ai))
                    .unwrap_or(2u32);
                out.push(RawPonSite {
                    chrom_id: cid,
                    pos,
                    ref_seq: ref_seq.clone(),
                    alt_seq,
                    pon_count,
                });
            }
        } else {
            let Ok(pos) = cols[1].parse::<u32>() else {
                line.clear();
                continue;
            };
            let ref_seq = cols[2].to_ascii_uppercase();
            if !is_iupac_dna_token(&ref_seq) {
                line.clear();
                continue;
            }
            let pon_count = cols
                .get(4)
                .and_then(|v| v.parse::<u32>().ok())
                .unwrap_or(2u32);
            let cid = chroms.get_or_insert(cols[0]);
            for alt_raw in cols[3].split(',') {
                let alt_seq = alt_raw.trim().to_ascii_uppercase();
                if !is_iupac_dna_token(&alt_seq) {
                    continue;
                }
                out.push(RawPonSite {
                    chrom_id: cid,
                    pos,
                    ref_seq: ref_seq.clone(),
                    alt_seq,
                    pon_count,
                });
            }
        }
        line.clear();
    }
    Ok(())
}

/// Split an RFC-4180 CSV line respecting double-quoted fields and `""` escapes.
fn split_csv_line(line: &str) -> Vec<String> {
    let mut fields = Vec::new();
    let mut cur = String::new();
    let mut in_quotes = false;
    let mut chars = line.chars().peekable();
    while let Some(ch) = chars.next() {
        match ch {
            '"' => {
                if in_quotes && chars.peek() == Some(&'"') {
                    cur.push('"');
                    chars.next();
                } else {
                    in_quotes = !in_quotes;
                }
            }
            ',' if !in_quotes => {
                fields.push(std::mem::take(&mut cur));
            }
            _ => cur.push(ch),
        }
    }
    fields.push(cur);
    fields
}

fn ingest_depmap_meta(path: &Path) -> Result<FxHashMap<String, CellLineMeta>> {
    let mut rdr = open_text_reader(path)?;
    let mut header_line = String::new();
    if rdr
        .read_line(&mut header_line)
        .map_err(|e| AnnoError::io_path(path, e))?
        == 0
    {
        return Ok(FxHashMap::default());
    }
    let header_trimmed = strip_bom(header_line.trim_end_matches(['\r', '\n']));
    let is_tsv = header_trimmed.contains('\t');
    let headers: Vec<String> = if is_tsv {
        header_trimmed
            .split('\t')
            .map(|s| s.trim().trim_matches('"').to_owned())
            .collect()
    } else {
        split_csv_line(header_trimmed)
    };

    let find_col = |names: &[&str]| -> Option<usize> {
        headers
            .iter()
            .position(|h| names.iter().any(|n| h.eq_ignore_ascii_case(n)))
    };

    let idx_model = find_col(&["ModelID", "DepMap_ID", "model_id", "sample_id"]).unwrap_or(0);
    let idx_name = find_col(&[
        "CellLineName",
        "StrippedCellLineName",
        "cell_line_name",
        "cell_line",
        "name",
    ]);
    let idx_patient = find_col(&["PatientID", "patient_id", "donor_id"]);
    let idx_lineage = find_col(&["OncotreeLineage", "lineage", "primary_disease"]);
    let idx_sex = find_col(&["Sex", "sex"]);
    let idx_msi = find_col(&["MSIStatus", "msi_status", "MSI"]);
    let idx_syn = find_col(&["Synonyms", "synonyms"]);

    let mut map = FxHashMap::default();
    let mut line = String::new();
    while rdr
        .read_line(&mut line)
        .map_err(|e| AnnoError::io_path(path, e))?
        > 0
    {
        let trimmed = line.trim_end_matches(['\r', '\n']);
        if trimmed.is_empty() {
            line.clear();
            continue;
        }
        let cols: Vec<String> = if is_tsv {
            trimmed
                .split('\t')
                .map(|s| s.trim().trim_matches('"').to_owned())
                .collect()
        } else {
            split_csv_line(trimmed)
        };
        let Some(model_id) = cols.get(idx_model).filter(|s| !s.is_empty()) else {
            line.clear();
            continue;
        };
        let name = idx_name
            .and_then(|i| cols.get(i))
            .filter(|s| !s.is_empty())
            .cloned()
            .unwrap_or_else(|| model_id.clone());
        let patient_id = idx_patient
            .and_then(|i| cols.get(i))
            .filter(|s| !s.is_empty())
            .cloned()
            .unwrap_or_else(|| model_id.clone());
        let lineage = idx_lineage
            .and_then(|i| cols.get(i))
            .cloned()
            .unwrap_or_default();
        let synonyms = idx_syn
            .and_then(|i| cols.get(i))
            .cloned()
            .unwrap_or_default();
        let mut flags = match idx_sex
            .and_then(|i| cols.get(i))
            .map(|s| s.trim().to_ascii_lowercase())
            .as_deref()
        {
            Some("female" | "f" | "xx") => CELLLINE_SEX_XX,
            Some("male" | "m" | "xy") => CELLLINE_SEX_XY,
            _ => CELLLINE_SEX_UNKNOWN,
        };
        if let Some(msi) = idx_msi.and_then(|i| cols.get(i)) {
            if msi.eq_ignore_ascii_case("MSI-H")
                || msi.eq_ignore_ascii_case("MSI")
                || msi.eq_ignore_ascii_case("high")
                || msi.eq_ignore_ascii_case("true")
            {
                flags |= CELLLINE_FLAG_MSI_HIGH;
            }
        }
        let meta = CellLineMeta {
            model_id: model_id.clone(),
            name: name.clone(),
            patient_id,
            lineage,
            synonyms,
            flags,
        };
        map.insert(model_id.clone(), meta.clone());
        if name != *model_id {
            map.entry(name).or_insert(meta);
        }
        line.clear();
    }
    Ok(map)
}

fn apply_cellosaurus_synonyms(
    path: &Path,
    meta_map: &mut FxHashMap<String, CellLineMeta>,
) -> Result<()> {
    let mut rdr = open_text_reader(path)?;
    let mut line = String::new();
    let mut first = true;
    while rdr
        .read_line(&mut line)
        .map_err(|e| AnnoError::io_path(path, e))?
        > 0
    {
        let raw = line.trim_end_matches(['\r', '\n']);
        let s = if first {
            first = false;
            strip_bom(raw)
        } else {
            raw
        };
        if s.is_empty() || s.starts_with('#') {
            line.clear();
            continue;
        }
        let cols: Vec<&str> = s.split('\t').collect();
        if cols.len() < 3 || cols[0].eq_ignore_ascii_case("cell_line_name") {
            line.clear();
            continue;
        }
        let key = cols[0].trim();
        let patient_cluster = cols[1].trim();
        let syns = cols[2].trim();
        for m in meta_map.values_mut() {
            if m.name.eq_ignore_ascii_case(key) || m.model_id.eq_ignore_ascii_case(key) {
                if !patient_cluster.is_empty() {
                    m.patient_id = patient_cluster.to_owned();
                }
                if !syns.is_empty() {
                    if m.synonyms.is_empty() {
                        m.synonyms = syns.to_owned();
                    } else {
                        m.synonyms.push(';');
                        m.synonyms.push_str(syns);
                    }
                }
            }
        }
        line.clear();
    }
    Ok(())
}

fn parse_gt_token(tok: &str) -> CellLineGenotype {
    let gt = tok.split(':').next().unwrap_or(tok).trim();
    match gt {
        "0" | "0/0" | "0|0" => CellLineGenotype::HomRef,
        "1" | "0/1" | "1/0" | "0|1" | "1|0" => CellLineGenotype::Het,
        "2" | "1/1" | "1|1" => CellLineGenotype::HomAlt,
        _ => CellLineGenotype::Missing,
    }
}

fn ingest_fp_snps_tsv(
    path: &Path,
    chroms: &mut ChromRegistry,
    out: &mut Vec<FpSnpRecord>,
) -> Result<()> {
    let mut rdr = open_text_reader(path)?;
    let mut line = String::new();
    let mut first = true;
    let mut seen: FxHashSet<(u32, u32, u8, u8)> = FxHashSet::default();
    while rdr
        .read_line(&mut line)
        .map_err(|e| AnnoError::io_path(path, e))?
        > 0
    {
        let raw = line.trim_end_matches(['\r', '\n']);
        let s = if first {
            first = false;
            strip_bom(raw)
        } else {
            raw
        };
        if s.is_empty() || s.starts_with('#') {
            line.clear();
            continue;
        }
        let cols: Vec<&str> = s.split('\t').collect();
        if cols.len() < 4 || cols[1].eq_ignore_ascii_case("pos") {
            line.clear();
            continue;
        }
        let Ok(pos) = cols[1].parse::<u32>() else {
            line.clear();
            continue;
        };
        if cols[2].len() != 1 || cols[3].len() != 1 {
            line.clear();
            continue;
        }
        let (Some(ref_2b), Some(alt_2b)) = (
            encode_base_2bit_opt(cols[2].as_bytes()[0]),
            encode_base_2bit_opt(cols[3].as_bytes()[0]),
        ) else {
            line.clear();
            continue;
        };
        if ref_2b == alt_2b {
            line.clear();
            continue;
        }
        let maf = cols
            .get(4)
            .and_then(|v| v.parse::<f32>().ok())
            .filter(|v| v.is_finite())
            .unwrap_or(0.35);
        let canon = canonical_chrom_bare(cols[0]);
        let mut flags = 0u32;
        if canon == "X" {
            flags |= FP_FLAG_CHRX;
        }
        if cols
            .get(5)
            .is_some_and(|v| v.eq_ignore_ascii_case("true") || *v == "1")
        {
            flags |= FP_FLAG_3P_ENRICHED;
        }
        let cid = chroms.get_or_insert(cols[0]);
        if seen.insert((cid, pos, ref_2b, alt_2b)) {
            out.push(FpSnpRecord::new(cid, pos, maf, ref_2b, alt_2b, flags));
        }
        line.clear();
    }
    Ok(())
}

fn ingest_cell_line_genotypes(
    path: &Path,
    chroms: &mut ChromRegistry,
    fp_snps: &mut Vec<FpSnpRecord>,
    fp_locked: bool,
) -> Result<(Vec<String>, Vec<Vec<CellLineGenotype>>)> {
    let mut rdr = open_text_reader(path)?;
    let mut line = String::new();
    let mut first = true;
    let mut sample_ids: Vec<String> = Vec::new();
    let mut is_vcf = false;
    let mut is_csv = false;

    let mut fp_index: FxHashMap<(u32, u32, u8, u8), usize> = FxHashMap::default();
    if fp_locked {
        for (i, s) in fp_snps.iter().enumerate() {
            fp_index.insert((s.chrom_id, s.pos, s.ref_base(), s.alt_base()), i);
        }
    }

    let mut per_sample_gts: Vec<Vec<CellLineGenotype>> = Vec::new();

    while rdr
        .read_line(&mut line)
        .map_err(|e| AnnoError::io_path(path, e))?
        > 0
    {
        let raw = line.trim_end_matches(['\r', '\n']);
        let s = if first {
            first = false;
            strip_bom(raw)
        } else {
            raw
        };
        if s.is_empty() || s.starts_with("##") {
            line.clear();
            continue;
        }
        if sample_ids.is_empty() {
            if s.starts_with("#CHROM") {
                is_vcf = true;
                let cols: Vec<&str> = s.split('\t').collect();
                if cols.len() < 10 {
                    return Err(AnnoError::InvalidAnn(
                        "cell-line genotype VCF has no sample columns".to_owned(),
                    ));
                }
                sample_ids = cols[9..].iter().map(|c| c.trim().to_owned()).collect();
            } else {
                is_csv = !s.contains('\t') && s.contains(',');
                let cols: Vec<String> = if is_csv {
                    split_csv_line(s)
                } else {
                    s.split('\t').map(|c| c.trim().to_owned()).collect()
                };
                if cols.len() < 5 {
                    return Err(AnnoError::InvalidAnn(
                        "cell-line genotype matrix requires chrom,pos,ref,alt,<samples...>"
                            .to_owned(),
                    ));
                }
                sample_ids = cols[4..].to_vec();
            }
            let init_len = if fp_locked { fp_snps.len() } else { 0 };
            per_sample_gts = vec![vec![CellLineGenotype::Missing; init_len]; sample_ids.len()];
            line.clear();
            continue;
        }

        let owned_cols: Vec<String>;
        let cols_ref: Vec<&str>;
        let (raw_chrom, pos_s, ref_s, alt_s, gt_start) = if is_vcf {
            cols_ref = s.split('\t').collect();
            if cols_ref.len() < 9 + sample_ids.len() {
                line.clear();
                continue;
            }
            (cols_ref[0], cols_ref[1], cols_ref[3], cols_ref[4], 9usize)
        } else if is_csv {
            owned_cols = split_csv_line(s);
            if owned_cols.len() < 4 + sample_ids.len() {
                line.clear();
                continue;
            }
            cols_ref = owned_cols.iter().map(String::as_str).collect();
            (cols_ref[0], cols_ref[1], cols_ref[2], cols_ref[3], 4usize)
        } else {
            cols_ref = s.split('\t').collect();
            if cols_ref.len() < 4 + sample_ids.len() {
                line.clear();
                continue;
            }
            (cols_ref[0], cols_ref[1], cols_ref[2], cols_ref[3], 4usize)
        };

        let Ok(pos) = pos_s.parse::<u32>() else {
            line.clear();
            continue;
        };
        if ref_s.len() != 1 || alt_s.len() != 1 {
            line.clear();
            continue;
        }
        let (Some(ref_2b), Some(alt_2b)) = (
            encode_base_2bit_opt(ref_s.as_bytes()[0]),
            encode_base_2bit_opt(alt_s.as_bytes()[0]),
        ) else {
            line.clear();
            continue;
        };
        if ref_2b == alt_2b {
            line.clear();
            continue;
        }
        let cid = chroms.get_or_insert(raw_chrom);
        let ref_b = ref_s.as_bytes()[0].to_ascii_uppercase();
        let alt_b = alt_s.as_bytes()[0].to_ascii_uppercase();

        let snp_idx = if fp_locked {
            let Some(&idx) = fp_index.get(&(cid, pos, ref_b, alt_b)) else {
                line.clear();
                continue;
            };
            idx
        } else if let Some(&existing) = fp_index.get(&(cid, pos, ref_b, alt_b)) {
            existing
        } else {
            let mut alt_alleles = 0u32;
            let mut tot_alleles = 0u32;
            for tok in &cols_ref[gt_start..gt_start + sample_ids.len()] {
                match parse_gt_token(tok) {
                    CellLineGenotype::HomRef => tot_alleles += 2,
                    CellLineGenotype::Het => {
                        alt_alleles += 1;
                        tot_alleles += 2;
                    }
                    CellLineGenotype::HomAlt => {
                        alt_alleles += 2;
                        tot_alleles += 2;
                    }
                    CellLineGenotype::Missing => {}
                }
            }
            let af = if tot_alleles > 0 {
                (alt_alleles as f32) / (tot_alleles as f32)
            } else {
                0.5
            };
            let maf = af.min(1.0 - af);
            let mut flags = 0u32;
            if canonical_chrom_bare(raw_chrom) == "X" {
                flags |= FP_FLAG_CHRX;
            }
            let idx = fp_snps.len();
            fp_snps.push(FpSnpRecord::new(cid, pos, maf, ref_2b, alt_2b, flags));
            fp_index.insert((cid, pos, ref_b, alt_b), idx);
            for v in &mut per_sample_gts {
                v.push(CellLineGenotype::Missing);
            }
            idx
        };

        for (si, tok) in cols_ref[gt_start..gt_start + sample_ids.len()]
            .iter()
            .enumerate()
        {
            per_sample_gts[si][snp_idx] = parse_gt_token(tok);
        }
        line.clear();
    }

    Ok((sample_ids, per_sample_gts))
}

fn ingest_masked_regions(
    path: &Path,
    bed_0based: bool,
    chroms: &mut ChromRegistry,
    out: &mut Vec<RawMaskedRegion>,
) -> Result<()> {
    let mut rdr = open_text_reader(path)?;
    let mut line = String::new();
    let mut first = true;
    while rdr
        .read_line(&mut line)
        .map_err(|e| AnnoError::io_path(path, e))?
        > 0
    {
        let raw = line.trim_end_matches(['\r', '\n']);
        let s = if first {
            first = false;
            strip_bom(raw)
        } else {
            raw
        };
        if s.is_empty() || s.starts_with('#') {
            line.clear();
            continue;
        }
        let cols: Vec<&str> = s.split('\t').collect();
        if cols.len() < 3 || cols[1].eq_ignore_ascii_case("start") {
            line.clear();
            continue;
        }
        let (Ok(start_raw), Ok(end)) = (cols[1].parse::<u32>(), cols[2].parse::<u32>()) else {
            line.clear();
            continue;
        };
        let start = if bed_0based {
            if end <= start_raw {
                line.clear();
                continue;
            }
            start_raw.saturating_add(1)
        } else {
            let s1 = start_raw.max(1);
            if end < s1 {
                line.clear();
                continue;
            }
            s1
        };
        let label = cols.get(3).copied().unwrap_or("Masked").to_owned();
        let kind_src = cols.get(4).or_else(|| cols.get(3)).copied().unwrap_or("");
        let kind = MaskedRegionKind::parse_label(kind_src).to_gann_u32();
        out.push(RawMaskedRegion {
            chrom_id: chroms.get_or_insert(cols[0]),
            start,
            end,
            kind,
            label,
        });
        line.clear();
    }
    Ok(())
}

fn is_ebv_decoy_contig(cname: &str) -> bool {
    cname.eq_ignore_ascii_case("chrEBV")
        || cname.eq_ignore_ascii_case("EBV")
        || cname.starts_with("NC_007605")
        || cname.starts_with("AJ507799")
        || cname.to_ascii_uppercase().contains("EBV")
}

fn extract_gtf_attr<'a>(attrs: &'a str, key: &str) -> Option<&'a str> {
    let mut rest = attrs;
    while let Some(pos) = rest.find(key) {
        let before_ok = pos == 0
            || matches!(
                rest.as_bytes()[pos - 1],
                b' ' | b'\t' | b';'
            );
        let after = &rest[pos + key.len()..];
        if before_ok {
            let trimmed = after.trim_start_matches([' ', '\t', '=']);
            if let Some(quoted) = trimmed.strip_prefix('"') {
                if let Some(end_q) = quoted.find('"') {
                    return Some(&quoted[..end_q]);
                }
            } else {
                let end = trimmed
                    .find([';', ' ', '\t'])
                    .unwrap_or(trimmed.len());
                if end > 0 {
                    return Some(&trimmed[..end]);
                }
            }
        }
        rest = after;
    }
    None
}

type TxExonEntry = (bool, Vec<(u32, u32)>);
type ChromTranscriptExons = FxHashMap<String, Vec<TxExonEntry>>;

/// Parse exon `(start_0based, end_0based)` intervals grouped by `(canonical_chrom_bare, transcript_id)`
/// from a plain or gzipped GTF2.2 file for spliced human transcriptome subtraction.
fn parse_gtf_exons(gtf_path: &Path) -> Result<ChromTranscriptExons> {
    let mut rdr = open_text_reader(gtf_path)?;
    let mut line = String::new();
    let mut first = true;
    // Key: (bare_chrom, transcript_id) -> (is_pos_strand, Vec<(start0, end0)>)
    let mut by_tx: FxHashMap<(String, String), TxExonEntry> = FxHashMap::default();

    while rdr
        .read_line(&mut line)
        .map_err(|e| AnnoError::io_path(gtf_path, e))?
        > 0
    {
        let raw = line.trim_end_matches(['\r', '\n']);
        let s = if first {
            first = false;
            strip_bom(raw)
        } else {
            raw
        };
        if s.is_empty() || s.starts_with('#') {
            line.clear();
            continue;
        }
        let mut it = s.split('\t');
        let (
            Some(chrom),
            Some(_src),
            Some(feature),
            Some(start_s),
            Some(end_s),
            Some(_score),
            Some(strand),
            Some(_frame),
            Some(attrs),
        ) = (
            it.next(),
            it.next(),
            it.next(),
            it.next(),
            it.next(),
            it.next(),
            it.next(),
            it.next(),
            it.next(),
        )
        else {
            line.clear();
            continue;
        };
        if feature != "exon" {
            line.clear();
            continue;
        }
        let (Ok(start1), Ok(end1)) = (start_s.parse::<u32>(), end_s.parse::<u32>()) else {
            line.clear();
            continue;
        };
        if start1 == 0 || end1 < start1 {
            line.clear();
            continue;
        }
        let Some(tx_id) = extract_gtf_attr(attrs, "transcript_id") else {
            line.clear();
            continue;
        };
        let bare = canonical_chrom_bare(chrom);
        let is_pos = strand != "-";
        let entry = by_tx
            .entry((bare, tx_id.to_owned()))
            .or_insert_with(|| (is_pos, Vec::new()));
        entry.1.push((start1 - 1, end1));
        line.clear();
    }

    let mut by_chrom: ChromTranscriptExons = FxHashMap::default();
    for ((chrom, _tx_id), (is_pos, mut exons)) in by_tx {
        exons.sort_unstable();
        exons.dedup();
        if !exons.is_empty() {
            by_chrom.entry(chrom).or_default().push((is_pos, exons));
        }
    }
    for txs in by_chrom.values_mut() {
        txs.sort_unstable();
    }
    Ok(by_chrom)
}

#[inline]
fn rc_2bit(mut kmer: u64, k: usize) -> u64 {
    let mut rc = 0u64;
    for _ in 0..k {
        rc = (rc << 2) | ((kmer & 3) ^ 3);
        kmer >>= 2;
    }
    rc
}

#[inline]
fn hamming_2bit_le1(a: u64, b: u64) -> bool {
    let x = a ^ b;
    let diff_bases = (x | (x >> 1)) & 0x5555_5555_5555_5555u64;
    diff_bases.count_ones() <= 1
}

/// Exact 2-half pigeonhole 1-bp Hamming index over `CrossSpecies` canonical k-mers.
///
/// Any two `k`-mers (`15..=25`) within Hamming distance `<= 1` must match identically on either
/// their upper `hi_bits` half or their lower `lo_bits` half. Indexing both `m` and `rc(m)` per
/// canonical `CrossSpecies` k-mer guarantees 0.00% false drops and 0.00% false negatives against
/// stride-1 human spliced transcript k-mers in ~35–40 MB RAM.
struct CrossSpeciesHammingIndex {
    k: usize,
    lo_bits: u32,
    lo_mask: u64,
    hi_bitset: Vec<u64>,
    hi_bmask: u64,
    lo_bitset: Vec<u64>,
    lo_bmask: u64,
    /// `(oriented_kmer, original_canon_kmer)` sorted by `(oriented_kmer >> lo_bits, oriented_kmer)`.
    by_hi: Vec<(u64, u64)>,
    /// `(oriented_kmer, original_canon_kmer)` sorted by `(oriented_kmer & lo_mask, oriented_kmer)`.
    by_lo: Vec<(u64, u64)>,
}

impl CrossSpeciesHammingIndex {
    fn build(k: usize, xsp_canon_kmers: &[u64]) -> Option<Self> {
        if xsp_canon_kmers.is_empty() {
            return None;
        }
        let lo_bits = ((k / 2) * 2) as u32;
        let lo_mask = (1u64 << lo_bits) - 1;
        let n_oriented = xsp_canon_kmers.len().saturating_mul(2);

        let mut by_hi = Vec::with_capacity(n_oriented);
        for &m in xsp_canon_kmers {
            by_hi.push((m, m));
            let r = rc_2bit(m, k);
            if r != m {
                by_hi.push((r, m));
            }
        }
        let mut by_lo = by_hi.clone();
        by_hi.sort_unstable_by_key(|&(key, orig)| (key >> lo_bits, key, orig));
        by_lo.sort_unstable_by_key(|&(key, orig)| (key & lo_mask, key, orig));

        let hi_bits_cap = (by_hi.len().saturating_mul(16))
            .clamp(1 << 14, 1 << 26)
            .next_power_of_two();
        let lo_bits_cap = (by_lo.len().saturating_mul(16))
            .clamp(1 << 14, 1 << 24)
            .next_power_of_two();
        let hi_bmask = (hi_bits_cap as u64) - 1;
        let lo_bmask = (lo_bits_cap as u64) - 1;
        let mut hi_bitset = vec![0u64; hi_bits_cap >> 6];
        let mut lo_bitset = vec![0u64; lo_bits_cap >> 6];

        for &(key, _) in &by_hi {
            let hb = (mix64(key >> lo_bits) & hi_bmask) as usize;
            hi_bitset[hb >> 6] |= 1u64 << (hb & 63);
            let lb = (mix64(key & lo_mask) & lo_bmask) as usize;
            lo_bitset[lb >> 6] |= 1u64 << (lb & 63);
        }

        Some(Self {
            k,
            lo_bits,
            lo_mask,
            hi_bitset,
            hi_bmask,
            lo_bitset,
            lo_bmask,
            by_hi,
            by_lo,
        })
    }

    fn subtract_1bp_from_seq(
        &self,
        seq: &[u8],
        kmer_map: &mut FxHashMap<u64, u16>,
        subtracted: &mut usize,
    ) {
        if seq.len() < self.k {
            return;
        }
        let k = self.k;
        let k_mask = (1u64 << (2 * k)) - 1;
        let rc_shift = (2 * (k - 1)) as u32;
        let lo_bits = self.lo_bits;
        let lo_mask = self.lo_mask;

        let mut fwd = 0u64;
        let mut rc = 0u64;
        let mut valid = 0usize;
        for &b in seq {
            let code = ASCII_TO_2BIT[b as usize];
            if code >= 4 {
                fwd = 0;
                rc = 0;
                valid = 0;
                continue;
            }
            let c = code as u64;
            fwd = ((fwd << 2) | c) & k_mask;
            rc = (rc >> 2) | ((c ^ 3) << rc_shift);
            valid += 1;
            if valid >= k {
                let canon = fwd.min(rc);

                let hi = canon >> lo_bits;
                let hb = (mix64(hi) & self.hi_bmask) as usize;
                if (self.hi_bitset[hb >> 6] & (1u64 << (hb & 63))) != 0 {
                    let start = self.by_hi.partition_point(|&(key, _)| (key >> lo_bits) < hi);
                    for &(key, orig) in &self.by_hi[start..] {
                        if (key >> lo_bits) != hi {
                            break;
                        }
                        if hamming_2bit_le1(key, canon) && kmer_map.remove(&orig).is_some() {
                            *subtracted += 1;
                        }
                    }
                }

                let lo = canon & lo_mask;
                let lb = (mix64(lo) & self.lo_bmask) as usize;
                if (self.lo_bitset[lb >> 6] & (1u64 << (lb & 63))) != 0 {
                    let start = self.by_lo.partition_point(|&(key, _)| (key & lo_mask) < lo);
                    for &(key, orig) in &self.by_lo[start..] {
                        if (key & lo_mask) != lo {
                            break;
                        }
                        if hamming_2bit_le1(key, canon) && kmer_map.remove(&orig).is_some() {
                            *subtracted += 1;
                        }
                    }
                }
            }
        }
    }
}

fn build_microbial_section(
    manifest_path: &Path,
    k_u8: u8,
    stride_shift: u8,
    fasta_path: Option<&Path>,
    gtf_path: Option<&Path>,
    extra_human_seqs: Option<ExtraHumanSeqsFn<'_>>,
    pool: &mut StringPoolBuilder,
) -> Result<(Vec<MicrobialTaxonRecord>, Vec<u64>, usize)> {
    const TAXON_DROP: u16 = 0xFFFF;
    let k = (k_u8 as usize).clamp(15, 25);
    let stride_mask = (1u64 << (stride_shift.min(12) as u32)) - 1;

    struct ManifestEntry {
        name: String,
        category: MicrobialCategory,
        accession: String,
        fasta_path: PathBuf,
    }

    let manifest_dir = manifest_path.parent().unwrap_or_else(|| Path::new("."));
    let mut reader = open_text_reader(manifest_path)?;
    let mut line = String::new();
    let mut entries: Vec<ManifestEntry> = Vec::new();
    let mut first_line = true;

    while reader
        .read_line(&mut line)
        .map_err(|e| AnnoError::io_path(manifest_path, e))?
        > 0
    {
        let s = if first_line {
            first_line = false;
            strip_bom(&line).trim()
        } else {
            line.trim()
        };
        if s.is_empty() || s.starts_with('#') {
            line.clear();
            continue;
        }
        let cols: Vec<&str> = s.split('\t').collect();
        if cols.len() < 4 {
            line.clear();
            continue;
        }
        if cols[0].eq_ignore_ascii_case("name") || cols[0].eq_ignore_ascii_case("taxon") {
            line.clear();
            continue;
        }
        let name = cols[0].trim().to_owned();
        let category = MicrobialCategory::parse_label(cols[1]).ok_or_else(|| {
            AnnoError::InvalidAnn(format!(
                "unknown microbial category '{}' for taxon '{}'",
                cols[1].trim(),
                name
            ))
        })?;
        let accession = cols[2].trim().to_owned();
        let raw_path = PathBuf::from(cols[3].trim());
        let resolved_path = if raw_path.is_absolute() {
            raw_path
        } else {
            manifest_dir.join(raw_path)
        };
        entries.push(ManifestEntry {
            name,
            category,
            accession,
            fasta_path: resolved_path,
        });
        line.clear();
    }

    if entries.is_empty() {
        return Ok((Vec::new(), Vec::new(), 0));
    }
    if entries.len() >= TAXON_SHARED_MYCOPLASMA as usize {
        return Err(AnnoError::InvalidAnn(format!(
            "too many microbial taxa ({}; max {})",
            entries.len(),
            TAXON_SHARED_MYCOPLASMA - 1
        )));
    }

    let taxa_cats: Vec<MicrobialCategory> = entries.iter().map(|e| e.category).collect();
    let mut kmer_map: FxHashMap<u64, u16> = FxHashMap::default();

    for (tid, entry) in entries.iter().enumerate() {
        let tid_u16 = tid as u16;
        let my_cat = entry.category;
        for_each_fasta_record(&entry.fasta_path, |_cname, seq| {
            for_each_sampled_canonical_kmer(seq, k, stride_mask, |canon| {
                if !is_informative_kmer(canon, k) {
                    return;
                }
                match kmer_map.get_mut(&canon) {
                    None => {
                        kmer_map.insert(canon, tid_u16);
                    }
                    Some(slot) => {
                        let prev = *slot;
                        if prev == tid_u16 || prev == TAXON_DROP {
                            return;
                        }
                        let prev_cat = if (prev as usize) < taxa_cats.len() {
                            Some(taxa_cats[prev as usize])
                        } else if prev == my_cat.shared_taxon_code() {
                            Some(my_cat)
                        } else {
                            None
                        };
                        if prev_cat == Some(my_cat) {
                            *slot = my_cat.shared_taxon_code();
                        } else {
                            *slot = TAXON_DROP;
                        }
                    }
                }
            });
            Ok(())
        })?;
    }

    kmer_map.retain(|_, &mut v| v != TAXON_DROP);
    if kmer_map.is_empty() {
        return Ok((Vec::new(), Vec::new(), 0));
    }

    // Fast 2-probe Bloom pre-filter so scanning GRCh38 + extra sequences takes seconds.
    let target_bits = (kmer_map.len().saturating_mul(16)).clamp(1 << 19, 1 << 27);
    let bloom_bits = target_bits.next_power_of_two();
    let bloom_mask = (bloom_bits as u64) - 1;
    let mut bloom = vec![0u64; bloom_bits >> 6];
    for &kmer in kmer_map.keys() {
        let h = mix64(kmer);
        let b1 = (h & bloom_mask) as usize;
        let b2 = ((h >> 32) & bloom_mask) as usize;
        bloom[b1 >> 6] |= 1u64 << (b1 & 63);
        bloom[b2 >> 6] |= 1u64 << (b2 & 63);
    }

    // Build exact 1-bp pigeonhole Hamming index over CrossSpecies k-mers whenever spliced
    // human transcript sequences are provided (via GTF+FASTA or extra_human_kmer_seqs).
    let has_spliced_human = (gtf_path.is_some() && fasta_path.is_some()) || extra_human_seqs.is_some();
    let xsp_hamming = if has_spliced_human {
        let xsp_kmers: Vec<u64> = kmer_map
            .iter()
            .filter_map(|(&km, &tc)| {
                let is_xsp = tc == TAXON_SHARED_CROSS_SPECIES
                    || ((tc as usize) < taxa_cats.len()
                        && taxa_cats[tc as usize] == MicrobialCategory::CrossSpecies);
                is_xsp.then_some(km)
            })
            .collect();
        CrossSpeciesHammingIndex::build(k, &xsp_kmers)
    } else {
        None
    };

    let gtf_by_chrom = match (gtf_path, fasta_path) {
        (Some(gp), Some(_)) => Some(parse_gtf_exons(gp)?),
        _ => None,
    };

    let mut subtracted = 0usize;
    let subtract_exact = |seq: &[u8], kmap: &mut FxHashMap<u64, u16>, sub: &mut usize| {
        for_each_sampled_canonical_kmer(seq, k, stride_mask, |canon| {
            let h = mix64(canon);
            let b1 = (h & bloom_mask) as usize;
            if (bloom[b1 >> 6] & (1u64 << (b1 & 63))) == 0 {
                return;
            }
            let b2 = ((h >> 32) & bloom_mask) as usize;
            if (bloom[b2 >> 6] & (1u64 << (b2 & 63))) == 0 {
                return;
            }
            if kmap.remove(&canon).is_some() {
                *sub += 1;
            }
        });
    };

    if let Some(emitter) = extra_human_seqs {
        let mut on_seq = |seq: &[u8]| {
            subtract_exact(seq, &mut kmer_map, &mut subtracted);
            if let Some(ref hidx) = xsp_hamming {
                hidx.subtract_1bp_from_seq(seq, &mut kmer_map, &mut subtracted);
            }
        };
        emitter(&mut on_seq);
    }

    if let Some(fp) = fasta_path {
        let mut tx_buf: Vec<u8> = Vec::new();
        for_each_fasta_record(fp, |cname, seq| {
            if is_ebv_decoy_contig(cname) {
                return Ok(());
            }
            // 1. Exact 0-mm unspliced genomic subtraction against all taxa.
            subtract_exact(seq, &mut kmer_map, &mut subtracted);

            // 2. Spliced transcript + 3'-end poly(A) subtraction (exact 0-mm all taxa + exact
            //    1-bp Hamming subtraction against CrossSpecies taxa).
            if let Some(ref gtf_map) = gtf_by_chrom {
                let bare = canonical_chrom_bare(cname);
                if let Some(txs) = gtf_map.get(&bare) {
                    let tail_len = k.saturating_sub(1);
                    for (is_pos, exons) in txs {
                        tx_buf.clear();
                        if !is_pos {
                            // 3'-end poly(A) of a `-`-strand transcript is 5'-genomic poly(T).
                            tx_buf.resize(tail_len, b'T');
                        }
                        for &(s0, e0) in exons {
                            let s = (s0 as usize).min(seq.len());
                            let e = (e0 as usize).min(seq.len());
                            if e > s {
                                tx_buf.extend_from_slice(&seq[s..e]);
                            }
                        }
                        if *is_pos {
                            tx_buf.resize(tx_buf.len() + tail_len, b'A');
                        }
                        subtract_exact(&tx_buf, &mut kmer_map, &mut subtracted);
                        if let Some(ref hidx) = xsp_hamming {
                            hidx.subtract_1bp_from_seq(&tx_buf, &mut kmer_map, &mut subtracted);
                        }
                    }
                }
            }
            Ok(())
        })?;
    }

    let mut per_taxon_counts = vec![0u32; entries.len()];
    let mut packed: Vec<u64> = Vec::with_capacity(kmer_map.len());
    for (kmer, tcode) in kmer_map {
        if (tcode as usize) < per_taxon_counts.len() {
            per_taxon_counts[tcode as usize] = per_taxon_counts[tcode as usize].saturating_add(1);
        }
        packed.push(pack_microbial_entry(kmer, tcode));
    }
    packed.sort_unstable();

    let taxa_recs: Vec<MicrobialTaxonRecord> = entries
        .iter()
        .enumerate()
        .map(|(i, e)| MicrobialTaxonRecord {
            name: pool.push(&e.name),
            accession: pool.push(&e.accession),
            category: e.category as u32,
            indexed_kmers: per_taxon_counts[i],
        })
        .collect();

    Ok((taxa_recs, packed, subtracted))
}

fn chrom_range<T>(slice: &[T], cid: u32, key: impl Fn(&T) -> u32) -> (u32, u32) {
    let start = slice.partition_point(|x| key(x) < cid);
    let end = slice[start..].partition_point(|x| key(x) == cid) + start;
    (start as u32, (end - start) as u32)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ann::{AnnFormat, MmapAnn, GANN_MAGIC};
    use flate2::write::GzEncoder;
    use flate2::Compression;
    use std::io::Write;

    #[test]
    fn build_gann_from_files_full_pipeline_and_determinism() {
        let dir = tempfile::tempdir().unwrap();

        // 1. gnomAD VCF (gz) with multiallelic fallback + non-PASS filtered
        let gnomad_path = dir.path().join("gnomad.vcf.gz");
        {
            let f = File::create(&gnomad_path).unwrap();
            let mut gz = GzEncoder::new(f, Compression::fast());
            writeln!(gz, "##fileformat=VCFv4.2").unwrap();
            writeln!(gz, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO").unwrap();
            writeln!(gz, "chr7\t140753336\t.\tA\tG,T\t.\tPASS\tAF_popmax=0.25,.;AF=0.20,0.02").unwrap();
            writeln!(gz, "chr7\t140753999\t.\tC\tT\t.\tLowQual\tAF_popmax=0.50").unwrap();
            writeln!(gz, "chr17\t7675088\t.\tC\tT\t.\tPASS\tAF_grpmax=0.005").unwrap();
            gz.finish().unwrap();
        }

        // 2. REDIportal TSV (overlaps one FP SNP to verify editing purge!)
        let redi_path = dir.path().join("redi.tsv");
        std::fs::write(
            &redi_path,
            "Region\tPosition\tRef\tEd\tStrand\tRepeat\n\
             chr7\t100\tA\tG\t+\tAluSx\n\
             chr7\t140753400\tA\tG\t-\tNonAlu\n",
        )
        .unwrap();

        // 3. ClinVar VCF (including a CLNSIGCONF conflicting-benign entry that MUST be skipped!)
        let clinvar_path = dir.path().join("clinvar.vcf");
        std::fs::write(
            &clinvar_path,
            "##fileformat=VCFv4.2\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             chr7\t140753336\t1\tA\tT\t.\tPASS\tCLNSIG=Pathogenic;GENEINFO=BRAF:673\n\
             chr7\t140753350\t2\tC\tG\t.\tPASS\tCLNSIG=Conflicting_classifications_of_pathogenicity;CLNSIGCONF=Pathogenic(1),Benign(5);GENEINFO=BRAF:673\n",
        )
        .unwrap();

        // 4. Hotspots TSV
        let hotspots_path = dir.path().join("hotspots.tsv");
        std::fs::write(
            &hotspots_path,
            "chrom\tpos\tref\talt\tgene\tlabel\tflags\n\
             chr17\t7675088\tC\tT\tTP53\tR175H\tcivic,tsg_nmd\n",
        )
        .unwrap();

        // 5. PoN TSV
        let pon_path = dir.path().join("pon.tsv");
        std::fs::write(
            &pon_path,
            "chrom\tpos\tref\talt\tcount\n\
             chr17\t7675100\tG\tA\t12\n",
        )
        .unwrap();

        // 6. FP SNPs + DepMap CSV + Cellosaurus synonyms + wide TSV genotypes
        let fp_path = dir.path().join("fp.tsv");
        std::fs::write(
            &fp_path,
            "chrom\tpos\tref\talt\tmaf\t3p_enriched\n\
             chr7\t100\tA\tG\t0.40\tfalse\n\
             chr7\t200\tC\tT\t0.45\ttrue\n\
             chrX\t300\tG\tA\t0.35\tfalse\n",
        )
        .unwrap();

        let meta_path = dir.path().join("Model.csv");
        std::fs::write(
            &meta_path,
            "ModelID,CellLineName,PatientID,OncotreeLineage,Sex,MSIStatus,Synonyms\n\
             ACH-000001,\"A375\",PT-001,\"Skin, Melanoma\",Female,MSI-H,A-375\n\
             ACH-000002,K562,PT-002,Myeloid,Male,MSS,\n",
        )
        .unwrap();

        let cello_path = dir.path().join("cello.tsv");
        std::fs::write(&cello_path, "cell_line_name\tpatient_id\tsynonyms\nK562\tPT-K562\tK-562\n")
            .unwrap();

        let gt_path = dir.path().join("gts.tsv");
        std::fs::write(
            &gt_path,
            "chrom\tpos\tref\talt\tACH-000001\tACH-000002\n\
             chr7\t100\tA\tG\t0/0\t1/1\n\
             chr7\t200\tC\tT\t0/1\t1/1\n\
             chrX\t300\tG\tA\t1/1\t0/0\n",
        )
        .unwrap();

        // 7. Custom masked regions BED (0-based)
        let mask_path = dir.path().join("masks.bed");
        std::fs::write(&mask_path, "chr17\t1000\t2000\tMY_SEGDUP\tSegDupParalog\n").unwrap();

        // 8. Microbial manifest + FASTA + human reference FASTA (with EBV decoy preserved!)
        let micro_seq = "ACGTACGTCTAGCTAGGCTTAGCCTGAACGTAGCTGATCGTAGCTAGCTA";
        let shared_human_seq = "GCTAGCTAGCATCGATCGTAGCTAGCATCGATCGTACGATCGATCGTAGC";
        let micro_fa = dir.path().join("myco.fa");
        std::fs::write(
            &micro_fa,
            format!(">myco1\n{micro_seq}\n>shared\n{shared_human_seq}\n"),
        )
        .unwrap();
        let ebv_seq = "TTAGGCCTAGGCTAAGCTTACGATCGTTACGATCGGCTAGCTAAGCTTAC";
        let ebv_fa = dir.path().join("ebv.fa");
        std::fs::write(&ebv_fa, format!(">ebv1\n{ebv_seq}\n")).unwrap();
        let manifest_path = dir.path().join("microbial.tsv");
        std::fs::write(
            &manifest_path,
            "Name\tCategory\tAccession\tFasta_Path\n\
             Mycoplasma_hyorhinis\tMycoplasma\tNC_014448.1\tmyco.fa\n\
             EBV\tVirus\tNC_007605.1\tebv.fa\n",
        )
        .unwrap();
        let human_fa = dir.path().join("grch38.fa");
        std::fs::write(
            &human_fa,
            format!(">chr1\n{shared_human_seq}\n>chrEBV\n{ebv_seq}\n"),
        )
        .unwrap();

        let cfg = BuildGannConfig {
            fasta_path: Some(human_fa),
            gnomad_path: Some(gnomad_path),
            rediportal_path: Some(redi_path),
            clinvar_path: Some(clinvar_path),
            hotspots_path: Some(hotspots_path),
            pon_path: Some(pon_path),
            fp_snps_path: Some(fp_path),
            cell_lines_meta_path: Some(meta_path),
            cellosaurus_synonyms_path: Some(cello_path),
            cell_lines_gt_path: Some(gt_path),
            masked_regions_path: Some(mask_path),
            masked_regions_0based: true,
            include_builtin_grch38_masks: true,
            purge_editing_fp_snps: true,
            microbial_manifest_path: Some(manifest_path),
            microbial_k: 21,
            microbial_stride_shift: 0, // 100% density for tiny synthetic sequences
            require_fasta_for_microbial: true,
            extra_chroms: vec!["chrM".to_owned()],
            extra_splice_flanks: vec![RawSpliceFlank {
                chrom: "chr7".to_owned(),
                intron_pos: 140_753_337,
                is_pos_strand: true,
                is_donor: true,
                outward_sense_seq: b"GTAAGTACGTACGTAC".to_vec(),
            }],
            ..BuildGannConfig::default()
        };

        let out1 = dir.path().join("run1.gann");
        let out2 = dir.path().join("run2.gann");
        let stats1 = build_gann_from_files(&out1, &cfg).unwrap();
        let stats2 = build_gann_from_files(&out2, &cfg).unwrap();
        assert_eq!(stats1, stats2);
        // Bitwise identical output across repeated runs!
        assert_eq!(std::fs::read(&out1).unwrap(), std::fs::read(&out2).unwrap());

        assert_eq!(stats1.num_gnomad_snps, 3); // chr7 A>G (0.25), A>T (0.02), chr17 C>T (0.005)
        assert_eq!(stats1.num_common_baf_snps, 2);
        assert_eq!(stats1.num_redi_sites, 2);
        assert_eq!(stats1.num_hotspots, 2); // ClinVar Pathogenic + TP53 R175H; CLNSIGCONF skipped!
        assert_eq!(stats1.num_pon_sites, 1);
        assert_eq!(stats1.num_fp_snps, 2); // chr7:100 purged by REDIportal!
        assert_eq!(stats1.num_fp_snps_purged_editing, 1);
        assert_eq!(stats1.num_cell_lines, 2);
        assert_eq!(stats1.num_masked_regions, 14); // 13 built-in + 1 custom BED
        assert_eq!(stats1.num_splice_flanks, 1);
        assert_eq!(stats1.num_microbial_taxa, 2);
        assert!(stats1.num_microbial_kmers_subtracted_human > 0);

        let ann = MmapAnn::open(&out1).unwrap();
        ann.verify_section_crcs().unwrap();
        assert_eq!(ann.format(), AnnFormat::GannV1);
        assert_eq!(ann.magic(), GANN_MAGIC);
        assert!(ann.has_cell_lines());
        assert!(ann.has_splice_flanks());
        assert!(ann.has_microbial());
        assert!(ann.has_pon());
        assert!(ann.has_redi_sites());

        // Check chr17 custom BED mask (0-based 1000..2000 -> 1-based 1001..=2000) & lossless SegDupParalog
        let cid17 = ann
            .chrom_canonical_names()
            .iter()
            .position(|c| c == "17")
            .unwrap() as u32;
        assert!(ann.find_masked_region(cid17, 1000).is_none());
        let mr = ann.find_masked_region(cid17, 1001).unwrap();
        assert_eq!(ann.masked_region_kind(mr), MaskedRegionKind::SegDupParalog);
        assert_eq!(ann.get_str(mr.label), "MY_SEGDUP");

        // Check Cellosaurus synonym & patient cluster update on K562
        assert_eq!(ann.get_str(ann.cell_lines()[0].lineage), "Skin, Melanoma");
        assert_eq!(ann.cell_line_sex_code(0), CELLLINE_SEX_XX);
        assert!(ann.cell_line_is_msi_high(0));
        assert_eq!(ann.get_str(ann.cell_lines()[1].patient_id), "PT-K562");
        assert_eq!(ann.get_str(ann.cell_lines()[1].synonyms), "K-562");

        // Check EBV k-mers survived human subtraction because >chrEBV was skipped!
        assert!(ann.microbial_taxa()[0].indexed_kmers > 0);
        assert!(ann.microbial_taxa()[1].indexed_kmers > 0);

        // Verify extra_chroms included chrM -> canonical "MT"
        assert!(ann.chrom_canonical_names().iter().any(|c| c == "MT"));
    }

    #[test]
    fn build_gann_hooks_locus_filter_and_extra_human_kmer_subtraction() {
        let dir = tempfile::tempdir().unwrap();
        let gnomad_path = dir.path().join("gnomad.tsv");
        std::fs::write(
            &gnomad_path,
            "chrom\tpos\tref\talt\taf\n\
             chr1\t500\tA\tG\t0.25\n\
             chr1\t5000\tC\tT\t0.30\n",
        )
        .unwrap();

        let seq_drop = "ACGTAGCTGATCGATCGTAGCTGATCGAT";
        let seq_keep = "CGTAGCTAAGGCTTAGCCTGAACGTAGCTGATCGTAGCTAGCTA";
        let micro_fa = dir.path().join("micro.fa");
        std::fs::write(&micro_fa, format!(">m1\n{seq_drop}\n>m2\n{seq_keep}\n")).unwrap();
        let manifest_path = dir.path().join("m.tsv");
        std::fs::write(
            &manifest_path,
            "Name\tCategory\tAccession\tFasta_Path\nTestBact\tBacteria\tACC1\tmicro.fa\n",
        )
        .unwrap();

        let filter = |canon: &str, pos: u32| canon == "1" && pos < 1000;
        let mut extra_sub = |emit: &mut dyn FnMut(&[u8])| {
            emit(seq_drop.as_bytes());
        };

        let out = dir.path().join("hooked.gann");
        let stats = build_gann_from_files_with_hooks(
            &out,
            &BuildGannConfig {
                gnomad_path: Some(gnomad_path),
                include_builtin_grch38_masks: false,
                microbial_manifest_path: Some(manifest_path),
                microbial_k: 21,
                microbial_stride_shift: 0,
                ..BuildGannConfig::default()
            },
            BuildGannHooks {
                locus_filter: Some(&filter),
                extra_human_kmer_seqs: Some(&mut extra_sub),
            },
        )
        .unwrap();

        assert_eq!(stats.num_gnomad_snps, 1); // only pos 500 survived filter
        assert!(stats.num_microbial_kmers_subtracted_human > 0);
        assert!(stats.num_microbial_kmers > 0);
    }

    #[test]
    fn build_gann_auto_populates_fp_snps_from_multisample_vcf() {
        let dir = tempfile::tempdir().unwrap();
        let vcf_path = dir.path().join("lines.vcf");
        std::fs::write(
            &vcf_path,
            "##fileformat=VCFv4.2\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tLINE_A\tLINE_B\n\
             chr1\t1000\t.\tA\tG\t.\tPASS\t.\tGT:DP\t0/0:30\t1/1:25\n\
             chrX\t2000\t.\tC\tT\t.\tPASS\t.\tGT:DP\t0|1:40\t./.:0\n",
        )
        .unwrap();

        let out = dir.path().join("vcf_auto.gann");
        let stats = build_gann_from_files(
            &out,
            &BuildGannConfig {
                cell_lines_gt_path: Some(vcf_path),
                include_builtin_grch38_masks: false,
                ..BuildGannConfig::default()
            },
        )
        .unwrap();

        assert_eq!(stats.num_fp_snps, 2);
        assert_eq!(stats.num_cell_lines, 2);

        let ann = MmapAnn::open(&out).unwrap();
        ann.verify_section_crcs().unwrap();
        assert_eq!(ann.format(), AnnFormat::GannV1);
        assert!(ann.has_cell_lines());
        assert_eq!(ann.fp_snps().len(), 2);
        // Chroms sorted lexicographically by bare canonical name: "1" then "X"
        assert_eq!(ann.chrom_canonical_names(), &["1", "X"]);
        assert!(!ann.fp_snps()[0].is_chrx());
        assert!(ann.fp_snps()[1].is_chrx());
        assert_eq!(ann.cell_line_genotype(0, 0), CellLineGenotype::HomRef);
        assert_eq!(ann.cell_line_genotype(1, 0), CellLineGenotype::HomAlt);
        assert_eq!(ann.cell_line_genotype(0, 1), CellLineGenotype::Het);
        assert_eq!(ann.cell_line_genotype(1, 1), CellLineGenotype::Missing);
    }

    #[test]
    fn build_gann_gtf_spliced_polya_hamming1_and_homopolymer_subtraction() {
        let dir = tempfile::tempdir().unwrap();

        // Construct a synthetic human chromosome with a 2-exon '+'-strand gene:
        //   exon1 = [1..=40]  (0-based 0..40)
        //   intron = [41..=80] (40 bp)
        //   exon2 = [81..=120] (0-based 80..120)
        // Use stride_shift = 0 (stride 1) so every single k-mer is deterministically tested!
        let exon1 = b"GCTAGCATCGATCGTAGCTAGCATCGATCGAACTGACGTT"; // 40 bp
        let intron = b"TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT"; // 40 bp
        let exon2 = b"CCATGCTAGTCGAATTCCGGAATGCTAGCTAGTCGATCCG"; // 40 bp
        let mut human_chr1 = Vec::new();
        human_chr1.extend_from_slice(exon1);
        human_chr1.extend_from_slice(intron);
        human_chr1.extend_from_slice(exon2);

        let human_fa = dir.path().join("human.fa");
        std::fs::write(
            &human_fa,
            format!(">chr1\n{}\n", std::str::from_utf8(&human_chr1).unwrap()),
        )
        .unwrap();

        let human_gtf = dir.path().join("human.gtf");
        std::fs::write(
            &human_gtf,
            "chr1\tTEST\texon\t1\t40\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
             chr1\tTEST\texon\t81\t120\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
        )
        .unwrap();

        // 1. Mouse 25-mer exactly matching human spliced exon1+exon2 junction (last 12 bp of exon1 + first 13 bp of exon2)
        let mut mouse_spliced_exact = Vec::new();
        mouse_spliced_exact.extend_from_slice(&exon1[28..40]);
        mouse_spliced_exact.extend_from_slice(&exon2[0..13]);
        assert_eq!(mouse_spliced_exact.len(), 25);

        // 2. Mouse 25-mer at Hamming distance 1 from human spliced junction (flip middle base)
        let mut mouse_spliced_1mm = mouse_spliced_exact.clone();
        mouse_spliced_1mm[10] = if mouse_spliced_1mm[10] == b'A' { b'C' } else { b'A' };

        // 3. Mouse 25-mer at Hamming distance 1 from human exon1 (reverse-complement orientation!)
        let mut mouse_exon_1mm_rc = genomics_core::seq::revcomp(&exon1[5..30]);
        mouse_exon_1mm_rc[7] = if mouse_exon_1mm_rc[7] == b'G' { b'T' } else { b'G' };

        // 4. Mouse 25-mer matching human 3'-end poly(A) junction (last 19 bp of exon2 + 6 'A's -> passes 7-bp homopolymer filter, caught specifically by poly(A) subtraction!)
        let mut mouse_polya_jnc = Vec::new();
        mouse_polya_jnc.extend_from_slice(&exon2[21..40]);
        mouse_polya_jnc.extend_from_slice(b"AAAAAA");
        assert_eq!(mouse_polya_jnc.len(), 25);

        // 5. Mouse 25-mer with 7-bp homopolymer run (AAAAAAA) -> filtered by is_informative_kmer
        let mouse_homopoly = b"CGTACGTCAAAAAAACGTTAGCTAC";

        // 6. Genuine divergent mouse 25-mer (Hamming distance >= 10 from anything in human) -> MUST survive!
        let mouse_divergent = b"ATGCTGAACCGGTTAGCATCGGCTA";

        let mouse_fa = dir.path().join("mouse.fa");
        let mouse_content = format!(
            ">spliced_exact\n{}\n>spliced_1mm\n{}\n>exon_1mm_rc\n{}\n>polya_jnc\n{}\n>homopoly\n{}\n>divergent\n{}\n",
            std::str::from_utf8(&mouse_spliced_exact).unwrap(),
            std::str::from_utf8(&mouse_spliced_1mm).unwrap(),
            std::str::from_utf8(&mouse_exon_1mm_rc).unwrap(),
            std::str::from_utf8(&mouse_polya_jnc).unwrap(),
            std::str::from_utf8(mouse_homopoly).unwrap(),
            std::str::from_utf8(mouse_divergent).unwrap(),
        );
        std::fs::write(&mouse_fa, mouse_content).unwrap();

        let manifest = dir.path().join("microbial.tsv");
        std::fs::write(
            &manifest,
            format!(
                "Name\tCategory\tAccession\tFasta_Path\nMus_musculus\tCrossSpecies\tGRCm39\t{}\n",
                mouse_fa.display()
            ),
        )
        .unwrap();

        let out_gann = dir.path().join("xsp_subtract.gann");
        let stats = build_gann_from_files(
            &out_gann,
            &BuildGannConfig {
                fasta_path: Some(human_fa),
                gtf_path: Some(human_gtf),
                microbial_manifest_path: Some(manifest),
                microbial_k: 25,
                microbial_stride_shift: 0,
                include_builtin_grch38_masks: false,
                ..BuildGannConfig::default()
            },
        )
        .unwrap();

        // Only the 1 genuine divergent mouse 25-mer should survive!
        assert_eq!(
            stats.num_microbial_kmers, 1,
            "expected exactly 1 surviving divergent mouse k-mer, got {} (subtracted={})",
            stats.num_microbial_kmers, stats.num_microbial_kmers_subtracted_human
        );
        assert_eq!(stats.num_microbial_kmers_subtracted_human, 4);

        let ann = MmapAnn::open(&out_gann).unwrap();
        let mut expected_canon = 0u64;
        for_each_sampled_canonical_kmer(mouse_divergent, 25, 0, |c| expected_canon = c);
        assert_eq!(
            crate::ann::unpack_microbial_kmer(ann.microbial_kmers()[0]),
            expected_canon
        );
    }

    #[test]
    fn build_gann_ingests_gnomad_snvs_indels_and_mnvs_with_normalization_and_cap() {
        let dir = tempfile::tempdir().unwrap();
        let vcf_path = dir.path().join("gnomad_mixed.vcf");
        let giant_ins = format!("A{}", "C".repeat(MAX_GNOMAD_INDEL_ALLELE_LEN + 10));
        std::fs::write(
            &vcf_path,
            format!(
                "##fileformat=VCFv4.2\n\
                 #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
                 chr1\t100\t.\tA\tG\t.\tPASS\tAF_popmax=0.25\n\
                 chr1\t200\t.\tATCG\tAG,ATCGTT,GTCG,ATAG\t.\tPASS\tAF_popmax=0.04,0.02,0.10,0.05\n\
                 chr1\t200\t.\tATC\tA\t.\tPASS\tAF_popmax=0.075\n\
                 chr1\t300\t.\tACG\tTTG\t.\tPASS\tAF_grpmax=0.015\n\
                 chr1\t400\t.\tA\t{giant_ins}\t.\tPASS\tAF=0.30\n\
                 chr1\t500\t.\tAT\t<DEL>,*\t.\tPASS\tAF=0.50,0.50\n\
                 chr1\t600\t.\tAT\tA\t.\tPASS\tAF=0.00001\n\
                 chr1\t700\t.\tAT\tA\t.\tLowQual\tAF=0.50\n\
                 chr2\t900\t.\tGT\tG\t.\tPASS\tAF=0.12\n"
            ),
        )
        .unwrap();

        let out_gann = dir.path().join("mixed.gann");
        let filter = |canon: &str, pos: u32| canon == "1" || (canon == "2" && pos < 1000);
        let stats = build_gann_from_files_with_hooks(
            &out_gann,
            &BuildGannConfig {
                gnomad_path: Some(vcf_path),
                min_gnomad_af: 1e-4,
                include_builtin_grch38_masks: false,
                ..BuildGannConfig::default()
            },
            BuildGannHooks {
                locus_filter: Some(&filter),
                extra_human_kmer_seqs: None,
            },
        )
        .unwrap();

        // SNVs: chr1:100 A>G, plus multiallelic normalized chr1:200 A>G (from ATCG>GTCG) & chr1:202 C>A (from ATCG>ATAG)
        assert_eq!(stats.num_gnomad_snps, 3);
        // Indels/MNVs: chr1:200 ATC>A (dedup max AF=0.075), chr1:203 G>GTT (from ATCG>ATCGTT),
        // chr1:300 AC>TT (MNV from ACG>TTG), chr2:900 GT>G (giant_ins, <DEL>, *, low AF, LowQual all excluded!)
        assert_eq!(stats.num_gnomad_indels, 4);

        let ann = MmapAnn::open(&out_gann).unwrap();
        ann.verify_section_crcs().unwrap();
        assert_eq!(ann.gann_header().unwrap().section_count, 14);
        assert!(ann.has_gnomad_indels());
        assert_eq!(ann.summary().num_gnomad_indels, 4);

        let cid1 = ann
            .chrom_canonical_names()
            .iter()
            .position(|c| c == "1")
            .unwrap() as u32;
        let cid2 = ann
            .chrom_canonical_names()
            .iter()
            .position(|c| c == "2")
            .unwrap() as u32;

        // SNVs (including normalized multiallelic SNVs!)
        assert_eq!(ann.find_gnomad_variant_af(cid1, 100, b"A", b"G"), Some(0.25));
        assert_eq!(ann.find_gnomad_variant_af(cid1, 200, b"A", b"G"), Some(0.10));
        assert_eq!(ann.find_gnomad_variant_af(cid1, 202, b"C", b"A"), Some(0.05));

        // Indels & MNVs (both raw minimal and padded queries resolve!)
        let del = ann.find_gnomad_indel(cid1, 200, b"ATC", b"A").unwrap();
        assert!((del.af_popmax - 0.075).abs() < 1e-6);
        assert_eq!(ann.find_gnomad_variant_af(cid1, 200, b"ATCG", b"AG"), Some(0.075));
        assert_eq!(ann.find_gnomad_variant_af(cid1, 203, b"G", b"GTT"), Some(0.02));
        assert_eq!(ann.find_gnomad_variant_af(cid1, 200, b"ATCG", b"ATCGTT"), Some(0.02));
        assert_eq!(ann.find_gnomad_variant_af(cid1, 300, b"AC", b"TT"), Some(0.015));
        assert_eq!(ann.find_gnomad_variant_af(cid1, 300, b"ACG", b"TTG"), Some(0.015));
        assert_eq!(ann.find_gnomad_variant_af(cid2, 900, b"GT", b"G"), Some(0.12));

        // Excluded variants return None
        assert_eq!(
            ann.find_gnomad_variant_af(cid1, 400, b"A", giant_ins.as_bytes()),
            None
        );
        assert_eq!(ann.find_gnomad_variant_af(cid1, 600, b"AT", b"A"), None);
        assert_eq!(ann.find_gnomad_variant_af(cid1, 700, b"AT", b"A"), None);
    }

    #[test]
    fn test_round3_ingest_gnomad_and_pon_multiallelic_and_8col_tsv() {
        let dir = tempfile::tempdir().unwrap();

        // 1. GR2-P1-1: Multi-allelic VCF with scalar AF_popmax must not copy ALT0's AF onto rare ALT1
        let vcf = dir.path().join("gnomad_multi.vcf");
        std::fs::write(
            &vcf,
            "##fileformat=VCFv4.2\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             chr1\t10000\t.\tA\tG,T\t.\tPASS\tAF_popmax=0.45;AF=0.45,0.00001\n",
        )
        .unwrap();
        let gann_vcf = dir.path().join("gnomad_multi.gann");
        let st_vcf = build_gann_from_files(
            &gann_vcf,
            &BuildGannConfig {
                gnomad_path: Some(vcf),
                min_gnomad_af: 1e-4,
                include_builtin_grch38_masks: false,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(st_vcf.num_gnomad_snps, 1);
        let ann_vcf = MmapAnn::open(&gann_vcf).unwrap();
        assert!(ann_vcf.find_gnomad(0, 10000, b'A', b'G').is_some());
        assert!(ann_vcf.find_gnomad(0, 10000, b'A', b'T').is_none());

        // 2. GR2-P1-1: 8-column gnomAD TSV must NOT be misclassified as VCF and dropped
        let tsv = dir.path().join("gnomad_8col.tsv");
        std::fs::write(
            &tsv,
            "chrom\tpos\tref\talt\taf_popmax\tac\tan\tnhomalt\n\
             chr1\t10000\tA\tG\t0.45\t900\t2000\t200\n\
             chr1\t20000\tC\tT\t0.30\t600\t2000\t90\n",
        )
        .unwrap();
        let gann_tsv = dir.path().join("gnomad_8col.gann");
        let st_tsv = build_gann_from_files(
            &gann_tsv,
            &BuildGannConfig {
                gnomad_path: Some(tsv),
                include_builtin_grch38_masks: false,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(st_tsv.num_gnomad_snps, 2);

        // 3. Sibling ingest_pon: multi-allelic AC per-allele + 8-column PoN TSV
        let pon_vcf = dir.path().join("pon_multi.vcf");
        std::fs::write(
            &pon_vcf,
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
             chr1\t5000\t.\tA\tG,T\t.\tPASS\tAC=50,3\n",
        )
        .unwrap();
        let gann_pon_vcf = dir.path().join("pon_vcf.gann");
        let st_pv = build_gann_from_files(
            &gann_pon_vcf,
            &BuildGannConfig {
                pon_path: Some(pon_vcf),
                include_builtin_grch38_masks: false,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(st_pv.num_pon_sites, 2);
        let ann_pv = MmapAnn::open(&gann_pon_vcf).unwrap();
        assert_eq!(ann_pv.find_pon(0, 5000, "A", "G").map(|r| r.pon_count), Some(50));
        assert_eq!(ann_pv.find_pon(0, 5000, "A", "T").map(|r| r.pon_count), Some(3));

        let pon_tsv = dir.path().join("pon_8col.tsv");
        std::fs::write(
            &pon_tsv,
            "chrom\tpos\tref\talt\tpon_count\tc5\tc6\tc7\n\
             chr1\t6000\tC\tT\t12\tx\ty\tz\n",
        )
        .unwrap();
        let gann_pon_tsv = dir.path().join("pon_tsv.gann");
        let st_pt = build_gann_from_files(
            &gann_pon_tsv,
            &BuildGannConfig {
                pon_path: Some(pon_tsv),
                include_builtin_grch38_masks: false,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(st_pt.num_pon_sites, 1);
        let ann_pt = MmapAnn::open(&gann_pon_tsv).unwrap();
        assert_eq!(ann_pt.find_pon(0, 6000, "C", "T").map(|r| r.pon_count), Some(12));

        // 4. GR4-P1-1: Headerless 8-col PoN/gnomAD TSV with row-1 '.' must not lock as VCF or corrupt alleles,
        //    and headerless PoN/gnomAD VCF with row-1 IUPAC REF='R' must lock as VCF cleanly.
        let hl_pon = dir.path().join("hl_pon_dot.tsv");
        std::fs::write(
            &hl_pon,
            "1\t1000\tA\tG\t.\tgene1\tx\ty\n\
             1\t2000\tC\tT\t15\tgene2\tx\ty\n\
             1\t3000\tG\tA\t8\tgene3\tx\ty\n",
        )
        .unwrap();
        let gann_hl_pon = dir.path().join("hl_pon_dot.gann");
        let st_hlp = build_gann_from_files(
            &gann_hl_pon,
            &BuildGannConfig {
                pon_path: Some(hl_pon),
                include_builtin_grch38_masks: false,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(st_hlp.num_pon_sites, 3);
        let ann_hlp = MmapAnn::open(&gann_hl_pon).unwrap();
        assert_eq!(ann_hlp.find_pon(0, 2000, "C", "T").map(|r| r.pon_count), Some(15));
        assert_eq!(ann_hlp.find_pon(0, 3000, "G", "A").map(|r| r.pon_count), Some(8));

        let hl_gnomad = dir.path().join("hl_gnomad_dot.tsv");
        std::fs::write(
            &hl_gnomad,
            "1\t1000\tA\tG\t.\tfoo\tbar\tbaz\n\
             1\t2000\tC\tT\t0.25\tfoo\tbar\tbaz\n\
             1\t3000\tG\tA\t0.15\tfoo\tbar\tbaz\n",
        )
        .unwrap();
        let gann_hlg = dir.path().join("hl_gnomad_dot.gann");
        let st_hlg = build_gann_from_files(
            &gann_hlg,
            &BuildGannConfig {
                gnomad_path: Some(hl_gnomad),
                include_builtin_grch38_masks: false,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(st_hlg.num_gnomad_snps, 2);

        let hl_iupac_vcf = dir.path().join("hl_iupac.vcf");
        std::fs::write(
            &hl_iupac_vcf,
            "1\t500\t.\tR\tG\t.\tPASS\tAC=10;AF=0.20\n\
             1\t1000\t.\tA\tG\t.\tPASS\tAC=12;AF=0.25\n\
             1\t2000\t.\tC\tT\t.\tPASS\tAC=7;AF=0.30\n",
        )
        .unwrap();
        let gann_iupac = dir.path().join("hl_iupac.gann");
        let st_iupac = build_gann_from_files(
            &gann_iupac,
            &BuildGannConfig {
                gnomad_path: Some(hl_iupac_vcf.clone()),
                pon_path: Some(hl_iupac_vcf),
                include_builtin_grch38_masks: false,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(st_iupac.num_pon_sites, 3);
        assert_eq!(st_iupac.num_gnomad_snps, 2);
    }

    #[test]
    fn build_gann_ingests_msi_pon_tsv_gz_and_preserves_backward_compat() {
        use crate::ann::{
            write_msi_pon_tsv_gz, MmapAnn, MsiPonEntry, FLAG_HAS_MSI_PON,
        };

        let dir = tempfile::tempdir().unwrap();
        let msi_gz = dir.path().join("kit.msipon.tsv.gz");
        let entries = vec![
            MsiPonEntry {
                chrom: "chr2".to_owned(),
                start_1based: 47_641_559,
                end_1based: 47_641_585,
                motif_len: 1,
                ref_repeats: 27,
                n_normals: 140,
                p_ref_mean: 0.721500,
                p_ref_sd: 0.032000,
                p_del1_mean: 0.195000,
                p_del1_sd: 0.021000,
                p_del2_mean: 0.048000,
                p_del2_sd: 0.011000,
                p_del3p_mean: 0.008500,
                p_del3p_sd: 0.003200,
                p_del3p_p95: 0.018000,
                germline_poly_rate: 0.014286,
            },
            // Duplicate coordinate with fewer normals: dedup must retain n_normals = 140
            MsiPonEntry {
                chrom: "2".to_owned(),
                start_1based: 47_641_559,
                end_1based: 47_641_585,
                motif_len: 1,
                ref_repeats: 27,
                n_normals: 12,
                p_ref_mean: 0.500000,
                p_ref_sd: 0.050000,
                p_del1_mean: 0.200000,
                p_del1_sd: 0.050000,
                p_del2_mean: 0.100000,
                p_del2_sd: 0.020000,
                p_del3p_mean: 0.050000,
                p_del3p_sd: 0.010000,
                p_del3p_p95: 0.090000,
                germline_poly_rate: 0.050000,
            },
            MsiPonEntry {
                chrom: "chr1".to_owned(),
                start_1based: 12_345,
                end_1based: 12_356,
                motif_len: 1,
                ref_repeats: 12,
                n_normals: 95,
                p_ref_mean: 0.941200,
                p_ref_sd: 0.011000,
                p_del1_mean: 0.041000,
                p_del1_sd: 0.007000,
                p_del2_mean: 0.009000,
                p_del2_sd: 0.002500,
                p_del3p_mean: 0.000800,
                p_del3p_sd: 0.000500,
                p_del3p_p95: 0.002500,
                germline_poly_rate: 0.000000,
            },
        ];
        write_msi_pon_tsv_gz(&msi_gz, &entries).unwrap();

        // Build WITH msi_pon_path
        let out_with = dir.path().join("with_msi.gann");
        let st_with = build_gann_from_files(
            &out_with,
            &BuildGannConfig {
                msi_pon_path: Some(msi_gz),
                include_builtin_grch38_masks: false,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(st_with.num_msi_pon_loci, 2);

        let ann = MmapAnn::open(&out_with).unwrap();
        ann.verify_section_crcs().unwrap();
        assert!(ann.has_msi_pon());
        assert_ne!(ann.raw_flags() & FLAG_HAS_MSI_PON, 0);
        assert_eq!(ann.msi_pon_len(), 2);
        assert_eq!(ann.summary().num_msi_pon_loci, 2);

        // Verify BAT-26 lookup via both "chr2" and "2" retained n_normals=140 & < 2e-5 Q16 accuracy
        let bat26 = ann
            .lookup_msi_pon_by_name("2", 47_641_559, 47_641_585)
            .unwrap();
        assert_eq!(bat26.n_normals, 140);
        assert!((bat26.p_ref_mean() - 0.721500).abs() < 2e-5);
        assert!((bat26.p_del3p_p95() - 0.018000).abs() < 2e-5);
        assert!((bat26.germline_poly_rate() - 0.014286).abs() < 2e-5);
        assert_eq!(
            ann.lookup_msi_pon_by_name("chr2", 47_641_559, 47_641_585),
            Some(bat26)
        );

        let chr1_id = ann.chrom_id_by_name("chr1").unwrap();
        let l1 = ann.lookup_msi_pon(chr1_id, 12_345, 12_356).unwrap();
        assert_eq!(l1.n_normals, 95);
        assert!((l1.p_ref_mean() - 0.941200).abs() < 2e-5);

        // Build WITHOUT msi_pon_path: backward-compatible 13-section file, FLAG_HAS_MSI_PON == 0
        let out_without = dir.path().join("without_msi.gann");
        let st_without = build_gann_from_files(
            &out_without,
            &BuildGannConfig {
                include_builtin_grch38_masks: false,
                extra_chroms: vec!["chr1".to_owned()],
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(st_without.num_msi_pon_loci, 0);
        let ann0 = MmapAnn::open(&out_without).unwrap();
        ann0.verify_section_crcs().unwrap();
        assert_eq!(ann0.gann_header().unwrap().section_count, 13);
        assert_eq!(ann0.raw_flags() & FLAG_HAS_MSI_PON, 0);
        assert!(!ann0.has_msi_pon());
        assert_eq!(ann0.msi_pon_len(), 0);
        assert!(ann0.msi_pon_records().is_empty());
        assert!(ann0.lookup_msi_pon(0, 12_345, 12_356).is_none());

        // P2-P1-2: equal n_normals tie-breaker in build_gann is deterministic regardless of input order
        let tie_1 = MsiPonEntry {
            chrom: "chr1".to_owned(),
            start_1based: 50_000,
            end_1based: 50_012,
            motif_len: 1,
            ref_repeats: 13,
            n_normals: 80,
            p_ref_mean: 0.81,
            p_ref_sd: 0.02,
            p_del1_mean: 0.12,
            p_del1_sd: 0.01,
            p_del2_mean: 0.04,
            p_del2_sd: 0.005,
            p_del3p_mean: 0.01,
            p_del3p_sd: 0.002,
            p_del3p_p95: 0.02,
            germline_poly_rate: 0.01,
        };
        let mut tie_2 = tie_1.clone();
        tie_2.p_ref_mean = 0.82;
        let tsv_12 = dir.path().join("tie_12.tsv");
        let tsv_21 = dir.path().join("tie_21.tsv");
        let fmt_row = |e: &MsiPonEntry| {
            format!(
                "{}\t{}\t{}\t{}\t{}\t{}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\n",
                e.chrom, e.start_1based, e.end_1based, e.motif_len, e.ref_repeats, e.n_normals,
                e.p_ref_mean, e.p_ref_sd, e.p_del1_mean, e.p_del1_sd,
                e.p_del2_mean, e.p_del2_sd, e.p_del3p_mean, e.p_del3p_sd,
                e.p_del3p_p95, e.germline_poly_rate,
            )
        };
        std::fs::write(
            &tsv_12,
            format!("{}\n{}{}", crate::ann::MSI_PON_TSV_HEADER, fmt_row(&tie_1), fmt_row(&tie_2)),
        )
        .unwrap();
        std::fs::write(
            &tsv_21,
            format!("{}\n{}{}", crate::ann::MSI_PON_TSV_HEADER, fmt_row(&tie_2), fmt_row(&tie_1)),
        )
        .unwrap();
        let g12 = dir.path().join("tie_12.gann");
        let g21 = dir.path().join("tie_21.gann");
        build_gann_from_files(
            &g12,
            &BuildGannConfig {
                msi_pon_path: Some(tsv_12),
                include_builtin_grch38_masks: false,
                ..Default::default()
            },
        )
        .unwrap();
        build_gann_from_files(
            &g21,
            &BuildGannConfig {
                msi_pon_path: Some(tsv_21),
                include_builtin_grch38_masks: false,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(std::fs::read(&g12).unwrap(), std::fs::read(&g21).unwrap());
    }
}
