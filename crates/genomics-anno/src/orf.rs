//! Zero-FASTA GENCODE GTF2.2 pipelined multi-threaded `.gtf.gz` / `.gtf` slab parser,
//! `MANE_Select` canonical transcript selector, nuclear + mitochondrial (`chrM`) codon
//! translation, 3'-shifted HGVS `c.` & `p.`, canonical `±1-2 bp` / extended `±3-20 bp`
//! splice sites, and 50-nt EJC NMD + Lindeboom `NMD_Escape` annotator.
//!
//! Sequence access is abstracted behind the 1-method [`ExonSeqProvider`] trait so Loris
//! (`.lidx` CSG extraction), Spurfowl (`.sidx` 2-bit slice extraction), and Drongo
//! (`.didx` 2-bit whole-genome extraction) plug directly into the same ORF/HGVS/NMD engine
//! without dragging assay-specific index types or fusion-ORF logic into `genomics-anno`.

use crate::error::{AnnoError, Result};
use flate2::read::MultiGzDecoder;
use genomics_core::seq::{canonical_chrom_bare, complement_base};
use memchr::memmem;
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet, FxHasher};
use std::collections::hash_map::Entry;
use std::fs::File;
use std::hash::{Hash, Hasher};
use std::io::{BufReader, Cursor, Read, Seek, SeekFrom};
use std::path::Path;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{mpsc, Mutex};

const GTF_READ_BUF_LEN: usize = 256 * 1024;
const GTF_GZ_READ_BUF_LEN: usize = 1024 * 1024;
const GTF_GZ_PIPELINE_MIN_BYTES: u64 = 32 * 1024;
const GTF_GZ_SLAB_MIN_BYTES: usize = 256 * 1024;
const GTF_GZ_SLAB_MAX_BYTES: usize = 4 * 1024 * 1024;
const GTF_GZ_MAX_WORKERS: usize = 4;
const VARIANT_LOCUS_PAD: u32 = 20;

/// Single-method exon sequence provider for zero-FASTA transcript reconstruction, with an
/// optional coarse `tx_overlaps` pre-filter for targeted/panel indexes.
///
/// Implementors fill `out` with the **1-based inclusive `+`-strand genomic bases** for
/// `[start_1based, end_1based]` on `chrom_id` (uppercase ASCII `A`/`C`/`G`/`T`/`N`).
/// Return `false` if the exon is not covered by the backing index (e.g., off-target exon
/// in a panel index or missing contig), which causes the transcript to be skipped cleanly.
pub trait ExonSeqProvider: Sync {
    /// Append or write 1-based inclusive `+`-strand genomic bases for `[start_1based, end_1based]`
    /// into `out` (which is cleared by the caller before invocation). Returns `true` if `out`
    /// contains `end_1based - start_1based + 1` bases covering the exon.
    fn extract_exon_seq(
        &self,
        chrom_id: u32,
        start_1based: u32,
        end_1based: u32,
        out: &mut Vec<u8>,
    ) -> bool;

    /// Optional fast coarse overlap check invoked before extracting any exon sequences for a
    /// canonical transcript.
    ///
    /// `exons` are sorted ascending 1-based inclusive genomic intervals `(start, end)`.
    /// Targeted/panel index providers can override this to skip off-target transcripts in O(log T)
    /// without unpacking sequences; defaults to `true`.
    fn tx_overlaps(&self, _chrom_id: u32, _exons: &[(u32, u32)]) -> bool {
        true
    }

    /// Optional metadata-only exon coverage check invoked for non-coding transcripts where
    /// nucleotide sequence is not needed.
    ///
    /// Defaults to delegating to [`ExonSeqProvider::extract_exon_seq`] so existing implementors
    /// keep exact coverage semantics, while index providers can override it to avoid unpacking
    /// bases for non-coding exons.
    fn exon_covered(&self, chrom_id: u32, start_1based: u32, end_1based: u32) -> bool {
        let Some(len) = end_1based
            .checked_sub(start_1based)
            .and_then(|d| d.checked_add(1))
        else {
            return false;
        };
        if start_1based == 0 {
            return false;
        }
        let mut scratch = Vec::new();
        self.extract_exon_seq(chrom_id, start_1based, end_1based, &mut scratch)
            && scratch.len() == len as usize
    }
}

/// Simple slice-backed [`ExonSeqProvider`] for in-memory reference chromosomes (1-based coords).
pub struct ChromSlicesProvider<'a>(pub &'a [&'a [u8]]);

impl ExonSeqProvider for ChromSlicesProvider<'_> {
    fn extract_exon_seq(
        &self,
        chrom_id: u32,
        start_1based: u32,
        end_1based: u32,
        out: &mut Vec<u8>,
    ) -> bool {
        let Some(seq) = self.0.get(chrom_id as usize) else {
            return false;
        };
        if start_1based == 0 || start_1based > end_1based {
            return false;
        }
        let s = (start_1based - 1) as usize;
        let e = end_1based as usize;
        if e > seq.len() {
            return false;
        }
        out.clear();
        out.extend(seq[s..e].iter().map(|b| b.to_ascii_uppercase()));
        true
    }

    fn exon_covered(&self, chrom_id: u32, start_1based: u32, end_1based: u32) -> bool {
        let Some(seq) = self.0.get(chrom_id as usize) else {
            return false;
        };
        start_1based > 0 && start_1based <= end_1based && (end_1based as usize) <= seq.len()
    }
}

/// Canonical coding / splice / UTR consequence classification for a single SNV or indel.
#[derive(Copy, Clone, Debug, Eq, PartialEq, Hash)]
pub enum CodingConsequence {
    Synonymous,
    Missense,
    NonsensePtc,
    FrameshiftPtc,
    FrameshiftNoStop,
    InframeDel,
    InframeIns,
    StartLost,
    StopLost,
    SpliceSiteCanonical,
    SpliceRegion,
    Utr5,
    Utr3,
    NonCoding,
    Intronic,
    Intergenic,
}

impl CodingConsequence {
    /// Canonical TSV string label.
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Synonymous => "Synonymous",
            Self::Missense => "Missense",
            Self::NonsensePtc => "Nonsense_PTC",
            Self::FrameshiftPtc => "Frameshift_PTC",
            Self::FrameshiftNoStop => "Frameshift_NoStop",
            Self::InframeDel => "Inframe_Del",
            Self::InframeIns => "Inframe_Ins",
            Self::StartLost => "Start_Lost",
            Self::StopLost => "Stop_Lost",
            Self::SpliceSiteCanonical => "Splice_Site_Canonical",
            Self::SpliceRegion => "Splice_Region",
            Self::Utr5 => "5UTR",
            Self::Utr3 => "3UTR",
            Self::NonCoding => "NonCoding",
            Self::Intronic => "Intronic",
            Self::Intergenic => "Intergenic",
        }
    }

    /// True iff this consequence creates a premature termination codon (`Nonsense_PTC` or `Frameshift_PTC`).
    #[inline]
    pub const fn is_ptc(self) -> bool {
        matches!(self, Self::NonsensePtc | Self::FrameshiftPtc)
    }

    /// True iff this consequence alters the encoded protein or canonical `±1-2 bp` splice motif.
    #[inline]
    pub const fn is_nonsynonymous_coding(self) -> bool {
        matches!(
            self,
            Self::Missense
                | Self::NonsensePtc
                | Self::FrameshiftPtc
                | Self::FrameshiftNoStop
                | Self::InframeDel
                | Self::InframeIns
                | Self::StartLost
                | Self::StopLost
                | Self::SpliceSiteCanonical
        )
    }

    /// Relative biological severity used to pick the most severe overlapping canonical transcript.
    #[inline]
    pub const fn severity(self) -> u8 {
        match self {
            Self::FrameshiftPtc => 15,
            Self::NonsensePtc => 14,
            Self::SpliceSiteCanonical => 13,
            Self::StartLost | Self::StopLost => 12,
            Self::FrameshiftNoStop => 11,
            Self::InframeDel | Self::InframeIns => 10,
            Self::Missense => 9,
            Self::SpliceRegion => 7,
            Self::Synonymous => 6,
            Self::Utr5 | Self::Utr3 => 4,
            Self::NonCoding => 3,
            Self::Intronic => 2,
            Self::Intergenic => 0,
        }
    }
}

/// Lindeboom NMD-escape classification under the 50-nt EJC rule.
#[derive(Copy, Clone, Debug, Eq, PartialEq, Hash)]
pub enum NmdEscape {
    None,
    StartProximal,
    LongExon,
    StartProximalAndLongExon,
    LastExonOr50nt,
    Na,
}

impl NmdEscape {
    /// Canonical TSV string label.
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::None => "None",
            Self::StartProximal => "Start_Proximal",
            Self::LongExon => "Long_Exon",
            Self::StartProximalAndLongExon => "Start_Proximal;Long_Exon",
            Self::LastExonOr50nt => "Last_Exon_50nt",
            Self::Na => "NA",
        }
    }
}

/// Full per-variant biological consequence, HGVS `c.` & `p.`, and 50-nt EJC NMD annotation.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct VariantOrfAnnotation {
    pub gene_name: String,
    pub transcript_id: String,
    pub consequence: CodingConsequence,
    pub hgvsc: String,
    pub hgvsp: String,
    /// `true` iff PTC sits `> 50 nt` upstream of the last exon-exon junction.
    pub is_nmd_sensitive: bool,
    pub nmd_escape: NmdEscape,
}

impl Default for VariantOrfAnnotation {
    fn default() -> Self {
        Self {
            gene_name: ".".to_owned(),
            transcript_id: ".".to_owned(),
            consequence: CodingConsequence::Intergenic,
            hgvsc: ".".to_owned(),
            hgvsp: ".".to_owned(),
            is_nmd_sensitive: false,
            nmd_escape: NmdEscape::Na,
        }
    }
}

impl VariantOrfAnnotation {
    /// True iff this variant is a truncating PTC predicted to undergo strong NMD (no escape).
    #[inline]
    pub fn is_nmd_rescue_candidate(&self) -> bool {
        self.consequence.is_ptc() && self.is_nmd_sensitive && self.nmd_escape == NmdEscape::None
    }
}

/// Optional pre-sorted per-chromosome locus/gene filter to avoid materializing exons for
/// irrelevant genes during streaming GTF parsing.
#[derive(Clone, Debug)]
pub struct OrfLocusFilter {
    intervals_by_chrom: Vec<Vec<(u32, u32)>>,
    retain_genes_by_chrom: Vec<FxHashSet<String>>,
    chrom_active: Vec<bool>,
    is_empty: bool,
}

impl OrfLocusFilter {
    /// Build a locus filter from candidate variant spans `(chrom_id, pos_1based, ref_len)` and
    /// optional gene names `(chrom_id, gene_name)` to retain regardless of coordinate overlap.
    pub fn from_loci<I, G, S>(num_chroms: usize, variant_loci: I, retain_genes: G) -> Self
    where
        I: IntoIterator<Item = (u32, u32, u32)>,
        G: IntoIterator<Item = (u32, S)>,
        S: AsRef<str>,
    {
        let mut intervals_by_chrom: Vec<Vec<(u32, u32)>> = vec![Vec::new(); num_chroms];
        let mut retain_genes_by_chrom: Vec<FxHashSet<String>> =
            vec![FxHashSet::default(); num_chroms];

        for (cid, pos, ref_len) in variant_loci {
            if let Some(ivs) = intervals_by_chrom.get_mut(cid as usize) {
                let s = pos.saturating_sub(VARIANT_LOCUS_PAD).max(1);
                let e = pos
                    .saturating_add(ref_len)
                    .saturating_add(VARIANT_LOCUS_PAD);
                ivs.push((s, e));
            }
        }
        for (cid, gene) in retain_genes {
            if let Some(set) = retain_genes_by_chrom.get_mut(cid as usize) {
                set.insert(gene.as_ref().to_owned());
            }
        }

        let mut chrom_active = vec![false; num_chroms];
        let mut any_active = false;
        for cid in 0..num_chroms {
            let ivs = &mut intervals_by_chrom[cid];
            if !ivs.is_empty() {
                *ivs = merge_adjacent_intervals(ivs);
            }
            let active = !ivs.is_empty() || !retain_genes_by_chrom[cid].is_empty();
            chrom_active[cid] = active;
            any_active |= active;
        }

        Self {
            intervals_by_chrom,
            retain_genes_by_chrom,
            chrom_active,
            is_empty: !any_active,
        }
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.is_empty
    }

    /// True iff `chrom_id` has at least one candidate locus or retained gene in this filter.
    #[inline]
    pub fn chrom_is_active(&self, chrom_id: u32) -> bool {
        self.chrom_active
            .get(chrom_id as usize)
            .copied()
            .unwrap_or(false)
    }

    #[inline]
    fn matches_retained_gene(&self, chrom_id: u32, gene_name: &str) -> bool {
        let Some(set) = self.retain_genes_by_chrom.get(chrom_id as usize) else {
            return false;
        };
        !set.is_empty() && set.contains(gene_name)
    }

    #[inline]
    fn overlaps_variant(&self, chrom_id: u32, gene_start: u32, gene_end: u32) -> bool {
        let Some(ivs) = self.intervals_by_chrom.get(chrom_id as usize) else {
            return false;
        };
        if ivs.is_empty() {
            return false;
        }
        let i = ivs.partition_point(|&(_, e)| e < gene_start);
        i < ivs.len() && ivs[i].0 <= gene_end
    }

    fn gene_matches(&self, chrom_id: u32, gtxs: &[RawTxAccum]) -> bool {
        if !self
            .chrom_active
            .get(chrom_id as usize)
            .copied()
            .unwrap_or(false)
        {
            return false;
        }
        let set = &self.retain_genes_by_chrom[chrom_id as usize];
        if !set.is_empty() && gtxs.iter().any(|tx| set.contains(&tx.gene_name)) {
            return true;
        }
        let mut min_s = u32::MAX;
        let mut max_e = 0u32;
        for tx in gtxs {
            for &(s, e) in &tx.exons {
                min_s = min_s.min(s);
                max_e = max_e.max(e);
            }
        }
        min_s <= max_e && self.overlaps_variant(chrom_id, min_s, max_e)
    }
}

/// Canonical transcript model reconstructed from GTF2.2 + [`ExonSeqProvider`].
#[derive(Clone, Debug)]
pub struct CanonicalTx {
    pub gene_name: String,
    pub tx_id: String,
    pub is_pos: bool,
    pub is_mito: bool,
    pub tx_start: u32,
    pub tx_end: u32,
    /// Exons in 5'->3' transcript order as 1-based inclusive genomic intervals `(start, end)`.
    pub exons_tx_order: Vec<(u32, u32)>,
    /// Cumulative 0-based nucleotide offsets in `tx_seq` (len == `exons_tx_order.len() + 1`).
    pub exon_tx_offsets: Vec<usize>,
    /// Spliced 5'->3' transcript sequence (`Vec::new()` for non-coding transcripts).
    pub tx_seq: Vec<u8>,
    /// 0-based offset of CDS start in `tx_seq` (`None` for non-coding transcripts).
    pub cds_start_tx: Option<usize>,
    /// 0-based exclusive end of CDS (including stop codon) in `tx_seq`.
    pub cds_end_tx: Option<usize>,
    /// Phase (`0/1/2`) of the 5'-most CDS feature.
    pub cds_start_phase: u8,
}

/// Per-chromosome interval index of canonical transcripts for fast variant ORF/HGVS/NMD annotation.
pub struct OrfAnnotator {
    by_chrom: Vec<Vec<CanonicalTx>>,
    prefix_max_end: Vec<Vec<u32>>,
    pub num_coding_txs: usize,
    pub num_total_txs: usize,
}

impl OrfAnnotator {
    /// Construct an empty annotator for `num_chroms` chromosomes.
    pub fn empty(num_chroms: usize) -> Self {
        Self {
            by_chrom: vec![Vec::new(); num_chroms],
            prefix_max_end: vec![Vec::new(); num_chroms],
            num_coding_txs: 0,
            num_total_txs: 0,
        }
    }

    /// Build canonical transcript models from a GTF2.2 file (plain `.gtf` or `.gtf.gz`) paired
    /// with any [`ExonSeqProvider`].
    ///
    /// Uses Loris's pipelined multi-threaded `.gtf.gz` slab parser (or parallel seekable
    /// plain-GTF chunking) when `n_threads > 1`, with automatic fallback if a GTF does not
    /// group gene records contiguously.
    pub fn from_gtf<P: ExonSeqProvider, S: AsRef<str>>(
        gtf_path: &Path,
        chrom_names: &[S],
        provider: &P,
        n_threads: usize,
        locus_filter: Option<&OrfLocusFilter>,
    ) -> Result<Self> {
        let num_chroms = chrom_names.len();
        if let Some(flt) = locus_filter {
            if flt.is_empty() {
                return Ok(Self::empty(num_chroms));
            }
        }

        let mut canon_to_cid: FxHashMap<String, u32> =
            FxHashMap::with_capacity_and_hasher(num_chroms, Default::default());
        let mut is_mito_chrom = vec![false; num_chroms];
        for (i, name) in chrom_names.iter().enumerate() {
            let bare = canonical_chrom_bare(name.as_ref());
            if bare == "MT" {
                is_mito_chrom[i] = true;
            }
            if locus_filter.is_none_or(|flt| flt.chrom_is_active(i as u32)) {
                canon_to_cid.entry(bare).or_insert(i as u32);
            }
        }

        let mut f = File::open(gtf_path).map_err(|e| AnnoError::io_path(gtf_path, e))?;
        let file_len = f.metadata().map(|m| m.len()).unwrap_or(0);
        let (magic, n_magic) = read_magic_bytes(&mut f).map_err(|e| AnnoError::io_path(gtf_path, e))?;
        let is_gz = n_magic >= 2 && magic == [0x1f, 0x8b];
        let seekable = f.seek(SeekFrom::Start(0)).is_ok();
        let prefix = if seekable {
            Vec::new()
        } else {
            magic[..n_magic].to_vec()
        };
        let finders = GtfFinders::new();
        let n_threads = n_threads.max(1);
        let in_rayon_pool = rayon::current_thread_index().is_some();

        let mut by_chrom: Vec<Vec<CanonicalTx>> = vec![Vec::new(); num_chroms];
        let mut num_coding = 0usize;
        let mut num_total = 0usize;

        let streamed_tail: Option<Vec<(u32, CanonicalTx, bool)>> = if is_gz {
            let chained = Cursor::new(prefix).chain(f);
            let gz = MultiGzDecoder::new(BufReader::with_capacity(GTF_GZ_READ_BUF_LEN, chained));
            // Only spawn the blocking-channel Rayon slab pipeline when called from outside a
            // Rayon worker pool (avoiding nested-Rayon deadlock) and on seekable files large
            // enough to amortize slab threading.
            if n_threads > 1 && seekable && file_len >= GTF_GZ_PIPELINE_MIN_BYTES && !in_rayon_pool
            {
                let outcomes = parse_gtf_gz_pipelined_streaming(
                    gz,
                    file_len,
                    &canon_to_cid,
                    &is_mito_chrom,
                    &finders,
                    provider,
                    n_threads,
                    locus_filter,
                )?;
                reduce_streaming_outcomes(
                    outcomes,
                    &mut by_chrom,
                    &mut num_coding,
                    &mut num_total,
                    &is_mito_chrom,
                    provider,
                    n_threads,
                    locus_filter,
                )
            } else {
                let outcome = parse_gtf_stream_streaming(
                    gz,
                    true,
                    false,
                    false,
                    &canon_to_cid,
                    &is_mito_chrom,
                    &finders,
                    provider,
                    locus_filter,
                )?;
                reduce_streaming_outcomes(
                    vec![outcome],
                    &mut by_chrom,
                    &mut num_coding,
                    &mut num_total,
                    &is_mito_chrom,
                    provider,
                    n_threads,
                    locus_filter,
                )
            }
        } else if seekable && n_threads > 1 && file_len >= 512 * 1024 {
            let n_chunks = (n_threads * 2).clamp(2, 64);
            let ranges = compute_gtf_byte_ranges(&mut f, file_len, n_chunks)?;
            let last_idx = ranges.len().saturating_sub(1);
            let outcomes_res: Result<Vec<ChunkParseOutcome>> = ranges
                .into_par_iter()
                .enumerate()
                .map(|(idx_c, (start, end))| {
                    let mut cf =
                        File::open(gtf_path).map_err(|e| AnnoError::io_path(gtf_path, e))?;
                    cf.seek(SeekFrom::Start(start))
                        .map_err(|e| AnnoError::io_path(gtf_path, e))?;
                    let limited = cf.take(end - start);
                    parse_gtf_stream_streaming(
                        limited,
                        idx_c == 0,
                        idx_c > 0,
                        idx_c < last_idx,
                        &canon_to_cid,
                        &is_mito_chrom,
                        &finders,
                        provider,
                        locus_filter,
                    )
                })
                .collect();
            let outcomes = outcomes_res?;
            reduce_streaming_outcomes(
                outcomes,
                &mut by_chrom,
                &mut num_coding,
                &mut num_total,
                &is_mito_chrom,
                provider,
                n_threads,
                locus_filter,
            )
        } else {
            let chained = Cursor::new(prefix).chain(f);
            let outcome = parse_gtf_stream_streaming(
                chained,
                true,
                false,
                false,
                &canon_to_cid,
                &is_mito_chrom,
                &finders,
                provider,
                locus_filter,
            )?;
            reduce_streaming_outcomes(
                vec![outcome],
                &mut by_chrom,
                &mut num_coding,
                &mut num_total,
                &is_mito_chrom,
                provider,
                n_threads,
                locus_filter,
            )
        };

        let tail_built = if let Some(b) = streamed_tail {
            b
        } else {
            if !seekable {
                return Err(AnnoError::InvalidGtf(format!(
                    "non-contiguous GTF cannot be re-read from non-seekable stream '{}'",
                    gtf_path.display()
                )));
            }
            // Non-contiguous GTF fallback: reset and perform full two-pass parse.
            for list in &mut by_chrom {
                list.clear();
            }
            num_coding = 0;
            num_total = 0;
            let raw_txs = if is_gz {
                let gz_file = File::open(gtf_path).map_err(|e| AnnoError::io_path(gtf_path, e))?;
                let gz =
                    MultiGzDecoder::new(BufReader::with_capacity(GTF_GZ_READ_BUF_LEN, gz_file));
                parse_gtf_stream(gz, true, &canon_to_cid, &finders)?
            } else {
                let f2 = File::open(gtf_path).map_err(|e| AnnoError::io_path(gtf_path, e))?;
                parse_gtf_stream(f2, true, &canon_to_cid, &finders)?
            };
            select_canonical_from_unreduced(
                raw_txs,
                &is_mito_chrom,
                provider,
                n_threads,
                locus_filter,
            )
        };

        for (cid, tx, is_coding) in tail_built {
            if is_coding {
                num_coding += 1;
            }
            by_chrom[cid as usize].push(tx);
            num_total += 1;
        }

        let mut prefix_max_end = Vec::with_capacity(num_chroms);
        for list in &mut by_chrom {
            list.sort_unstable_by(|a, b| {
                (a.tx_start, a.tx_end, &a.tx_id).cmp(&(b.tx_start, b.tx_end, &b.tx_id))
            });
            let mut pmax = Vec::with_capacity(list.len());
            let mut cur_max = 0u32;
            for tx in list.iter() {
                cur_max = cur_max.max(tx.tx_end);
                pmax.push(cur_max);
            }
            prefix_max_end.push(pmax);
        }

        Ok(Self {
            by_chrom,
            prefix_max_end,
            num_coding_txs: num_coding,
            num_total_txs: num_total,
        })
    }

    /// Build canonical transcript models directly from in-memory GTF bytes (useful for tests).
    pub fn from_gtf_bytes<P: ExonSeqProvider, S: AsRef<str>>(
        gtf_bytes: &[u8],
        chrom_names: &[S],
        provider: &P,
    ) -> Result<Self> {
        let num_chroms = chrom_names.len();
        let mut canon_to_cid: FxHashMap<String, u32> =
            FxHashMap::with_capacity_and_hasher(num_chroms, Default::default());
        let mut is_mito_chrom = vec![false; num_chroms];
        for (i, name) in chrom_names.iter().enumerate() {
            let bare = canonical_chrom_bare(name.as_ref());
            if bare == "MT" {
                is_mito_chrom[i] = true;
            }
            canon_to_cid.entry(bare).or_insert(i as u32);
        }
        let finders = GtfFinders::new();
        let raw_txs = parse_gtf_stream(Cursor::new(gtf_bytes), true, &canon_to_cid, &finders)?;
        let built =
            select_canonical_from_unreduced(raw_txs, &is_mito_chrom, provider, 1, None);

        let mut by_chrom: Vec<Vec<CanonicalTx>> = vec![Vec::new(); num_chroms];
        let mut num_coding = 0usize;
        let mut num_total = 0usize;
        for (cid, tx, is_coding) in built {
            if is_coding {
                num_coding += 1;
            }
            by_chrom[cid as usize].push(tx);
            num_total += 1;
        }
        let mut prefix_max_end = Vec::with_capacity(num_chroms);
        for list in &mut by_chrom {
            list.sort_unstable_by(|a, b| {
                (a.tx_start, a.tx_end, &a.tx_id).cmp(&(b.tx_start, b.tx_end, &b.tx_id))
            });
            let mut pmax = Vec::with_capacity(list.len());
            let mut cur_max = 0u32;
            for tx in list.iter() {
                cur_max = cur_max.max(tx.tx_end);
                pmax.push(cur_max);
            }
            prefix_max_end.push(pmax);
        }
        Ok(Self {
            by_chrom,
            prefix_max_end,
            num_coding_txs: num_coding,
            num_total_txs: num_total,
        })
    }

    /// Read-only view of canonical transcripts indexed on `chrom_id`.
    #[inline]
    pub fn canonical_txs(&self, chrom_id: u32) -> &[CanonicalTx] {
        self.by_chrom
            .get(chrom_id as usize)
            .map_or(&[], Vec::as_slice)
    }

    /// Annotate a variant `(chrom_id, pos_1based, ref_allele, alt_allele)` with gene, canonical
    /// transcript, coding consequence, 3'-shifted HGVS `c.` & `p.`, canonical/extended splice
    /// site, and 50-nt EJC NMD + Lindeboom `NMD_Escape`.
    pub fn annotate(
        &self,
        chrom_id: u32,
        pos: u32,
        ref_allele: &[u8],
        alt_allele: &[u8],
    ) -> VariantOrfAnnotation {
        let Some(txs) = self.by_chrom.get(chrom_id as usize) else {
            return VariantOrfAnnotation::default();
        };
        if txs.is_empty() || ref_allele.is_empty() || alt_allele.is_empty() {
            return VariantOrfAnnotation::default();
        }
        let pmax = &self.prefix_max_end[chrom_id as usize];
        let span_end = pos.saturating_add(ref_allele.len().saturating_sub(1) as u32);
        let query_lo = pos.saturating_sub(VARIANT_LOCUS_PAD);
        let query_hi = span_end.saturating_add(VARIANT_LOCUS_PAD);

        // First transcript with `prefix_max_end >= query_lo`
        let lo = pmax.partition_point(|&m| m < query_lo);
        let mut best: Option<VariantOrfAnnotation> = None;
        for tx in &txs[lo..] {
            if tx.tx_start > query_hi {
                break;
            }
            if tx.tx_end < query_lo {
                continue;
            }
            let ann = annotate_on_tx(tx, pos, ref_allele, alt_allele);
            let take = match &best {
                None => true,
                Some(prev) => ann.consequence.severity() > prev.consequence.severity(),
            };
            if take {
                best = Some(ann);
            }
        }
        best.unwrap_or_default()
    }
}

// ── GTF2.2 pipelined parser internals ─────────────────────────────────────────

struct RawTxAccum {
    chrom_id: u32,
    gene_id: String,
    gene_name: String,
    tx_id: String,
    is_pos: bool,
    biotype_rank: u8,
    tag_rank: u8,
    exons: Vec<(u32, u32)>,
    cds: Vec<(u32, u32, u8)>,
    stops: Vec<(u32, u32)>,
}

#[derive(Copy, Clone, Eq, PartialEq)]
enum GtfFeat {
    Transcript,
    Exon,
    Cds,
    StopCodon,
}

const BIOTYPE_UNSET: u8 = u8::MAX;

#[inline]
fn biotype_priority_bytes(attrs: &[u8], finders: &GtfFinders) -> Option<u8> {
    let bt_bytes = extract_gtf_attr_bytes(attrs, &finders.tx_type)
        .or_else(|| extract_gtf_attr_bytes(attrs, &finders.tx_biotype))?;
    Some(match bt_bytes {
        b"protein_coding" => 0,
        b"nonsense_mediated_decay" | b"non_stop_decay" => 2,
        _ => 1,
    })
}

struct GtfFinders {
    tx_id: memmem::Finder<'static>,
    gene_id: memmem::Finder<'static>,
    gene_name: memmem::Finder<'static>,
    tx_type: memmem::Finder<'static>,
    tx_biotype: memmem::Finder<'static>,
    tag: memmem::Finder<'static>,
    mane: memmem::Finder<'static>,
}

impl GtfFinders {
    fn new() -> Self {
        Self {
            tx_id: memmem::Finder::new(b"transcript_id \""),
            gene_id: memmem::Finder::new(b"gene_id \""),
            gene_name: memmem::Finder::new(b"gene_name \""),
            tx_type: memmem::Finder::new(b"transcript_type \""),
            tx_biotype: memmem::Finder::new(b"transcript_biotype \""),
            tag: memmem::Finder::new(b"tag "),
            mane: memmem::Finder::new(b"MANE_Select"),
        }
    }
}

fn hash_cid_bytes(chrom_id: u32, bytes: &[u8]) -> u64 {
    let mut h = FxHasher::default();
    chrom_id.hash(&mut h);
    bytes.hash(&mut h);
    h.finish()
}

struct TxIndex {
    by_hash: FxHashMap<u64, usize>,
    collisions: Vec<(u64, usize)>,
}

impl TxIndex {
    fn new() -> Self {
        Self {
            by_hash: FxHashMap::default(),
            collisions: Vec::new(),
        }
    }

    fn with_capacity(cap: usize) -> Self {
        Self {
            by_hash: FxHashMap::with_capacity_and_hasher(cap, Default::default()),
            collisions: Vec::new(),
        }
    }

    fn get(&self, txs: &[RawTxAccum], h: u64, chrom_id: u32, tx_id: &[u8]) -> Option<usize> {
        let &first_idx = self.by_hash.get(&h)?;
        let first = &txs[first_idx];
        if first.chrom_id == chrom_id && first.tx_id.as_bytes() == tx_id {
            return Some(first_idx);
        }
        for &(ch, idx) in &self.collisions {
            if ch == h {
                let tx = &txs[idx];
                if tx.chrom_id == chrom_id && tx.tx_id.as_bytes() == tx_id {
                    return Some(idx);
                }
            }
        }
        None
    }

    fn insert(&mut self, h: u64, idx: usize) {
        if let Entry::Vacant(v) = self.by_hash.entry(h) {
            v.insert(idx);
        } else {
            self.collisions.push((h, idx));
        }
    }
}

fn read_magic_bytes(f: &mut File) -> std::io::Result<([u8; 2], usize)> {
    let mut magic = [0u8; 2];
    let mut total = 0usize;
    while total < magic.len() {
        match f.read(&mut magic[total..]) {
            Ok(0) => break,
            Ok(n) => total += n,
            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e),
        }
    }
    Ok((magic, total))
}

fn compute_gtf_byte_ranges(
    f: &mut File,
    file_len: u64,
    n_chunks: usize,
) -> Result<Vec<(u64, u64)>> {
    let mut boundaries = Vec::with_capacity(n_chunks + 1);
    boundaries.push(0u64);
    let mut probe_buf = [0u8; 8192];

    for i in 1..n_chunks {
        let target = (file_len as u128 * i as u128 / n_chunks as u128) as u64;
        let prev = *boundaries.last().unwrap();
        if target <= prev || target >= file_len {
            continue;
        }
        f.seek(SeekFrom::Start(target))?;
        let mut pos = target;
        let mut found = None;
        while pos < file_len {
            let n = match f.read(&mut probe_buf) {
                Ok(0) => break,
                Ok(n) => n,
                Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
                Err(e) => return Err(e.into()),
            };
            let lim = (n as u64).min(file_len - pos) as usize;
            if let Some(nl) = memchr::memchr(b'\n', &probe_buf[..lim]) {
                found = Some(pos + nl as u64 + 1);
                break;
            }
            pos += lim as u64;
        }
        let next_bound = found.unwrap_or(file_len).min(file_len);
        if next_bound >= file_len {
            break;
        }
        if next_bound > prev {
            boundaries.push(next_bound);
        }
    }

    boundaries.push(file_len);
    let mut ranges = Vec::with_capacity(boundaries.len().saturating_sub(1));
    for w in boundaries.windows(2) {
        if w[0] < w[1] {
            ranges.push((w[0], w[1]));
        }
    }
    Ok(ranges)
}

fn parse_gtf_stream<R: Read>(
    mut rdr: R,
    strip_bom: bool,
    canon_to_cid: &FxHashMap<String, u32>,
    finders: &GtfFinders,
) -> Result<Vec<RawTxAccum>> {
    let mut tx_index = TxIndex::new();
    let mut txs: Vec<RawTxAccum> = Vec::new();

    let mut last_chrom_raw: Vec<u8> = Vec::new();
    let mut last_chrom_cid: Option<u32> = None;
    let mut has_last_chrom = false;

    let mut last_tx_cid: Option<u32> = None;
    let mut last_tx_id: Vec<u8> = Vec::new();
    let mut last_tx_idx: usize = 0;

    let mut buf = vec![0u8; GTF_READ_BUF_LEN];
    let mut valid = 0usize;
    let mut first = strip_bom;

    let mut process_line = |mut line: &[u8]| -> Result<()> {
        if first {
            first = false;
            line = line.strip_prefix(&[0xEF, 0xBB, 0xBF]).unwrap_or(line);
        }
        while let Some(&b'\r') = line.last() {
            line = &line[..line.len() - 1];
        }
        if line.is_empty() || line[0] == b'#' {
            return Ok(());
        }
        let Some((col0, rest)) = next_tab(line) else {
            return Ok(());
        };
        let Some((_col1, rest)) = next_tab(rest) else {
            return Ok(());
        };
        let Some((col2, rest)) = next_tab(rest) else {
            return Ok(());
        };
        let feat = match col2 {
            b"transcript" => GtfFeat::Transcript,
            b"exon" => GtfFeat::Exon,
            b"CDS" => GtfFeat::Cds,
            b"stop_codon" => GtfFeat::StopCodon,
            _ => return Ok(()),
        };
        let Some((col3, rest)) = next_tab(rest) else {
            return Ok(());
        };
        let Some((col4, rest)) = next_tab(rest) else {
            return Ok(());
        };
        let Some((_col5, rest)) = next_tab(rest) else {
            return Ok(());
        };
        let Some((col6, rest)) = next_tab(rest) else {
            return Ok(());
        };
        let Some((col7, rest)) = next_tab(rest) else {
            return Ok(());
        };
        let attrs = match memchr::memchr(b'\t', rest) {
            Some(t) => &rest[..t],
            None => rest,
        };

        let chrom_id = if has_last_chrom && col0 == last_chrom_raw.as_slice() {
            match last_chrom_cid {
                Some(cid) => cid,
                None => return Ok(()),
            }
        } else {
            last_chrom_raw.clear();
            last_chrom_raw.extend_from_slice(col0);
            has_last_chrom = true;
            let col0_str = std::str::from_utf8(col0)
                .map_err(|e| AnnoError::InvalidGtf(format!("non-UTF-8 chrom: {e}")))?;
            let cid = canon_to_cid.get(&canonical_chrom_bare(col0_str)).copied();
            last_chrom_cid = cid;
            match cid {
                Some(cid) => cid,
                None => return Ok(()),
            }
        };

        let (Some(start), Some(end)) = (parse_u32_bytes(col3), parse_u32_bytes(col4)) else {
            return Ok(());
        };
        if start == 0 || start > end {
            return Ok(());
        }
        let is_pos = col6 != b"-";
        let Some(tx_id_bytes) = extract_gtf_attr_bytes(attrs, &finders.tx_id) else {
            return Ok(());
        };

        let (tx_idx, is_new) =
            if last_tx_cid == Some(chrom_id) && tx_id_bytes == last_tx_id.as_slice() {
                (last_tx_idx, false)
            } else {
                let h = hash_cid_bytes(chrom_id, tx_id_bytes);
                if let Some(existing_idx) = tx_index.get(&txs, h, chrom_id, tx_id_bytes) {
                    last_tx_cid = Some(chrom_id);
                    last_tx_id.clear();
                    last_tx_id.extend_from_slice(tx_id_bytes);
                    last_tx_idx = existing_idx;
                    (existing_idx, false)
                } else {
                    let tx_id_str = std::str::from_utf8(tx_id_bytes)
                        .map_err(|e| AnnoError::InvalidGtf(format!("non-UTF-8 tx_id: {e}")))?;
                    let gene_id_bytes =
                        extract_gtf_attr_bytes(attrs, &finders.gene_id).unwrap_or(tx_id_bytes);
                    let gene_name_bytes =
                        extract_gtf_attr_bytes(attrs, &finders.gene_name).unwrap_or(gene_id_bytes);
                    let gene_id_str = std::str::from_utf8(gene_id_bytes)
                        .map_err(|e| AnnoError::InvalidGtf(format!("non-UTF-8 gene_id: {e}")))?;
                    let gene_name_str = std::str::from_utf8(gene_name_bytes)
                        .map_err(|e| AnnoError::InvalidGtf(format!("non-UTF-8 gene_name: {e}")))?;
                    let biotype_rank = biotype_priority_bytes(attrs, finders).unwrap_or(BIOTYPE_UNSET);
                    let tag_rank = tag_priority_bytes(attrs, &finders.tag);
                    let new_idx = txs.len();
                    txs.push(RawTxAccum {
                        chrom_id,
                        gene_id: gene_id_str.to_owned(),
                        gene_name: gene_name_str.to_owned(),
                        tx_id: tx_id_str.to_owned(),
                        is_pos,
                        biotype_rank,
                        tag_rank,
                        exons: Vec::new(),
                        cds: Vec::new(),
                        stops: Vec::new(),
                    });
                    tx_index.insert(h, new_idx);
                    last_tx_cid = Some(chrom_id);
                    last_tx_id.clear();
                    last_tx_id.extend_from_slice(tx_id_bytes);
                    last_tx_idx = new_idx;
                    (new_idx, true)
                }
            };

        let entry = &mut txs[tx_idx];
        if !is_new {
            if entry.tag_rank > 0 {
                entry.tag_rank =
                    update_tag_rank(attrs, entry.tag_rank, &finders.tag, &finders.mane);
            }
            if entry.biotype_rank == BIOTYPE_UNSET || feat == GtfFeat::Transcript {
                if let Some(br) = biotype_priority_bytes(attrs, finders) {
                    entry.biotype_rank = br;
                }
            }
        }

        match feat {
            GtfFeat::Transcript => {}
            GtfFeat::Exon => entry.exons.push((start, end)),
            GtfFeat::Cds => {
                let phase = parse_phase_bytes(col7);
                entry.cds.push((start, end, phase));
            }
            GtfFeat::StopCodon => entry.stops.push((start, end)),
        }
        Ok(())
    };

    loop {
        if valid == buf.len() {
            buf.resize(buf.len() * 2, 0);
        }
        let n = match rdr.read(&mut buf[valid..]) {
            Ok(n) => n,
            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e.into()),
        };
        if n == 0 {
            if valid > 0 {
                process_line(&buf[..valid])?;
            }
            break;
        }
        valid += n;
        if let Some(last_nl) = memchr::memrchr(b'\n', &buf[..valid]) {
            let mut start = 0usize;
            for nl in memchr::memchr_iter(b'\n', &buf[..=last_nl]) {
                process_line(&buf[start..nl])?;
                start = nl + 1;
            }
            let rem = valid - (last_nl + 1);
            if rem > 0 {
                buf.copy_within(last_nl + 1..valid, 0);
            }
            valid = rem;
        }
    }

    Ok(txs)
}

fn merge_gtf_chunks(chunk_txs: Vec<Vec<RawTxAccum>>) -> Vec<RawTxAccum> {
    let total_est: usize = chunk_txs.iter().map(Vec::len).sum();
    let mut merged: Vec<RawTxAccum> = Vec::with_capacity(total_est);
    let mut tx_index = TxIndex::with_capacity(total_est);

    for chunk in chunk_txs {
        for tx in chunk {
            let h = hash_cid_bytes(tx.chrom_id, tx.tx_id.as_bytes());
            if let Some(existing_idx) = tx_index.get(&merged, h, tx.chrom_id, tx.tx_id.as_bytes()) {
                let dst = &mut merged[existing_idx];
                dst.tag_rank = dst.tag_rank.min(tx.tag_rank);
                if dst.biotype_rank == BIOTYPE_UNSET {
                    dst.biotype_rank = tx.biotype_rank;
                } else if tx.biotype_rank != BIOTYPE_UNSET {
                    dst.biotype_rank = dst.biotype_rank.min(tx.biotype_rank);
                }
                dst.exons.extend(tx.exons);
                dst.cds.extend(tx.cds);
                dst.stops.extend(tx.stops);
            } else {
                let new_idx = merged.len();
                tx_index.insert(h, new_idx);
                merged.push(tx);
            }
        }
    }

    merged
}

struct StreamingChunkOut {
    built: Vec<(u32, CanonicalTx, bool)>,
    boundary_txs: Vec<RawTxAccum>,
    interior_gene_hashes: Vec<u64>,
}

enum ChunkParseOutcome {
    Streaming(StreamingChunkOut),
    NonContiguous,
}

struct StreamingGeneParser<'a, P: ExonSeqProvider> {
    canon_to_cid: &'a FxHashMap<String, u32>,
    is_mito_chrom: &'a [bool],
    finders: &'a GtfFinders,
    provider: &'a P,
    filter: Option<&'a OrfLocusFilter>,

    built: Vec<(u32, CanonicalTx, bool)>,
    boundary_txs: Vec<RawTxAccum>,
    seen_interior_genes: FxHashSet<u64>,

    first_line: bool,
    has_leading_boundary: bool,
    has_trailing_boundary: bool,
    is_first_gene: bool,
    first_gene_hash: Option<u64>,

    cur_gene_cid: Option<u32>,
    cur_gene_id: Vec<u8>,
    cur_gene_txs: Vec<RawTxAccum>,
    cur_gene_tx_index: Option<TxIndex>,
    cur_gene_min_start: u32,
    cur_gene_max_end: u32,
    cur_gene_retain_hit: bool,

    last_chrom_raw: Vec<u8>,
    last_chrom_cid: Option<u32>,
    has_last_chrom: bool,
    last_tx_cid: Option<u32>,
    last_tx_id: Vec<u8>,
    last_tx_idx: usize,
    genomic_buf: Vec<u8>,
}

impl<'a, P: ExonSeqProvider> StreamingGeneParser<'a, P> {
    fn new(
        canon_to_cid: &'a FxHashMap<String, u32>,
        is_mito_chrom: &'a [bool],
        finders: &'a GtfFinders,
        provider: &'a P,
        filter: Option<&'a OrfLocusFilter>,
    ) -> Self {
        Self {
            canon_to_cid,
            is_mito_chrom,
            finders,
            provider,
            filter,
            built: Vec::new(),
            boundary_txs: Vec::new(),
            seen_interior_genes: FxHashSet::default(),
            first_line: false,
            has_leading_boundary: false,
            has_trailing_boundary: false,
            is_first_gene: true,
            first_gene_hash: None,
            cur_gene_cid: None,
            cur_gene_id: Vec::new(),
            cur_gene_txs: Vec::new(),
            cur_gene_tx_index: None,
            cur_gene_min_start: u32::MAX,
            cur_gene_max_end: 0,
            cur_gene_retain_hit: false,
            last_chrom_raw: Vec::new(),
            last_chrom_cid: None,
            has_last_chrom: false,
            last_tx_cid: None,
            last_tx_id: Vec::new(),
            last_tx_idx: 0,
            genomic_buf: Vec::new(),
        }
    }

    fn begin_slab(
        &mut self,
        strip_bom: bool,
        has_leading_boundary: bool,
        has_trailing_boundary: bool,
    ) {
        self.first_line = strip_bom;
        self.has_leading_boundary = has_leading_boundary;
        self.has_trailing_boundary = has_trailing_boundary;
        self.is_first_gene = true;
        self.first_gene_hash = None;
        self.cur_gene_cid = None;
        self.cur_gene_id.clear();
        self.cur_gene_txs.clear();
        self.cur_gene_tx_index = None;
        self.cur_gene_min_start = u32::MAX;
        self.cur_gene_max_end = 0;
        self.cur_gene_retain_hit = false;
        self.last_tx_cid = None;
    }

    fn flush_cur_gene(&mut self, is_eof: bool) -> Result<bool> {
        let Some(cid) = self.cur_gene_cid else {
            return Ok(true);
        };
        let gh = hash_cid_bytes(cid, self.cur_gene_id.as_slice());
        let is_boundary = (self.is_first_gene && self.has_leading_boundary)
            || (is_eof && self.has_trailing_boundary);
        if is_boundary {
            if self.seen_interior_genes.contains(&gh) {
                return Ok(false);
            }
            if self.is_first_gene && self.has_leading_boundary {
                self.first_gene_hash = Some(gh);
            }
            let gid_str = std::str::from_utf8(self.cur_gene_id.as_slice())
                .map_err(|e| AnnoError::InvalidGtf(format!("non-UTF-8 gene_id: {e}")))?;
            for mut tx in self.cur_gene_txs.drain(..) {
                tx.gene_id = gid_str.to_owned();
                self.boundary_txs.push(tx);
            }
        } else {
            if self.first_gene_hash == Some(gh) || !self.seen_interior_genes.insert(gh) {
                return Ok(false);
            }
            let keep = match self.filter {
                None => true,
                Some(flt) => {
                    self.cur_gene_retain_hit
                        || (self.cur_gene_min_start <= self.cur_gene_max_end
                            && flt.overlaps_variant(
                                cid,
                                self.cur_gene_min_start,
                                self.cur_gene_max_end,
                            ))
                }
            };
            if keep {
                if let Some((winner, exon_len)) = select_best_tx_for_gene(&mut self.cur_gene_txs) {
                    if let Some(canon) = build_canonical_tx(
                        self.provider,
                        self.is_mito_chrom,
                        winner,
                        exon_len,
                        &mut self.genomic_buf,
                    ) {
                        self.built.push(canon);
                    }
                }
            } else {
                self.cur_gene_txs.clear();
            }
        }
        self.is_first_gene = false;
        self.cur_gene_cid = None;
        self.cur_gene_id.clear();
        self.cur_gene_txs.clear();
        self.cur_gene_tx_index = None;
        self.cur_gene_min_start = u32::MAX;
        self.cur_gene_max_end = 0;
        self.cur_gene_retain_hit = false;
        self.last_tx_cid = None;
        Ok(true)
    }

    fn process_line(&mut self, mut line: &[u8]) -> Result<bool> {
        if self.first_line {
            self.first_line = false;
            line = line.strip_prefix(&[0xEF, 0xBB, 0xBF]).unwrap_or(line);
        }
        while let Some(&b'\r') = line.last() {
            line = &line[..line.len() - 1];
        }
        if line.is_empty() || line[0] == b'#' {
            return Ok(true);
        }
        let Some((col0, rest)) = next_tab(line) else {
            return Ok(true);
        };
        let Some((_col1, rest)) = next_tab(rest) else {
            return Ok(true);
        };
        let Some((col2, rest)) = next_tab(rest) else {
            return Ok(true);
        };
        let feat = match col2 {
            b"transcript" => GtfFeat::Transcript,
            b"exon" => GtfFeat::Exon,
            b"CDS" => GtfFeat::Cds,
            b"stop_codon" => GtfFeat::StopCodon,
            _ => return Ok(true),
        };
        let Some((col3, rest)) = next_tab(rest) else {
            return Ok(true);
        };
        let Some((col4, rest)) = next_tab(rest) else {
            return Ok(true);
        };
        let Some((_col5, rest)) = next_tab(rest) else {
            return Ok(true);
        };
        let Some((col6, rest)) = next_tab(rest) else {
            return Ok(true);
        };
        let Some((col7, rest)) = next_tab(rest) else {
            return Ok(true);
        };
        let attrs = match memchr::memchr(b'\t', rest) {
            Some(t) => &rest[..t],
            None => rest,
        };

        let chrom_id = if self.has_last_chrom && col0 == self.last_chrom_raw.as_slice() {
            match self.last_chrom_cid {
                Some(cid) => cid,
                None => return Ok(true),
            }
        } else {
            self.last_chrom_raw.clear();
            self.last_chrom_raw.extend_from_slice(col0);
            self.has_last_chrom = true;
            let col0_str = std::str::from_utf8(col0)
                .map_err(|e| AnnoError::InvalidGtf(format!("non-UTF-8 chrom: {e}")))?;
            let cid = self.canon_to_cid.get(&canonical_chrom_bare(col0_str)).copied();
            self.last_chrom_cid = cid;
            match cid {
                Some(cid) => cid,
                None => return Ok(true),
            }
        };

        let (Some(start), Some(end)) = (parse_u32_bytes(col3), parse_u32_bytes(col4)) else {
            return Ok(true);
        };
        if start == 0 || start > end {
            return Ok(true);
        }
        let is_pos = col6 != b"-";
        let Some(tx_id_bytes) = extract_gtf_attr_bytes(attrs, &self.finders.tx_id) else {
            return Ok(true);
        };

        let (tx_idx, is_new) =
            if self.last_tx_cid == Some(chrom_id) && tx_id_bytes == self.last_tx_id.as_slice() {
                (self.last_tx_idx, false)
            } else {
                let gene_id_bytes =
                    extract_gtf_attr_bytes(attrs, &self.finders.gene_id).unwrap_or(tx_id_bytes);
                let same_gene = self.cur_gene_cid == Some(chrom_id)
                    && gene_id_bytes == self.cur_gene_id.as_slice();
                if !same_gene {
                    if self.cur_gene_cid.is_some() && !self.flush_cur_gene(false)? {
                        return Ok(false);
                    }
                    self.cur_gene_cid = Some(chrom_id);
                    self.cur_gene_id.clear();
                    self.cur_gene_id.extend_from_slice(gene_id_bytes);
                }

                let existing_idx = if let Some(ref idx_map) = self.cur_gene_tx_index {
                    let h = hash_cid_bytes(chrom_id, tx_id_bytes);
                    idx_map.get(&self.cur_gene_txs, h, chrom_id, tx_id_bytes)
                } else {
                    self.cur_gene_txs
                        .iter()
                        .position(|t| t.chrom_id == chrom_id && t.tx_id.as_bytes() == tx_id_bytes)
                };

                if let Some(ei) = existing_idx {
                    self.last_tx_cid = Some(chrom_id);
                    self.last_tx_id.clear();
                    self.last_tx_id.extend_from_slice(tx_id_bytes);
                    self.last_tx_idx = ei;
                    (ei, false)
                } else {
                    let tx_id_str = std::str::from_utf8(tx_id_bytes)
                        .map_err(|e| AnnoError::InvalidGtf(format!("non-UTF-8 tx_id: {e}")))?;
                    let gene_name_bytes = extract_gtf_attr_bytes(attrs, &self.finders.gene_name)
                        .unwrap_or(gene_id_bytes);
                    let gene_name_str = std::str::from_utf8(gene_name_bytes)
                        .map_err(|e| AnnoError::InvalidGtf(format!("non-UTF-8 gene_name: {e}")))?;
                    if let Some(flt) = self.filter {
                        if !self.cur_gene_retain_hit
                            && flt.matches_retained_gene(chrom_id, gene_name_str)
                        {
                            self.cur_gene_retain_hit = true;
                        }
                    }
                    let biotype_rank =
                        biotype_priority_bytes(attrs, self.finders).unwrap_or(BIOTYPE_UNSET);
                    let tag_rank = tag_priority_bytes(attrs, &self.finders.tag);
                    let new_idx = self.cur_gene_txs.len();
                    self.cur_gene_txs.push(RawTxAccum {
                        chrom_id,
                        gene_id: String::new(),
                        gene_name: gene_name_str.to_owned(),
                        tx_id: tx_id_str.to_owned(),
                        is_pos,
                        biotype_rank,
                        tag_rank,
                        exons: Vec::new(),
                        cds: Vec::new(),
                        stops: Vec::new(),
                    });
                    if let Some(ref mut idx_map) = self.cur_gene_tx_index {
                        idx_map.insert(hash_cid_bytes(chrom_id, tx_id_bytes), new_idx);
                    } else if self.cur_gene_txs.len() > 16 {
                        let mut idx_map = TxIndex::with_capacity(self.cur_gene_txs.len() * 2);
                        for (i, t) in self.cur_gene_txs.iter().enumerate() {
                            idx_map.insert(hash_cid_bytes(t.chrom_id, t.tx_id.as_bytes()), i);
                        }
                        self.cur_gene_tx_index = Some(idx_map);
                    }
                    self.last_tx_cid = Some(chrom_id);
                    self.last_tx_id.clear();
                    self.last_tx_id.extend_from_slice(tx_id_bytes);
                    self.last_tx_idx = new_idx;
                    (new_idx, true)
                }
            };

        let entry = &mut self.cur_gene_txs[tx_idx];
        if !is_new {
            if entry.tag_rank > 0 {
                entry.tag_rank = update_tag_rank(
                    attrs,
                    entry.tag_rank,
                    &self.finders.tag,
                    &self.finders.mane,
                );
            }
            if entry.biotype_rank == BIOTYPE_UNSET || feat == GtfFeat::Transcript {
                if let Some(br) = biotype_priority_bytes(attrs, self.finders) {
                    entry.biotype_rank = br;
                }
            }
        }

        match feat {
            GtfFeat::Transcript => {}
            GtfFeat::Exon => {
                self.cur_gene_min_start = self.cur_gene_min_start.min(start);
                self.cur_gene_max_end = self.cur_gene_max_end.max(end);
                entry.exons.push((start, end));
            }
            GtfFeat::Cds => {
                let phase = parse_phase_bytes(col7);
                entry.cds.push((start, end, phase));
            }
            GtfFeat::StopCodon => entry.stops.push((start, end)),
        }
        Ok(true)
    }

    fn process_slab(&mut self, data: &[u8]) -> Result<bool> {
        let mut start = 0usize;
        for nl in memchr::memchr_iter(b'\n', data) {
            if !self.process_line(&data[start..nl])? {
                return Ok(false);
            }
            start = nl + 1;
        }
        if start < data.len() && !self.process_line(&data[start..])? {
            return Ok(false);
        }
        if self.cur_gene_cid.is_some() && !self.flush_cur_gene(true)? {
            return Ok(false);
        }
        Ok(true)
    }

    fn into_output(self) -> StreamingChunkOut {
        let interior_gene_hashes: Vec<u64> = self.seen_interior_genes.into_iter().collect();
        StreamingChunkOut {
            built: self.built,
            boundary_txs: self.boundary_txs,
            interior_gene_hashes,
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn parse_gtf_stream_streaming<R: Read, P: ExonSeqProvider>(
    mut rdr: R,
    strip_bom: bool,
    has_leading_boundary: bool,
    has_trailing_boundary: bool,
    canon_to_cid: &FxHashMap<String, u32>,
    is_mito_chrom: &[bool],
    finders: &GtfFinders,
    provider: &P,
    filter: Option<&OrfLocusFilter>,
) -> Result<ChunkParseOutcome> {
    let mut parser =
        StreamingGeneParser::new(canon_to_cid, is_mito_chrom, finders, provider, filter);
    parser.begin_slab(strip_bom, has_leading_boundary, has_trailing_boundary);

    let mut buf = vec![0u8; GTF_READ_BUF_LEN];
    let mut valid = 0usize;

    loop {
        if valid == buf.len() {
            buf.resize(buf.len() * 2, 0);
        }
        let n = match rdr.read(&mut buf[valid..]) {
            Ok(n) => n,
            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e.into()),
        };
        if n == 0 {
            if valid > 0 && !parser.process_line(&buf[..valid])? {
                return Ok(ChunkParseOutcome::NonContiguous);
            }
            break;
        }
        valid += n;
        if let Some(last_nl) = memchr::memrchr(b'\n', &buf[..valid]) {
            let mut start = 0usize;
            for nl in memchr::memchr_iter(b'\n', &buf[..=last_nl]) {
                if !parser.process_line(&buf[start..nl])? {
                    return Ok(ChunkParseOutcome::NonContiguous);
                }
                start = nl + 1;
            }
            let rem = valid - (last_nl + 1);
            if rem > 0 {
                buf.copy_within(last_nl + 1..valid, 0);
            }
            valid = rem;
        }
    }

    if parser.cur_gene_cid.is_some() && !parser.flush_cur_gene(true)? {
        return Ok(ChunkParseOutcome::NonContiguous);
    }

    Ok(ChunkParseOutcome::Streaming(parser.into_output()))
}

#[allow(clippy::too_many_arguments)]
fn parse_gtf_gz_pipelined_streaming<R: Read + Send, P: ExonSeqProvider>(
    mut gz: R,
    file_len: u64,
    canon_to_cid: &FxHashMap<String, u32>,
    is_mito_chrom: &[bool],
    finders: &GtfFinders,
    provider: &P,
    n_threads: usize,
    filter: Option<&OrfLocusFilter>,
) -> Result<Vec<ChunkParseOutcome>> {
    let n_workers = (n_threads - 1).clamp(1, GTF_GZ_MAX_WORKERS);
    let est_uncompressed = file_len.saturating_mul(32);
    let target_slabs = (n_workers as u64).saturating_mul(8).max(1);
    let slab_bytes = ((est_uncompressed / target_slabs) as usize)
        .clamp(GTF_GZ_SLAB_MIN_BYTES, GTF_GZ_SLAB_MAX_BYTES);
    let pool_slabs = n_workers + 2;

    let (work_tx, work_rx) = mpsc::sync_channel::<(usize, usize, bool, Vec<u8>)>(pool_slabs);
    let (free_tx, free_rx) = mpsc::sync_channel::<Vec<u8>>(pool_slabs);
    for _ in 0..pool_slabs {
        let _ = free_tx.send(vec![0u8; slab_bytes]);
    }

    let work_rx = Mutex::new(work_rx);
    let cancel = AtomicBool::new(false);
    let worker_results: Vec<Mutex<Option<Result<ChunkParseOutcome>>>> =
        (0..n_workers).map(|_| Mutex::new(None)).collect();
    let producer_err_slot = Mutex::new(None::<AnnoError>);

    let work_rx_ref = &work_rx;
    let cancel_ref = &cancel;
    let worker_results_ref = &worker_results;
    let producer_err_ref = &producer_err_slot;

    rayon::scope(move |s| {
        for res_slot in worker_results_ref {
            let free_tx = free_tx.clone();
            s.spawn(move |_| {
                let mut parser = StreamingGeneParser::new(
                    canon_to_cid,
                    is_mito_chrom,
                    finders,
                    provider,
                    filter,
                );
                let mut worker_err: Option<AnnoError> = None;
                let mut non_contig = false;

                loop {
                    let item = {
                        let rx = work_rx_ref.lock().unwrap();
                        rx.recv()
                    };
                    let Ok((slab_idx, valid_len, is_last, slab)) = item else {
                        break;
                    };
                    if cancel_ref.load(Ordering::Relaxed) || worker_err.is_some() || non_contig {
                        let _ = free_tx.send(slab);
                        continue;
                    }
                    parser.begin_slab(slab_idx == 0, slab_idx > 0, !is_last);
                    match parser.process_slab(&slab[..valid_len]) {
                        Ok(true) => {}
                        Ok(false) => {
                            non_contig = true;
                            cancel_ref.store(true, Ordering::Relaxed);
                        }
                        Err(e) => {
                            worker_err = Some(e);
                            cancel_ref.store(true, Ordering::Relaxed);
                        }
                    }
                    let _ = free_tx.send(slab);
                }

                let outcome = if let Some(e) = worker_err {
                    Err(e)
                } else if non_contig {
                    Ok(ChunkParseOutcome::NonContiguous)
                } else {
                    Ok(ChunkParseOutcome::Streaming(parser.into_output()))
                };
                *res_slot.lock().unwrap() = Some(outcome);
            });
        }
        drop(free_tx);

        let mut carry: Vec<u8> = Vec::with_capacity(8192);
        let mut slab_idx = 0usize;
        let mut read_err: Option<AnnoError> = None;

        'produce: loop {
            if cancel_ref.load(Ordering::Relaxed) {
                break;
            }
            let Ok(mut slab) = free_rx.recv() else {
                break;
            };
            let min_len = carry.len().max(slab_bytes);
            if slab.len() < min_len {
                slab.resize(min_len, 0);
            }
            let mut valid = carry.len();
            if valid > 0 {
                slab[..valid].copy_from_slice(&carry);
                carry.clear();
            }
            let target = slab_bytes.max(valid);
            let mut eof = false;
            while valid < target {
                match gz.read(&mut slab[valid..target]) {
                    Ok(0) => {
                        eof = true;
                        break;
                    }
                    Ok(n) => valid += n,
                    Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
                    Err(e) => {
                        read_err = Some(e.into());
                        cancel_ref.store(true, Ordering::Relaxed);
                        break 'produce;
                    }
                }
            }
            if valid == 0 {
                break;
            }
            if eof {
                let _ = work_tx.send((slab_idx, valid, true, slab));
                break;
            }
            if let Some(last_nl) = memchr::memrchr(b'\n', &slab[..valid]) {
                let rem_start = last_nl + 1;
                if rem_start < valid {
                    carry.extend_from_slice(&slab[rem_start..valid]);
                }
                if work_tx.send((slab_idx, rem_start, false, slab)).is_err() {
                    break;
                }
                slab_idx += 1;
            } else {
                loop {
                    let old_len = slab.len();
                    slab.resize(old_len * 2, 0);
                    let n = match gz.read(&mut slab[valid..]) {
                        Ok(0) => {
                            let _ = work_tx.send((slab_idx, valid, true, slab));
                            eof = true;
                            break;
                        }
                        Ok(n) => n,
                        Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
                        Err(e) => {
                            read_err = Some(e.into());
                            cancel_ref.store(true, Ordering::Relaxed);
                            break 'produce;
                        }
                    };
                    valid += n;
                    if let Some(last_nl) = memchr::memrchr(b'\n', &slab[..valid]) {
                        let rem_start = last_nl + 1;
                        if rem_start < valid {
                            carry.extend_from_slice(&slab[rem_start..valid]);
                        }
                        if work_tx.send((slab_idx, rem_start, false, slab)).is_err() {
                            eof = true;
                        }
                        slab_idx += 1;
                        break;
                    }
                }
                if eof {
                    break;
                }
            }
        }
        drop(work_tx);
        *producer_err_ref.lock().unwrap() = read_err;
    });

    if let Some(e) = producer_err_slot.into_inner().unwrap() {
        return Err(e);
    }

    let mut outcomes = Vec::with_capacity(n_workers);
    for slot in worker_results {
        if let Some(res) = slot.into_inner().unwrap() {
            outcomes.push(res?);
        }
    }
    Ok(outcomes)
}

#[allow(clippy::too_many_arguments)]
fn reduce_streaming_outcomes<P: ExonSeqProvider>(
    outcomes: Vec<ChunkParseOutcome>,
    by_chrom: &mut [Vec<CanonicalTx>],
    num_coding: &mut usize,
    num_total: &mut usize,
    is_mito_chrom: &[bool],
    provider: &P,
    n_threads: usize,
    filter: Option<&OrfLocusFilter>,
) -> Option<Vec<(u32, CanonicalTx, bool)>> {
    if outcomes
        .iter()
        .any(|o| matches!(o, ChunkParseOutcome::NonContiguous))
    {
        return None;
    }

    let mut chunks: Vec<StreamingChunkOut> = outcomes
        .into_iter()
        .map(|o| match o {
            ChunkParseOutcome::Streaming(c) => c,
            ChunkParseOutcome::NonContiguous => unreachable!(),
        })
        .collect();

    let total_interior: usize = chunks.iter().map(|c| c.interior_gene_hashes.len()).sum();
    let mut all_interior: FxHashSet<u64> =
        FxHashSet::with_capacity_and_hasher(total_interior, Default::default());
    let mut contig_ok = true;
    'check_cross: for c in &mut chunks {
        for gh in c.interior_gene_hashes.drain(..) {
            if !all_interior.insert(gh) {
                contig_ok = false;
                break 'check_cross;
            }
        }
    }
    if contig_ok {
        'check_bounds: for c in &chunks {
            for tx in &c.boundary_txs {
                let gh = hash_cid_bytes(tx.chrom_id, tx.gene_id.as_bytes());
                if all_interior.contains(&gh) {
                    contig_ok = false;
                    break 'check_bounds;
                }
            }
        }
    }
    drop(all_interior);
    if !contig_ok {
        return None;
    }

    let mut boundary_chunks: Vec<Vec<RawTxAccum>> = Vec::with_capacity(chunks.len());
    for c in &mut chunks {
        for (cid, tx, is_coding) in c.built.drain(..) {
            if is_coding {
                *num_coding += 1;
            }
            by_chrom[cid as usize].push(tx);
            *num_total += 1;
        }
        if !c.boundary_txs.is_empty() {
            boundary_chunks.push(std::mem::take(&mut c.boundary_txs));
        }
    }
    drop(chunks);
    let merged_boundary = merge_gtf_chunks(boundary_chunks);
    Some(select_canonical_from_unreduced(
        merged_boundary,
        is_mito_chrom,
        provider,
        n_threads,
        filter,
    ))
}

fn select_canonical_from_unreduced<P: ExonSeqProvider>(
    mut txs: Vec<RawTxAccum>,
    is_mito_chrom: &[bool],
    provider: &P,
    n_threads: usize,
    filter: Option<&OrfLocusFilter>,
) -> Vec<(u32, CanonicalTx, bool)> {
    if n_threads > 1 && txs.len() >= n_threads * 4 {
        txs.par_iter_mut().for_each(|tx| {
            if !tx.exons.is_empty() {
                tx.exons.sort_unstable();
                tx.exons.dedup();
            }
        });
    } else {
        for tx in &mut txs {
            if !tx.exons.is_empty() {
                tx.exons.sort_unstable();
                tx.exons.dedup();
            }
        }
    }

    let mut by_gene: FxHashMap<(u32, String), Vec<RawTxAccum>> = FxHashMap::default();
    for tx in txs {
        by_gene
            .entry((tx.chrom_id, tx.gene_id.clone()))
            .or_default()
            .push(tx);
    }

    let mut gene_groups: Vec<((u32, String), Vec<RawTxAccum>)> = by_gene.into_iter().collect();
    gene_groups.sort_unstable_by(|a, b| a.0.cmp(&b.0));

    let winners: Vec<(RawTxAccum, u64)> = gene_groups
        .into_iter()
        .filter_map(|((cid, _), mut gtxs)| {
            if let Some(flt) = filter {
                if !flt.gene_matches(cid, &gtxs) {
                    return None;
                }
            }
            select_best_tx_for_gene(&mut gtxs)
        })
        .collect();

    if n_threads > 1 && winners.len() >= n_threads * 4 {
        winners
            .into_par_iter()
            .map_init(Vec::new, |gbuf, (winner, exon_len)| {
                build_canonical_tx(provider, is_mito_chrom, winner, exon_len, gbuf)
            })
            .flatten()
            .collect()
    } else {
        let mut gbuf = Vec::new();
        winners
            .into_iter()
            .filter_map(|(winner, exon_len)| {
                build_canonical_tx(provider, is_mito_chrom, winner, exon_len, &mut gbuf)
            })
            .collect()
    }
}

fn select_best_tx_for_gene(txs: &mut Vec<RawTxAccum>) -> Option<(RawTxAccum, u64)> {
    let mut candidates: Vec<(RawTxAccum, u64, u64)> = Vec::with_capacity(txs.len());
    for mut tx in txs.drain(..) {
        if tx.exons.is_empty() && !tx.cds.is_empty() {
            let mut ivs: Vec<(u32, u32)> = tx.cds.iter().map(|&(s, e, _)| (s, e)).collect();
            ivs.extend_from_slice(&tx.stops);
            tx.exons = merge_adjacent_intervals(&ivs);
        }
        if tx.exons.is_empty() {
            continue;
        }
        tx.exons.sort_unstable();
        tx.exons.dedup();
        let cds_len: u64 = tx.cds.iter().map(|&(s, e, _)| e as u64 - s as u64 + 1).sum();
        let exon_len: u64 = tx.exons.iter().map(|&(s, e)| e as u64 - s as u64 + 1).sum();
        candidates.push((tx, cds_len, exon_len));
    }
    if candidates.is_empty() {
        return None;
    }
    candidates.sort_by(|(a, a_cds, a_ex), (b, b_cds, b_ex)| {
        let a_bt = if a.biotype_rank == BIOTYPE_UNSET {
            1
        } else {
            a.biotype_rank
        };
        let b_bt = if b.biotype_rank == BIOTYPE_UNSET {
            1
        } else {
            b.biotype_rank
        };
        let ka = (
            *a_cds == 0,
            a_bt,
            a.tag_rank,
            std::cmp::Reverse(*a_cds),
            std::cmp::Reverse(*a_ex),
            &a.tx_id,
        );
        let kb = (
            *b_cds == 0,
            b_bt,
            b.tag_rank,
            std::cmp::Reverse(*b_cds),
            std::cmp::Reverse(*b_ex),
            &b.tx_id,
        );
        ka.cmp(&kb)
    });
    let (winner, _, exon_len) = candidates.into_iter().next()?;
    Some((winner, exon_len))
}

fn build_canonical_tx<P: ExonSeqProvider>(
    provider: &P,
    is_mito_chrom: &[bool],
    mut raw: RawTxAccum,
    exon_len: u64,
    genomic_buf: &mut Vec<u8>,
) -> Option<(u32, CanonicalTx, bool)> {
    let chrom_id = raw.chrom_id;
    let tx_start = raw.exons.first()?.0;
    let tx_end = raw.exons.iter().map(|&(_, e)| e).max().unwrap_or(tx_start);
    if !provider.tx_overlaps(chrom_id, &raw.exons) {
        return None;
    }
    if !raw.is_pos {
        raw.exons.reverse();
    }

    let mut exon_tx_offsets = Vec::with_capacity(raw.exons.len() + 1);
    exon_tx_offsets.push(0usize);
    let mut acc_len = 0usize;
    for &(es, ee) in &raw.exons {
        if es == 0 || es > ee {
            return None;
        }
        acc_len += (ee as u64 - es as u64 + 1) as usize;
        exon_tx_offsets.push(acc_len);
    }
    if acc_len == 0 {
        return None;
    }

    let (cds_start_tx, cds_end_tx, cds_start_phase, is_coding) = if !raw.cds.is_empty() {
        raw.cds.sort_unstable();
        let (cds_5p_genomic, phase) = if raw.is_pos {
            (raw.cds.first().unwrap().0, raw.cds.first().unwrap().2)
        } else {
            (raw.cds.last().unwrap().1, raw.cds.last().unwrap().2)
        };
        let mut cds_3p_genomic = if raw.is_pos {
            raw.cds.last().unwrap().1
        } else {
            raw.cds.first().unwrap().0
        };
        for &(ss, se) in &raw.stops {
            if raw.is_pos {
                cds_3p_genomic = cds_3p_genomic.max(se);
            } else {
                cds_3p_genomic = cds_3p_genomic.min(ss);
            }
        }
        let s_tx = genomic_to_tx_offset(cds_5p_genomic, raw.is_pos, &raw.exons, &exon_tx_offsets);
        let e_tx = genomic_to_tx_offset(cds_3p_genomic, raw.is_pos, &raw.exons, &exon_tx_offsets)
            .map(|p| p + 1);
        let is_coding = s_tx.is_some() && e_tx.is_some();
        (s_tx, e_tx, phase, is_coding)
    } else {
        (None, None, 0, false)
    };

    let tx_seq = if is_coding {
        let mut seq = Vec::with_capacity((exon_len as usize).max(acc_len));
        for &(es, ee) in &raw.exons {
            let expected = (ee - es + 1) as usize;
            genomic_buf.clear();
            if !provider.extract_exon_seq(chrom_id, es, ee, genomic_buf)
                || genomic_buf.len() != expected
            {
                return None;
            }
            if raw.is_pos {
                seq.extend_from_slice(genomic_buf);
            } else {
                for &b in genomic_buf.iter().rev() {
                    seq.push(complement_base(b));
                }
            }
        }
        seq
    } else {
        for &(es, ee) in &raw.exons {
            if !provider.exon_covered(chrom_id, es, ee) {
                return None;
            }
        }
        Vec::new()
    };

    let is_mito = is_mito_chrom.get(chrom_id as usize).copied().unwrap_or(false);
    Some((
        chrom_id,
        CanonicalTx {
            gene_name: raw.gene_name,
            tx_id: raw.tx_id,
            is_pos: raw.is_pos,
            is_mito,
            tx_start,
            tx_end,
            exons_tx_order: raw.exons,
            exon_tx_offsets,
            tx_seq,
            cds_start_tx,
            cds_end_tx,
            cds_start_phase,
        },
        is_coding,
    ))
}

// ── Variant consequence, 3'-shifted HGVS c./p., and 50-nt EJC NMD ─────────────

fn genomic_to_tx_offset(
    pos: u32,
    is_pos: bool,
    exons: &[(u32, u32)],
    offsets: &[usize],
) -> Option<usize> {
    for (i, &(es, ee)) in exons.iter().enumerate() {
        if pos >= es && pos <= ee {
            let local = if is_pos {
                (pos - es) as usize
            } else {
                (ee - pos) as usize
            };
            return Some(offsets[i] + local);
        }
    }
    None
}

fn annotate_on_tx(
    tx: &CanonicalTx,
    pos: u32,
    ref_allele: &[u8],
    alt_allele: &[u8],
) -> VariantOrfAnnotation {
    let mut out = VariantOrfAnnotation {
        gene_name: tx.gene_name.clone(),
        transcript_id: tx.tx_id.clone(),
        consequence: CodingConsequence::Intronic,
        hgvsc: ".".to_owned(),
        hgvsp: ".".to_owned(),
        is_nmd_sensitive: false,
        nmd_escape: NmdEscape::Na,
    };

    // Check canonical & extended splice-site overlap across the entire variant span [pos ..= span_end].
    let span_end = pos.saturating_add(ref_allele.len().saturating_sub(1) as u32);
    let mut min_splice_dist = u32::MAX;
    let mut best_signed: i32 = 0;
    let mut best_boundary_tx_off: usize = 0;

    for (ei, &(es, ee)) in tx.exons_tx_order.iter().enumerate() {
        let has_left_intron = if tx.is_pos {
            ei > 0
        } else {
            ei + 1 < tx.exons_tx_order.len()
        };
        let has_right_intron = if tx.is_pos {
            ei + 1 < tx.exons_tx_order.len()
        } else {
            ei > 0
        };

        if has_left_intron && pos < es {
            let closest = span_end.min(es - 1);
            let d = es - closest;
            if d < min_splice_dist {
                min_splice_dist = d;
                best_signed = if tx.is_pos { -(d as i32) } else { d as i32 };
                best_boundary_tx_off = if tx.is_pos {
                    tx.exon_tx_offsets[ei]
                } else {
                    tx.exon_tx_offsets[ei + 1].saturating_sub(1)
                };
            }
        }
        if has_right_intron && span_end > ee {
            let closest = pos.max(ee + 1);
            let d = closest - ee;
            if d < min_splice_dist {
                min_splice_dist = d;
                best_signed = if tx.is_pos { d as i32 } else { -(d as i32) };
                best_boundary_tx_off = if tx.is_pos {
                    tx.exon_tx_offsets[ei + 1].saturating_sub(1)
                } else {
                    tx.exon_tx_offsets[ei]
                };
            }
        }
    }

    let tx_pos_opt = genomic_to_tx_offset(pos, tx.is_pos, &tx.exons_tx_order, &tx.exon_tx_offsets);
    if min_splice_dist <= 2 || tx_pos_opt.is_none() {
        if min_splice_dist <= VARIANT_LOCUS_PAD {
            let is_coding_intron = if let (Some(cs), Some(ce)) = (tx.cds_start_tx, tx.cds_end_tx) {
                best_boundary_tx_off >= cs
                    && best_boundary_tx_off < ce
                    && ((best_signed > 0 && best_boundary_tx_off + 1 < ce)
                        || (best_signed < 0 && best_boundary_tx_off > cs))
            } else {
                false
            };
            out.consequence = if min_splice_dist <= 2 && is_coding_intron {
                CodingConsequence::SpliceSiteCanonical
            } else {
                CodingConsequence::SpliceRegion
            };
            if let (Some(cs), Some(ce)) = (tx.cds_start_tx, tx.cds_end_tx) {
                let r_o = orient_allele(ref_allele, tx.is_pos);
                let a_o = orient_allele(alt_allele, tx.is_pos);
                let sign = if best_signed >= 0 { "+" } else { "" };
                let anchor = if best_boundary_tx_off >= ce {
                    format!("*{}", best_boundary_tx_off - ce + 1)
                } else if best_boundary_tx_off < cs {
                    format!("-{}", cs - best_boundary_tx_off)
                } else {
                    format!("{}", best_boundary_tx_off - cs + 1)
                };
                out.hgvsc = if r_o.len() == 1 && a_o.len() == 1 {
                    format!(
                        "c.{anchor}{sign}{best_signed}{}>{}",
                        r_o[0] as char, a_o[0] as char
                    )
                } else if a_o.len() == 1 && r_o.len() > 1 {
                    format!("c.{anchor}{sign}{best_signed}del")
                } else if r_o.len() == 1 && a_o.len() > 1 {
                    let ins = if tx.is_pos {
                        &a_o[1..]
                    } else {
                        &a_o[..a_o.len() - 1]
                    };
                    format!(
                        "c.{anchor}{sign}{best_signed}ins{}",
                        String::from_utf8_lossy(ins)
                    )
                } else {
                    format!(
                        "c.{anchor}{sign}{best_signed}delins{}",
                        String::from_utf8_lossy(&a_o)
                    )
                };
            }
        }
        return out;
    }

    let tx_pos = tx_pos_opt.unwrap();
    let (Some(cds_start_raw), Some(cds_end)) = (tx.cds_start_tx, tx.cds_end_tx) else {
        out.consequence = CodingConsequence::NonCoding;
        return out;
    };
    let cds_start = cds_start_raw + (tx.cds_start_phase as usize);
    if cds_start >= cds_end {
        out.consequence = CodingConsequence::NonCoding;
        return out;
    }

    let r_len = ref_allele.len();
    let a_len = alt_allele.len();

    let (mut_start_tx, r_tx, a_tx) = if tx.is_pos {
        (
            tx_pos,
            ref_allele.iter().map(|b| b.to_ascii_uppercase()).collect(),
            alt_allele.iter().map(|b| b.to_ascii_uppercase()).collect(),
        )
    } else {
        if r_len.saturating_sub(1) > tx_pos {
            out.consequence = CodingConsequence::SpliceRegion;
            return out;
        }
        let start = tx_pos - (r_len - 1);
        (
            start,
            orient_allele(ref_allele, false),
            orient_allele(alt_allele, false),
        )
    };
    let mut_end_tx = mut_start_tx + r_len;

    let (eff_s, eff_e) = if a_len == 1 && r_len > 1 {
        if tx.is_pos {
            (mut_start_tx + 1, mut_end_tx)
        } else {
            (mut_start_tx, mut_end_tx.saturating_sub(1))
        }
    } else {
        (mut_start_tx, mut_end_tx)
    };
    let fmt_cpos = |tx_off: usize| -> String {
        if tx_off < cds_start {
            format!("-{}", cds_start - tx_off)
        } else if tx_off >= cds_end {
            format!("*{}", tx_off - cds_end + 1)
        } else {
            format!("{}", tx_off - cds_start + 1)
        }
    };

    // Pure insertion (`r_len == 1 && a_len > 1`): in transcript 5'->3' coordinates, the inserted
    // bases sit immediately between `ins_pos - 1` and `ins_pos` on BOTH strands:
    //   + strand: anchor `mut_start_tx`, inserted bases `a_tx[1..]` sit after `mut_start_tx` (`ins_pos = mut_start_tx + 1`).
    //   - strand: anchor `mut_start_tx`, inserted bases `a_tx[..a_len-1]` sit before `mut_start_tx` (`ins_pos = mut_start_tx`).
    if r_len == 1 && a_len > 1 {
        let ins_pos = if tx.is_pos {
            mut_start_tx + 1
        } else {
            mut_start_tx
        };
        let ins_seq = if tx.is_pos {
            String::from_utf8_lossy(&a_tx[1..])
        } else {
            String::from_utf8_lossy(&a_tx[..a_len - 1])
        };
        if ins_pos <= cds_start {
            out.consequence = CodingConsequence::Utr5;
            out.hgvsc = if ins_pos == 0 {
                format!("c.-{}_{}ins{ins_seq}", cds_start + 1, fmt_cpos(0))
            } else {
                format!(
                    "c.{}_{}ins{ins_seq}",
                    fmt_cpos(ins_pos - 1),
                    fmt_cpos(ins_pos)
                )
            };
            return out;
        }
        if ins_pos >= cds_end {
            out.consequence = CodingConsequence::Utr3;
            out.hgvsc = format!(
                "c.{}_{}ins{ins_seq}",
                fmt_cpos(ins_pos - 1),
                fmt_cpos(ins_pos)
            );
            return out;
        }
    }

    if eff_e <= cds_start || eff_s >= cds_end {
        out.consequence = if eff_e <= cds_start {
            CodingConsequence::Utr5
        } else {
            CodingConsequence::Utr3
        };
        out.hgvsc = if r_len == 1 && a_len == 1 {
            format!(
                "c.{}{}>{}",
                fmt_cpos(eff_s),
                r_tx[0] as char,
                a_tx[0] as char
            )
        } else if a_len == 1 && r_len > 1 {
            let del_bp = eff_e - eff_s;
            if del_bp <= 1 {
                format!("c.{}del", fmt_cpos(eff_s))
            } else {
                format!("c.{}_{}del", fmt_cpos(eff_s), fmt_cpos(eff_e - 1))
            }
        } else if eff_e <= eff_s + 1 {
            format!(
                "c.{}delins{}",
                fmt_cpos(eff_s),
                String::from_utf8_lossy(&a_tx)
            )
        } else {
            format!(
                "c.{}_{}delins{}",
                fmt_cpos(eff_s),
                fmt_cpos(eff_e - 1),
                String::from_utf8_lossy(&a_tx)
            )
        };
        return out;
    }

    out.hgvsc = if r_len == 1 && a_len == 1 {
        format!(
            "c.{}{}>{}",
            fmt_cpos(mut_start_tx),
            r_tx[0] as char,
            a_tx[0] as char
        )
    } else if r_len == a_len {
        format!(
            "c.{}_{}delins{}",
            fmt_cpos(mut_start_tx),
            fmt_cpos(mut_start_tx + r_len - 1),
            String::from_utf8_lossy(&a_tx)
        )
    } else if a_len == 1 && r_len > 1 {
        // Pure deletion: HGVS 3'-rule right-shift in transcript orientation.
        let del_bp = r_len - 1;
        let mut del_s_off = if tx.is_pos {
            mut_start_tx + 1
        } else {
            mut_start_tx
        };
        while del_s_off + del_bp < tx.tx_seq.len()
            && tx.tx_seq[del_s_off] != b'N'
            && tx.tx_seq[del_s_off] == tx.tx_seq[del_s_off + del_bp]
        {
            del_s_off += 1;
        }
        let del_e_off = del_s_off + del_bp - 1;
        if del_bp == 1 {
            format!("c.{}del", fmt_cpos(del_s_off))
        } else {
            format!("c.{}_{}del", fmt_cpos(del_s_off), fmt_cpos(del_e_off))
        }
    } else if r_len == 1 && a_len > 1 {
        // Pure insertion: HGVS 3'-rule right-shift & `dup` detection.
        let mut ins_seq: Vec<u8> = if tx.is_pos {
            a_tx[1..].to_vec()
        } else {
            a_tx[..a_len - 1].to_vec()
        };
        let mut ins_pos = if tx.is_pos {
            mut_start_tx + 1
        } else {
            mut_start_tx
        };
        while ins_pos < tx.tx_seq.len()
            && !ins_seq.is_empty()
            && tx.tx_seq[ins_pos] != b'N'
            && tx.tx_seq[ins_pos] == ins_seq[0]
        {
            let first = ins_seq.remove(0);
            ins_seq.push(first);
            ins_pos += 1;
        }
        let ilen = ins_seq.len();
        if ilen > 0
            && ins_pos >= ilen
            && !ins_seq.contains(&b'N')
            && tx.tx_seq[ins_pos - ilen..ins_pos] == ins_seq[..]
        {
            if ilen == 1 {
                format!("c.{}dup", fmt_cpos(ins_pos - 1))
            } else {
                format!(
                    "c.{}_{}dup",
                    fmt_cpos(ins_pos - ilen),
                    fmt_cpos(ins_pos - 1)
                )
            }
        } else {
            format!(
                "c.{}_{}ins{}",
                fmt_cpos(ins_pos.saturating_sub(1)),
                fmt_cpos(ins_pos),
                String::from_utf8_lossy(&ins_seq)
            )
        }
    } else {
        format!(
            "c.{}_{}delins{}",
            fmt_cpos(mut_start_tx),
            fmt_cpos(mut_start_tx + r_len - 1),
            String::from_utf8_lossy(&a_tx)
        )
    };

    if mut_start_tx + r_tx.len() > tx.tx_seq.len() {
        out.consequence = if mut_start_tx < cds_end {
            CodingConsequence::StopLost
        } else {
            CodingConsequence::Utr3
        };
        return out;
    }

    let mut mut_tx = Vec::with_capacity(tx.tx_seq.len() + a_tx.len());
    mut_tx.extend_from_slice(&tx.tx_seq[..mut_start_tx]);
    mut_tx.extend_from_slice(&a_tx);
    mut_tx.extend_from_slice(&tx.tx_seq[mut_start_tx + r_tx.len()..]);

    let delta_len = a_len as isize - r_len as isize;
    let mut_cds_start = if mut_start_tx < cds_start {
        if eff_e > cds_start {
            out.consequence = CodingConsequence::StartLost;
            out.hgvsp = "p.M1?".to_owned();
            return out;
        }
        (cds_start as isize + delta_len).max(0) as usize
    } else {
        cds_start
    };
    let ref_cds = &tx.tx_seq[cds_start..cds_end.min(tx.tx_seq.len())];
    let mut_cds = &mut_tx[mut_cds_start.min(mut_tx.len())..];
    let ref_prot = translate_cds(ref_cds, tx.is_mito);
    let mut_prot = translate_cds(mut_cds, tx.is_mito);

    let cds_off = mut_start_tx.saturating_sub(cds_start);
    let aa_idx = cds_off / 3;

    if delta_len != 0 && delta_len.rem_euclid(3) != 0 {
        let mut first_diff = 0usize;
        while first_diff < ref_prot.len()
            && first_diff < mut_prot.len()
            && ref_prot[first_diff] == mut_prot[first_diff]
        {
            first_diff += 1;
        }
        if first_diff == ref_prot.len() && ref_prot == mut_prot {
            let last_aa = ref_prot.last().copied().unwrap_or(b'*') as char;
            out.consequence = CodingConsequence::Synonymous;
            out.hgvsp = format!("p.{last_aa}{}=", ref_prot.len());
            return out;
        }
        let ref_aa = ref_prot.get(first_diff).copied().unwrap_or(b'X');
        if first_diff == 0 && ref_aa == b'M' {
            out.consequence = CodingConsequence::StartLost;
            out.hgvsp = "p.M1?".to_owned();
            return out;
        }
        if ref_aa == b'*' {
            out.consequence = CodingConsequence::StopLost;
            let m_aa = mut_prot.get(first_diff).copied().unwrap_or(b'X') as char;
            out.hgvsp = format!("p.*{}{m_aa}ext*?", first_diff + 1);
            return out;
        }
        if let Some(stop_rel) = mut_prot[first_diff..].iter().position(|&aa| aa == b'*') {
            out.consequence = CodingConsequence::FrameshiftPtc;
            out.hgvsp = format!(
                "p.{}{}fs*{}",
                ref_aa as char,
                first_diff + 1,
                stop_rel + 1
            );
            let ptc_tx_pos = mut_cds_start + (first_diff + stop_rel) * 3;
            let (nmd, esc) =
                classify_nmd_50nt(tx, mut_cds_start, ptc_tx_pos, mut_start_tx, delta_len);
            out.is_nmd_sensitive = nmd;
            out.nmd_escape = esc;
        } else {
            out.consequence = CodingConsequence::FrameshiftNoStop;
            out.hgvsp = format!("p.{}{}fs*?", ref_aa as char, first_diff + 1);
        }
        return out;
    }

    if delta_len == 0 && r_len == 1 {
        let r_aa = ref_prot.get(aa_idx).copied().unwrap_or(b'X');
        let m_aa = mut_prot.get(aa_idx).copied().unwrap_or(b'X');
        if r_aa == m_aa {
            out.consequence = CodingConsequence::Synonymous;
            out.hgvsp = format!("p.{}{}=", r_aa as char, aa_idx + 1);
        } else if aa_idx == 0 && r_aa == b'M' {
            out.consequence = CodingConsequence::StartLost;
            out.hgvsp = format!("p.M1{}", m_aa as char);
        } else if r_aa == b'*' {
            out.consequence = CodingConsequence::StopLost;
            out.hgvsp = format!("p.*{}{}", aa_idx + 1, m_aa as char);
        } else if m_aa == b'*' {
            out.consequence = CodingConsequence::NonsensePtc;
            out.hgvsp = format!("p.{}{}*", r_aa as char, aa_idx + 1);
            let ptc_tx_pos = cds_start + aa_idx * 3;
            let (nmd, esc) = classify_nmd_50nt(tx, cds_start, ptc_tx_pos, mut_start_tx, 0);
            out.is_nmd_sensitive = nmd;
            out.nmd_escape = esc;
        } else {
            out.consequence = CodingConsequence::Missense;
            out.hgvsp = format!("p.{}{}{}", r_aa as char, aa_idx + 1, m_aa as char);
        }
        return out;
    }

    // In-frame indel or MNV
    let mut first_diff = 0usize;
    while first_diff < ref_prot.len()
        && first_diff < mut_prot.len()
        && ref_prot[first_diff] == mut_prot[first_diff]
    {
        first_diff += 1;
    }
    if ref_prot == mut_prot {
        let idx_s = aa_idx.min(ref_prot.len().saturating_sub(1));
        let r_aa = ref_prot.get(idx_s).copied().unwrap_or(b'X') as char;
        out.consequence = CodingConsequence::Synonymous;
        out.hgvsp = format!("p.{r_aa}{}=", idx_s + 1);
        return out;
    }
    if first_diff == 0 && ref_prot.first() == Some(&b'M') && mut_prot.first() != Some(&b'M') {
        out.consequence = CodingConsequence::StartLost;
        let m0 = mut_prot.first().copied().unwrap_or(b'?') as char;
        out.hgvsp = format!("p.M1{m0}");
        return out;
    }
    if ref_prot.get(first_diff) == Some(&b'*') {
        out.consequence = CodingConsequence::StopLost;
        let m_aa = mut_prot.get(first_diff).copied().unwrap_or(b'X') as char;
        out.hgvsp = format!("p.*{}{m_aa}", first_diff + 1);
        return out;
    }
    let mut r_tail = ref_prot.len();
    let mut m_tail = mut_prot.len();
    while r_tail > first_diff
        && m_tail > first_diff
        && ref_prot[r_tail - 1] == mut_prot[m_tail - 1]
    {
        r_tail -= 1;
        m_tail -= 1;
    }
    if let Some(stop_rel) = mut_prot[first_diff..m_tail]
        .iter()
        .position(|&aa| aa == b'*')
    {
        let stop_aa = first_diff + stop_rel;
        if ref_prot.get(stop_aa) != Some(&b'*') {
            out.consequence = CodingConsequence::NonsensePtc;
            let r_aa = ref_prot.get(stop_aa).copied().unwrap_or(b'X') as char;
            out.hgvsp = format!("p.{r_aa}{}*", stop_aa + 1);
            let ptc_tx_pos = mut_cds_start + stop_aa * 3;
            let (nmd, esc) =
                classify_nmd_50nt(tx, mut_cds_start, ptc_tx_pos, mut_start_tx, delta_len);
            out.is_nmd_sensitive = nmd;
            out.nmd_escape = esc;
            return out;
        }
    }

    if delta_len == 0 {
        out.consequence = CodingConsequence::Missense;
        if r_tail <= first_diff + 1 && m_tail <= first_diff + 1 {
            let r_aa = ref_prot.get(first_diff).copied().unwrap_or(b'X') as char;
            let m_aa = mut_prot.get(first_diff).copied().unwrap_or(b'X') as char;
            out.hgvsp = format!("p.{r_aa}{}{m_aa}", first_diff + 1);
        } else {
            let r1 = ref_prot.get(first_diff).copied().unwrap_or(b'X') as char;
            let r_last = r_tail.saturating_sub(1).max(first_diff);
            let r2 = ref_prot.get(r_last).copied().unwrap_or(b'X') as char;
            let m_str = String::from_utf8_lossy(&mut_prot[first_diff..m_tail]);
            out.hgvsp = format!(
                "p.{r1}{}_{r2}{}delins{m_str}",
                first_diff + 1,
                r_last + 1
            );
        }
    } else if delta_len < 0 {
        out.consequence = CodingConsequence::InframeDel;
        let a1 = ref_prot.get(first_diff).copied().unwrap_or(b'X') as char;
        let del_last = r_tail.saturating_sub(1).max(first_diff);
        let a2 = ref_prot.get(del_last).copied().unwrap_or(b'X') as char;
        if m_tail > first_diff {
            let m_str = String::from_utf8_lossy(&mut_prot[first_diff..m_tail]);
            if del_last == first_diff {
                out.hgvsp = format!("p.{a1}{}delins{m_str}", first_diff + 1);
            } else {
                out.hgvsp = format!(
                    "p.{a1}{}_{a2}{}delins{m_str}",
                    first_diff + 1,
                    del_last + 1
                );
            }
        } else if del_last == first_diff {
            out.hgvsp = format!("p.{a1}{}del", first_diff + 1);
        } else {
            out.hgvsp = format!("p.{a1}{}_{a2}{}del", first_diff + 1, del_last + 1);
        }
    } else {
        out.consequence = CodingConsequence::InframeIns;
        let ins_str = String::from_utf8_lossy(&mut_prot[first_diff..m_tail]);
        if r_tail > first_diff {
            let a1 = ref_prot.get(first_diff).copied().unwrap_or(b'X') as char;
            let del_last = r_tail.saturating_sub(1);
            if del_last == first_diff {
                out.hgvsp = format!("p.{a1}{}delins{ins_str}", first_diff + 1);
            } else {
                let a2 = ref_prot.get(del_last).copied().unwrap_or(b'X') as char;
                out.hgvsp = format!(
                    "p.{a1}{}_{a2}{}delins{ins_str}",
                    first_diff + 1,
                    del_last + 1
                );
            }
        } else if first_diff > 0 && first_diff < ref_prot.len() {
            let prev_aa = ref_prot[first_diff - 1] as char;
            let next_aa = ref_prot[first_diff] as char;
            out.hgvsp = format!(
                "p.{prev_aa}{}_{next_aa}{}ins{ins_str}",
                first_diff,
                first_diff + 1
            );
        } else {
            let a1 = ref_prot.get(first_diff).copied().unwrap_or(b'X') as char;
            out.hgvsp = format!("p.{a1}{}ins{ins_str}", first_diff + 1);
        }
    }

    out
}

/// 50-nt EJC NMD rule + Lindeboom `NMD_Escape` classifier evaluated in mutated transcript coords.
fn classify_nmd_50nt(
    tx: &CanonicalTx,
    cds_start: usize,
    ptc_tx_pos: usize,
    mut_start_tx: usize,
    delta_len: isize,
) -> (bool, NmdEscape) {
    let n_exons = tx.exons_tx_order.len();
    if n_exons <= 1 {
        return (false, NmdEscape::LastExonOr50nt);
    }
    let shift_off = |off: usize| -> usize {
        if mut_start_tx < off {
            (off as isize + delta_len).max(0) as usize
        } else {
            off
        }
    };
    let last_ejc = shift_off(tx.exon_tx_offsets[n_exons - 1]);
    if ptc_tx_pos + 50 >= last_ejc {
        return (false, NmdEscape::LastExonOr50nt);
    }
    let has_canonical_start = tx.cds_start_phase == 0
        && tx.cds_start_tx.is_some_and(|s| {
            tx.tx_seq.get(s..s + 3).is_some_and(|cod| {
                cod.eq_ignore_ascii_case(b"ATG")
                    || (tx.is_mito && translate_codon(cod[0], cod[1], cod[2], true) == b'M')
            })
        });
    let start_proximal = has_canonical_start && ptc_tx_pos.saturating_sub(cds_start) < 150;
    let mut in_long_exon = false;
    for i in 0..n_exons {
        let ex_s = shift_off(tx.exon_tx_offsets[i]);
        let ex_e = shift_off(tx.exon_tx_offsets[i + 1]);
        if ptc_tx_pos >= ex_s && ptc_tx_pos < ex_e {
            if ex_e - ex_s > 407 {
                in_long_exon = true;
            }
            break;
        }
    }
    let esc = match (start_proximal, in_long_exon) {
        (true, true) => NmdEscape::StartProximalAndLongExon,
        (true, false) => NmdEscape::StartProximal,
        (false, true) => NmdEscape::LongExon,
        (false, false) => NmdEscape::None,
    };
    (true, esc)
}

fn orient_allele(seq: &[u8], is_pos: bool) -> Vec<u8> {
    if is_pos {
        seq.iter().map(|b| b.to_ascii_uppercase()).collect()
    } else {
        seq.iter().rev().map(|&b| complement_base(b)).collect()
    }
}

/// Translate a 5'->3' CDS nucleotide sequence up to and including the first stop codon (`*`).
///
/// Uses Standard Nuclear code (NCBI Table 1) when `is_mito == false`, and Vertebrate
/// Mitochondrial code (NCBI Table 2: `TGA->W`, `ATA->M`, `AGA/AGG->*`) when `is_mito == true`.
pub fn translate_cds(seq: &[u8], is_mito: bool) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len() / 3);
    let mut i = 0usize;
    while i + 3 <= seq.len() {
        let aa = translate_codon(seq[i], seq[i + 1], seq[i + 2], is_mito);
        out.push(aa);
        if aa == b'*' {
            break;
        }
        i += 3;
    }
    out
}

/// Translate one codon (`b0`, `b1`, `b2`) under Standard Nuclear (Table 1) or Vertebrate
/// Mitochondrial (Table 2, `chrM`/`MT`) genetic code. Ambiguous bases yield `b'X'`.
#[inline]
pub const fn translate_codon(b0: u8, b1: u8, b2: u8, is_mito: bool) -> u8 {
    let c0 = base_idx(b0);
    let c1 = base_idx(b1);
    let c2 = base_idx(b2);
    if c0 >= 4 || c1 >= 4 || c2 >= 4 {
        return b'X';
    }
    const STD_TABLE: &[u8; 64] =
        b"KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF";
    const MITO_TABLE: &[u8; 64] =
        b"KNKNTTTT*S*SMIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSSWCWCLFLF";
    let idx = (c0 << 4) | (c1 << 2) | c2;
    if is_mito {
        MITO_TABLE[idx]
    } else {
        STD_TABLE[idx]
    }
}

#[inline]
const fn base_idx(b: u8) -> usize {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' | b'U' | b'u' => 3,
        _ => 4,
    }
}

fn merge_adjacent_intervals(intervals: &[(u32, u32)]) -> Vec<(u32, u32)> {
    let mut sorted = intervals.to_vec();
    sorted.sort_unstable();
    let mut out: Vec<(u32, u32)> = Vec::with_capacity(sorted.len());
    for (s, e) in sorted {
        if let Some(last) = out.last_mut() {
            if s <= last.1.saturating_add(1) {
                last.1 = last.1.max(e);
                continue;
            }
        }
        out.push((s, e));
    }
    out
}

#[inline]
fn next_tab(s: &[u8]) -> Option<(&[u8], &[u8])> {
    let pos = memchr::memchr(b'\t', s)?;
    Some((&s[..pos], &s[pos + 1..]))
}

#[inline]
fn parse_u32_bytes(mut bytes: &[u8]) -> Option<u32> {
    if bytes.is_empty() {
        return None;
    }
    if bytes[0] == b'+' {
        bytes = &bytes[1..];
        if bytes.is_empty() {
            return None;
        }
    }
    if bytes.len() <= 9 {
        let mut val = 0u32;
        for &b in bytes {
            let d = b.wrapping_sub(b'0');
            if d > 9 {
                return None;
            }
            val = val * 10 + d as u32;
        }
        Some(val)
    } else {
        let mut val = 0u32;
        for &b in bytes {
            let d = b.wrapping_sub(b'0');
            if d > 9 {
                return None;
            }
            val = val.checked_mul(10)?.checked_add(d as u32)?;
        }
        Some(val)
    }
}

#[inline]
fn parse_phase_bytes(bytes: &[u8]) -> u8 {
    match bytes {
        b"0" => 0,
        b"1" => 1,
        b"2" => 2,
        _ => std::str::from_utf8(bytes)
            .ok()
            .and_then(|s| s.parse::<u8>().ok())
            .unwrap_or(0)
            .min(2),
    }
}

#[inline]
fn extract_gtf_attr_bytes<'a>(attrs: &'a [u8], finder: &memmem::Finder<'_>) -> Option<&'a [u8]> {
    let mut offset = 0usize;
    while let Some(rel) = finder.find(&attrs[offset..]) {
        let pos = offset + rel;
        if pos == 0 || matches!(attrs[pos - 1], b' ' | b';' | b'\t') {
            let rest = &attrs[pos + finder.needle().len()..];
            let end = memchr::memchr(b'"', rest)?;
            return Some(&rest[..end]);
        }
        offset = pos + 1;
    }
    None
}

#[inline]
fn is_ascii_ws(b: u8) -> bool {
    matches!(b, b' ' | b'\t' | b'\n' | b'\r' | 0x0B | 0x0C)
}

#[inline]
fn trim_ascii_ws(mut s: &[u8]) -> &[u8] {
    while let Some(&b) = s.first() {
        if is_ascii_ws(b) {
            s = &s[1..];
        } else {
            break;
        }
    }
    while let Some(&b) = s.last() {
        if is_ascii_ws(b) {
            s = &s[..s.len() - 1];
        } else {
            break;
        }
    }
    s
}

#[inline]
fn trim_quotes(mut s: &[u8]) -> &[u8] {
    while let Some(&b'"') = s.first() {
        s = &s[1..];
    }
    while let Some(&b'"') = s.last() {
        s = &s[..s.len() - 1];
    }
    s
}

fn tag_priority_str(attrs: &str) -> u8 {
    let mut rank = 3u8;
    for part in attrs.split(';') {
        let p = part.trim();
        if let Some(rest) = p.strip_prefix("tag ") {
            let val = rest.trim().trim_matches('"');
            for tok in val.split(',') {
                match tok.trim() {
                    "MANE_Select" => return 0,
                    "Ensembl_canonical" => rank = rank.min(1),
                    "appris_principal_1" => rank = rank.min(2),
                    _ => {}
                }
            }
        }
    }
    rank
}

#[inline]
fn tag_priority_bytes(attrs: &[u8], tag_finder: &memmem::Finder<'_>) -> u8 {
    let mut rank = 3u8;
    let mut pos = 0usize;
    while pos < attrs.len() {
        let Some(rel) = tag_finder.find(&attrs[pos..]) else {
            break;
        };
        let idx = pos + rel;
        let mut j = idx;
        let mut non_ascii = false;
        while j > pos {
            let b = attrs[j - 1];
            if b == b';' {
                break;
            }
            if is_ascii_ws(b) {
                j -= 1;
            } else {
                if b >= 0x80 {
                    non_ascii = true;
                }
                break;
            }
        }
        if non_ascii {
            return std::str::from_utf8(attrs).map_or(rank, tag_priority_str);
        }
        let semi = match memchr::memchr(b';', &attrs[idx + 4..]) {
            Some(k) => idx + 4 + k,
            None => attrs.len(),
        };
        if j == pos || attrs[j - 1] == b';' {
            let rest = &attrs[idx + 4..semi];
            let trimmed = trim_ascii_ws(rest);
            if trimmed.first().is_some_and(|&b| b >= 0x80)
                || trimmed.last().is_some_and(|&b| b >= 0x80)
            {
                return std::str::from_utf8(attrs).map_or(rank, tag_priority_str);
            }
            let val = trim_ascii_ws(trim_quotes(trimmed));
            match val {
                b"MANE_Select" => return 0,
                b"Ensembl_canonical" => rank = rank.min(1),
                b"appris_principal_1" => rank = rank.min(2),
                _ => {
                    if val.first().is_some_and(|&b| b >= 0x80)
                        || val.last().is_some_and(|&b| b >= 0x80)
                    {
                        return std::str::from_utf8(attrs).map_or(rank, tag_priority_str);
                    }
                    if val.len() >= 12 && memchr::memchr(b',', val).is_some() {
                        for tok in val.split(|&b| b == b',') {
                            let t = trim_ascii_ws(tok);
                            if t.first().is_some_and(|&b| b >= 0x80)
                                || t.last().is_some_and(|&b| b >= 0x80)
                            {
                                return std::str::from_utf8(attrs).map_or(rank, tag_priority_str);
                            }
                            match t {
                                b"MANE_Select" => return 0,
                                b"Ensembl_canonical" => rank = rank.min(1),
                                b"appris_principal_1" => rank = rank.min(2),
                                _ => {}
                            }
                        }
                    }
                }
            }
        }
        pos = semi.saturating_add(1);
    }
    rank
}

#[inline]
fn update_tag_rank(
    attrs: &[u8],
    cur_rank: u8,
    tag_finder: &memmem::Finder<'_>,
    mane_finder: &memmem::Finder<'_>,
) -> u8 {
    match cur_rank {
        0 => 0,
        1 => {
            if mane_finder.find(attrs).is_none() {
                1
            } else {
                1.min(tag_priority_bytes(attrs, tag_finder))
            }
        }
        _ => cur_rank.min(tag_priority_bytes(attrs, tag_finder)),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::write::GzEncoder;
    use flate2::Compression;
    use std::io::Write;

    #[test]
    fn mitochondrial_vs_nuclear_genetic_code() {
        assert_eq!(translate_codon(b'T', b'G', b'A', false), b'*');
        assert_eq!(translate_codon(b'A', b'T', b'A', false), b'I');
        assert_eq!(translate_codon(b'A', b'G', b'A', false), b'R');
        assert_eq!(translate_codon(b'A', b'G', b'G', false), b'R');

        assert_eq!(translate_codon(b'T', b'G', b'A', true), b'W');
        assert_eq!(translate_codon(b'A', b'T', b'A', true), b'M');
        assert_eq!(translate_codon(b'A', b'G', b'A', true), b'*');
        assert_eq!(translate_codon(b'A', b'G', b'G', true), b'*');

        assert_eq!(translate_codon(b'A', b'T', b'G', true), b'M');
        assert_eq!(translate_codon(b'T', b'A', b'A', true), b'*');
    }

    #[test]
    fn minus_strand_snv_3prime_shift_and_splice_site() {
        // Construct a minus-strand 2-exon gene on chr1:
        // Exon 1 (5' in tx, higher genomic coords): [101..=118] (18 bp)
        // Intron: [51..=100] (50 bp)
        // Exon 2 (3' in tx, lower genomic coords): [33..=50] (18 bp)
        // Transcript 5'->3' CDS (36 bp = 12 codons):
        //   Exon 1 (18 bp): ATG AAA AAA GCT GCA CAG   (M K K A A Q)
        //   Exon 2 (18 bp): TTT GGG CCC AAA GAA TAA   (F G P K E *)
        let mut chrom = vec![b'C'; 200];
        let tx_ex1 = b"ATGAAAAAAGCTGCACAG";
        let tx_ex2 = b"TTTGGGCCCAAAGAATAA";
        // Put revcomp on genomic + strand
        let rc = |s: &[u8]| -> Vec<u8> { s.iter().rev().map(|&b| complement_base(b)).collect() };
        chrom[100..118].copy_from_slice(&rc(tx_ex1));
        chrom[32..50].copy_from_slice(&rc(tx_ex2));

        let gtf = "\
chr1\tGENCODE\texon\t101\t118\t.\t-\t.\tgene_id \"G1\"; gene_name \"MINUS1\"; transcript_id \"T1\"; transcript_type \"protein_coding\"; tag \"MANE_Select\";
chr1\tGENCODE\tCDS\t101\t118\t.\t-\t0\tgene_id \"G1\"; gene_name \"MINUS1\"; transcript_id \"T1\"; transcript_type \"protein_coding\"; tag \"MANE_Select\";
chr1\tGENCODE\texon\t33\t50\t.\t-\t.\tgene_id \"G1\"; gene_name \"MINUS1\"; transcript_id \"T1\"; transcript_type \"protein_coding\"; tag \"MANE_Select\";
chr1\tGENCODE\tCDS\t36\t50\t.\t-\t0\tgene_id \"G1\"; gene_name \"MINUS1\"; transcript_id \"T1\"; transcript_type \"protein_coding\"; tag \"MANE_Select\";
chr1\tGENCODE\tstop_codon\t33\t35\t.\t-\t0\tgene_id \"G1\"; gene_name \"MINUS1\"; transcript_id \"T1\"; transcript_type \"protein_coding\"; tag \"MANE_Select\";
";
        let slices: [&[u8]; 1] = [&chrom];
        let provider = ChromSlicesProvider(&slices);
        let orf = OrfAnnotator::from_gtf_bytes(gtf.as_bytes(), &["chr1"], &provider).unwrap();
        assert_eq!(orf.num_coding_txs, 1);

        // Codon 6 is CAG at tx offsets 15..18 -> genomic coords 103(C->G), 102(A->T), 101(G->C).
        // Mutating CAG -> TAG (nonsense Q6*) means tx[15] C->T, i.e. genomic pos 103 G->A.
        let ann_stop = orf.annotate(0, 103, b"G", b"A");
        assert_eq!(ann_stop.gene_name, "MINUS1");
        assert_eq!(ann_stop.consequence, CodingConsequence::NonsensePtc);
        assert_eq!(ann_stop.hgvsc, "c.16C>T");
        assert_eq!(ann_stop.hgvsp, "p.Q6*");

        // 3'-rule right-shift on minus-strand deletion in the 6-A homopolymer (tx offsets 3..9, genomic 110..=115 = TTTTTT).
        // Deleting one T with genomic anchor at pos 110 (ref="TT", alt="T") deletes genomic 111 (tx offset 7),
        // and HGVS 3'-shift shifts it to the 3'-most A at tx offset 8 -> c.9del!
        let ann_del = orf.annotate(0, 110, b"TT", b"T");
        assert_eq!(ann_del.hgvsc, "c.9del");
        assert!(matches!(
            ann_del.consequence,
            CodingConsequence::FrameshiftPtc | CodingConsequence::FrameshiftNoStop
        ));

        // Canonical donor +1 on minus strand is genomic pos 100 (immediately left of Exon 1 [101..=118]).
        let ann_splice = orf.annotate(0, 100, b"C", b"T");
        assert_eq!(ann_splice.consequence, CodingConsequence::SpliceSiteCanonical);
        assert_eq!(ann_splice.hgvsc, "c.18+1G>A");
    }

    #[test]
    fn chrm_annotation_uses_vertebrate_mitochondrial_code() {
        // chrM single-exon coding gene: ATG TGA AGA -> M W * (under Table 2!)
        // Under Table 1 TGA would be stop, so a variant inside TGA or AGA differentiates Table 2 cleanly.
        let mut chrm = vec![b'A'; 100];
        // Pos 11..=19: ATG TGA AGA (M W *)
        chrm[10..19].copy_from_slice(b"ATGTGAAGA");

        let gtf = "\
chrM\tGENCODE\texon\t11\t19\t.\t+\t.\tgene_id \"MT1\"; gene_name \"MT-TEST\"; transcript_id \"MT_T1\"; transcript_type \"protein_coding\"; tag \"MANE_Select\";
chrM\tGENCODE\tCDS\t11\t16\t.\t+\t0\tgene_id \"MT1\"; gene_name \"MT-TEST\"; transcript_id \"MT_T1\"; transcript_type \"protein_coding\"; tag \"MANE_Select\";
chrM\tGENCODE\tstop_codon\t17\t19\t.\t+\t0\tgene_id \"MT1\"; gene_name \"MT-TEST\"; transcript_id \"MT_T1\"; transcript_type \"protein_coding\"; tag \"MANE_Select\";
";
        let slices: [&[u8]; 1] = [&chrm];
        let provider = ChromSlicesProvider(&slices);
        let orf = OrfAnnotator::from_gtf_bytes(gtf.as_bytes(), &["chrM"], &provider).unwrap();

        // Pos 16: TGA (W) -> TGG (W) must be Synonymous p.W2= on chrM!
        let ann_syn = orf.annotate(0, 16, b"A", b"G");
        assert_eq!(ann_syn.consequence, CodingConsequence::Synonymous);
        assert_eq!(ann_syn.hgvsp, "p.W2=");

        // Pos 17: AGA (*) -> CGA (R) must be StopLost p.*3R on chrM!
        let ann_sl = orf.annotate(0, 17, b"A", b"C");
        assert_eq!(ann_sl.consequence, CodingConsequence::StopLost);
        assert_eq!(ann_sl.hgvsp, "p.*3R");
    }

    #[test]
    fn fifty_nt_ejc_nmd_and_lindeboom_escape_classes() {
        // 3-exon + strand gene on chr1:
        // Exon 1: 1..=210 (210 bp = 70 codons; starts with ATG, then 69 x CAG (Q))
        // Intron 1: 211..=300
        // Exon 2: 301..=750 (450 bp = 150 codons > 407 bp LONG EXON; 150 x CAG (Q))
        // Intron 2: 751..=850
        // Exon 3: 851..=1000 (150 bp; 49 x CAG + TAA)
        // Last EJC is at tx_offset = 210 + 450 = 660.
        let mut chrom = vec![b'A'; 1100];
        let fill_cag = |slice: &mut [u8]| {
            for c in slice.chunks_exact_mut(3) {
                c.copy_from_slice(b"CAG");
            }
        };
        chrom[0..3].copy_from_slice(b"ATG");
        fill_cag(&mut chrom[3..210]);
        fill_cag(&mut chrom[300..750]);
        fill_cag(&mut chrom[850..997]);
        chrom[997..1000].copy_from_slice(b"TAA");

        let gtf = "\
chr1\tGENCODE\texon\t1\t210\t.\t+\t.\tgene_id \"GNMD\"; gene_name \"NMDGENE\"; transcript_id \"TNMD\"; transcript_type \"protein_coding\"; tag \"MANE_Select\";
chr1\tGENCODE\tCDS\t1\t210\t.\t+\t0\tgene_id \"GNMD\"; gene_name \"NMDGENE\"; transcript_id \"TNMD\"; transcript_type \"protein_coding\"; tag \"MANE_Select\";
chr1\tGENCODE\texon\t301\t750\t.\t+\t.\tgene_id \"GNMD\"; gene_name \"NMDGENE\"; transcript_id \"TNMD\"; transcript_type \"protein_coding\"; tag \"MANE_Select\";
chr1\tGENCODE\tCDS\t301\t750\t.\t+\t0\tgene_id \"GNMD\"; gene_name \"NMDGENE\"; transcript_id \"TNMD\"; transcript_type \"protein_coding\"; tag \"MANE_Select\";
chr1\tGENCODE\texon\t851\t1000\t.\t+\t.\tgene_id \"GNMD\"; gene_name \"NMDGENE\"; transcript_id \"TNMD\"; transcript_type \"protein_coding\"; tag \"MANE_Select\";
chr1\tGENCODE\tCDS\t851\t997\t.\t+\t0\tgene_id \"GNMD\"; gene_name \"NMDGENE\"; transcript_id \"TNMD\"; transcript_type \"protein_coding\"; tag \"MANE_Select\";
chr1\tGENCODE\tstop_codon\t998\t1000\t.\t+\t0\tgene_id \"GNMD\"; gene_name \"NMDGENE\"; transcript_id \"TNMD\"; transcript_type \"protein_coding\"; tag \"MANE_Select\";
";
        let slices: [&[u8]; 1] = [&chrom];
        let provider = ChromSlicesProvider(&slices);
        let orf = OrfAnnotator::from_gtf_bytes(gtf.as_bytes(), &["chr1"], &provider).unwrap();

        // 1. Start-proximal PTC in Exon 1 (pos 31, tx_off=30 < 150, well > 50 nt before last EJC 660):
        let a_sp = orf.annotate(0, 31, b"C", b"T");
        assert_eq!(a_sp.consequence, CodingConsequence::NonsensePtc);
        assert!(a_sp.is_nmd_sensitive);
        assert_eq!(a_sp.nmd_escape, NmdEscape::StartProximal);

        // 2. Classic strong NMD-sensitive PTC in Exon 1 (pos 181, tx_off=180 >= 150, exon len 210 <= 407):
        let a_nmd = orf.annotate(0, 181, b"C", b"T");
        assert_eq!(a_nmd.consequence, CodingConsequence::NonsensePtc);
        assert!(a_nmd.is_nmd_sensitive);
        assert_eq!(a_nmd.nmd_escape, NmdEscape::None);
        assert!(a_nmd.is_nmd_rescue_candidate());

        // 3. Long-exon escape PTC in Exon 2 (pos 361, tx_off=270, exon len 450 > 407, >50 nt before EJC 660):
        let a_long = orf.annotate(0, 361, b"C", b"T");
        assert_eq!(a_long.consequence, CodingConsequence::NonsensePtc);
        assert!(a_long.is_nmd_sensitive);
        assert_eq!(a_long.nmd_escape, NmdEscape::LongExon);

        // 4. Within 50 nt of last EJC (pos 721 -> tx_off=630; 630+50 = 680 >= 660 -> LastExonOr50nt):
        let a_50 = orf.annotate(0, 721, b"C", b"T");
        assert_eq!(a_50.consequence, CodingConsequence::NonsensePtc);
        assert!(!a_50.is_nmd_sensitive);
        assert_eq!(a_50.nmd_escape, NmdEscape::LastExonOr50nt);
    }

    #[test]
    fn pipelined_gtf_gz_matches_plain_gtf() {
        let dir = tempfile::tempdir().unwrap();
        let plain_path = dir.path().join("genes.gtf");
        let gz_path = dir.path().join("genes.gtf.gz");

        // Create 400 small genes so the compressed GTF is > 32 KB and exercises multi-slab pipelining.
        let mut chrom = vec![b'A'; 40_000];
        let mut gtf = String::new();
        for g in 0..400u32 {
            let s = g * 90 + 1;
            let e = s + 29;
            chrom[(s - 1) as usize..(s + 2) as usize].copy_from_slice(b"ATG");
            for off in (3..27).step_by(3) {
                chrom[(s - 1 + off) as usize..(s + 2 + off) as usize].copy_from_slice(b"CAG");
            }
            chrom[(e - 3) as usize..e as usize].copy_from_slice(b"TAA");

            // Emit two isoforms per gene, second one MANE_Select
            for (ti, tag) in [("basic", "basic"), ("mane", "MANE_Select")].iter().enumerate() {
                gtf.push_str(&format!(
                    "chr1\tGENCODE\texon\t{s}\t{e}\t.\t+\t.\tgene_id \"G{g:04}\"; gene_name \"GENE{g:04}\"; transcript_id \"T{g:04}_{ti}\"; transcript_type \"protein_coding\"; tag \"{}\"; extra_padding \"{}\";\n",
                    tag.1,
                    "x".repeat(120)
                ));
                gtf.push_str(&format!(
                    "chr1\tGENCODE\tCDS\t{s}\t{}\t.\t+\t0\tgene_id \"G{g:04}\"; gene_name \"GENE{g:04}\"; transcript_id \"T{g:04}_{ti}\"; transcript_type \"protein_coding\"; tag \"{}\";\n",
                    e - 3,
                    tag.1
                ));
                gtf.push_str(&format!(
                    "chr1\tGENCODE\tstop_codon\t{}\t{e}\t.\t+\t0\tgene_id \"G{g:04}\"; gene_name \"GENE{g:04}\"; transcript_id \"T{g:04}_{ti}\"; transcript_type \"protein_coding\"; tag \"{}\";\n",
                    e - 2,
                    tag.1
                ));
            }
        }
        std::fs::write(&plain_path, &gtf).unwrap();
        {
            let f = File::create(&gz_path).unwrap();
            let mut enc = GzEncoder::new(f, Compression::fast());
            enc.write_all(gtf.as_bytes()).unwrap();
            enc.finish().unwrap();
        }

        let slices: [&[u8]; 1] = [&chrom];
        let provider = ChromSlicesProvider(&slices);
        let orf_plain = OrfAnnotator::from_gtf(&plain_path, &["chr1"], &provider, 1, None).unwrap();
        let orf_gz = OrfAnnotator::from_gtf(&gz_path, &["chr1"], &provider, 4, None).unwrap();

        assert_eq!(orf_plain.num_coding_txs, 400);
        assert_eq!(orf_gz.num_coding_txs, 400);
        for g in [0u32, 137, 399] {
            let pos = g * 90 + 4; // second codon C->T => Q2*
            let a1 = orf_plain.annotate(0, pos, b"C", b"T");
            let a2 = orf_gz.annotate(0, pos, b"C", b"T");
            assert_eq!(a1, a2);
            assert_eq!(a1.transcript_id, format!("T{g:04}_1"));
            assert_eq!(a1.hgvsp, "p.Q2*");
        }
    }

    #[test]
    fn non_contiguous_gtf_falls_back_cleanly() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("interleaved.gtf");
        // Interleave gene A and gene B lines so gene A is non-contiguous.
        let mut chrom = vec![b'A'; 400];
        chrom[10..19].copy_from_slice(b"ATGCAGTAA");
        chrom[100..109].copy_from_slice(b"ATGCAGTAA");
        let gtf = "\
chr1\tGENCODE\texon\t11\t19\t.\t+\t.\tgene_id \"GA\"; gene_name \"GENEA\"; transcript_id \"TA\"; transcript_type \"protein_coding\";
chr1\tGENCODE\texon\t101\t109\t.\t+\t.\tgene_id \"GB\"; gene_name \"GENEB\"; transcript_id \"TB\"; transcript_type \"protein_coding\";
chr1\tGENCODE\tCDS\t11\t16\t.\t+\t0\tgene_id \"GA\"; gene_name \"GENEA\"; transcript_id \"TA\"; transcript_type \"protein_coding\";
chr1\tGENCODE\tstop_codon\t17\t19\t.\t+\t0\tgene_id \"GA\"; gene_name \"GENEA\"; transcript_id \"TA\"; transcript_type \"protein_coding\";
chr1\tGENCODE\tCDS\t101\t106\t.\t+\t0\tgene_id \"GB\"; gene_name \"GENEB\"; transcript_id \"TB\"; transcript_type \"protein_coding\";
chr1\tGENCODE\tstop_codon\t107\t109\t.\t+\t0\tgene_id \"GB\"; gene_name \"GENEB\"; transcript_id \"TB\"; transcript_type \"protein_coding\";
";
        std::fs::write(&path, gtf).unwrap();
        let slices: [&[u8]; 1] = [&chrom];
        let provider = ChromSlicesProvider(&slices);
        let orf = OrfAnnotator::from_gtf(&path, &["chr1"], &provider, 2, None).unwrap();
        assert_eq!(orf.num_coding_txs, 2);
        assert_eq!(orf.annotate(0, 14, b"C", b"T").hgvsp, "p.Q2*");
        assert_eq!(orf.annotate(0, 104, b"C", b"T").hgvsp, "p.Q2*");
    }

    #[test]
    fn transcript_line_mane_select_beats_longer_ensembl_canonical_in_both_parsers() {
        let dir = tempfile::tempdir().unwrap();
        let mut chrom = vec![b'A'; 400];
        // Short MANE_Select transcript: 11..=19 (ATG CAG TAA)
        chrom[10..19].copy_from_slice(b"ATGCAGTAA");
        // Longer Ensembl_canonical transcript: 11..=28 (ATG CAG CAG CAG CAG TAA)
        chrom[10..28].copy_from_slice(b"ATGCAGCAGCAGCAGTAA");

        // Contiguous GTF where tag "MANE_Select" & transcript_biotype appear ONLY on `transcript` lines!
        let gtf_contig = "\
chr1\tGENCODE\ttranscript\t11\t28\t.\t+\t.\tgene_id \"G1\"; gene_name \"GENE1\"; transcript_id \"T_LONG_EC\"; transcript_biotype \"protein_coding\"; tag \"Ensembl_canonical\";
chr1\tGENCODE\texon\t11\t28\t.\t+\t.\tgene_id \"G1\"; gene_name \"GENE1\"; transcript_id \"T_LONG_EC\";
chr1\tGENCODE\tCDS\t11\t25\t.\t+\t0\tgene_id \"G1\"; gene_name \"GENE1\"; transcript_id \"T_LONG_EC\";
chr1\tGENCODE\tstop_codon\t26\t28\t.\t+\t0\tgene_id \"G1\"; gene_name \"GENE1\"; transcript_id \"T_LONG_EC\";
chr1\tGENCODE\ttranscript\t11\t19\t.\t+\t.\tgene_id \"G1\"; gene_name \"GENE1\"; transcript_id \"T_SHORT_MANE\"; transcript_biotype \"protein_coding\"; tag \"MANE_Select\";
chr1\tGENCODE\texon\t11\t19\t.\t+\t.\tgene_id \"G1\"; gene_name \"GENE1\"; transcript_id \"T_SHORT_MANE\";
chr1\tGENCODE\tCDS\t11\t16\t.\t+\t0\tgene_id \"G1\"; gene_name \"GENE1\"; transcript_id \"T_SHORT_MANE\";
chr1\tGENCODE\tstop_codon\t17\t19\t.\t+\t0\tgene_id \"G1\"; gene_name \"GENE1\"; transcript_id \"T_SHORT_MANE\";
";
        let path_contig = dir.path().join("tx_tags_contig.gtf");
        std::fs::write(&path_contig, gtf_contig).unwrap();

        // Non-contiguous GTF (interleaved with G2) exercising parse_gtf_stream fallback
        // AND putting `transcript` line AFTER `exon`/`CDS` lines to verify biotype_rank & tag_rank updates!
        let gtf_noncontig = "\
chr1\tGENCODE\texon\t11\t28\t.\t+\t.\tgene_id \"G1\"; gene_name \"GENE1\"; transcript_id \"T_LONG_EC\";
chr1\tGENCODE\tCDS\t11\t25\t.\t+\t0\tgene_id \"G1\"; gene_name \"GENE1\"; transcript_id \"T_LONG_EC\";
chr1\tGENCODE\texon\t201\t209\t.\t+\t.\tgene_id \"G2\"; gene_name \"GENE2\"; transcript_id \"T_G2\";
chr1\tGENCODE\ttranscript\t11\t28\t.\t+\t.\tgene_id \"G1\"; gene_name \"GENE1\"; transcript_id \"T_LONG_EC\"; transcript_biotype \"protein_coding\"; tag \"Ensembl_canonical\";
chr1\tGENCODE\texon\t11\t19\t.\t+\t.\tgene_id \"G1\"; gene_name \"GENE1\"; transcript_id \"T_SHORT_MANE\";
chr1\tGENCODE\tCDS\t11\t16\t.\t+\t0\tgene_id \"G1\"; gene_name \"GENE1\"; transcript_id \"T_SHORT_MANE\";
chr1\tGENCODE\tstop_codon\t17\t19\t.\t+\t0\tgene_id \"G1\"; gene_name \"GENE1\"; transcript_id \"T_SHORT_MANE\";
chr1\tGENCODE\ttranscript\t11\t19\t.\t+\t.\tgene_id \"G1\"; gene_name \"GENE1\"; transcript_id \"T_SHORT_MANE\"; transcript_biotype \"protein_coding\"; tag \"MANE_Select\";
";
        let path_noncontig = dir.path().join("tx_tags_noncontig.gtf");
        std::fs::write(&path_noncontig, gtf_noncontig).unwrap();

        let slices: [&[u8]; 1] = [&chrom];
        let provider = ChromSlicesProvider(&slices);

        let orf1 = OrfAnnotator::from_gtf(&path_contig, &["chr1"], &provider, 2, None).unwrap();
        assert_eq!(orf1.canonical_txs(0).len(), 1);
        assert_eq!(orf1.canonical_txs(0)[0].tx_id, "T_SHORT_MANE");

        let orf2 = OrfAnnotator::from_gtf(&path_noncontig, &["chr1"], &provider, 2, None).unwrap();
        let g1_tx = orf2
            .canonical_txs(0)
            .iter()
            .find(|t| t.gene_name == "GENE1")
            .unwrap();
        assert_eq!(g1_tx.tx_id, "T_SHORT_MANE");
    }

    #[test]
    fn tx_overlaps_skips_off_target_transcripts_before_extraction() {
        use std::sync::atomic::AtomicUsize;

        struct FilteredProvider<'a> {
            seq: &'a [u8],
            target_range: (u32, u32),
            extract_calls: AtomicUsize,
        }
        impl ExonSeqProvider for FilteredProvider<'_> {
            fn extract_exon_seq(
                &self,
                _chrom_id: u32,
                start_1based: u32,
                end_1based: u32,
                out: &mut Vec<u8>,
            ) -> bool {
                self.extract_calls.fetch_add(1, Ordering::Relaxed);
                out.clear();
                out.extend_from_slice(&self.seq[(start_1based - 1) as usize..end_1based as usize]);
                true
            }
            fn tx_overlaps(&self, _chrom_id: u32, exons: &[(u32, u32)]) -> bool {
                exons
                    .iter()
                    .any(|&(s, e)| s <= self.target_range.1 && e >= self.target_range.0)
            }
        }

        let mut chrom = vec![b'A'; 400];
        chrom[10..19].copy_from_slice(b"ATGCAGTAA");
        chrom[200..209].copy_from_slice(b"ATGCAGTAA");
        let gtf = "\
chr1\tGENCODE\texon\t11\t19\t.\t+\t.\tgene_id \"G_ON\"; gene_name \"ON_TGT\"; transcript_id \"T_ON\"; transcript_type \"protein_coding\";
chr1\tGENCODE\tCDS\t11\t16\t.\t+\t0\tgene_id \"G_ON\"; gene_name \"ON_TGT\"; transcript_id \"T_ON\";
chr1\tGENCODE\tstop_codon\t17\t19\t.\t+\t0\tgene_id \"G_ON\"; gene_name \"ON_TGT\"; transcript_id \"T_ON\";
chr1\tGENCODE\texon\t201\t209\t.\t+\t.\tgene_id \"G_OFF\"; gene_name \"OFF_TGT\"; transcript_id \"T_OFF\"; transcript_type \"protein_coding\";
chr1\tGENCODE\tCDS\t201\t206\t.\t+\t0\tgene_id \"G_OFF\"; gene_name \"OFF_TGT\"; transcript_id \"T_OFF\";
chr1\tGENCODE\tstop_codon\t207\t209\t.\t+\t0\tgene_id \"G_OFF\"; gene_name \"OFF_TGT\"; transcript_id \"T_OFF\";
";
        let prov = FilteredProvider {
            seq: &chrom,
            target_range: (1, 50),
            extract_calls: AtomicUsize::new(0),
        };
        let orf = OrfAnnotator::from_gtf_bytes(gtf.as_bytes(), &["chr1"], &prov).unwrap();
        assert_eq!(orf.num_coding_txs, 1);
        assert_eq!(orf.canonical_txs(0)[0].gene_name, "ON_TGT");
        // Only the 1 on-target exon was extracted; off-target gene never called extract_exon_seq!
        assert_eq!(prov.extract_calls.load(Ordering::Relaxed), 1);
    }

    #[test]
    fn nested_rayon_gtf_gz_does_not_deadlock_and_prunes_inactive_chroms() {
        use flate2::write::GzEncoder;
        use flate2::Compression;
        use std::io::Write;
        use std::sync::atomic::AtomicUsize;

        struct CountingProvider<'a> {
            slices: &'a [&'a [u8]],
            extract_calls: AtomicUsize,
        }
        impl ExonSeqProvider for CountingProvider<'_> {
            fn extract_exon_seq(
                &self,
                chrom_id: u32,
                start_1based: u32,
                end_1based: u32,
                out: &mut Vec<u8>,
            ) -> bool {
                self.extract_calls.fetch_add(1, Ordering::Relaxed);
                ChromSlicesProvider(self.slices).extract_exon_seq(
                    chrom_id,
                    start_1based,
                    end_1based,
                    out,
                )
            }
            fn exon_covered(&self, chrom_id: u32, start_1based: u32, end_1based: u32) -> bool {
                ChromSlicesProvider(self.slices).exon_covered(chrom_id, start_1based, end_1based)
            }
        }

        let dir = tempfile::tempdir().unwrap();
        let gz_path = dir.path().join("nested_rayon.gtf.gz");
        let mut chrom1 = vec![b'A'; 80_000];
        let mut chrom2 = vec![b'A'; 80_000];
        let mut gtf = String::new();
        for g in 0..350u32 {
            let s = g * 120 + 1;
            chrom1[(s - 1) as usize..(s + 8) as usize].copy_from_slice(b"ATGCAGTAA");
            chrom2[(s - 1) as usize..(s + 8) as usize].copy_from_slice(b"ATGCAGTAA");
            // Coding gene on chr1 + non-coding gene on chr1 + coding gene on chr2
            gtf.push_str(&format!(
                "chr1\tGENCODE\texon\t{s}\t{}\t.\t+\t.\tgene_id \"G1_{g}\"; gene_name \"G1_{g}\"; transcript_id \"T1_{g}\"; transcript_type \"protein_coding\";\n\
                 chr1\tGENCODE\tCDS\t{s}\t{}\t.\t+\t0\tgene_id \"G1_{g}\"; gene_name \"G1_{g}\"; transcript_id \"T1_{g}\"; transcript_type \"protein_coding\";\n\
                 chr1\tGENCODE\tstop_codon\t{}\t{}\t.\t+\t0\tgene_id \"G1_{g}\"; gene_name \"G1_{g}\"; transcript_id \"T1_{g}\"; transcript_type \"protein_coding\";\n\
                 chr1\tGENCODE\texon\t{}\t{}\t.\t+\t.\tgene_id \"NC1_{g}\"; gene_name \"NC1_{g}\"; transcript_id \"TN1_{g}\"; transcript_type \"lncRNA\";\n\
                 chr2\tGENCODE\texon\t{s}\t{}\t.\t+\t.\tgene_id \"G2_{g}\"; gene_name \"G2_{g}\"; transcript_id \"T2_{g}\"; transcript_type \"protein_coding\";\n\
                 chr2\tGENCODE\tCDS\t{s}\t{}\t.\t+\t0\tgene_id \"G2_{g}\"; gene_name \"G2_{g}\"; transcript_id \"T2_{g}\"; transcript_type \"protein_coding\";\n\
                 chr2\tGENCODE\tstop_codon\t{}\t{}\t.\t+\t0\tgene_id \"G2_{g}\"; gene_name \"G2_{g}\"; transcript_id \"T2_{g}\"; transcript_type \"protein_coding\";\n",
                s + 8,
                s + 5,
                s + 6,
                s + 8,
                s + 20,
                s + 40,
                s + 8,
                s + 5,
                s + 6,
                s + 8,
            ));
        }
        {
            let mut enc = GzEncoder::new(File::create(&gz_path).unwrap(), Compression::fast());
            enc.write_all(gtf.as_bytes()).unwrap();
            enc.finish().unwrap();
        }
        let slices: [&[u8]; 2] = [&chrom1, &chrom2];
        let prov = CountingProvider {
            slices: &slices,
            extract_calls: AtomicUsize::new(0),
        };
        // Only locus on chr1 (around G1_0 + NC1_0), chr2 is completely inactive.
        let flt = OrfLocusFilter::from_loci(2, [(0u32, 4u32, 1u32), (0u32, 25u32, 1u32)], std::iter::empty::<(u32, &str)>());
        assert!(flt.chrom_is_active(0));
        assert!(!flt.chrom_is_active(1));

        // Build inside a 1-thread Rayon pool — previously deadlocked in parse_gtf_gz_pipelined_streaming!
        let pool = rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap();
        let orf = pool.install(|| {
            OrfAnnotator::from_gtf(&gz_path, &["chr1", "chr2"], &prov, 4, Some(&flt)).unwrap()
        });
        assert_eq!(orf.canonical_txs(1).len(), 0);
        assert_eq!(orf.num_coding_txs, 1);
        assert!(orf.num_total_txs >= 2);
        // Only the single coding exon of G1_0 called extract_exon_seq (NC1_0 used exon_covered!).
        assert_eq!(prov.extract_calls.load(Ordering::Relaxed), 1);
        assert_eq!(orf.annotate(0, 4, b"C", b"T").hgvsp, "p.Q2*");
    }

    #[test]
    fn start_proximal_nmd_escape_requires_canonical_phase0_atg() {
        // Two-exon transcript with incomplete 5' CDS (phase = 1, starts with non-ATG) and a PTC
        // within 150 nt of the partial CDS start, >50 nt before the EJC.
        let mut chrom = vec![b'C'; 400];
        // Exon 1: 1..=200 (len 200), phase=1 -> frame starts at offset 1 (1-based pos 2):
        // pos 2..=4 = CAG (Q), pos 5..=7 = CAG (Q), ..., pos 11..=13 = CAG (Q -> TAG stop at pos 11)
        chrom[1..4].copy_from_slice(b"CAG");
        chrom[4..7].copy_from_slice(b"CAG");
        chrom[7..10].copy_from_slice(b"CAG");
        chrom[10..13].copy_from_slice(b"CAG");
        // Exon 2: 301..=360 (len 60), ending with TAA stop at 358..=360
        chrom[357..360].copy_from_slice(b"TAA");
        let gtf = "\
chr1\tGENCODE\texon\t1\t200\t.\t+\t.\tgene_id \"GI\"; gene_name \"INC\"; transcript_id \"TI\"; transcript_type \"protein_coding\";
chr1\tGENCODE\tCDS\t1\t200\t.\t+\t1\tgene_id \"GI\"; gene_name \"INC\"; transcript_id \"TI\"; transcript_type \"protein_coding\";
chr1\tGENCODE\texon\t301\t360\t.\t+\t.\tgene_id \"GI\"; gene_name \"INC\"; transcript_id \"TI\"; transcript_type \"protein_coding\";
chr1\tGENCODE\tCDS\t301\t357\t.\t+\t0\tgene_id \"GI\"; gene_name \"INC\"; transcript_id \"TI\"; transcript_type \"protein_coding\";
chr1\tGENCODE\tstop_codon\t358\t360\t.\t+\t0\tgene_id \"GI\"; gene_name \"INC\"; transcript_id \"TI\"; transcript_type \"protein_coding\";
";
        let slices: [&[u8]; 1] = [&chrom];
        let orf =
            OrfAnnotator::from_gtf_bytes(gtf.as_bytes(), &["chr1"], &ChromSlicesProvider(&slices))
                .unwrap();
        let ann = orf.annotate(0, 11, b"C", b"T");
        assert_eq!(ann.consequence, CodingConsequence::NonsensePtc);
        assert!(ann.is_nmd_sensitive);
        assert_eq!(ann.nmd_escape, NmdEscape::None);
    }

    #[test]
    fn test_pure_ins_anchored_on_stop_codon_last_base_emits_cds_len_star1() {
        // + strand single-exon transcript: exon 1..=30, CDS 4..=12 (ATG CAG CAG -> 9 nt),
        // stop_codon 13..=15 (TAA) => cds_len = 12, cds_end_tx = 15 (0-based exclusive).
        let mut chrom = vec![b'A'; 40];
        // 1-based pos 4..=15 -> 0-based 3..15
        chrom[3..15].copy_from_slice(b"ATGCAGCAGTAA");
        chrom[15..20].copy_from_slice(b"CCCCC");
        let gtf = "\
chr1\tGENCODE\texon\t1\t30\t.\t+\t.\tgene_id \"G1\"; gene_name \"STOPINS\"; transcript_id \"T1\"; transcript_type \"protein_coding\";
chr1\tGENCODE\tCDS\t4\t12\t.\t+\t0\tgene_id \"G1\"; gene_name \"STOPINS\"; transcript_id \"T1\"; transcript_type \"protein_coding\";
chr1\tGENCODE\tstop_codon\t13\t15\t.\t+\t0\tgene_id \"G1\"; gene_name \"STOPINS\"; transcript_id \"T1\"; transcript_type \"protein_coding\";
";
        let slices: [&[u8]; 1] = [&chrom];
        let orf =
            OrfAnnotator::from_gtf_bytes(gtf.as_bytes(), &["chr1"], &ChromSlicesProvider(&slices))
                .unwrap();

        // Insertion anchored on the last base of the stop codon (1-based pos 15 = 'A' -> "AG"):
        // inserted strictly between c.12 and c.*1 -> must emit `c.12_*1insG`!
        let ann_stop = orf.annotate(0, 15, b"A", b"AG");
        assert_eq!(ann_stop.consequence, CodingConsequence::Utr3);
        assert_eq!(ann_stop.hgvsc, "c.12_*1insG");

        // Insertion anchored on the first 3'-UTR base (1-based pos 16 = 'C' -> "CT"):
        // inserted between c.*1 and c.*2 -> must emit `c.*1_*2insT`!
        let ann_utr = orf.annotate(0, 16, b"C", b"CT");
        assert_eq!(ann_utr.consequence, CodingConsequence::Utr3);
        assert_eq!(ann_utr.hgvsc, "c.*1_*2insT");

        // GR2-P2-1: +strand insertion right before start codon (pos 3 = 'A' -> "AGGG"): c.-1_1insGGG
        let ann_pre_start = orf.annotate(0, 3, b"A", b"AGGG");
        assert_eq!(ann_pre_start.consequence, CodingConsequence::Utr5);
        assert_eq!(ann_pre_start.hgvsc, "c.-1_1insGGG");

        // GR2-P2-1: +strand 3'-UTR 1-bp deletion anchored at stop (pos 15 "AC" -> "A"): c.*1del
        let ann_utr3_del = orf.annotate(0, 15, b"AC", b"A");
        assert_eq!(ann_utr3_del.consequence, CodingConsequence::Utr3);
        assert_eq!(ann_utr3_del.hgvsc, "c.*1del");

        // GR2-P2-1: -strand symmetric UTR boundary insertions & deletions
        // -strand transcript on chr2: exon 101..=160, CDS 124..=150 (27 nt), stop_codon 121..=123 -> cds_len = 30
        let mut chrom_neg = vec![b'C'; 200];
        // Reverse-complement of ATG(CAG*8)TAA -> TTA(CTG*8)CAT at 0-based 120..150 (1-based 121..=150)
        chrom_neg[120..123].copy_from_slice(b"TTA");
        for i in 0..8 {
            chrom_neg[123 + i * 3..126 + i * 3].copy_from_slice(b"CTG");
        }
        chrom_neg[147..150].copy_from_slice(b"CAT");
        let gtf_neg = "\
chr2\tGENCODE\texon\t101\t160\t.\t-\t.\tgene_id \"G2\"; gene_name \"NEG\"; transcript_id \"T2\"; transcript_type \"protein_coding\";
chr2\tGENCODE\tCDS\t124\t150\t.\t-\t0\tgene_id \"G2\"; gene_name \"NEG\"; transcript_id \"T2\"; transcript_type \"protein_coding\";
chr2\tGENCODE\tstop_codon\t121\t123\t.\t-\t0\tgene_id \"G2\"; gene_name \"NEG\"; transcript_id \"T2\"; transcript_type \"protein_coding\";
";
        let slices_neg: [&[u8]; 1] = [&chrom_neg];
        let orf_neg = OrfAnnotator::from_gtf_bytes(
            gtf_neg.as_bytes(),
            &["chr2"],
            &ChromSlicesProvider(&slices_neg),
        )
        .unwrap();
        // -strand insertion right after stop codon (1-based pos 120, C->CAAA => tx ins TTT between c.30 and c.*1)
        let neg_stop = orf_neg.annotate(0, 120, b"C", b"CAAA");
        assert_eq!(neg_stop.consequence, CodingConsequence::Utr3);
        assert_eq!(neg_stop.hgvsc, "c.30_*1insTTT");
        // -strand insertion at *1_*2 (1-based pos 119, C->CAAA => c.*1_*2insTTT)
        let neg_utr3 = orf_neg.annotate(0, 119, b"C", b"CAAA");
        assert_eq!(neg_utr3.consequence, CodingConsequence::Utr3);
        assert_eq!(neg_utr3.hgvsc, "c.*1_*2insTTT");
        // -strand insertion right before start (1-based pos 150, T->TGGG => c.-1_1insCCC)
        let neg_pre = orf_neg.annotate(0, 150, b"T", b"TGGG");
        assert_eq!(neg_pre.consequence, CodingConsequence::Utr5);
        assert_eq!(neg_pre.hgvsc, "c.-1_1insCCC");
        // -strand 5'-UTR 1-bp deletion of -1 anchored at start (1-based pos 150 "TC" -> "T" => deletes pos 151 = c.-1del)
        let neg_utr5_del = orf_neg.annotate(0, 150, b"TC", b"T");
        assert_eq!(neg_utr5_del.consequence, CodingConsequence::Utr5);
        assert_eq!(neg_utr5_del.hgvsc, "c.-1del");
        // GR4-P2-2: -strand 5'-most exon end insertion (ins_pos == 0, pos 160 C->CAA, cds_start = 10)
        // must emit two-coordinate HGVS `c.-11_-10insTT`, never single-position `c.-10insTT`.
        let neg_5p_end = orf_neg.annotate(0, 160, b"C", b"CAA");
        assert_eq!(neg_5p_end.consequence, CodingConsequence::Utr5);
        assert_eq!(neg_5p_end.hgvsc, "c.-11_-10insTT");
    }
}
