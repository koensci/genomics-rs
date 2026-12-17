# genomics-rs

[![CI](https://github.com/koensci/genomics-rs/actions/workflows/ci.yml/badge.svg)](https://github.com/koensci/genomics-rs/actions/workflows/ci.yml)
[![crates.io](https://img.shields.io/crates/v/genomics-core.svg)](https://crates.io/crates/genomics-core)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

Shared Rust libraries for our short-read genomics tools: [Spurfowl](https://github.com/koensci/spurfowl) (WES and DNA panels), [Loris](https://github.com/koensci/loris) (bulk RNA-seq variant/fusion/CNV profiling), Drongo (ATAC, CUT&RUN, CUT&Tag, ChIP, Hi-C), and [Langur](https://github.com/koensci/langur) (RNA splicing, APA, and expression).

## Layout

The workspace has three crates. `genomics-qc` and `genomics-anno` both depend on `genomics-core`, and neither depends on the other.

- **`genomics-core`** — low-level sequence, alignment, I/O, container, and stats primitives (used by all four tools)
- **`genomics-qc`** — sample authentication, cross-contamination, microbial/vector screening, and sex QC (used by Spurfowl, Loris, Drongo)
- **`genomics-anno`** — canonical `.gann` v1 (`GENANN01`) companion annotation DBs (with read/write compatibility for legacy `.lann`/`.sann` v1), shared file compiler, and GTF2.2 ORF/HGVS/NMD annotation (used by Spurfowl, Loris, Drongo)

### Usage

```toml
[dependencies]
genomics-core = "0.1"
genomics-qc = "0.1"    # optional
genomics-anno = "0.1"  # optional
```

Requires Rust 1.87 or newer (`edition = "2021"`). Building from source needs `cmake` and a C compiler for `flate2`'s `zlib-ng` backend.

## What's in each crate

### `genomics-core`

- **`container`** — 64-byte-aligned memory-mapped section containers with header and per-section CRC32 checks and `bytemuck::Pod` slice casting.
- **`seq`** — 2-bit base encoding and packing, XOR mismatch counting, `mix64`, UCSC and Ensembl chromosome canonicalization, and 8-wide SWAR rolling minimizers.
- **`bloom`** — single-cache-line 3-probe and 5-probe blocked Bloom filters.
- **`umi`** — UMI extraction from FASTQ headers (`:UMI`, `_UMI`, `RX:Z:`/`UMI:Z:`, or auto-detect) and 256-way sharded 64-bit dedup sets/maps.
- **`adapter`** — 3'-adapter detection, 12-mer paired-end dovetail consensus learning, dovetail overlap trimming, and 2-color poly-G tail trimming.
- **`gotoh`** — stack-banded `i16` Kogge-Stone affine-gap Gotoh DP (`BAND=8` and `BAND=24`, optional `N`-base handling and score-only mode), `i32` fallback for long alignments, `CigarOp`, `LinearHit`, and `compute_mapq` / `compute_mapq_uncapped`.
- **`io::bgzf`** — pure-Rust RFC 1952 `tabix`-compatible BGZF writer (sequential and parallel).
- **`io::fastq`** — streaming FASTQ reader for plain, `.gz`, comma-separated lanes, interleaved streams, and stdin (`-`). Paired-end reading uses a single persistent background thread for R2 decompression, and a sequence-only `SeqChunk` mode avoids allocating quality buffers when you don't need them.
- **`stats`** — Lanczos `ln_gamma`, Bernoulli `digamma`, regularized incomplete gamma (`regularized_gamma_p/q`), regularized incomplete beta (`regularized_beta`/`beta_cdf`, `beta_inverse_cdf`), tail-safe `normal_cdf`/`normal_sf`/`normal_inverse_cdf`, `poisson_cdf`/`poisson_sf`, `chi2_sf`, `f_dist_sf`, `erfc`, `ln_choose`, Beta-Binomial PMF/QUAL, 2×2 Fisher's exact test, and Benjamini-Hochberg FDR (written directly so downstream crates don't have to pull in `statrs`).
- **`types`** — shared `CellLineGenotype` and `MicrobialCategory` enums re-exported by `genomics-qc` and `genomics-anno`.

### `genomics-qc`

- **`cohort`** — unified cross-assay cohort QC & pairwise sample-swap driver (`discover_cohort_samples`, `parse_qc_tsv`, `run_cohort_qc`) merging RNA-seq, WES, and chromatin/Hi-C `.qc.tsv` + `.fp_sites.tsv.gz` outputs into `.cohort_qc.tsv`, `.cohort_kinship.tsv` (with `IBS_Rate` & KING-robust `Kinship_Phi`), and `.cohort_swaps.tsv`.
- **`fingerprint`** — DepMap/CCLE cell-line authentication from per-site REF/ALT counts with presets for WES, RNA-seq, and chromatin assays, plus a lazy-loaded (`OnceLock`) embedded GRCh38 DepMap/CCLE panel (`builtin_depmap_panel`, 180 SNPs × 1,042 cell lines, 64 KiB compressed) for zero-setup QC. Includes HWE population-null filtering, 2-line BIC-penalized cross-contamination deconvolution, truncation-conditioned VerifyBamID `Contam_Alpha` estimation, cross-assay pairwise sample-swap kinship (`.fp_sites.tsv.gz` / `.kinship.tsv`), and a standalone `.fpdb` v1 binary format (~1–2 MB for ~4,000 SNPs × ~2,000 lines).
- **`vector_cassettes`** — the 17 PerturbAtlas engineering/selection cassettes plus a list of 21-mers that collide with GRCh38.
- **`microbial`** — 5-probe blocked Bloom 21-mer/25-mer screening for unmapped reads, a lazy-loaded (`OnceLock`) embedded GRCh38 contamination panel (`builtin_microbial_panel` / `builtin_microbial_screen`, 8 lab *Mycoplasma*/*Acholeplasma* + 6 viruses + 17 vector cassettes, ~896 KiB compressed), a genome-breadth guard to avoid false Mycoplasma calls from conserved rRNA bursts, and hooks for chromatin spike-in species.
- **`sex`** — GRCh38 non-PAR `chrX` and MSY X-degenerate `chrY` intervals, DNA sex dosage classification with `chrX` het-SNP rescue, and RNA-seq `XIST` classification.

### `genomics-anno`

- **`ann`** — zero-copy reader and writers for the canonical unified `.gann` v1 (`GENANN01`, 13 sections) companion database format, with 100% backwards-compatible reading and writing of legacy Loris `.lann` v1 (`LORISAN1`) and Spurfowl `.sann` v1 (`SPURAN01`) files behind one `MmapAnn` interface.
- **`build`** — shared pure-Rust `.gann` v1 compiler (`build_gann_from_files` / `build_gann_from_files_with_hooks`) ingesting gnomAD, REDIportal, ClinVar, hotspots, Panel-of-Normals, fingerprint SNPs, DepMap/CCLE metadata + Cellosaurus synonyms + cell-line genotype matrices, GRCh38 + custom masked regions, splice flanks, and human-subtracted microbial/viral/vector k-mer panels.
- **`orf`** — multi-threaded streaming GENCODE GTF2.2 parser (plain and `.gtf.gz`, with fallback for unsorted/interleaved GTFs), `MANE_Select` canonical transcript selection, nuclear and mitochondrial (`chrM`) translation, 3'-shifted HGVS `c.` and `p.`, canonical (`±1–2 bp`) and extended (`±3–20 bp`) splice-site annotation, and 50-nt EJC NMD / Lindeboom escape classification. Exon sequences are supplied through a small `ExonSeqProvider` trait so tools can read directly from their own binary indexes without a separate genome FASTA.

## Safety and testing

The entire workspace has a single `unsafe` block: the read-only `memmap2::Mmap::map` call inside `genomics_core::container::ReadOnlyMmap`. Everything else in `genomics-core` is `#![deny(unsafe_code)]`, and both `genomics-qc` and `genomics-anno` are `#![forbid(unsafe_code)]`.

```bash
cargo clippy --workspace --all-targets -- -D warnings
cargo test --workspace --release
```

## License

MIT for all Rust source code (see [LICENSE](LICENSE)). Embedded built-in QC reference data in `crates/genomics-qc/data/` carries CC BY 4.0 (Broad Institute DepMap Public & SIB Cellosaurus) and Public Domain (NCBI RefSeq) attributions — see [crates/genomics-qc/NOTICE](crates/genomics-qc/NOTICE).
