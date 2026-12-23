# genomics-rs

[![CI](https://github.com/rustgenomics/genomics-rs/actions/workflows/ci.yml/badge.svg)](https://github.com/rustgenomics/genomics-rs/actions/workflows/ci.yml)
[![crates.io](https://img.shields.io/crates/v/genomics-core.svg)](https://crates.io/crates/genomics-core)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

Shared Rust libraries powering [Spurfowl](https://github.com/rustgenomics/spurfowl) (WES and DNA panels), [Loris](https://github.com/rustgenomics/loris) (bulk RNA-seq profiling), [Drongo](https://github.com/rustgenomics/drongo) (ATAC, CUT&RUN, CUT&Tag, ChIP, Hi-C), and [Langur](https://github.com/rustgenomics/langur) (RNA splicing, APA, and expression).

## Crates

The workspace has three library crates and one standalone CLI crate. Both `genomics-qc` and `genomics-anno` depend only on `genomics-core` and never on each other.

- **`genomics-core`** — sequence, alignment, I/O, binary container, and pure-Rust statistical primitives.
- **`genomics-qc`** — cell-line authentication, cross-contamination, microbial/vector screening, sex QC, alignment-free `fastq_qc` scanning, and cross-assay `cohort-qc`.
- **`genomics-anno`** — canonical `.gann` v1 annotation databases, shared DB compiler, and GTF2.2 ORF/HGVS/NMD annotation.
- **`genomics-qc-cli`** — standalone zero-index forensic QC CLI (`genomics-qc`) for raw FASTQ/FASTA streams (single, `--batch <manifest.tsv>`, gzipped stdin `-1 -`, and zero-recompression passthrough via `--passthrough-interleaved`, `--passthrough-stdout`, `--passthrough-r1 <PATH>`, `--passthrough-r2 <PATH>`), `--json` reports, `--expect-line`/`--expect-sex`/`--fail-on-hold` (exit code `2`) CI gating, offline `--fp-sites` batch re-scoring, and cross-assay `--cohort <PATH>...` sample-swap kinship (with `--expected-donors`, `--ref-bank`, `--json`, and `--fail-on-hold`; prebuilt binaries on [GitHub Releases](https://github.com/rustgenomics/genomics-rs/releases) or `cargo install genomics-qc-cli`).

```toml
[dependencies]
genomics-core = "0.4.6"
genomics-qc = "0.4.6"    # optional
genomics-anno = "0.4.6"  # optional
```

Requires Rust 1.87+ (`edition = "2021"`). Building from source requires `cmake` and a C compiler for `flate2`'s `zlib-ng` backend.

## Modules

### `genomics-core`

- **`container`** — `ContainerReader` and atomic writers for 64-byte-aligned memory-mapped section containers with header/section CRC32 checks and `bytemuck::Pod` slice casting.
- **`seq`** — 2-bit DNA packing, XOR mismatch bounds, `mix64`, UCSC/Ensembl chromosome canonicalization, and 8-wide SWAR rolling minimizers.
- **`bloom`** — single-cache-line 3-probe and 5-probe blocked Bloom filters.
- **`umi`** — FASTQ header UMI extraction and 256-way sharded 64-bit deduplication sets and maps.
- **`adapter`** — 3'-adapter detection, paired-end dovetail consensus learning and overlap trimming, and 2-color poly-G trimming.
- **`gotoh`** — anti-diagonal `i16` wavefront affine-gap Gotoh alignment with `i32` fallback, `> 65k bp` CIGAR run splitting, saturating `u16` counters, and MAPQ scoring.
- **`io::bgzf`** — sequential and parallel pure-Rust SAMv1/RFC 1952 `tabix`-compatible BGZF writer (with stored-block fallback and drop-guard EOF blocks) and `ParallelBgzfReader` (auto-detected via `is_bgzf_header`, shared `OnceLock` inflation pool, pre-allocation `ISIZE <= 65,536` OOM guard, CRC32 verification, and transparent non-BGZF fallback).
- **`io::fastq`** — streaming FASTQ/FASTA reader for plain, `.gz`/BGZF, multi-lane, interleaved, and stdin inputs, with auto-parallel BGZF decompression, deterministic concurrent multi-lane (`2..=8` pairs) paired-end decompression, persistent background R2 wave I/O, and quality-free `SeqChunk` mode.
- **`stats`** — pure-Rust, `statrs`-free special functions and tests (`ln_gamma`, `digamma`, Temme-stabilized incomplete gamma, log-space Newton incomplete beta quantiles, normal/Poisson/chi-square/F tails, Beta-Binomial PMF/QUAL, Fisher's exact test, and Benjamini-Hochberg FDR).
- **`types`** — shared `CellLineGenotype` and `MicrobialCategory` enums.

### `genomics-qc`

- **`fastq_qc` & `passthrough`** — alignment-free, zero-index single-pass FASTQ/FASTA forensic QC scanner using an embedded GRCh38 `k = 25` probe table (~102 KiB compressed: 7,998/8,000 stratified fingerprinting SNPs + 127 spliced flank pairs + 3,600 assay-aware sex/normalization probes) fused with 17-cassette vector and 35-taxon microbial/viral/cross-species screening, plus hardened zero-recompression FASTQ passthrough (`--passthrough-interleaved`, `--passthrough-stdout`, and independent two-thread FIFO-safe `--passthrough-r1`/`--passthrough-r2` with record-count, EOF-truncation, and rolling mate-name synchronization checks).
- **`fingerprint`** — DepMap/CCLE cell-line authentication, 2-line BIC mixture deconvolution, native pure-Rust two-stage reference-free contamination estimation (`Contam_Alpha` with `A2_CrossChk` shallow-chromatin calibration, analogous to the sequence-only likelihood model of VerifyBamID, with no BAM or external dependency), hardened low-depth chromatin and high-depth pairwise kinship, and `.fpdb` v1 I/O. Ships a lazy-loaded built-in GRCh38 panel (8,000 stratified SNPs × 1,069 lines: 1,042 DepMap/CCLE + 15 workhorse + 10 Ewing sarcoma + 2 canonical iPSC lines [`WTC11`, `GM23338`/`PGP1`], ~1.78 MiB compressed) for zero-setup QC.
- **`microbial` & `vector_cassettes`** — 5-probe blocked Bloom screening for unmapped reads (including short `< 50 bp` reads) with a genome-breadth Mycoplasma guard, cross-species breadth gating, immortalization-vector separation (`SV40`, `Ad5`), and chromatin spike-in hooks. Ships a lazy-loaded built-in GRCh38 panel covering 35 taxa (all 11 lab *Mycoplasma*/*Acholeplasma* species, 18 viruses/retroviruses including XMRV/MLV, SMRV, Ad5, MIEP-masked CMV, KSHV, HTLV1, BKV, JCV, AAV2, BVDV, plasmid-masked HIV1, and AcMNPV, stratified *Mus musculus*, *Drosophila melanogaster*, and *Spodoptera frugiperda*/Sf9, plus rRNA-masked *E. coli*, *S. cerevisiae*, and *C. acnes*) alongside 17 PerturbAtlas vector cassettes (~2.28 MiB compressed) for zero-external-file QC across all 8 forensic axes.
- **`cohort`** — unified cross-assay `cohort-qc` driver merging RNA-seq, WES, and chromatin/Hi-C `.qc.tsv` and `.fp_sites.tsv.gz` outputs into `.cohort_qc.tsv`, streamed `.cohort_kinship.tsv`, `.cohort_swaps.tsv`, and Union-Find donor `.cohort_clusters.tsv` with `--expected-donors` and `--ref-bank` support.
- **`sex`** — GRCh38 non-PAR `chrX` and MSY `chrY` intervals, DNA sex dosage with `chrX` het-SNP rescue, and RNA-seq `XIST` classification.

### `genomics-anno`

- **`ann`** — zero-copy `MmapAnn` reader and writers for canonical `.gann` v1 (`GENANN01`, 13 base sections plus optional backward-compatible `GnomadIndels` tag `14` and `SECTION_MSI_PON` `GannSectionTag::MsiPon = 15`, 36 B/locus `Pod`), along with canonical `.msipon.tsv[.gz]` I/O (`read_msi_pon_tsv`, `write_msi_pon_tsv_gz`, `MmapAnn::lookup_msi_pon_by_name`).
- **`build`** — deterministic `.gann` v1 file compiler (`build_gann_from_files`) for gnomAD SNPs/indels, REDIportal, ClinVar, hotspots, PoN, normal MSI PoN (`msi_pon_path`), cell-line genotypes, masked regions, splice flanks, and human-subtracted microbial panels.
- **`orf`** — multi-threaded streaming GENCODE GTF2.2 parser, `MANE_Select` selection, nuclear and mitochondrial (`chrM`) HGVS `c.`/`p.` translation, splice-site annotation, and 50-nt EJC NMD classification via `ExonSeqProvider`.

## Safety and testing

The workspace contains a single `unsafe` block: read-only `memmap2::Mmap::map` inside `genomics_core::container::ReadOnlyMmap`. Everything else in `genomics-core` is `#![deny(unsafe_code)]`, and `genomics-qc`, `genomics-anno`, and `genomics-qc-cli` are `#![forbid(unsafe_code)]`.

```bash
cargo clippy --workspace --all-targets -- -D warnings
cargo test --workspace --release
```

## License

MIT for all Rust source code (see [LICENSE](LICENSE)). Embedded built-in QC panels in `crates/genomics-qc/data/` carry CC BY 4.0 (Broad Institute DepMap Public and SIB Cellosaurus) and Public Domain (NCBI RefSeq) attributions — see [crates/genomics-qc/NOTICE](crates/genomics-qc/NOTICE).
