# genomics-rs

Shared pure-Rust genomics primitives, sample QC, and annotation engines powering **Spurfowl** (WES / DNA panel), **Loris** (bulk RNA-seq genomic profiling), **Drongo** (ATAC / CUT&RUN / CUT&Tag / ChIP / Hi-C), and **Langur** (RNA splicing / APA / expression).

## Design Principles

- **Pure formats & stateless kernels:** Shares binary data formats and deterministic math/SIMD/I/O primitives without forcing assay-specific alignment or calling control flow into shared abstractions.
- **Minimal unsafe surface:** `#![deny(unsafe_code)]` across `genomics-core` with a single `#[allow(unsafe_code)]` scoped exclusively to read-only `memmap2::Mmap::map` inside `genomics_core::container::ReadOnlyMmap`. Both `genomics-qc` and `genomics-anno` enforce `#![forbid(unsafe_code)]`.
- **Lean, acyclic workspace:** `genomics-qc` and `genomics-anno` depend **only** on `genomics-core` and never on each other.
- **Determinism & MSRV:** Strict bitwise determinism, Rust `edition = "2021"`, MSRV `1.87`, MIT licensed.

```text
           ┌───────────────┐
           │ genomics-core │  (used by Spurfowl, Loris, Drongo, Langur)
           └──────┬─┬──────┘
                  │ │
      ┌───────────┘ └───────────┐
      ▼                         ▼
┌─────────────┐           ┌───────────────┐
│ genomics-qc │           │ genomics-anno │  (used by Spurfowl, Loris, Drongo)
└─────────────┘           └───────────────┘
```

## Crates

### `genomics-core`
Minimal-dependency low-level primitives shared across all four tools:
- `container`: Zero-copy 64-byte-aligned `mmap` section reader/writer with header & per-section CRC32 verification and `bytemuck::Pod` slice casting.
- `seq`: 2-bit DNA encoding/packing, XOR mismatch bounds, `mix64`, unified chromosome canonicalization (`canonical_chrom`, `canonical_chrom_bare`), and const-specialized 8-wide SWAR rolling minimizers.
- `bloom`: Single-cache-line 3-probe and 5-probe `BlockedBloom`.
- `umi`: `UmiMode` header extraction (`None`, `ColonSuffix`, `UnderscoreSuffix`, `HeaderTag`, `Auto`) and 256-way sharded `ShardedKeySet` / `ShardedKeyMap`.
- `adapter`: Stateless Wave-0 primitives (known 3' adapters, 12-mer dovetail consensus learner, paired-end dovetail overlap, 2-color poly-G detector) plus configurable eager trimmer.
- `gotoh`: Kogge-Stone NEON-friendly `i16` stack-banded affine-gap Gotoh DP (`BAND=8` constant-width interior fast-path, `BAND=24`, `HAS_N`, `SCORE_ONLY`), `i32` wide fallback, `CigarOp`, `LinearHit`, and `compute_mapq`.
- `io`: RFC 1952 `tabix`-compatible `BgzfWriter` (`bgzf`) and multi-lane / `.gz` / stdin / interleaved streaming FASTQ reader with a persistent background R2 decompression thread plus zero-quality-allocation `SeqChunk` mode (`fastq`).
- `stats`: Pure-Rust Lanczos `ln_gamma`, `erfc`, `ln_choose`, `log_beta_binomial_pmf`, `fisher_exact_2x2`, and `benjamini_hochberg` (no `statrs`).
- `types`: Unified `#[repr]` `CellLineGenotype` and `MicrobialCategory` enums shared without conversion glue across `genomics-qc` and `genomics-anno`.

### `genomics-qc`
Assay-agnostic sample authentication, contamination screening, and sex QC (`#![forbid(unsafe_code)]`):
- `fingerprint`: DepMap/CCLE Beta-Binomial cell-line authentication (`AssayProfile::DnaWes`, `RnaSeq`, `Chromatin`), HWE population-null check, 2-line BIC-penalized cross-contamination mixture deconvolution, truncation-conditioned VerifyBamID `Contam_Alpha` MLE, cross-assay `.fp_sites.tsv.gz` / `.kinship.tsv` sample-swap detection, and standalone zero-copy **`.fpdb v1`** binary database format.
- `vector_cassettes`: Canonical 17 PerturbAtlas engineering/selection cassettes and GRCh38-colliding 21-mer filter.
- `microbial`: L1/L2 5-probe blocked Bloom 21-mer vector & microbial screening, genome-breadth Mycoplasma guard, and extensible chromatin spike-in classification hooks.
- `sex`: Canonical GRCh38 non-PAR `chrX` / MSY X-degenerate `chrY` tables, DNA sex dosage + `chrX` het-SNP rescue classifier, and optional `XIST` RNA-seq hook.

### `genomics-anno`
Zero-copy companion annotation DB and zero-FASTA ORF/HGVS/NMD engine (`#![forbid(unsafe_code)]`):
- `ann`: Unified zero-copy `MmapAnn` reader and atomic builders (`write_lann`, `write_sann`) with 100% backwards-compatible support for both Loris `.lann v1` (`LORISAN1`, 10-section legacy & 12-section full) and Spurfowl `.sann v1` (`SPURAN01`, 11-section), reconciling header CRC32 scope, header bitflag drift, section tags, `CellLineRecord` tail layout, and `MaskedRegionKind` discriminants.
- `orf`: Pipelined multi-threaded `.gtf.gz` / `.gtf` slab parser (with automatic non-contiguous fallback), `MANE_Select` canonical transcript selector, nuclear (Table 1) + mitochondrial (`chrM`, Table 2) codon translation, 3'-shifted HGVS `c.` & `p.`, canonical `±1-2 bp` / extended `±3-20 bp` splice sites, and 50-nt EJC NMD + Lindeboom `NMD_Escape` behind the 1-method `ExonSeqProvider` trait.

## License

MIT — see [LICENSE](LICENSE).
