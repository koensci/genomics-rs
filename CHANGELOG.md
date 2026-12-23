# Changelog

All notable changes to `genomics-rs` (`genomics-core`, `genomics-qc`, `genomics-anno`, and `genomics-qc-cli`) are documented in this file.

## [0.4.6] - 2026-12-23

### Added & Optimized (`genomics-core`)
- **Native parallel SAMv1 BGZF reader (`crates/genomics-core/src/io/bgzf.rs`, `fastq.rs`, `mod.rs`):**
  - Added `is_bgzf_header` and `ParallelBgzfReader` inflating 64-block (~4 MiB) batches in parallel on a single lazily-initialized shared `OnceLock<rayon::ThreadPool>` (sized `(available_parallelism / 2).clamp(2, 8)`, isolated from Rayon's global pool to remain deadlock-free without per-file thread oversubscription on multi-lane inputs).
  - Enforces SAMv1 `ISIZE <= 65,536` validation *before* buffer allocation (`ErrorKind::InvalidData` OOM guard), verifies per-block CRC32 & ISIZE, and falls back transparently to `MultiGzDecoder` if a non-BGZF gzip member appears mid-stream.
  - Auto-enabled inside `open_fastq_stream` for BGZF-compressed FASTQs (`sracha`, `bgzip`, NovaSeq BGZF) across all downstream suite tools.
- **Deterministic parallel multi-lane paired-end FASTQ reader (`crates/genomics-core/src/io/fastq.rs`):**
  - Added `PairedFastqInner::MultiLaneSeparate` for `2..=8` comma-separated matched R1/R2 lane pairs, decompressing lanes concurrently via bounded per-lane reader threads and draining waves in strict deterministic round-robin order for both `Qual` and `Seq` modes.
  - **Tests:** Added BGZF round-trip, hybrid non-BGZF fallback, CRC32 corruption, crafted `ISIZE = u32::MAX` OOM-guard, and multi-lane paired-end parity tests (all workspace release tests passing, `0` clippy/MSRV/rustdoc warnings).

## [0.4.5] - 2026-12-21

### Added (`genomics-anno`)
- **Backward-compatible optional `SECTION_MSI_PON` in `.gann v1` (`crates/genomics-anno/src/ann.rs`, `build.rs`, `lib.rs`):**
  - Added `GannSectionTag::MsiPon = 15` and `GANN_FLAG_HAS_MSI_PON` / `FLAG_HAS_MSI_PON` (`1 << 7`) to `GENANN01` `.gann v1` (accepting `13..=15` sections seamlessly so existing 13- and 14-section `.gann v1` and legacy `.lann`/`.sann` files continue to load with `msi_pon_len() == 0` and `lookup_msi_pon -> None`).
  - Added 36-byte, 4-byte-aligned, zero-padding `#[repr(C)] Pod + Zeroable` **`MsiPonRecord`** storing `chrom_id`, `start_1based`, `end_1based`, `n_normals`, `motif_len`, `ref_repeats`, and 10 `u16` Q16 fixed-point normal baseline statistics (`p_ref`, `p_del1`, `p_del2`, `p_del3p` mean/SD, `p_del3p_p95`, `germline_poly_rate`; `< 8e-6` max quantization error) with decoded `f64` getters, plus `MmapAnn::msi_pon_records`, `msi_pon_len`, `has_msi_pon`, `chrom_id_by_name`, `lookup_msi_pon` ($O(\log N)$), `lookup_msi_pon_by_name` (`chr`-prefix and `chrM`/`MT` normalized), and `AnnSummary::num_msi_pon_loci` + `Display`.
  - Added canonical 16-column `.msipon.tsv[.gz]` I/O (`MsiPonEntry`, `MSI_PON_TSV_HEADER`, `read_msi_pon_tsv`, `write_msi_pon_tsv_gz`) and `BuildGannConfig::msi_pon_path` / `BuildGannStats::num_msi_pon_loci` integration, enforcing strict ascending unique key ordering on write and open, non-zero `motif_len`/`ref_repeats`, simplex-sum (`<= 1.001`) and Popoviciu SD (`<= 0.501`) validation with Q16 rounding slack, `-0.0 -> +0.0` canonicalization, chrom comment/control-char rejection, and total deterministic tie-breaking across equal `n_normals`.
  - **Tests:** Added comprehensive round-trip, backward-compatibility, CRC32/corruption, audit-hardening, and 3,000-locus `< 100 KB` gzip size tests (`116/116` workspace release tests passing, `0` clippy/MSRV/rustdoc warnings).

## [0.4.4] - 2026-12-21

### Fixed (`genomics-core`, `genomics-anno`, `genomics-qc`, `genomics-qc-cli`)
- **Binary container & BGZF safety (`genomics-core`):**
  - Clamped out-of-bounds `StrRef.offset` in `container::resolve_str` and `MmapAnn::get_str`, validated every `StrRef` on `.gann`/`.lann`/`.sann` open (`InvalidAnn` on corruption), and hardened `align_up` against `usize` overflow.
  - Added deflate stored-block fallback in `io::bgzf::compress_bgzf_block` / `BgzfWriter` so incompressible 64 KiB payloads at `Compression::fast()` never fail the `BSIZE` 65,536-byte limit.
- **Numerical tail accuracy (`genomics-core::stats`):**
  - Added Temme asymptotic expansion for `regularized_gamma_p`/`q` at large shape `a`, fixed deep-tail catastrophic cancellation in `beta_log_bt`, and upgraded `beta_inverse_cdf` to log-space Newton + bisection bracketing (`0` errors across extreme tails).
- **Gotoh long-alignment safety (`genomics-core::gotoh`):**
  - Split `> 65,535 bp` CIGAR runs cleanly across `u16::MAX`-bounded ops and replaced unchecked `u16` mismatch/indel counters with `.saturating_add(1)` / saturating casts across both `traceback_antidiag` and `traceback_banded_gotoh`.
- **Annotation DB ingestion & ORF/HGVS (`genomics-anno`):**
  - Fixed multiallelic `AF_popmax`/`AF_grpmax` extraction in `build::ingest_gnomad`, deferred headerless VCF-vs-TSV locking across ambiguous rows (`"."`, `"NA"`, IUPAC `REF`), and validated IUPAC DNA alleles in `ingest_pon` so numeric counts are never written as alleles.
  - Fixed 5'-UTR and 3'-UTR boundary insertion/deletion HGVS formatting on both `+` and `-` strands (`orf.rs`), including two-coordinate `c.-{N+1}_-{N}ins...` at transcript 5'-end (`ins_pos == 0`).
- **QC screening, contamination & passthrough hardening (`genomics-qc`, `genomics-qc-cli`):**
  - Fixed short-read (`< 50 bp`) vector screening in `MicrobialScreenIndex::screen_unmapped_pair`.
  - Hardened FASTQ/FASTA passthrough (`passthrough.rs`): record-count validation (supporting multi-line FASTA and trailing blank lines past `--max-reads`), order-dependent rolling mate-name digest check on split R1/R2 passthrough, and strict EOF truncation errors on incomplete tail FASTQ records.
  - Closed the `estimate_ref_free_contam` `10..=14` homozygous-site dead zone (`used_stage2`), preserved `extreme_hom_depleted` high-contamination rescue, and maintained `0.0%` FP across pure diploid, triploid, mixed-ploidy (`1:2+2:2`), pentaploid (`2:3`), and subclonal (`0.38`) aneuploid nulls.
  - Wired `--json` and `--fail-on-hold` in `--cohort` mode, added complete `--fp-sites` flag conflict declarations, and stripped UTF-8 BOM (`\u{feff}`) on manifest line 0 across `--batch`, `--cohort`, `--expected-donors`, and `--fp-sites`.
- **Tests:** Added regression suites across all 4 crates (`112/112` workspace release tests + debug Gotoh saturation test passing; `0` clippy/MSRV/rustdoc warnings).

## [0.4.3] - 2026-12-21

### Added & Optimized (`genomics-qc`, `genomics-qc-cli`)
- **Zero-recompression FASTQ passthrough mode (`crates/genomics-qc/src/passthrough.rs`, `genomics-qc-cli`):**
  - Adds `--passthrough-interleaved` / `--passthrough-stdout` (lockstep uncompressed FASTQ streaming to `stdout` via a `256 KiB` `BufWriter`, 2-thread parallel `zlib-ng` decompression, exact SHA-256 QC output parity with standalone mode) and `--passthrough-r1 <PATH>` / `--passthrough-r2 <PATH>` (two completely independent decompression→writer threads opening files or UNIX FIFOs without inter-mate blocking — immune to sequential-mate FIFO consumers such as Chromap, with pair-consistent RPM normalization on merge).
  - Preserves original FASTQ bytes verbatim (`@hdr\nseq\n+...\nqual\n` including `+` comments, plain `.fq`, `.fq.gz`/BGZF, and comma-separated multi-lane paths), streams all reads past `--max-reads` via raw `256 KiB` byte-copy (`~3,080 MiB/s` on Apple Silicon — within 6% of parallel `gzip -dc`), and handles `ErrorKind::BrokenPipe` gracefully without panicking.
- **`2.93×` faster fused `MicrobialScreenIndex::screen_unmapped_pair` (`crates/genomics-qc/src/microbial.rs`, `fastq_qc.rs`):**
  - Fuses `k = 25` microbial screening and coarse-to-fine `k = 21` vector Bloom probing (stride-16/8/4 with stride-1 fallback on Bloom hit) into a single pass with a 3×8-base warmup prologue, 16-base unrolled hot path, dual 8-entry branchless power-of-two scatter buffers, and outlined cold lookup/fallback paths — accelerating clean 150 bp PE screening from `852.1 → 291.3 ns/pair` (`3.43 M pairs/s`, 100% bit-identical).
- **`73.7×` faster `authenticate_sample` / `solve_mixture_top2` (`crates/genomics-qc/src/fingerprint.rs`):**
  - Eliminates the `~400M`-lookup serial `panel_lines_same_donor` cliff in `solve_mixture_top2` (gating `is_dup_donor` strictly on `distinct_seen.len() < 24` and adding exact lossless early-exit bounds to `panel_lines_same_donor` and `resolve_opaque_line_name`), plus per-depth `binomial_cdf` caching & Rayon parallelization in Stage 1 (`14.6×`) and 130-point parallelization in Stage 2 (`7.5×`) of `estimate_ref_free_contam` — dropping `GM12878 5M PE` `Low_Trace` `authenticate_sample` from `684.5 → 9.29 ms` (`100%` bit-identical).
- **Tests:** Added `test_fused_screen_unmapped_pair_parity_lengths_and_edges` and 5 CLI passthrough integration tests (`tests/passthrough_cli.rs`, including 2-FIFO sequential-drain zero-deadlock and `BrokenPipe`; `97/97` workspace release tests passing, `0` clippy/MSRV/rustdoc warnings).

## [0.4.2] - 2026-12-20

### Fixed (`genomics-qc`)
- **Chromatin & RAMPAGE `--cohort` kinship hardening (`crates/genomics-qc/src/fingerprint.rs`, `crates/genomics-qc/src/cohort.rs`):**
  - **Low-depth chromatin kinship (`evaluate_low_depth_kinship_with_mafs`):** Added assay- & depth-aware heterozygous dropout tolerance (`0.10` for RNA-seq, `0.10` for chromatin/TF ChIP/Mint-ChIP/Hi-C/DNA at `DP < 10`, `0.02` for WES/WGS and `DP >= 10` DNA peaks) and a `dp5_clean_guard` (`hom_both_dp5 >= 1 && disc_hom_dp5 == 0 && ibs_rate >= 0.65`) plus negative-LLR-backed homozygous discordance requirements — cutting same-donor TF ChIP-seq / Mint-ChIP / Hi-C false `Distinct` calls `12×–42×` while maintaining `96–99%` unrelated swap recall (`0%` false `Same_Donor`) and `20/20` `ATAC ↔ H3K27ac` (`11/11` sites) TPR.
  - **High-depth classifier (`classify_cohort_relationship_with_min_sites`, shared identically across scalar and 4-bitvector `cohort.rs` paths):** Requires `opp_hom_count >= 3 && opp_hom_rate >= 0.05` or `opp_hom_count >= 2 && opp_hom_rate >= 0.05 && ibs_rate < 0.85` for `Distinct`, routing 2 isolated RAMPAGE/RNA/ChIP allelic-dropout sites at high `IBS >= 0.85` cleanly to `Related_or_Contaminated` (`0.0%` false `Distinct` on `39–53`-site RAMPAGE replicates; `97.8–100%` unrelated swap recall).
  - **Tests:** Added `test_v042_chromatin_low_depth_and_rampage_high_depth_kinship_hardening` and `test_v042_high_depth_scalar_vs_bitvector_parity_on_two_opp_hom_rampage` (`91/91` workspace release tests passing).

## [0.4.1] - 2026-12-20

### Fixed (`genomics-qc`)
- **Shallow-chromatin `Contam_Alpha` calibration (`estimate_ref_free_contam`, `crates/genomics-qc/src/fingerprint.rs`):**
  - Added the exact folded host-heterozygote leakage component (`G_H = 1`, HWE prior `2fq` with a diploid + triploid/aneuploid `RHO_HET_TAIL = 0.07` mixture tail, conditioned on `m <= k_max` via a lazy `[f64; 301]` stack CDF cache) directly into Stage 1, preventing shallow `dp = 6..14` diploid and triploid `1:2`/`2:1` hets leaking into `HOM_BAND = 0.25` from masquerading as `5–8%` contamination.
  - Added a shallow-depth full-spectrum Stage 2 cross-check (`stage1_alpha >= 0.04 && med_dp <= 15`, zero cost on clean libraries), eliminating the `[0.05, 0.08]` diploid/triploid shallow-chromatin false-positive pileup (`23.5% / 33.5% / 9.5%` → **`0.0%` FP** across diploid & triploid shallow chromatin suites) while preserving `100%` shallow evaluability, `GSE64098` `50:50` accuracy (`0.3420`), and deep-sequencing sensitivity (`5%–48%`).
  - Added `test_shallow_chromatin_dp6_9_diploid_and_triploid_zero_fp_and_mixture_recall` (`89/89` workspace release tests passing).

## [0.4.0] - 2026-12-20

### Added & Upgraded (`genomics-qc`, `genomics-qc-cli`, `genomics-core`)
- **Expanded built-in GRCh38 fingerprinting panel (`4,000 → 8,000` SNPs × `1,067 → 1,069` cell lines):**
  - Preserves slots `0..4000` verbatim and appends `+4,000` GRCh38 `k = 25`-unique Affy6 transitions (`+2,900` ENCODE V3 cCRE / Meuleman 733-biosample DHS open-chromatin/enhancer SNPs + `+1,100` GENCODE v50 protein-coding exon/3'-UTR SNPs + `63` new spliced exon-junction probe pairs → `16,250` total SNP probes covering `7,998/8,000` SNPs + `127` spliced junction pairs + `3,600` sex/auto probes), cross-validated to `0` opposite homozygotes across `K-562`, `HCT 116`, `A-673`, and `NCI-H2228`.
  - Adds canonical human iPSC lines **`WTC11`** (`CVCL_Y803`) and **`GM23338` / `PGP1`** (`CVCL_F182`) with zero pairwise collisions across all `1,069` lines (`builtin_depmap_grch38.fpdb.gz` `1.78 MiB`, `builtin_kmer_qc_probes.bin.gz` `102 KiB`, total `genomics-qc` crate `4.3 MiB`).
- **2-line mixture solver acceleration & HWE-marginalized specificity (`fingerprint.rs`):**
  - Precomputes coarse `[ll_db0, ll_db1, ll_db2, ll_missing]` lookup tables per `(coarse_alpha, site)`, refines only top-24 distinct-donor candidates on the fine grid, hoists single-line `ll_s`, scales the pure-line early-exit bypass with covered homozygous sites, and evaluates symmetric 3-genotype HWE-marginalized nulls (`H0_unlisted_A` and `H0_unlisted_B`) in Gate (b) — eliminating the 8k-SNP CPU cliff while maintaining `0/30` false positives on unlisted multi-donor and 1-listed+unlisted negative controls.
- **Lossless grey-zone `.fp_sites.tsv.gz` emission & rescore parity (`fingerprint.rs`):**
  - Emits `GT = "."` with `:.6` VAF for grey-zone sites (`VAF ∈ (0.10, 0.20) ∪ (0.80, 0.85)`) so hard-call readers keep skipping `"."` while `read_fp_sites_all_dp_tsv_gz` and `--fp-sites` offline re-scoring achieve 100% lossless parity with live FASTQ scanning.
- **Reference-free contamination & statistical math hardening (`fingerprint.rs`, `stats.rs`):**
  - Folded-MAF symmetrized Stage 1 priors, severe `HOM_BAND` depletion Stage 2 trigger (`all_sites >= 20 && n_tested < 10`), continuous Stage 1→2 blend, smooth `rho_hm`/`rho_hh` interpolation from `RHO_PURE`, per-site DP cap `<= 300`, `min_dp = 6` shallow fallback when `< 30` sites reach `min_dp`, unified `Contam_Status` (`Insufficient` at `< 15`, `Clean`, `Low_Trace`, `Contaminated`), $O(1)$ `stats::binomial_cdf` via `regularized_beta`, and `u32::MAX`-safe `stats::ln_choose`.
- **Fast streaming cohort kinship, donor clustering & low-depth hardening (`cohort.rs`, `fingerprint.rs`):**
  - 4-bitvector packed popcnt $O(N^2)$ high-depth kinship, streamed `.cohort_kinship.tsv`, Union-Find `<out>.cohort_clusters.tsv`, and `--expected-donors` / `--ref-bank` CLI support.
  - Routes to low-depth Beta-Binomial LLR (`evaluate_low_depth_kinship_with_mafs` with panel MAFs, assay-aware `het_dropout`, DP cap `<= 50`, and 1% outlier floor at `dp >= 8`) only on `Insufficient_Overlap` or `median_shared_dp < 5`, never overwriting a non-`Insufficient_Overlap` high-depth call.
- **Scanner throughput & CLI automation (`fastq_qc.rs`, `microbial.rs`, `fastq.rs`, `genomics-qc-cli`):**
  - Persistent 8-slot `FastqQcAccum`, double-buffered chunk I/O, and dynamic `128 KiB` Bloom filter sizing (`5–13%` faster than `v0.3.3` on Apple Silicon across all 7 K-562 modalities despite doubling to 8,000 SNPs, with `-t 1 == -t 4 == -t 8 == stdin-gzip` SHA-256 bit-identity).
  - Global Rayon thread pool wired cleanly to `-t/--threads` (including `scanner.finalize(...)`).
  - New CLI flags: `--batch <manifest.tsv>` (scanner initialized once), `--json` (with nested panel provenance), `--expect-line`, `--expect-sex`, `--fail-on-hold` (exit code `2` on `HOLD`), `--expected-donors`, and `--ref-bank`.
  - Viral `reads >= 5` high-RPM floor, LCA conserved `Mycoplasma_spp_conserved` escalation (`shared_unique_kmers >= 150 && myco_rpm >= 100.0`), RNA sex calibration (`male_y_strong >= 8`, mixed-sex XIST-silenced `Ambiguous_XX_XY`), multi-lane FASTA lane 2+ fix, comma-in-existing-filename guard in `split_lane_paths`, `NaN` MAF/VAF sanitization, and stderr notice when `-d` external FP panel has `< 8,000` SNPs.
- **Tests:** Added unit and CLI integration tests across all 4 crates (`88/88` release tests passing, `0` clippy/MSRV/rustdoc warnings).

## [0.3.3] - 2026-12-20

### Fixed (`genomics-qc`)
- **Confirmed mixture `top_matches[0..2]` alignment & primary-subline deduplication (`authenticate_sample_with_contam_sites`, `solve_mixture_top2`):**
  - Resolves opaque `ACH-*` names on confirmed mixtures first, unconditionally aligns `top_matches[0]` / `top_matches[1]` to the canonical primary and contaminant donors, and deduplicates `top_matches[2..]` by `model_id`, resolved display name, `Patient_ID`, and `panel_lines_same_donor` — eliminating duplicate `FP_TopMatch` / `FP_RunnerUp` pairs (e.g., `MCF7 / MCF7` at `35%`).
  - Upgrades same-donor primary selection (`push_distinct_prim`) to replace sparse 180-SNP-only sublines (e.g., `ACH-004417`) with full-panel donors (`MCF7`) and prefer canonical shorter names within the same coverage tier (`MCF7` over `KPL-1`), eliminating sparse-subline primary shadowing at `35%–45%`.
- **Trace-regime (`<4%` / `alpha <= 0.05`) minor-line specificity (`solve_mixture_top2` Gate (d)):**
  - Tracks `delta_bic` across all distinct-donor candidates (including Gate-(a/b)-rejected higher-BIC `RunnerUp` lines) and enforces Bonferroni-grounded separation (`delta_bic_gap >= 14.0`) plus tightened generic-LRT thresholds (`2*LLR_generic >= 20.0`, `2*LLR_generic_LOO >= 16.0`) in the trace regime (and `delta_bic_gap >= 6.0` at `>= 5%`), eliminating `<3%` spurious minor-line calls (e.g., `MCF7 + 2.5% MDA-MB-231` → `None`) while preserving exact `5%` recall across `MCF7 + MDA-MB-231`, `A-673 + K-562`, `A-673 + HeLa`, and `H2228 + HCT116`.
- **Tests:** Added `test_mcf7_mdamb231_top_matches_dedup_and_trace_2_5pct_vs_5pct_specificity` (`82/82` workspace tests passing).

## [0.3.2] - 2026-12-20

### Changed & Added (`genomics-qc`)
- **Two-stage reference-free contamination estimator (`estimate_ref_free_contam`):**
  - **Stage 1 (aneuploidy-safe clean gate):** Retains the truncation-conditioned 3-component MLE inside `HOM_BAND = 0.25` (`vaf <= 0.25 || vaf >= 0.75`) with a 2% uniform floor and `Insufficient_Sites` guard, keeping pure diploid, triploid/aneuploid (`1:2`/`2:1` hets at `0.33/0.67`), multi-locus LOH, and RNA-seq ASE samples cleanly gated at `~0%` with zero Stage 2 overhead.
  - **Stage 2 (full-spectrum high-contamination refinement up to `0.50`):** Triggered only when Stage 1 indicates substantial contamination (`stage1_alpha >= 0.08`, or severe hom-band depletion `< 70%` of HWE with `stage1_alpha >= 0.05`), smoothly blended over `[0.08, 0.16]`. Fits a full-spectrum 3×3 allele-polarization-symmetrized Wright-LOH `(F_H, F_C)` Beta-Binomial profile MLE over `(alpha ∈ [0.000..=0.500], rho ∈ [0.003..=0.085])` with a matched-core + `0.07` triploid/ASE tail on heterozygous components, eliminating high-contamination (`>20%`) truncation saturation and dip.
- **Near-50/50 2-line mixture solver rescue (`solve_mixture_top2`):**
  - When `ref_free_contam.estimated_alpha >= 0.12`, scores panel lines under a marginalized 1-line HWE-contaminant mixture model at `alpha_hat` to append the top 2 distinct-donor primaries so low-SNP DepMap lines with negative single-line LOD cannot crowd out true high-SNP donors on `35%–50%` mixtures (all candidates still pass the existing 2-line BIC, LOO, and generic-LRT gates; verified `0/30` false positives across unlisted 2-/4-donor pools and `60%` listed + `40%` unlisted heavy mixtures).
  - Selects distinct-donor primaries from single-line `scored`, deterministically promotes canonical parental names within the same `Patient_ID` on near-tied `delta_bic`, and aligns `top_matches[0..2]` with confirmed high-fraction mixture pairs.
- **Tests:** Added comprehensive diploid, triploid, DE/ASE RNA-seq, `A-673 + HeLa` (`1.97×` yield), and 30-case negative-control unit tests (`81/81` workspace tests passing; `-t 1 == -t 4 == -t 8` SHA-256 bit-identical).

## [0.3.1] - 2026-12-20

### Performance (`genomics-core`)
- Replaced row-wise Kogge-Stone `i16` Gotoh DP in `extend_banded_gotoh` with a zero-horizontal-dependency anti-diagonal SIMD `i16` wavefront (`BAND = 8` register-resident + `BAND = 24` wide rescue), zero-scalar-boundary masked NEON ramp-up/ramp-down, exact sliding row-max early abort, active-band `memchr('N')`, and fast diagonal-run traceback (`2.06×–3.18×` speedup across all 11 benchmark workloads; `88,656/88,656` differential fuzz parity vs `i32`).
