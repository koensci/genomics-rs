# Changelog

All notable changes to `genomics-rs` (`genomics-core`, `genomics-qc`, `genomics-anno`, and `genomics-qc-cli`) are documented in this file.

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
