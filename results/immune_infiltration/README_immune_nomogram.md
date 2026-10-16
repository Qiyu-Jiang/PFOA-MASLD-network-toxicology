# Immune Infiltration & Nomogram (Companion Signature Study)

Analysis code and per-sample results for the immune microenvironment and
diagnostic-nomogram components of the companion manuscript
*"A Five-Gene Machine-Learning Diagnostic Signature for MASLD with Immune
Microenvironment Characterization Across Three Independent Liver
Transcriptomic Cohorts"* (under preparation).

## Cohorts

| GEO | Platform | n | Groups |
|---|---|---|---|
| GSE89632 | Illumina HumanHT-12 (DASL) | 63 | HC 24 / NAFL 20 / NASH 19 |
| GSE48452 | Illumina HumanHT-12 | 73 | Control(healthy+healthy-obese) 41 / NAFL 14 / NASH 18 |
| GSE126848 | Illumina NextSeq 500 (RNA-seq) | 57 | Normal-weight 14 / Obese 12 / NAFL 15 / NASH 16 |

Expression matrices were gene-symbol collapsed (duplicate symbols averaged);
GSE126848 raw counts were normalized as log2(CPM + 1).

## 1. Immune cell infiltration (`code/11_immune_infiltration/`)

| Script | Purpose |
|---|---|
| `ssgsea_run.R` | ssGSEA (GSVA 2.6.12) with the 28 immune-cell signature sets of Charoentong et al. 2017 across all three cohorts; per-cohort Wilcoxon tests (NASH vs HC, NAFL vs HC) with BH correction |
| `run_cibersort_GSE48452.R` | CIBERSORT v1.04 (LM22, 1,000 permutations, QN = TRUE) as a sensitivity analysis in GSE48452 — the only cohort passing LM22 deconvolution quality control (73/73 samples P < 0.05, correlation 0.24–0.47) |
| `figs_immune.R` | Publication figures (300 dpi, PNG + TIFF) |
| `Charoentong2017_28celltypes.gmt` | 28 immune-cell gene sets (Charoentong et al., Cell Rep 2017) |
| `CIBERSORT.R` / `LM22.txt` | CIBERSORT v1.04 source (Newman et al., Nat Methods 2015) and LM22 signature matrix |

**Note on platform effects.** CIBERSORT-LM22 passed QC only on GSE48452.
GSE89632 (DASL chemistry) and GSE126848 (RNA-seq) yielded deconvolution
correlations of ~0.11 and ~0.03 respectively and were therefore analyzed by
ssGSEA (platform-independent) as the primary method.

### Key results (`results/immune_infiltration/`)

- `ssgsea_<cohort>.csv` — per-sample enrichment scores, 28 cell types + group
- `wilcoxon_ssgsea_3cohorts.csv` — 168 tests (3 cohorts × 2 contrasts × 28 cells)
- `cibersort_GSE48452.csv` / `wilcoxon_GSE48452.csv` — CIBERSORT results

Concordant across all three cohorts (NASH vs controls): **CD56bright NK cells
(significant in all three), activated CD8 T cells and gamma-delta T cells
(significant in two of three) — all increased in NASH.**

## 2. Nomogram (`code/12_nomogram/`)

| Script | Purpose |
|---|---|
| `run_nomogram.R` | Logistic model on the five signature genes (EPHA2, FMO1, MYC, PHLDA1, WNT5A; z-scored) in GSE89632; `rms::nomogram`; internal bootstrap calibration (1,000 reps); external validation in GSE126848 (`rms::val.prob`) |
| `dca_run.R` | Decision-curve analysis (`dcurves`) for training and external cohorts |

**External validation (GSE126848, NASH vs normal-weight):** validated C = 0.808
(Dxy = 0.615), Brier = 0.146; calibration intercept −1.27, slope 0.05 —
predicted probabilities are not transportable across platforms without
recalibration, and the nomogram is presented as an exploratory visualization
of the signature rather than a deployable clinical instrument.

`results/nomogram/lp_to_prob.csv` — linear-predictor → probability conversion
table used in the nomogram figure legend.
`results/nomogram/gse126848_nomogram_pred.csv` — per-sample predictions.

## Environment

R 4.6.1; packages: GSVA, rms, dcurves, ggplot2, e1071, preprocessCore
(CIBERSORT dependency). Fixed random seeds; all outputs reproducible from the
GEO series matrices.

## Reference

Newman AM et al. Nat Methods 2015;12:453–457 (CIBERSORT, LM22).
Charoentong P et al. Cell Rep 2017;18:248–262 (28 immune cell types).
Hänzelmann S et al. BMC Bioinformatics 2013;14:7 (GSVA/ssGSEA).
Vickers AJ, Elkin EB. Med Decis Making 2006 (decision curve analysis).
