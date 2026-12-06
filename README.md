# Exponential Tilting in Latent-Class Multiple Imputation

**Missing-not-at-random sensitivity analysis for categorical data at census scale, with an application to 36 million US births**

Selorm Buaka · PhD Student, Applied Statistics and Research Methods, University of Northern Colorado · ORCID [0009-0005-3991-4859](https://orcid.org/0009-0005-3991-4859)

📄 **Paper:** [`paper/main.pdf`](paper/main.pdf) (LaTeX source: [`paper/main.tex`](paper/main.tex))

---

## What this project does

Birth certificates are among the largest health data sources in the United States, and many of their items are blank. When the chance of a blank depends on the value that would have been written (for example, heavier smokers leaving the smoking section empty), the data are **missing not at random (MNAR)**, and no method can recover the truth from the observed data alone. The standard answer is a **sensitivity analysis**: assume a family of MNAR departures indexed by a parameter δ and report how the conclusion changes.

This repository implements and evaluates a latent-class multiple-imputation procedure that makes MNAR sensitivity analysis routine at registry scale:

1. **Outcome-stratified latent-class model.** A mixture of product-multinomial distributions is fitted separately within each gestational-age level, so imputations are congenial with the outcome analysis.
2. **Exponential tilt with class reweighting.** MNAR departures tilt each item's within-class distribution by exp(δ·g(z)). The paper shows this is exactly a logistic selection model (δ = log odds ratio of nonresponse per score step), and that each record's latent-class posterior must be reweighted too. Tilting only the item is incomplete.
3. **Census-scale computation.** 36 million records are compressed to about 3 million distinct response patterns (the likelihood depends only on patterns and counts), and EM is accelerated with SQUAREM.
4. **Evaluation.** A fully synthetic simulation against complete-case analysis and MICE, a masking validation on real births, and an application to quitting smoking during pregnancy and preterm birth.

## Main results

| | Finding |
|---|---|
| **Simulation** (200 replicates × 8 scenarios) | With smoking MNAR at 10× missingness, bias per 1000 (coverage) was **+18.4 (0.395)** complete case, **+10.3 (0.715)** MICE, **+9.6 (0.72)** MAR latent-class EM, and **−1.5 (0.945)** tilted EM with the true δ. Under MAR, MICE and the latent-class EM gave the same answer. |
| **Speed** | 75 s per replicate for the latent-class procedure (both δ values) vs 1038 s for MICE: **13.9× faster**. |
| **Masking validation** (real births, ~200,000 hidden values per item) | Both models beat mode imputation by 4–43% (Brier score). MICE's imputation model was slightly better on 17 of 18 comparisons (by 0.1–3.4 points). The latent-class EM matches MICE; it does not beat it. |
| **Application** (2,365,008 pre-pregnancy smokers) | Quitting by the first trimester lowered preterm-birth risk from 12.78% to 9.82%: **RD −0.0296 (95% CI −0.0308, −0.0285), RR 0.768**. Across δ from −1 to 2 the RD stayed between −0.0279 and −0.0296. Complete-case analysis understated the benefit (RD −0.0235). |
| **Compact risk scores** (secondary) | Distillation and class-imbalance corrections did not beat a plain lasso for very preterm birth. All compact scores under-predicted risk by about 25% among births with a missing item. |

### Figures

| | |
|---|---|
| ![Missingness](figures/fig1_missingness.png) | ![Simulation](figures/fig4_simulation.png) |
| **Fig 1.** Item missingness and its link to preterm birth | **Fig 4.** Simulation bias and coverage |
| ![Masking](figures/fig6_masking.png) | ![Causal](figures/fig5_causal_delta.png) |
| **Fig 6.** Masking validation vs MICE | **Fig 5.** Effect of quitting across the MNAR tilt δ |

All seven figures (PDF and PNG) are in [`figures/`](figures/).

## Repository layout

```
R/                     analysis code
  layout.R               fixed-width positions of the natality public-use file
  01_read_natality.R     read each year's file (only needed columns)
  02_missing_profile.R   missingness profile and its link to preterm birth
  lcem.R                 latent-class EM, SQUAREM, BFGS comparison, tilted imputation
  03_fit_lcem.R          K selection by BIC and full fit per gestational stratum
  causal.R               cross-fitted AIPW, Rubin's rules, E-values
  04_impute_causal.R     multiple imputation + causal estimate for one δ
  05_combine.R           combine δ values, tipping-point summary
  08_masking_validation.R  hide reported values and predict them back (EM vs MICE model)
  09_figures.R           all figures (base R, pdf device)
  10_distill.R           compact risk scores: distillation and class-imbalance corrections
sim/
  06_simulation.R        fully synthetic simulation (oracle, complete case, MICE, EM-MAR, EM-MNAR)
  07_sim_summary.R       bias, Monte Carlo SE, coverage, timing
slurm/                 Slurm scripts used on the CU Boulder Alpine cluster (run_real.sh, run_sim.sh chain the steps)
results/               all result tables and logs produced by the scripts
figures/               all figures (PDF + PNG)
paper/                 LaTeX source and PDF of the paper
```

## Reproducing the analysis

**Software:** R 4.4 with `data.table`, `ranger`, `glmnet`, `mice`, `nnet`.

**Data:** the NCHS natality public-use files for 2016–2025 (about 2.3 GB zipped) are public and are not redistributed here. `slurm/00_download.sh` downloads them from the CDC server into `data/raw/`. Use of the files is subject to the NCHS data use restrictions (statistical analysis only; no attempt to identify any person).

**Order of steps** (each `slurm/*.sh` wraps one step; set the account and partition lines for your cluster):

| Step | Script | What it produces |
|---|---|---|
| 0 | `slurm/00_download.sh` | raw zip files |
| 1 | `slurm/01_profile.sh` | per-year tables, missingness profile (`results/02_*`) |
| 2 | `slurm/03_lcem.sh` | latent-class fits, K choice, EM vs SQUAREM vs BFGS (`results/03_*`) |
| 3 | `slurm/04_causal.sh` (array over δ) → `slurm/05_combine.sh` | causal estimates (`results/04_*`, `results/05_*`) |
| 4 | `slurm/run_sim.sh` | simulation (200 tasks) → summary (`results/07_*`) |
| 5 | `slurm/08_masking.sh` | masking validation (`results/08_*`) |
| 6 | `slurm/10_distill.sh` | compact risk scores (`results/10_*`) |
| 7 | `slurm/09_figures.sh` | `figures/` |

`slurm/run_real.sh` chains steps 2–3. All random numbers use seed 100 as the base; each simulation replicate has its own seed derived from it.

## Notes and limitations

- δ is not identifiable from the data; it is a sensitivity parameter. The range used (−1 to 2) should be bounded by external evidence in future work, such as validation studies of smoking reporting on birth certificates.
- The tilted imputation plugs in the MAR-fitted parameters (paper, Remark 1). This is exact at δ = 0 and an approximation otherwise; refitting EM under each δ would remove the small residual bias seen under heavy MNAR.
- BIC selected the largest number of classes considered (K = 30) in every stratum, so K is treated as a tuning choice for imputation.
- Marital status is suppressed for California births (structural missingness).

## Citation

> Buaka, S. (2026). *Exponential tilting in latent-class multiple imputation: Missing-not-at-random sensitivity analysis for categorical data at census scale.* GitHub repository, https://github.com/SelormB/natality-mnar-lcem
