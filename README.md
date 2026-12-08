# Exponential Tilting in Latent-Class Multiple Imputation: Missing-Not-at-Random Sensitivity Analysis for Categorical Data at Census Scale

**Author:** Selorm Buaka, PhD Student, Applied Statistics and Research Methods, University of Northern Colorado ([ORCID 0009-0005-3991-4859](https://orcid.org/0009-0005-3991-4859))

**Compute:** CU Boulder Alpine (RMACC), CPU nodes · **Language:** R 4.4 (`data.table`, `ranger`, `glmnet`, `mice`, `nnet`) · **Seed:** 100

**Final report:** [`natality_final_report.pdf`](natality_final_report.pdf) (LaTeX source: [`paper/main.tex`](paper/main.tex))

---

## Contents

1. [Summary](#summary)
2. [Why this study](#why-this-study)
3. [Research questions](#research-questions)
4. [Main findings](#main-findings)
5. [Data](#data)
6. [Methods](#methods)
7. [Results: computation](#results-computation)
8. [Results: simulation study](#results-simulation-study)
9. [Results: masking validation](#results-masking-validation)
10. [Results: quitting smoking and preterm birth](#results-quitting-smoking-and-preterm-birth)
11. [Results: compact risk scores](#results-compact-risk-scores)
12. [Interpretation](#interpretation)
13. [Limitations](#limitations)
14. [Reproducing the study](#reproducing-the-study)
15. [Repository layout](#repository-layout)
16. [How to cite](#how-to-cite)
17. [References](#references)
18. [Data use](#data-use)

---

## Summary

Birth certificates are among the largest health data sources in the United States, and many of their items are blank. In the 2016–2025 natality files, father's age and education are missing on 11–13% of records, pre-pregnancy BMI on 2.3% and the month prenatal care began on 2.2%. Only 81.6% of births are complete on nine key items. Blanks are not random: a missing item goes with 1.15 to 1.92 times higher odds of preterm birth. When the chance of a blank depends on the value that would have been written (for example, heavier smokers leaving the smoking section empty), the data are **missing not at random (MNAR)**. No method can recover the truth from the observed data alone, so the accepted answer is a **sensitivity analysis**: assume a family of MNAR departures indexed by a parameter δ and report how the conclusion changes.

This project builds and tests a latent-class multiple-imputation procedure that makes MNAR sensitivity analysis routine at registry scale:

- **Outcome-stratified latent-class model:** a mixture of product-multinomial distributions is fitted separately within each gestational-age level (<32, 32–36, 37+ weeks), so imputations are congenial with the outcome analysis.
- **Exponential tilt with class reweighting:** MNAR departures tilt each item's within-class distribution by exp(δ·g(z)). The tilt is exactly a logistic selection model, so δ is a log odds ratio of nonresponse per score step. Each record's latent-class posterior must be reweighted too; tilting only the item is incomplete.
- **Census-scale computation:** 36 million births are compressed to 2,974,795 distinct response patterns (the likelihood depends only on patterns and their counts), and EM is accelerated with SQUAREM.
- **Causal estimation:** multiple imputation, then cross-fitted augmented inverse-probability weighting (AIPW) with random forests, Rubin's rules and E-values.
- **Evaluation:** a fully synthetic simulation against complete-case analysis and MICE, a masking validation on real births, and an application to quitting smoking during pregnancy.

**When smoking is MNAR, complete-case analysis, MAR imputation and MICE are all biased, and only the tilted imputation with the right δ removes the bias. The latent-class model imputes about as well as MICE (not better) and is 14 times faster. In 2.4 million pre-pregnancy smokers, quitting by the first trimester lowers preterm-birth risk by about 3 percentage points, and the answer barely moves across δ from −1 to 2.**

![Simulation: bias and coverage of five methods across eight missingness scenarios](figures/fig4_simulation.png)

---

## Why this study

- **Missing items on birth certificates are common and informative.** One in five births is incomplete on key items, and incomplete records are more often preterm (`results/02_missing_profile.txt`).
- **The usual shortcuts are biased.** Complete-case analysis keeps a selectively lower-risk group. Imputation under missing at random (MAR) fails when blanks depend on the hidden value.
- **MNAR sensitivity analysis is rarely run at registry scale.** Chained equations (MICE) can be extended to MNAR (Tompsett et al., 2018), but they are slow on tens of millions of records, and the conditional models need not agree with one joint distribution.
- **Latent-class models suit many categorical items** (Vermunt et al., 2008; Si & Reiter, 2013), and latent-variable models for nonignorable categorical data exist (Jung et al., 2011; Sadinle & Reiter, 2017; Linero & Daniels, 2018). They are fitted by EM on individual records or by MCMC, and none has been run on a national registry; this project extends latent-class imputation to MNAR sensitivity analysis at that scale, with an explicit class-reweighting step.
- **The substantive question matters.** Whether quitting smoking during pregnancy lowers preterm risk is estimated from these same incomplete records.

---

## Research questions

1. What is the correct form of an MNAR exponential tilt inside a latent-class imputation model, and what does δ mean?
2. Can the procedure be fitted to 36 million records, and how do EM, SQUAREM and direct optimisation compare?
3. When smoking is MNAR, how biased are complete-case analysis, MAR imputation and MICE, and does the tilted imputation with the true δ remove the bias?
4. On real births, how well does the latent-class model recover hidden values compared with MICE's imputation model?
5. How large is the effect of quitting smoking on preterm birth, and how far would missingness have to be MNAR to change the conclusion?
6. Can a compact risk score inherit a flexible model's accuracy through knowledge distillation, and do class-imbalance corrections help for a rare outcome?

---

## Main findings

1. **The tilt is a selection model, and the class posterior must be reweighted.** Under a logistic selection model with odds ratio exp(δ) per score step, the nonrespondent distribution within a class is the tilted respondent distribution, and each record's class posterior picks up a factor c_jk = Σ_z θ_j[z,k] exp(δ g_j(z)) for every missing item (paper, Proposition 2). The first implementation omitted the reweighting, and the simulation caught it.
2. **Only the tilted imputation fixes MNAR bias.** With smoking MNAR at 10× missingness, bias in the risk difference per 1000 (95% CI coverage) was +18.4 (0.395) for complete case, +10.3 (0.715) for MICE, +9.6 (0.72) for MAR latent-class EM, and −1.5 (0.945) for the tilted EM with the true δ.
3. **Under MAR, MICE and the latent-class EM agree.** Their estimates differ by at most 0.7 per 1000 in every scenario.
4. **Speed:** 75 seconds per simulation replicate for the latent-class procedure (both δ values) against 1038 seconds for MICE, 13.9 times faster. The full real-data fit took about 3.6 hours on four cores.
5. **The latent-class model matches MICE on real data; it does not beat it.** Both improved the Brier score over mode imputation by 4–43%. MICE's imputation model was ahead on 17 of 18 comparisons, by 0.1 to 3.4 points.
6. **Quitting smoking lowers preterm-birth risk by about 3 points, robustly.** Risk fell from 12.78% to 9.82% (RD −0.0296, 95% CI −0.0308 to −0.0285; RR 0.768; E-value 1.93). Across δ from −1 to 2 the RD stayed between −0.0279 and −0.0296, with no tipping point. Complete-case analysis understated the benefit by about one fifth (RD −0.0235).
7. **Compact risk scores:** distillation and class-imbalance corrections did not beat a plain lasso for very preterm birth, and every compact score under-predicted risk by about 25% among births with a missing item (an honest null for prediction, and more evidence that missingness carries information).

---

## Data

The NCHS natality public-use files for 2016–2025 (National Center for Health Statistics, 2025), downloaded by `slurm/00_download.sh`. They are public and are not redistributed here.

| Quantity | Value |
|---|---|
| Births in the files | 37,209,272 |
| Singleton births with known gestational age | 35,973,416 |
| Distinct response patterns (17 items) | 2,974,795 |
| Pre-pregnancy smokers (causal analysis) | 2,365,008 (1,420,850 complete on all items) |
| Test births for compact scores (2024–2025) | 7,028,756 (26.8% with a missing item) |

**Items in the model and their missing share** (singleton births; `results/03_lcem.txt`):

| Item | Levels | Missing | Item | Levels | Missing |
|---|---|---|---|---|---|
| Maternal age | 6 | 0.00% | WIC receipt | 2 | 1.31% |
| Race and Hispanic origin | 7 | 0.93% | Smoking (before × first trimester) | 9 | 0.47% |
| Mother's education | 4 | 1.53% | Pre-pregnancy BMI | 4 | 2.28% |
| Marital status | 2 | 10.34% | Payer | 4 | 0.73% |
| Father's age | 3 | 11.11% | Pre-pregnancy diabetes, hypertension, prior preterm birth, infertility treatment | 2 each | 0.17% each |
| Father's education | 4 | 13.46% | Gestational age (outcome) | 3 | 0.08% |
| Parity | 3 | 0.19% | | | |
| Prenatal care began | 3 | 2.21% | | | |

Marital status is suppressed for California births (structural missingness). Third-trimester smoking and weight gain were excluded because they are structurally missing for early births or derived from the outcome.

![Item missingness and its link to preterm birth](figures/fig1_missingness.png)

---

## Methods

### Outcome-stratified latent-class model

Within each gestational level *y*, P(Z = z | Y = y) = Σ_k π_yk Π_j θ_yj[z_j, k]: K_y latent classes, each with its own distribution for every item. Missing items drop out of the product (MAR given the class). Fitting each outcome level separately makes the imputation condition on the outcome in a fully flexible way. An earlier version that pooled the outcome as one more item attenuated the treatment effect in simulation, the familiar sign of an uncongenial imputation model (Meng, 1994); stratification removed it.

### Census-scale estimation

- **Pattern compression.** Records with the same observed pattern contribute identical terms to the likelihood, so EM runs on the 2,974,795 distinct patterns with counts rather than 36 million rows. The estimates are identical (paper, Proposition 1).
- **EM with SQUAREM.** EM (Dempster et al., 1977) is accelerated with SQUAREM (Varadhan & Roland, 2008), which extrapolates along the EM path using two EM updates and falls back to EM if the likelihood drops.
- **Choice of K.** BIC over K ∈ {8, 12, 16, 20, 25, 30} with two random starts on a 500,000-birth subsample per level, then a full fit on all births of that level.
- **Comparison.** Plain EM, SQUAREM and BFGS (with an analytic gradient) on a subsample with K = 5.

### The MNAR tilt

Each tilted item has a score g_j: smoking = before-pregnancy level + first-trimester level (0 none, 1 for 1–9, 2 for 10+ per day); BMI = 0, 0, 1, 2 (under, normal, over, obese); prenatal care = 0, 1, 2 (first, second, third trimester or none). Within class k, the selection model is

logit P(item missing | Z = z, C = k) = a_jk + δ·g_j(z),

so exp(δ) is the odds ratio of nonresponse per score step and δ = 0 is MAR. Then:

- the missing value is drawn from θ_j[z, k] · exp(δ g_j(z)) / c_jk;
- the record's class posterior is multiplied by c_jk for each missing item.

The procedure plugs in the MAR-fitted parameters. This is exact at δ = 0 and an approximation otherwise (paper, Remark 1). A common δ ∈ {−1, −0.5, 0, 0.5, 1, 2} is applied to smoking, BMI and prenatal care.

### Multiple imputation and causal estimation

- **Imputation:** M = 10 imputations, each refitting the stratified model to a Poisson bootstrap of the pattern counts (30 EM iterations from the full fit), so that parameter uncertainty is carried through (Rubin, 1987).
- **Estimand:** risk difference (RD) and risk ratio (RR) of preterm (<37 weeks) and very preterm (<32 weeks) birth for quitting by the first trimester versus continuing, among women who smoked before pregnancy.
- **Estimator:** AIPW (Robins et al., 1994) with five-fold cross-fitting (Chernozhukov et al., 2018); folds by multinomial thinning of the pattern counts; random-forest nuisance models (R package `ranger`).
- **Inference:** Rubin's rules across imputations; E-values for unmeasured confounding (VanderWeele & Ding, 2017).

### Masking validation

Up to 200,000 reported values per item were hidden, either completely at random or with probability ∝ (1 + Medicaid)(1 + 1.5 · preterm) to mimic the real mechanism, then predicted from the remaining items. Methods compared:

- overall distribution (mode imputation);
- distribution within gestational level;
- the latent-class model (class posterior × θ̂);
- **MICE's imputation model:** multinomial logistic regression of the item on all other items and gestational level, fitted on 300,000 births whose item was reported and not masked. Using predicted probabilities rather than single draws gives MICE its best possible Brier score.

### Simulation design

Fully synthetic; no real births are used.

- **Data:** N = 100,000 births per replicate from 3 latent classes (weights 0.5, 0.3, 0.2) with 10 categorical items: age, race, education, parity, BMI, prenatal care, payer, prior preterm birth, a 5-level combined smoking item and a 3-level gestational outcome.
- **Treatment and outcome:** among smokers, quitting depends on education, heavy smoking, payer and late care. Preterm birth depends on payer, education, BMI, care, prior preterm birth and heavy smoking, with a log-odds effect of quitting of −0.35. Confounding runs only through recorded items, so the full-data estimate is unbiased. True RD among smokers −0.03797 (RR 0.740), from 5 million draws.
- **Missingness** on education, BMI, care and smoking, at the real birth-certificate rates (×1) or ten times higher (×10):

| Mechanism | Definition |
|---|---|
| MCAR | constant rate |
| MAR | depends on payer and the outcome |
| MNAR-cov | each item depends on its own value (δ = 1) |
| MNAR-smoking | smoking depends on its own value (δ = 1) and on preterm birth; other items MAR |

- **Methods:** full data (oracle); complete case; MICE (polytomous regression, MAR; van Buuren & Groothuis-Oudshoorn, 2011); latent-class EM with δ = 0; latent-class EM with the true δ. M = 5 imputations; K by BIC in {2, 3, 4} per level. All methods use the same data sets.
- **Size:** 8 scenarios × 200 replicates, each replicate with its own random-number stream (base seed 100).

### Compact risk scores (secondary)

Very preterm birth (1.24%). A random forest (teacher; 300 trees on a random 25% of 2016–2022 births, isotonic calibration on 2023) was distilled (Hinton et al., 2015) into lasso scores with at most 20 terms, with missing values as their own category. Compared with a lasso on the 0/1 outcome, class weights, and ×10 oversampling or 10% undersampling, each with intercept (prior) correction. Tested on 2024–2025 births; paired bootstrap with 200 replicates.

---

## Results: computation

Full log: `results/03_lcem.txt`, `results/03_em_vs_optim.csv`, `results/03_choose_K.csv`.

| Gestational stratum | Births | Distinct patterns | K (BIC) | SQUAREM iterations | Time |
|---|---|---|---|---|---|
| Very preterm (<32 wk) | 447,656 | 209,390 | 30 | 7 | 86 s |
| Preterm (32–36 wk) | 2,603,706 | 642,961 | 30 | 78 | 52 min |
| Term (37+ wk) | 32,922,054 | 2,122,444 | 30 | 74 | 2.7 h |

Plain EM steps after each fit raised the log-likelihood by at most 2 units, confirming convergence. BIC chose the largest K tried in all three strata: with tens of millions of records BIC keeps favouring more classes, so K is treated as a tuning choice for imputation and judged by the masking validation.

**EM vs SQUAREM vs BFGS** (500,000-birth subsample, K = 5, two random starts):

| Method | Iterations | Seconds (mean) | Result |
|---|---|---|---|
| Plain EM | 72–148 | 94 | optimum |
| SQUAREM | 18–29 | 60 | same optimum as EM within each start |
| BFGS (analytic gradient) | 2,261–3,269 | 2,538 | 9,025 and 74,558 log-likelihood units below EM |

The EM linear rate (largest fraction of missing information) was 0.76 and 0.96 in the two starts. The two starts reached optima 3,427 units apart, so multiple starts remain necessary.

![EM, SQUAREM and BFGS on a subsample](figures/fig2_em_vs_optim.png)

![BIC by number of latent classes and gestational stratum](figures/fig3_choose_K.png)

---

## Results: simulation study

8 scenarios × 200 replicates. Full table: `results/07_sim_summary.csv`; per-task results: `results/sim/`.

### Bias of the risk difference (×1000) and coverage of 95% intervals

Monte Carlo SE of the bias is about 0.5.

| Mechanism | Missing | Oracle | Complete case | MICE | LC-EM, MAR | LC-EM, MNAR (true δ) |
|---|---|---|---|---|---|---|
| MCAR | ×1 | 0.07 (0.935) | 0.20 (0.945) | 0.09 (0.935) | 0.06 (0.935) | 0.03 (0.930) |
| MCAR | ×10 | 0.23 (0.960) | 0.03 (0.945) | 0.22 (0.950) | −0.10 (0.945) | −0.26 (0.950) |
| MAR | ×1 | −0.86 (0.930) | 0.51 (0.940) | −0.80 (0.930) | −0.80 (0.935) | −0.79 (0.930) |
| MAR | ×10 | −0.45 (0.950) | **10.97 (0.750)** | −0.53 (0.955) | −0.84 (0.955) | −0.88 (0.955) |
| MNAR-cov | ×1 | 0.55 (0.945) | 0.98 (0.960) | 0.51 (0.950) | 0.42 (0.950) | 0.45 (0.945) |
| MNAR-cov | ×10 | −0.25 (0.950) | 1.52 (0.960) | −1.09 (0.955) | −1.44 (0.955) | −0.92 (0.960) |
| MNAR-smoking | ×1 | −0.29 (0.975) | 2.71 (0.935) | 1.33 (0.970) | 1.30 (0.970) | **−0.32 (0.955)** |
| MNAR-smoking | ×10 | −0.51 (0.925) | **18.40 (0.395)** | **10.26 (0.715)** | **9.61 (0.720)** | **−1.46 (0.945)** |

- **The oracle is unbiased everywhere** (coverage 0.925–0.975), so the design is sound.
- **Under MAR with heavy missingness**, complete case is biased (+11.0, coverage 0.75); MICE and both latent-class versions are not.
- **MICE and the MAR latent-class EM are interchangeable** (within 0.7 per 1000 in every scenario).
- **Under MNAR in smoking**, both MAR methods keep about half of the complete-case bias at ×10; only the tilted imputation restores nominal coverage. Its −1.5 bias (about 2.6 Monte Carlo SEs) is consistent with the plug-in approximation (paper, Remark 1).
- **MNAR in the covariates only** (MNAR-cov) barely biases anything, because those items are confounders rather than the treatment.

### Computing time per replicate

| Method | Mean seconds |
|---|---|
| Latent-class EM (fit + imputation for both δ values) | 75 |
| MICE (5 imputations, 5 iterations) | 1,038 |
| Ratio | 13.9 |

---

## Results: masking validation

About 200,000 hidden values per item and scheme. Full table: `results/08_masking.csv`, `results/08_masking.txt`.

### Brier-score improvement over mode imputation (%): latent-class EM / MICE model

| Item | Random masking | Realistic masking |
|---|---|---|
| Payer | 38.0 / 38.1 | **43.4** / 42.5 |
| Father's age | 33.6 / 34.5 | 32.7 / 33.8 |
| WIC | 33.6 / 33.7 | 30.8 / 31.0 |
| Mother's education | 28.9 / 30.3 | 27.2 / 28.6 |
| Father's education | 26.4 / 27.5 | 25.8 / 27.0 |
| Race and Hispanic origin | 13.6 / 16.8 | 13.7 / 17.1 |
| Smoking | 8.7 / 10.1 | 9.8 / 11.0 |
| Prenatal care began | 5.7 / 7.3 | 5.3 / 7.0 |
| Pre-pregnancy BMI | 3.9 / 4.6 | 3.9 / 4.5 |

- **Both models are far better than mode imputation.** The distribution within gestational level adds almost nothing (≤ 1.1%).
- **MICE's model is slightly better on 17 of 18 comparisons** (by 0.1–3.4 points, largest for race). The latent-class EM is better for payer under realistic masking. With K = 30 the mixture loses some pairwise detail that a direct regression on all other items keeps.

![Masking validation: Brier-score improvement by item](figures/fig6_masking.png)

---

## Results: quitting smoking and preterm birth

Pre-pregnancy smokers, singleton births 2016–2025. Full results: `results/05_causal_all.csv`, `results/05_causal_summary.txt`.

### Preterm birth (<37 weeks)

| Method | δ | Risk if quit | Risk if continued | RD (95% CI) | RR (95% CI) | E-value |
|---|---|---|---|---|---|---|
| Complete case | – | 8.60% | 10.94% | −0.0235 (−0.0247, −0.0222) | 0.786 (0.775, 0.796) | 1.86 |
| LC-EM, MNAR | −1 | 10.03% | 12.82% | −0.0279 (−0.0290, −0.0267) | 0.783 (0.774, 0.791) | 1.87 |
| LC-EM, MNAR | −0.5 | 9.91% | 12.81% | −0.0290 (−0.0302, −0.0279) | 0.773 (0.765, 0.782) | 1.91 |
| **LC-EM, MAR** | **0** | **9.82%** | **12.78%** | **−0.0296 (−0.0308, −0.0285)** | **0.768 (0.760, 0.777)** | **1.93** |
| LC-EM, MNAR | 0.5 | 9.79% | 12.75% | −0.0295 (−0.0307, −0.0284) | 0.768 (0.760, 0.777) | 1.93 |
| LC-EM, MNAR | 1 | 9.78% | 12.72% | −0.0294 (−0.0306, −0.0282) | 0.769 (0.760, 0.778) | 1.93 |
| LC-EM, MNAR | 2 | 9.82% | 12.70% | −0.0289 (−0.0300, −0.0277) | 0.773 (0.764, 0.782) | 1.91 |

### Very preterm birth (<32 weeks)

| Method | δ | RD (95% CI) | RR (95% CI) | E-value |
|---|---|---|---|---|
| Complete case | – | −0.0043 (−0.0048, −0.0038) | 0.718 (0.689, 0.748) | 2.13 |
| LC-EM, MNAR | −1 | −0.0045 (−0.0050, −0.0040) | 0.778 (0.756, 0.802) | 1.89 |
| LC-EM, MNAR | −0.5 | −0.0050 (−0.0055, −0.0044) | 0.754 (0.729, 0.780) | 1.98 |
| **LC-EM, MAR** | **0** | **−0.0054 (−0.0059, −0.0049)** | **0.734 (0.711, 0.757)** | **2.07** |
| LC-EM, MNAR | 0.5 | −0.0056 (−0.0061, −0.0051) | 0.724 (0.701, 0.747) | 2.11 |
| LC-EM, MNAR | 1 | −0.0057 (−0.0061, −0.0052) | 0.720 (0.698, 0.743) | 2.12 |
| LC-EM, MNAR | 2 | −0.0056 (−0.0061, −0.0051) | 0.721 (0.698, 0.744) | 2.12 |

- **The benefit holds for every δ** from −1 to 2: about 3 fewer preterm births per 100 quitters, and no interval comes near zero.
- **Complete case understates the benefit** and the risks themselves, because complete records are selectively lower-risk.
- **For very preterm birth,** δ = −1 moves the estimate into the complete-case range; that is the only place the sensitivity parameter matters.
- **With 2.4 million births, an interval that excludes zero is not by itself informative.** The evidence is the stability across δ and E-values near 2.

![Risk difference for quitting across the MNAR tilt δ](figures/fig5_causal_delta.png)

---

## Results: compact risk scores

Very preterm birth, test years 2024–2025 (7,028,756 births). Full results: `results/10_distill.txt`, `results/10_distill.csv`, `results/10_distill_diffs.csv`, `results/10_distill_score.csv`.

| Model | Terms | AUROC (all) | AUROC (missing item) | O/E (all) | O/E (missing item) |
|---|---|---|---|---|---|
| Random forest (teacher, calibrated) | – | **0.710** | 0.707 | 0.98 | 0.97 |
| Plain lasso (0/1 outcome) | 19 | 0.683 | 0.666 | 0.97 | 1.24 |
| Distilled (soft labels) | 17 | 0.681 | 0.662 | 1.00 | 1.28 |
| Class weights | 16 | 0.678 | 0.660 | **0.03** | 0.04 |
| Class weights + prior correction | 16 | 0.678 | 0.660 | 0.98 | 1.26 |
| Oversampling ×10 + prior correction | 19 | 0.681 | 0.663 | 0.98 | 1.25 |
| Undersampling 10% + prior correction | 19 | 0.681 | 0.663 | 0.98 | 1.25 |

**AUROC difference from the plain lasso** (paired bootstrap, 200 replicates): forest +0.027 (0.024, 0.029); distilled −0.002 (−0.003, −0.001); class weights −0.005 (−0.006, −0.004); resampling −0.0025 (−0.003, −0.002).

- **Honest null.** Neither distillation nor any imbalance correction beat the plain lasso. The forest's extra accuracy comes from interactions that a 17-term additive score cannot carry.
- **Class weights wreck calibration** (predicting more than 30 times too many cases) until the prior correction restores it; ranking is unchanged.
- **Every compact score under-predicts by about 25% among births with a missing item**, while the forest does not. In the distilled score, "no prior preterm birth" has log-odds −1.10 against a missing field, and "prior preterm birth" only +0.05: a blank carries about the same risk as a reported prior preterm birth.

![Compact risk scores: discrimination and calibration](figures/fig7_distill.png)

---

## Interpretation

- **The main methodological message:** an MNAR exponential tilt inside a latent-class imputation is a logistic selection model, and implementing it correctly requires reweighting the class posterior, not only tilting the imputed item. Done this way, it removes MNAR bias that MAR methods, MICE included, cannot.
- **The method matches MICE; it does not beat it.** Under MAR the two give the same causal answer, and MICE's conditional models recover hidden values slightly better. The advantages of the latent-class route are a single coherent joint model, outcome-stratified congeniality, a δ with a direct interpretation, and speed (14 times faster at 100,000 records).
- **Substantively, the benefit of quitting smoking during pregnancy is robust to missing data** across a wide range of MNAR departures, and complete-case analysis understates it by about one fifth.
- **This study is observational.** The causal estimate assumes no unmeasured confounding given the recorded items; E-values near 2 bound but do not exclude it.

---

## Limitations

- **δ is not identified.** It is a sensitivity parameter; the range used (−1 to 2) is plausible but should be bounded by external evidence, such as validation studies of smoking reporting on birth certificates.
- **The tilted imputation plugs in MAR-fitted parameters** (paper, Remark 1). This is exact at δ = 0 and an approximation otherwise, which explains the small residual bias under heavy MNAR. Refitting EM under each δ would remove it.
- **BIC chose the largest K tried** (30) in every stratum, so the mixture may still be too coarse, as the masking comparison with MICE suggests.
- **Marital status is structurally missing** for California births and is not described well by any random mechanism.
- **The simulation is smaller than the application** (10 items and 3 classes against 17 items and 30 classes).
- **The compact-score analysis predicts one rare outcome** from pre-pregnancy birth-record items only, where accuracy is modest for every model.

---

## Reproducing the study

Everything runs from the job scripts in `slurm/`, written for CU Boulder Alpine. On another cluster, change the `#SBATCH` account, partition and QoS lines. The scripts expect the project in `/projects/$USER/natem`.

1. **Clone:**
   ```
   git clone https://github.com/SelormBuaka/natality-mnar-lcem.git /projects/$USER/natem
   ```
2. **Software:** R 4.4 with `data.table`, `ranger`, `glmnet`, `mice` and `nnet`. Install `mice` once on the login node before the simulation (array tasks installing it at the same time can collide).
3. **Run the stages in order:**

| Step | Command | What it does |
|---|---|---|
| 1 | `sbatch slurm/00_download.sh` | download the 2016–2025 natality files (about 2.3 GB) |
| 2 | `sbatch slurm/01_profile.sh` | read the files; missingness profile (`results/01_*`, `results/02_*`) |
| 3 | `bash slurm/run_real.sh` | latent-class fits and K choice (`results/03_*`), then imputation and causal estimates for each δ (`results/04_*`, `results/05_*`) |
| 4 | `bash slurm/run_sim.sh` | 200-task simulation, summary and figures (`results/sim/`, `results/07_*`) |
| 5 | `sbatch slurm/08_masking.sh` | masking validation (`results/08_*`) |
| 6 | `sbatch slurm/10_distill.sh` | compact risk scores (`results/10_*`) |
| 7 | `sbatch slurm/09_figures.sh` | all figures (`figures/`) |

The seed is fixed (100) throughout; each simulation replicate derives its own seed from it.

---

## Repository layout

| Path | Contents |
|---|---|
| `R/layout.R` | fixed-width positions of the natality public-use record |
| `R/01_read_natality.R` | read each year's file (only the needed columns), unknown codes to missing |
| `R/02_missing_profile.R` | missingness profile and its link to preterm birth |
| `R/lcem.R` | **the method:** latent-class EM on patterns, SQUAREM, BFGS comparison, tilted multiple imputation |
| `R/03_fit_lcem.R` | item coding, K selection by BIC, full fit per gestational stratum |
| `R/causal.R` | cross-fitted AIPW (random forest and logistic versions), Rubin's rules, E-values |
| `R/04_impute_causal.R` | imputation and causal estimates for one δ |
| `R/05_combine.R` | all δ values combined; tipping-point summary |
| `R/08_masking_validation.R` | masking validation: mode, gestational level, latent-class EM, MICE model |
| `R/09_figures.R` | figures 1–7 |
| `R/10_distill.R` | compact risk scores: distillation, class weights, resampling, prior correction |
| `sim/06_simulation.R` | fully synthetic simulation (oracle, complete case, MICE, LC-EM MAR and MNAR) |
| `sim/07_sim_summary.R` | bias, Monte Carlo SE, coverage, RMSE, timing |
| `slurm/` | job scripts and the `run_real.sh` / `run_sim.sh` launchers |
| `results/` | all result tables and logs; `results/sim/` holds the 200 per-task simulation files |
| `figures/` | figures 1–7 (PDF and PNG) |
| `paper/` | LaTeX source and PDF of the paper |

---

## How to cite

Citation metadata are in [`CITATION.cff`](CITATION.cff) (GitHub shows a "Cite this repository" button).

> Buaka, S. (2026). *Exponential tilting in latent-class multiple imputation: Missing-not-at-random sensitivity analysis for categorical data at census scale* [Computer software]. https://github.com/SelormBuaka/natality-mnar-lcem

---

## References

1. Chernozhukov, V., Chetverikov, D., Demirer, M., Duflo, E., Hansen, C., Newey, W., & Robins, J. (2018). Double/debiased machine learning for treatment and structural parameters. *The Econometrics Journal*, 21(1), C1–C68.
2. Dempster, A. P., Laird, N. M., & Rubin, D. B. (1977). Maximum likelihood from incomplete data via the EM algorithm. *Journal of the Royal Statistical Society: Series B*, 39(1), 1–38.
3. Hinton, G., Vinyals, O., & Dean, J. (2015). Distilling the knowledge in a neural network. arXiv:1503.02531.
4. Jung, H., Schafer, J. L., & Seo, B. (2011). A latent class selection model for nonignorably missing data. *Computational Statistics & Data Analysis*, 55(1), 802–812.
5. Linero, A. R., & Daniels, M. J. (2018). Bayesian approaches for missing not at random outcome data: The role of identifying restrictions. *Statistical Science*, 33(2), 198–213.
6. Little, R. J. A., & Rubin, D. B. (2019). *Statistical Analysis with Missing Data* (3rd ed.). Wiley.
7. Meng, X.-L. (1994). Multiple-imputation inferences with uncongenial sources of input. *Statistical Science*, 9(4), 538–558.
8. Morris, T. P., White, I. R., & Crowther, M. J. (2019). Using simulation studies to evaluate statistical methods. *Statistics in Medicine*, 38(11), 2074–2102.
9. National Center for Health Statistics. (2025). Natality public-use data files, 2016–2025. National Vital Statistics System, Centers for Disease Control and Prevention.
10. Robins, J. M., Rotnitzky, A., & Zhao, L. P. (1994). Estimation of regression coefficients when some regressors are not always observed. *Journal of the American Statistical Association*, 89(427), 846–866.
11. Rubin, D. B. (1987). *Multiple Imputation for Nonresponse in Surveys*. Wiley.
12. Sadinle, M., & Reiter, J. P. (2017). Itemwise conditionally independent nonresponse modelling for incomplete multivariate data. *Biometrika*, 104(1), 207–220.
13. Scharfstein, D. O., Rotnitzky, A., & Robins, J. M. (1999). Adjusting for nonignorable drop-out using semiparametric nonresponse models. *Journal of the American Statistical Association*, 94(448), 1096–1120.
14. Si, Y., & Reiter, J. P. (2013). Nonparametric Bayesian multiple imputation for incomplete categorical variables in large-scale assessment surveys. *Journal of Educational and Behavioral Statistics*, 38(5), 499–521.
15. Tompsett, D. M., Leacy, F., Moreno-Betancur, M., Heron, J., & White, I. R. (2018). On the use of the not-at-random fully conditional specification (NARFCS) procedure in practice. *Statistics in Medicine*, 37(15), 2338–2353.
16. van Buuren, S., & Groothuis-Oudshoorn, K. (2011). mice: Multivariate imputation by chained equations in R. *Journal of Statistical Software*, 45(3), 1–67.
17. VanderWeele, T. J., & Ding, P. (2017). Sensitivity analysis in observational research: introducing the E-value. *Annals of Internal Medicine*, 167(4), 268–274.
18. Varadhan, R., & Roland, C. (2008). Simple and globally convergent methods for accelerating the convergence of any EM algorithm. *Scandinavian Journal of Statistics*, 35(2), 335–353.
19. Vermunt, J. K., van Ginkel, J. R., van der Ark, L. A., & Sijtsma, K. (2008). Multiple imputation of incomplete categorical data using latent class analysis. *Sociological Methodology*, 38(1), 369–397.

Software: R packages `data.table`, `ranger`, `glmnet`, `mice` and `nnet`.

---

## Data use

The natality files are public-use data from the National Center for Health Statistics, used for statistical analysis only, with no attempt to identify any person. This repository redistributes only aggregate results (counts of births and patterns, missing shares, effect estimates, model metrics and timings), not birth-level records, and no table reports a count of 9 or fewer.
