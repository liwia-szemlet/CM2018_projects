# Seminar 4 – Task 3: Agreement of CEA measurements across five ELISA assays

## Objective
Assess whether five ELISA assays give interchangeable measurements of carcinoembryonic antigen (CEA), a candidate biomarker for a colorectal cancer detection model, and identify which assays drive any disagreement.

## Data
- `data_t3.csv`: 100 samples, each measured once by five assays (X1–X5). No missing values. Unit not stated; ng/mL assumed.
- Raw data are **not included** in this repository.

## Methods
| Step | Method | Rationale |
|---|---|---|
| Description | Mean, SD, median, range per assay; boxplot; sample-profile plot | Compare levels and spread; within- vs between-sample variation |
| Distribution | Shapiro–Wilk test, Q–Q plots | Decides parametric vs rank-based methods |
| Association | Pearson correlation (Spearman as check), heatmap | Association only; not a measure of agreement |
| Systematic difference | Repeated-measures ANOVA (`lm(value ~ sample + assay)`); Friedman test | Paired design: every sample measured by every assay |
| Overall agreement | ICC: two-way, absolute agreement, single measures (`irr::icc`) | Only measure covering all five assays; penalises bias and random error; one assay used per patient in practice |
| Pairwise agreement | Bland–Altman for all 10 pairs: bias, 95% limits of agreement; Lin's CCC | Disagreement in measurement units |
| BA assumptions | Spearman correlation of \|difference\| with mean; Shapiro–Wilk on differences | Decides raw vs log scale |
| Assay precision | Each assay vs mean of other four; Grubbs' error SD; Friedman test on absolute deviations | Identifies the least precise assays |
| Influence of each assay | Leave-one-out ICC | Change in agreement when an assay is removed |
| Clinical translation | Classification at 5 ng/mL; Fleiss' kappa | Agreement on the clinical decision |

## Results
- **Descriptive:** means 4.52–4.58 ng/mL; SD 0.30 (X1, X4), 0.35 (X3), 0.42 (X5), 0.48 (X2). All assays consistent with normality (Shapiro–Wilk p = 0.21–0.84).
- **Correlation:** Pearson r = 0.29–0.68; highest X1–X3 (0.68), all X2 pairs 0.29–0.41.
- **Systematic difference:** none. Repeated-measures ANOVA F(4, 396) = 0.76, p = 0.552; Friedman χ² = 3.19, p = 0.527.
- **ICC:**

| Form | ICC | 95% CI | Interpretation |
|---|---|---|---|
| Two-way, agreement, single | **0.437** | 0.344–0.536 | poor |
| Two-way, consistency, single | 0.436 | 0.343–0.535 | poor |
| Two-way, agreement, average | 0.795 | 0.724–0.852 | good (not applicable in practice) |

- **Bland–Altman:** spread of differences did not increase with CEA level, so the analysis used the raw scale. |bias| ≤ 0.06 ng/mL in all pairs (all p > 0.2). Limits of agreement ranged from ±0.49 ng/mL (X1–X4) to ±1.05 ng/mL (X2–X5). Lin's CCC 0.28–0.67.
- **Assay precision** (Friedman test for equal precision p = 3.8 × 10⁻⁷):

| Assay | Error SD (ng/mL) | Share of variance that is signal |
|---|---|---|
| X4 | 0.167 | 0.69 |
| X1 | 0.183 | 0.64 |
| X3 | 0.245 | 0.51 |
| X5 | 0.342 | 0.34 |
| X2 | 0.401 | 0.29 |

- **Leave-one-out ICC:** without X2 0.556 (0.460–0.650), moderate; X4 + X1 + X3 0.635 (0.536–0.724), moderate. Removing X1 or X4 lowers ICC.
- **Cut-off 5 ng/mL:** positives per assay X1 6, X2 18, X3 10, X4 6, X5 12. 35 samples positive in ≥ 1 assay, 1 in all five. Fleiss' κ = 0.174.

## Conclusions
The assays show no systematic bias but poor agreement for individual samples, driven by random error, mainly from X2 and X5. They are not interchangeable. A CEA-based model should use one assay for all patients, preferably X4 or X1.

## Files
| File | Content |
|---|---|
| `task3.R` | Full analysis script |
| `output/tables/t3_01`–`t3_02` | Descriptive statistics, normality |
| `output/tables/t3_03`–`t3_04` | Pearson and Spearman correlation matrices |
| `output/tables/t3_05` | Tests for systematic difference |
| `output/tables/t3_06` | ICC variants |
| `output/tables/t3_07` | Bland–Altman results and CCC for all pairs |
| `output/tables/t3_08`–`t3_09` | Assay precision, leave-one-out ICC |
| `output/tables/t3_10`–`t3_11` | Classification at 5 ng/mL, Fleiss' kappa |
| `output/tables/t3_12` | Summary of main results |
| `output/figures/fig3_01`–`fig3_03` | Boxplot, sample profiles, Q–Q plots |
| `output/figures/fig3_04` | Correlation heatmap |
| `output/figures/fig3_05`–`fig3_07` | Bland–Altman plots and limits of agreement |
| `output/figures/fig3_08`–`fig3_09` | Error SD per assay, leave-one-out ICC |
| `output/figures/fig3_10`–`fig3_11` | Agreement at 5 ng/mL cut-off |

## Limitations
No gold-standard method (agreement, not accuracy); one measurement per assay (repeatability not separable); narrow CEA range (3.3–6.0 ng/mL) lowers ICC; unit and cut-off assumed.
