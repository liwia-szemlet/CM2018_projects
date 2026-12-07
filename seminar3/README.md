# Seminar 3 – Task 4: Predictors of neutropenia in the treatment arm

## Objective
Identify patient characteristics associated with neutropenia, an adverse effect of the experimental treatment, among patients in the treatment arm.

## Data
- `Data_T3.csv`: trial data, including treatment group.
- `Data_T4.csv`: adverse-event and baseline data, including neutropenia, GFR, age, sex and ECOG performance status.
- The two files are merged by `ID`; only patients with `TreatmentGroup == "Treatment"` are analysed.
- Raw data are **not included** in this repository.

## Methods
| Step | Method | Rationale |
|---|---|---|
| Data checks | Missing values, duplicated IDs | Validity of the merge |
| Variable coding | Factors for sex, ECOG PS and neutropenia; GFR categories < 60, 60–89, ≥ 90 mL/min | Clinical kidney-function categories for descriptive comparison |
| Univariable comparison | Wilcoxon rank-sum test (GFR, age); χ² test (sex, ECOG PS) | Continuous variables not assumed normal |
| Confounding check | GFR by sex (Wilcoxon); correlation of age and GFR | Whether predictors are related to each other |
| Model | Logistic regression: neutropenia ~ GFR/10 + age/10 + sex + ECOG PS | Binary outcome; odds ratios per 10 units for interpretability |
| Effect modification | GFR × sex interaction, likelihood-ratio test | Whether the GFR effect differs by sex |
| Model fit | Likelihood-ratio test vs null model; AUC (rank formula) | Overall significance and discrimination |
| Presentation | Forest plot of odds ratios; predicted risk vs GFR by sex | Effect sizes and absolute risk |

## Results
| Univariable test | p |
|---|---|
| GFR by neutropenia (Wilcoxon) | 3.4 × 10⁻⁸ |
| Age by neutropenia (Wilcoxon) | 0.476 |
| Sex by neutropenia (χ²) | 0.070 |
| ECOG PS by neutropenia (χ²) | 0.958 |

- Patients with neutropenia had lower GFR; the proportion with neutropenia was highest in the GFR < 60 category.
- Age, sex and ECOG PS were not associated with neutropenia in univariable tests.
- Logistic regression (odds ratios with 95% CI), interaction test and AUC: see the console output of `task4.R` and the plots below.

## Files
| File | Content |
|---|---|
| `task4.R` | Full analysis script |
| `plots/gfr by neutropenia.png` | GFR by neutropenia, stratified by sex |
| `plots/stacked_bar_chart.png` | Proportion with neutropenia by GFR category |
| `plots/plot 15.png` | Odds ratios with 95% CI (forest plot) |
| `plots/predicted risk.png` | Predicted risk of neutropenia across GFR, by sex |

## Limitations
- Observational analysis within one trial arm: associations only.
- GFR categories are used for description only; the model uses continuous GFR.
- AUC is computed on the same data used to fit the model (no external or cross-validation).
