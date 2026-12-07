# Seminar 2 – Task 1: DiGeHormone – biomarkers of gastric emptying in type 2 diabetes

## Objective
Quantify the association between gastrointestinal hormones, T2DM factors and gastric emptying half-time (GE t½, min) in 560 patients with type 2 diabetes. Cross-sectional data: associations, not causal effects.

## Data
- `Data_T1.csv`: 560 patients, 26 variables (GE t½, demographics, glycaemic control, 8 GI hormones, inflammation and gut-barrier markers). Not included in this repository.

## Methods
| Step | Method | Rationale |
|---|---|---|
| Cleaning | Removal of GE = 2.0 min (physiologically implausible); BMI recomputed from weight/height for 3 missing values | Clinical plausibility, not a statistical rule alone |
| Outliers | Tukey fences (1.5 × IQR) | 10 flagged; 9 long but plausible values kept |
| Missing data | Complete-case analysis (n = 474); multiple imputation (`mice`, m = 20) as sensitivity analysis | 20% of patients had ≥ 1 missing value |
| Group comparison | Welch t-test, χ² test | GE and metformin use by sex |
| Association | Pearson and Spearman correlation, pairwise complete | Spearman as robustness check |
| Multicollinearity | Pairs with \|r\| > 0.7; VIF (`car::vif`) | One variable per family retained |
| Model | Multiple linear regression `lm(GE ~ .)`, 18 predictors | Continuous, near-symmetric outcome, linear relationships |
| Model form | Sex × leptin interaction, quadratic terms (F-tests); backward stepwise AIC | Checks whether a more complex model is needed |
| Diagnostics | `plot(m1)`, Shapiro–Wilk, `ncvTest`, `residualPlots`, VIF, Cook's distance, `influencePlot` | Linearity, normality, constant variance, influence |
| Performance | R², adjusted R², residual SE; 10-fold cross-validated RMSE vs log-linear, Gamma GLM and null model | Out-of-sample error |
| Behaviour | `predict()` with confidence and prediction intervals for a reference patient | Effect size on the original scale |

## Results
**Model m1** (n = 474; R² = 0.709, adjusted R² = 0.698, residual SE 9.68 min)

| Predictor | β (min per unit) | 95% CI | p |
|---|---|---|---|
| GLP-1 (pmol/L) | 5.466 | 4.859 to 6.073 | < 0.001 |
| Leptin (ng/mL) | 2.863 | 2.343 to 3.382 | < 0.001 |
| Ghrelin (pg/mL) | −0.024 | −0.031 to −0.017 | < 0.001 |
| Sex: male vs female | 8.117 | 3.880 to 12.355 | < 0.001 |
| Metformin: yes vs no | −2.772 | −4.699 to −0.845 | 0.005 |
| PYY (ng/L) | 0.104 | 0.013 to 0.196 | 0.026 |
| Other 12 predictors | — | all include 0 | 0.07–0.83 |

- Effect between typical low and high patients (25th → 75th percentile): leptin +18.8 min, GLP-1 +11.6 min, ghrelin −4.5 min.
- Sex: women had slower GE (62.1 vs 50.4 min; Welch t = 7.99, p < 0.001) and higher leptin (11.8 vs 5.4 ng/mL). The sex coefficient changes from −11.6 (sex only) to +8.1 (full model): leptin confounds or mediates the crude difference.
- Model form: interaction p = 0.76; quadratic terms p = 0.92 → not needed.
- Diagnostics: Shapiro–Wilk p = 0.69; ncvTest p = 0.34; all VIF < 10; max Cook's distance 0.023. Curvature for CRP (p = 0.003) and HOMA-B (p = 0.035); adding squared terms did not change the hormone coefficients.
- 10-fold CV RMSE: linear 9.92 · Gamma GLM 10.65 · log-linear 10.81 · mean only 17.51 min.
- Sensitivity analyses (GE = 2 kept, Matsuda instead of HOMA-B, IL-6 instead of BMI, multiple imputation): key coefficients changed by < 0.25 min per unit; PYY not robust after imputation (p = 0.055).

## Conclusions
Higher GLP-1 and leptin are associated with slower gastric emptying and higher ghrelin with faster emptying, independently of demographics, glycaemic control and medication. HbA1c, CCK, gastrin, amylin, glucagon and inflammation markers show no independent association.

## Files
| File | Content |
|---|---|
| `task1.R` | Full analysis script |
| `tables/table1_descriptives.csv` | Descriptive statistics, all numeric variables |
| `tables/table_by_sex.csv` | Means by sex |
| `tables/model_m1_results.csv` | Coefficients, 95% CI and p-values of m1 |
| `figures/fig1_1`–`fig1_2` | Distribution and outliers of GE t½ |
| `figures/fig1_3` | GE vs 12 predictors with linear fit and lowess |
| `figures/fig1_4`–`fig1_5` | Leptin, sex and GE |
| `figures/fig1_6`–`fig1_8` | Regression diagnostics and influence |
| `figures/fig1_9`–`fig1_10` | Effect plots and observed vs predicted |

## Limitations
Cross-sectional design; single fasting hormone measurement; no data on diet, diabetes duration or other drugs; 37 patients with complications; 18 tests without multiplicity correction.
