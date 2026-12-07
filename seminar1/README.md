# Seminar 1 – Task 2: Sample size for an NfL trial in prion disease

## Objective
Estimate the number of patients per arm needed to detect a 20% reduction in neurofilament light chain (NfL) with a two-arm trial, assess whether that number can be recruited, and analyse a simulated trial of that size.

## Data
- `T1_data.csv`: NfL measurements in healthy and diseased participants (from Task 1). Only the `Group == "Disease"` subset is used to estimate variability.
- `hpd_trial_data()`: course-provided simulator of trial data (control = 0, treatment = 1).
- Raw data are **not included** in this repository.

## Methods
| Step | Method | Rationale |
|---|---|---|
| Scale | log(NfL) | Concentration biomarker, right-skewed; a difference in mean log equals a ratio of geometric means |
| Effect size | δ = \|log(0.8)\| = 0.223 | 20% reduction = treated geometric mean is 80% of control |
| Variability | SD of log(NfL) in diseased patients | Variability within the target population, not the whole cohort |
| Sample size | `power.t.test()`, two-sample, two-sided, α = 0.05, power = 0.80 | Primary analysis is a comparison of two independent arms |
| Feasibility | Recruitment time from incidence × catchment × eligibility | Checks whether the required N is realistic for a rare disease |
| Primary analysis | Welch two-sample t-test on log(NfL) | No baseline measurement available, so ANCOVA is not possible |
| Effect estimate | exp(difference in mean log) with 95% CI | Reported as a ratio of geometric means |
| Assumption checks | `shapiro.test()` on residuals, `var.test()` | Normality of log values, equal variances |
| Robustness | `wilcox.test()` on raw NfL | Rank-based check, independent of the log assumption |
| Empirical power | 500 simulated trials (`replicate()`, seed 2026) | Proportion of p < 0.05 and spread of the effect estimate |

## Results
- SD of log(NfL) in diseased patients: **0.746**, with outliers visible in the boxplot and histogram.
- Required sample size: n = 176.3 → **177 per arm, 354 in total**.
- Feasibility (catchment 10 million; incidence 1–2 per million per year; 20–80% eligible):

| Scenario | Eligible patients per year | Years to recruit 354 |
|---|---|---|
| Worst case | 2 | 177 |
| Best case | 16 | 22.1 |

- Conclusion on design: even under optimistic assumptions, recruitment from one catchment area takes over 20 years. The trial requires multi-centre or international recruitment, or a smaller detectable effect must be accepted.
- Simulated trial (t-test, geometric-mean ratio, assumption checks, Wilcoxon, empirical power): see the console output of `task2.R`.

## Files
| File | Content |
|---|---|
| `task2.R` | Full analysis script |
| `figures/boxplot_disease_patients_nfl.png` | NfL in diseased patients, boxplot |
| `figures/histogram_disease_patients_nfl.png` | NfL in diseased patients, histogram (right skew) |
| `figures/nfl_boxplot.png`, `figures/boxplot_NfL_comparison.png`, `figures/histogram_measurements_distribution.png` | Distribution of NfL in Task 1 data |

## Limitations
- SD is estimated from the Task 1 sample and is inflated by outliers; a robust estimate would lower N.
- Feasibility parameters (catchment, eligibility) are assumptions.
- `hpd_trial_data()` is not documented; group coding was inferred (0 = control, 1 = treatment).
