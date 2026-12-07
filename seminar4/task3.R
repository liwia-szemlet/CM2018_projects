# Task 3 Checking the Agreement of CEA measurements across five ELISA assays
# Question: can the five assays be used interchangeably?

# Setup
library(ggplot2)
library(irr)        # icc(), kappam.fleiss()

fig_dir <- "output/figures/task3"
tab_dir <- "output/tables/task3"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

save_table <- function(df, name) {
  write.csv(df, file.path(tab_dir, paste0(name, ".csv")), row.names = FALSE)
  df
}

save_plot <- function(p, name, width = 8, height = 5) {
  ggsave(file.path(fig_dir, paste0(name, ".png")), p,
         width = width, height = height, dpi = 300, bg = "white")
  print(p)
  invisible(p)
}

theme_set(theme_minimal(base_size = 12) +
            theme(panel.grid.minor = element_blank(),
                  plot.title = element_text(face = "bold"),
                  plot.title.position = "plot"))

assay_cols <- c(X1 = "#0072B2", X2 = "#D55E00", X3 = "#009E73",
                X4 = "#CC79A7", X5 = "#E69F00")

icc_label <- function(x) {
  as.character(cut(x, c(-Inf, 0.5, 0.75, 0.9, Inf), right = FALSE,
                   labels = c("poor", "moderate", "good", "excellent")))
}

cea <- read.csv("data_t3.csv")
cea$X <- NULL                       # row-number column
str(cea)
n_samples <- nrow(cea)
n_assays  <- ncol(cea)
sum(is.na(cea))

cea_long <- data.frame(
  sample = factor(rep(seq_len(n_samples), times = n_assays)),
  assay  = factor(rep(names(cea), each = n_samples)),
  value  = unlist(cea, use.names = FALSE)
)

# Descriptive
descriptives <- data.frame(
  assay  = names(cea),
  mean   = sapply(cea, mean),
  sd     = sapply(cea, sd),
  median = sapply(cea, median),
  min    = sapply(cea, min),
  max    = sapply(cea, max)
)
descriptives[, -1] <- round(descriptives[, -1], 3)
save_table(descriptives, "t3_01_descriptives")

p_box <- ggplot(cea_long, aes(assay, value, fill = assay)) +
  geom_boxplot(alpha = 0.35, outlier.shape = NA, width = 0.6) +
  geom_jitter(aes(colour = assay), width = 0.12, alpha = 0.5, size = 1.3) +
  scale_fill_manual(values = assay_cols, guide = "none") +
  scale_colour_manual(values = assay_cols, guide = "none") +
  labs(title = "CEA by assay", x = "Assay", y = "CEA (ng/mL)")
save_plot(p_box, "fig3_01_boxplot_by_assay")

# within-sample vs between-sample variation: each line, one sample
sample_order <- order(rowMeans(cea))
cea_long$sample_rank <- match(as.integer(cea_long$sample), sample_order)

p_profile <- ggplot(cea_long, aes(sample_rank, value)) +
  stat_summary(aes(group = sample), fun.min = min, fun.max = max,
               geom = "linerange", colour = "grey75") +
  geom_point(aes(colour = assay), size = 1.4, alpha = 0.85) +
  scale_colour_manual(values = assay_cols) +
  labs(title = "Five measurements of the same sample",
       subtitle = "Samples ordered by their mean CEA; grey line = range across assays",
       x = "Sample (ordered by mean)", y = "CEA (ng/mL)", colour = "Assay")
save_plot(p_profile, "fig3_02_sample_profiles", width = 10, height = 5)

# Distribution check -> parametric or non-parametric methods
normality <- data.frame(
  assay   = names(cea),
  shapiro_w = sapply(cea, function(x) shapiro.test(x)$statistic),
  p_value   = sapply(cea, function(x) shapiro.test(x)$p.value)
)
normality[, -1] <- round(normality[, -1], 3)
save_table(normality, "t3_02_normality")

use_parametric <- all(normality$p_value > 0.05)
message(if (use_parametric) "All assays approx. normal -> parametric methods"
        else "At least one assay non-normal -> rank-based methods where possible")

p_qq <- ggplot(cea_long, aes(sample = value, colour = assay)) +
  stat_qq(size = 1) + stat_qq_line(colour = "grey40") +
  facet_wrap(~ assay, nrow = 1) +
  scale_colour_manual(values = assay_cols, guide = "none") +
  labs(title = "Normal Q-Q plot per assay", x = "Theoretical quantiles", y = "CEA (ng/mL)")
save_plot(p_qq, "fig3_03_qq_by_assay", width = 11, height = 3.5)

#Association between assays
# correlation = do the assays rank samples alike? (not the same as agreement)
cor_method <- if (use_parametric) "pearson" else "spearman"
r_pearson  <- cor(cea)
r_spearman <- cor(cea, method = "spearman")
r_used     <- if (cor_method == "pearson") r_pearson else r_spearman

save_table(data.frame(assay = rownames(r_pearson), round(r_pearson, 3)), "t3_03_cor_pearson")
save_table(data.frame(assay = rownames(r_spearman), round(r_spearman, 3)), "t3_04_cor_spearman")

r_long <- as.data.frame(as.table(r_used))
names(r_long) <- c("assay_a", "assay_b", "r")
r_long <- r_long[as.integer(r_long$assay_a) < as.integer(r_long$assay_b), ]

p_cor <- ggplot(r_long, aes(assay_b, assay_a, fill = r)) +
  geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = sprintf("%.2f", r)), size = 4.5) +
  scale_fill_gradient(low = "#F1F5FB", high = "#2166AC", limits = c(0, 1)) +
  scale_y_discrete(limits = rev) +
  coord_equal() +
  labs(title = paste0("Correlation between assays (", cor_method, ")"),
       subtitle = "Association only - agreement is assessed below",
       x = NULL, y = NULL, fill = "r")
save_plot(p_cor, "fig3_04_correlation_heatmap", width = 6, height = 5.5)

# Systematic difference between assays (bias)
rm_anova <- anova(lm(value ~ sample + assay, data = cea_long))  # two-way = repeated-measures
friedman <- friedman.test(as.matrix(cea))

bias_test <- data.frame(
  test      = c("Repeated-measures ANOVA", "Friedman test"),
  statistic = c(rm_anova["assay", "F value"], unname(friedman$statistic)),
  df        = c(paste(rm_anova["assay", "Df"], rm_anova["Residuals", "Df"], sep = ", "),
                as.character(unname(friedman$parameter))),
  p_value   = c(rm_anova["assay", "Pr(>F)"], friedman$p.value)
)
bias_test$statistic <- round(bias_test$statistic, 3)
bias_test$p_value   <- signif(bias_test$p_value, 3)
save_table(bias_test, "t3_05_bias_tests")

p_bias_main <- if (use_parametric) bias_test$p_value[1] else bias_test$p_value[2]
systematic_bias <- p_bias_main < 0.05
message(if (systematic_bias) "Assays differ in mean level -> agreement must account for bias"
        else "No evidence of a mean shift -> check random disagreement next")

#Overall agreement: ICC
# two-way-every sample measured by every assay
# agreement -values must match, not just rank alike
# single-in practice one assay is used per patient
icc_variant <- function(model, type, unit) {
  x <- icc(cea, model = model, type = type, unit = unit)
  data.frame(model = model, type = type, unit = unit,
             icc = x$value, lower = x$lbound, upper = x$ubound, p_value = x$p.value)
}
icc_table <- rbind(
  icc_variant("twoway", "agreement",   "single"),
  icc_variant("twoway", "consistency", "single"),
  icc_variant("twoway", "agreement",   "average")
)
icc_table$interpretation <- icc_label(icc_table$icc)
icc_table[, c("icc", "lower", "upper")] <- round(icc_table[, c("icc", "lower", "upper")], 3)
save_table(icc_table, "t3_06_icc_variants")

icc_main <- icc_table[1, ]
message("ICC(A,1) = ", icc_main$icc, " [", icc_main$lower, "; ", icc_main$upper, "] -> ",
        icc_main$interpretation)

# agreement vs consistency close -> disagreement is random, not a shift
icc_gap <- icc_table$icc[2] - icc_table$icc[1]
message("Consistency minus agreement ICC = ", round(icc_gap, 3))

#Pairwise agreement: Bland-Altman
ccc <- function(x, y) {
  sxy <- mean((x - mean(x)) * (y - mean(y)))
  2 * sxy / (mean((x - mean(x))^2) + mean((y - mean(y))^2) + (mean(x) - mean(y))^2)
}

pair_list <- combn(names(cea), 2, simplify = FALSE)

ba_compute <- function(data) {
  stats <- do.call(rbind, lapply(pair_list, function(p) {
    a <- data[[p[1]]]; b <- data[[p[2]]]
    d <- a - b; m <- (a + b) / 2
    data.frame(
      pair           = paste(p, collapse = "-"),
      bias           = mean(d),
      sd_diff        = sd(d),
      lower_loa      = mean(d) - 1.96 * sd(d),
      upper_loa      = mean(d) + 1.96 * sd(d),
      loa_halfwidth  = 1.96 * sd(d),
      p_bias         = t.test(d)$p.value,
      p_normal_diff  = shapiro.test(d)$p.value,
      p_spread_trend = cor.test(abs(d), m, method = "spearman", exact = FALSE)$p.value,
      ccc            = ccc(a, b)
    )
  }))
  points <- do.call(rbind, lapply(pair_list, function(p) {
    a <- data[[p[1]]]; b <- data[[p[2]]]
    data.frame(pair = paste(p, collapse = "-"), mean = (a + b) / 2, diff = a - b)
  }))
  list(stats = stats, points = points)
}

ba_raw <- ba_compute(cea)

# does the spread of differences grow with CEA level? if so, we'll use the log scale
spread_grows <- mean(ba_raw$stats$p_spread_trend < 0.05) > 0.5
ba <- if (spread_grows) ba_compute(log(cea)) else ba_raw
ba_scale <- if (spread_grows) "log(CEA)" else "CEA (ng/mL)"
message(if (spread_grows) "Spread grows with level -> Bland-Altman on log scale"
        else "Spread constant across levels -> Bland-Altman on raw scale")

ba_stats <- ba$stats
ba_stats <- ba_stats[order(ba_stats$loa_halfwidth), ]
pair_levels <- ba_stats$pair
ba_stats$pair  <- factor(ba_stats$pair, levels = pair_levels)
ba_points      <- ba$points
ba_points$pair <- factor(ba_points$pair, levels = pair_levels)

ba_out <- ba_stats
ba_out[, -1] <- signif(ba_out[, -1], 3)
save_table(ba_out, "t3_07_bland_altman_pairs")

p_ba_all <- ggplot(ba_points, aes(mean, diff)) +
  geom_hline(yintercept = 0, colour = "grey70") +
  geom_point(alpha = 0.55, size = 1) +
  geom_hline(data = ba_stats, aes(yintercept = bias), colour = "#2166AC", linewidth = 0.8) +
  geom_hline(data = ba_stats, aes(yintercept = lower_loa), colour = "#B2182B", linetype = "dashed") +
  geom_hline(data = ba_stats, aes(yintercept = upper_loa), colour = "#B2182B", linetype = "dashed") +
  facet_wrap(~ pair, ncol = 5) +
  labs(title = "Bland-Altman plots for all assay pairs",
       subtitle = "Blue = mean difference (bias); red dashed = 95% limits of agreement",
       x = paste("Mean of the two assays,", ba_scale),
       y = paste("Difference,", ba_scale))
save_plot(p_ba_all, "fig3_05_bland_altman_all_pairs", width = 13, height = 6)

best_pair  <- pair_levels[1]
worst_pair <- pair_levels[length(pair_levels)]
bw <- ba_stats[ba_stats$pair %in% c(best_pair, worst_pair), ]

p_ba_bw <- ggplot(ba_points[ba_points$pair %in% c(best_pair, worst_pair), ], aes(mean, diff)) +
  geom_hline(yintercept = 0, colour = "grey70") +
  geom_point(alpha = 0.6, size = 1.6) +
  geom_hline(data = bw, aes(yintercept = bias), colour = "#2166AC", linewidth = 0.9) +
  geom_hline(data = bw, aes(yintercept = lower_loa), colour = "#B2182B", linetype = "dashed") +
  geom_hline(data = bw, aes(yintercept = upper_loa), colour = "#B2182B", linetype = "dashed") +
  geom_text(data = bw, aes(x = Inf, y = upper_loa, label = sprintf("+%.2f", loa_halfwidth)),
            hjust = 1.1, vjust = -0.5, colour = "#B2182B", size = 3.5) +
  geom_text(data = bw, aes(x = Inf, y = lower_loa, label = sprintf("-%.2f", loa_halfwidth)),
            hjust = 1.1, vjust = 1.5, colour = "#B2182B", size = 3.5) +
  facet_wrap(~ pair) +
  labs(title = "Best vs worst agreeing pair",
       x = paste("Mean of the two assays,", ba_scale),
       y = paste("Difference,", ba_scale))
save_plot(p_ba_bw, "fig3_06_bland_altman_best_worst", width = 10, height = 4.5)

p_loa <- ggplot(ba_stats, aes(y = pair)) +
  geom_vline(xintercept = 0, colour = "grey60") +
  geom_linerange(aes(xmin = lower_loa, xmax = upper_loa), linewidth = 1, colour = "grey45") +
  geom_point(aes(x = bias), size = 2.8, colour = "#2166AC") +
  geom_text(aes(x = upper_loa, label = sprintf("±%.2f", loa_halfwidth)),
            hjust = -0.2, size = 3.5, colour = "grey30") +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  labs(title = "Bias and 95% limits of agreement for every pair",
       subtitle = "Pairs ordered from narrowest to widest limits",
       x = paste("Difference between assays,", ba_scale), y = NULL)
save_plot(p_loa, "fig3_07_limits_of_agreement", width = 8, height = 5)

#Which assay drives the disagreement?
vs_rest <- do.call(rbind, lapply(names(cea), function(a) {
  d <- cea[[a]] - rowMeans(cea[, names(cea) != a])
  data.frame(assay = a, bias_vs_rest = mean(d), loa_halfwidth_vs_rest = 1.96 * sd(d))
}))

# Grubbs:covariance shared with other assays is true signal, the rest is assay's own error
S <- cov(cea)
true_var_all <- mean(S[upper.tri(S)])
grubbs <- do.call(rbind, lapply(seq_len(n_assays), function(j) {
  o <- setdiff(seq_len(n_assays), j)
  true_var <- mean(S[o, o][upper.tri(S[o, o])])
  data.frame(assay = names(cea)[j],
             error_sd = sqrt(max(S[j, j] - true_var, 0)),
             signal_share = true_var / S[j, j])
}))

precision <- merge(vs_rest, grubbs, by = "assay")
precision <- precision[order(precision$error_sd), ]
precision[, -1] <- round(precision[, -1], 3)
save_table(precision, "t3_08_assay_precision")

dev_abs <- abs(cea - rowMeans(cea))
precision_test <- friedman.test(as.matrix(dev_abs))
message("Equal precision across assays? Friedman p = ", signif(precision_test$p.value, 3))

precision$assay <- factor(precision$assay, levels = precision$assay)
p_prec <- ggplot(precision, aes(assay, error_sd, fill = assay)) +
  geom_col(width = 0.6) +
  geom_hline(yintercept = sqrt(true_var_all), linetype = "dashed", colour = "grey30") +
  annotate("text", x = 0.6, y = sqrt(true_var_all), label = "true between-sample SD",
           hjust = 0, vjust = -0.6, size = 3.5, colour = "grey30") +
  geom_text(aes(label = sprintf("%.2f", error_sd)), vjust = -0.4, size = 3.8) +
  scale_fill_manual(values = assay_cols, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(title = "Measurement error of each assay vs the real signal",
       x = "Assay (most to least precise)", y = "Error SD (ng/mL)")
save_plot(p_prec, "fig3_08_assay_error_sd", width = 7, height = 5)

# ICC when one assay at a time is left out, and for the most precise assays
icc_subset <- function(cols, label) {
  x <- icc(cea[, cols], model = "twoway", type = "agreement", unit = "single")
  data.frame(set = label, icc = x$value, lower = x$lbound, upper = x$ubound)
}
most_precise <- as.character(precision$assay[1:3])
icc_drop <- rbind(
  icc_subset(names(cea), "All five"),
  do.call(rbind, lapply(names(cea), function(a)
    icc_subset(setdiff(names(cea), a), paste("Without", a)))),
  icc_subset(most_precise, paste(most_precise, collapse = " + "))
)
icc_drop$interpretation <- icc_label(icc_drop$icc)
icc_drop[, c("icc", "lower", "upper")] <- round(icc_drop[, c("icc", "lower", "upper")], 3)
save_table(icc_drop, "t3_09_icc_leave_one_out")

icc_drop$set <- factor(icc_drop$set, levels = rev(icc_drop$set))
p_icc <- ggplot(icc_drop, aes(icc, set)) +
  annotate("rect", xmin = -Inf, xmax = 0.5, ymin = -Inf, ymax = Inf, fill = "#FBE9E7", alpha = 0.6) +
  annotate("rect", xmin = 0.5, xmax = 0.75, ymin = -Inf, ymax = Inf, fill = "#FFF8E1", alpha = 0.6) +
  annotate("rect", xmin = 0.75, xmax = Inf, ymin = -Inf, ymax = Inf, fill = "#E8F5E9", alpha = 0.6) +
  geom_linerange(aes(xmin = lower, xmax = upper), linewidth = 1, colour = "grey40") +
  geom_point(size = 3, colour = "#2166AC") +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 0.75, 0.9, 1)) +
  labs(title = "ICC(A,1) with 95% CI: which assay drives disagreement?",
       subtitle = "Background: poor < 0.5 | moderate 0.5-0.75 | good > 0.75 (Koo & Li, 2016)",
       x = "ICC (two-way, absolute agreement, single)", y = NULL)
save_plot(p_icc, "fig3_09_icc_leave_one_out", width = 8, height = 4.5)

#Clinical translation: classification at a cut-off
# unit and cut-off are not given in the task; 5 ng/mL is a common CEA reference limit
cutoff <- 5
positive <- cea > cutoff

positives_per_assay <- data.frame(assay = names(cea), n_positive = colSums(positive))
save_table(positives_per_assay, "t3_10_positives_per_assay")

n_assays_positive <- rowSums(positive)
flagged <- n_assays_positive[n_assays_positive > 0]
agreement_at_cutoff <- data.frame(
  samples_flagged_by_any = length(flagged),
  samples_flagged_by_all = sum(n_assays_positive == n_assays),
  fleiss_kappa = kappam.fleiss(positive * 1)$value,
  kappa_p_value = kappam.fleiss(positive * 1)$p.value
)
agreement_at_cutoff[, 3:4] <- signif(agreement_at_cutoff[, 3:4], 3)
save_table(agreement_at_cutoff, "t3_11_agreement_at_cutoff")

flag_counts <- as.data.frame(table(factor(flagged, levels = 1:n_assays)))
names(flag_counts) <- c("n_assays_positive", "n_samples")
p_cut <- ggplot(flag_counts, aes(n_assays_positive, n_samples)) +
  geom_col(fill = "#2166AC", width = 0.6) +
  geom_text(aes(label = n_samples), vjust = -0.4, size = 4) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(title = paste0("Samples above ", cutoff, " ng/mL in at least one assay"),
       subtitle = "How many of the five assays call each of these samples positive",
       x = "Number of assays above the cut-off", y = "Number of samples")
save_plot(p_cut, "fig3_10_cutoff_agreement", width = 7, height = 4.5)

p_profile_cut <- p_profile +
  geom_hline(yintercept = cutoff, linetype = "dashed", colour = "#B2182B") +
  annotate("text", x = 1, y = cutoff, label = paste(cutoff, "ng/mL cut-off"),
           hjust = 0, vjust = -0.5, colour = "#B2182B", size = 3.5)
save_plot(p_profile_cut, "fig3_11_sample_profiles_cutoff", width = 10, height = 5)

#Summary for the final slide
summary_table <- data.frame(
  question = c("Mean shift between assays?",
               "Overall agreement (ICC A,1)",
               "Best pair: limits of agreement",
               "Worst pair: limits of agreement",
               "Most / least precise assay (error SD)",
               "Equal precision across assays?",
               paste0("Agreement at ", cutoff, " ng/mL (Fleiss kappa)")),
  result = c(sprintf("p = %.3f", p_bias_main),
             sprintf("%.2f [%.2f; %.2f], %s", icc_main$icc, icc_main$lower,
                     icc_main$upper, icc_main$interpretation),
             sprintf("%s: %.2f ± %.2f", best_pair, ba_stats$bias[1], ba_stats$loa_halfwidth[1]),
             sprintf("%s: %.2f ± %.2f", worst_pair, ba_stats$bias[nrow(ba_stats)],
                     ba_stats$loa_halfwidth[nrow(ba_stats)]),
             sprintf("%s %.2f / %s %.2f", as.character(precision$assay[1]), precision$error_sd[1],
                     as.character(precision$assay[nrow(precision)]),
                     precision$error_sd[nrow(precision)]),
             sprintf("Friedman p = %.2g", precision_test$p.value),
             sprintf("%.2f", agreement_at_cutoff$fleiss_kappa))
)
save_table(summary_table, "t3_12_summary")
summary_table