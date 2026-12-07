# reading the source data file - healthy & sick patients
#first - checking the sd and variability of the diseased patients data
t1 <- read.csv("T1_data.csv")

# creating a subset of patients with a disease (treated arm)
disease <- subset(t1, Group == "Disease")

#concentration type biomarkers push to use the geometric mean because biological concentrations tend to be right-skewed with clustering at lower values; this is why biomarkers are summarised.
log_nfl <- log(disease$NfL)
log_nfl
#task no.2 asks for an estimation of N while mentioning a 20% of geometric mean reduction; mean of the logs converts into a ration of geometric means (20% vs 80%)

#the trial recruits prion disease patients to both arms (health and not) but it's relevant to check how much NfL varies withing disease patients (from task1)
sd_log_nfl <- sd(log_nfl)
sd_log_nfl

#variability named as delta
delta <- abs(log(0.8))
#20% reduction = treated arm's geometric mean is 80% of control arm's, hence 0.8
delta

#SD came out very high - 0.746 and there are some outliers, hence checking via diagrams
boxplot(disease$NfL)
hist(disease$NfL)
sort(disease$NfL)

#and saving the diagram
png("boxplot_disease_patients_nfl.png", width = 1200, height = 900, res = 150)
boxplot(disease$NfL)
png("histogram_disease_patients_nfl.png", width = 1200, height = 900, res = 150)
hist(disease$NfL)
dev.off()

#sample size calculation
#using power.t.test() to solve the equation based on delta, sd, sig.level (using conventional 0.05) and power (0.8 used in log before)
power.t.test(
  delta = delta, #from task1 data
  sd = sd_log_nfl, #from task1 data as well
  sig.level = 0.05, #conventional 5% alpha
  power = 0.8,
  type = "two.sample",
  alternative = "two.sided"
)

#saving the results
pt_result <- power.t.test(
  delta = delta,
  sd = sd_log_nfl,
  sig.level = 0.05,
  power = 0.8,
  type = "two.sample",
  alternative = "two.sided"
)
pt_result$n

#no chance to recruit 176.3 of a person - we're rounding up the result to 177
n_per_arm <- ceiling(pt_result$n)
n_per_arm #now 177

#feasibility against the epidemiology
#re-using a code found in other repositories with clinical tests
#incidence in the task: 1-2 cases per 1M yearly
#population of 10M (catchment)

#the e notation used for simple calculation
feasibility <- function(n_per_arm, catchment = 10e6,
                         incidence_low = 1e-6, incidence_high = 2e-6,
                         eligible_low = 0.20, eligible_high = 0.80) {
  cases_per_year     <- catchment * c(incidence_low, incidence_high)
  eligible_per_year  <- c(min(cases_per_year) * eligible_low,
                           max(cases_per_year) * eligible_high)
  n_total            <- 2 * n_per_arm
  years_to_recruit   <- n_total / eligible_per_year

  data.frame(
    scenario          = c("worst case", "best case"),
    eligible_per_year = round(eligible_per_year, 1),
    years_to_recruit  = round(years_to_recruit, 1)
  )
}
feasibility(n_per_arm = 177) 

#extracting simulated trial data
trial_data <- hpd_trial_data(n_per_arm = n_per_arm)

#check on the data
str(trial_data)
head(trial_data)

#no baseline available (no arm size), hence two-sample t-test is preferred over ANCOVA
table(trial_data$Group) #checking the data groups and count
nrow(trial_data) # 2 * arm size

#no documentation for the trial data but TRT is 1 (experimental treatment arm), HPD is 0 (control arm, not receiving the drug)
#relabeling
trial_data$Group <- factor(trial_data$Group, levels = c(0, 1), labels = c("control", "treatment"))

trial_data$log_nfl <- log(trial_data$NfL)

fit <- t.test(log_nfl ~ Group, data = trial_data)
fit

exp(diff(fit$estimate))       # GM(treatment) / GM(control)
exp(-rev(fit$conf.int)) 
#sensitivity - underlying assumptions must hold
#checking if both arms are normally distributed and have similar variability

#trying shapiro.test(), var.test() and wilcox.test() non-parametric
# assumption checks
shapiro.test(residuals(lm(log_nfl ~ Group, data = trial_data)))
var.test(log_nfl ~ Group, data = trial_data)   # equal-variance check

# pre-specified robustness check
wilcox.test(NfL ~ Group, data = trial_data)

# visualise on the natural (log) scale
ggplot(trial_data, aes(x = Group, y = NfL)) +
  geom_boxplot() +
  scale_y_log10() +
  labs(y = "NfL (pg/mL, log scale)", x = NULL)

set.seed(2026)

reps <- replicate(500, {
  d <- hpd_trial_data(n_per_arm = n_per_arm)
  d$log_nfl <- log(d$NfL)
  test <- t.test(log_nfl ~ Group, data = d)
  c(estimate = -diff(test$estimate), p_value = test$p.value)
}, simplify = TRUE)

reps <- as.data.frame(t(reps))

mean(reps$p_value < 0.05)                    # empirical power
quantile(reps$estimate, c(.025, .5, .975))   # spread of the effect
hist(reps$estimate)