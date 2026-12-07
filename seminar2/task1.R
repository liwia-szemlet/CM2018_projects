library(car)
library(mice) #for the multiple imputation at the end
set.seed(2026)
getwd()

#folders for tables and plots, otherwise write.csv and png crash
dir.create("output/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)
graphics.off() #closing any half-drawn plots
par(mfrow = c(1, 1))

dataset <- read.csv("data/raw/Data_T1.csv")

dim(dataset) #dimensions of the dataset - count of rows and columns
names(dataset) #column names
head(dataset) #first rows
str(dataset) #data types - int etc.

dataset$X <- NULL #picking X column and removing it
dim(dataset) #560 26 now

#turning 0/1 codes into groups with names
dataset$Sex <- factor(dataset$Sex, levels = c(0, 1), labels = c("Female", "Male"))
dataset$Metformin <- factor(dataset$Metformin, levels = c(0, 1), labels = c("No", "Yes"))
dataset$DiabetesComplications <- factor(dataset$DiabetesComplications, levels = c(0, 1), labels = c("No", "Yes"))

summary(dataset)
table(dataset$DiabetesComplications, useNA = "ifany") #only 37 with complications - small group

num_variables <- names(dataset)[sapply(dataset, is.numeric)]
num_variables <- setdiff(num_variables, "ID") # cutting out the ID column in numerical columns in the new tables

#will use sapply as a loop to apply the summary to each of the numeric columns at once
tab1 <- data.frame(
  mean = sapply(dataset[num_variables], mean, na.rm = TRUE),
  sd = sapply(dataset[num_variables], sd, na.rm = TRUE),
  median = sapply(dataset[num_variables], median, na.rm = TRUE),
  q1 = sapply(dataset[num_variables], quantile, probs = 0.25, na.rm = TRUE),
  q3 = sapply(dataset[num_variables], quantile, probs = 0.75, na.rm = TRUE),
  count_na = sapply(dataset[num_variables], function(x) sum(is.na(x)))
)
round(tab1, 2)
write.csv(round(tab1, 2), "output/tables/table1_descriptives.csv")

#splitting the population by sex
by_sex <- sapply(dataset[num_variables], function(x) tapply(x, dataset$Sex, mean, na.rm = TRUE))
round(t(by_sex), 1) #women GE 62.1 vs men 50.4, leptin 11.8 vs 5.4
write.csv(round(t(by_sex), 1), "output/tables/table_by_sex.csv")

#comparing GE between females and males using t.test - Welch two-sample t-test parametric
t.test(GE ~ Sex, data = dataset) #t = 7.99, p < 0.001 - women clearly slower
#does the metformin level depend on the gender? Pearson test - chi-squares
chisq.test(table(dataset$Sex, dataset$Metformin)) #p = 0.98 - no, same in both

#distribution
#saving plots to files because the Plots pane was showing them empty
png("output/figures/fig1_1_histogram_GE.png", width = 1600, height = 1200, res = 200)
hist(dataset$GE, breaks = 30, main = "Gastric emptying half-time",
     xlab = "GE t1/2 [min]", col = "steelblue")
abline(v = median(dataset$GE, na.rm = TRUE), lty = 2)    # break line = median
dev.off()

png("output/figures/fig1_2_boxplot_GE.png", width = 1600, height = 900, res = 200)
boxplot(dataset$GE, horizontal = TRUE, xlab = "GE t1/2 [min]")
dev.off()

#looking for min and max values of the distribution - this to be run in the console as a check
head(sort(dataset$GE), 6) #2.0 12.3 13.2 ... - the 2 is way off
tail(sort(dataset$GE), 6)
dataset[which(dataset$GE < 6), c("ID", "GE")] #it's ID 234

#Tukey>> we're calculating the Q1-IQR*1.5 and Q3+1.5*IQR
q <- quantile(dataset$GE, c(0.25, 0.75), na.rm = TRUE)
iqr <- q[2] - q[1]
c(lower = q[1] - 1.5 * iqr, upper = q[2] + 1.5 * iqr) #here we get lower.25 = 9.35 and upper.75=101.75
sum(dataset$GE < 9.35 | dataset$GE > 101.75, na.rm = TRUE) #summing how many records fall below lower and upper tukey limit
#we've got 10 "outliers" but 9 of them are long, still possible times - keeping them

#proceeding with labeling only the impossible one
dataset$GE_implausible <- !is.na(dataset$GE) & dataset$GE < 7 #the value 7 means "whatever falls below 7mins in GE is likely a mistake", any number between >2 and <12.3 would be okay
table(dataset$GE_implausible) #number of ok and excluded (TRUE) - 559 and 1

data_cleared <- dataset[!dataset$GE_implausible,  ] #creating a dataset for further analysis, without implausible records
nrow(data_cleared) #should show 559 because 1 implausible = excluded

#checking the missing values per variable and per patient
colSums(is.na(data_cleared)) #0-11 per variable
sum(!complete.cases(data_cleared)) #112 patients
mean(complete.cases(data_cleared)) #0.80

#summarising: 112 patients have any missing value - main model uses complete cases,
#multiple imputation later as a sensitivity test

#recalculating BMI where it's missing
bmi_calc <- data_cleared$BW / (data_cleared$Height / 100)^2
max(abs(bmi_calc - data_cleared$BMI), na.rm = TRUE) #0.005 - so the formula matches, only rounding

missing <- is.na(data_cleared$BMI)
data_cleared$BMI[missing] <- bmi_calc[missing]
sum(is.na(data_cleared$BMI)) #0 - the 3 missing BMI are filled from weight and height

#correlation
num <- data_cleared[sapply(data_cleared, is.numeric)]
num$ID <- NULL

#Correlation Pearson (r)
r_pearson <- cor(num, use = "pairwise.complete.obs") #not everything because we have missing data, complete.obs would use only ~450 patients
sort(round(r_pearson[, "GE"], 2)) #top: leptin 0.66, BMI 0.53, IL6 0.53, GLP1 0.48

r_spearman <- cor(num, use = "pairwise.complete.obs", method="spearman")
sort(round(r_spearman[, "GE"], 2)) #same order more or less, so no single outliers driving it

#plotting the spread
plot(GE ~ Leptin, data = data_cleared, pch = 16, col=rgb(0, 0, 0, 0.3), xlab = "Leptin [ng/mL]", ylab = "GE t1/2 [min]")
abline(lm(GE ~ Leptin, data = data_cleared), col = "green", lwd = 2)
clear <- complete.cases(data_cleared$Leptin, data_cleared$GE)
lines(lowess(data_cleared$Leptin[clear], data_cleared$GE[clear]), col = "blue", lwd = 2)

#plot for multiple variables (different hormones)
hormones_vars <- c("Leptin", "GLP1", "Ghrelin", "PYY", "CCK", "Gastrin",
          "Amylin", "Glucagon", "BMI", "HbA1c", "CRP", "IFABP")
png("output/figures/fig1_3_scatter_panels.png", width = 2800, height = 2100, res = 200)
par(mfrow = c(3, 4), mar = c(4, 4, 1, 1))
for (v in hormones_vars) {
  x <- data_cleared[[v]]; y <- data_cleared$GE
  clear <- complete.cases(x, y)
  plot(x, y, pch = 16, col = rgb(0, 0, 0, 0.2), xlab = v, ylab = "GE")
  abline(lm(y ~ x), col = "red", lwd = 2)
  lines(lowess(x[clear], y[clear]), col = "blue", lwd = 2)
}
dev.off()
par(mfrow = c(1, 1))
#red and blue lines almost the same everywhere -> straight lines are fine

#plot for Leptin, sex and GE
png("output/figures/fig1_4_leptin_sex.png", width = 1600, height = 1400, res = 200)
sketch <- c("pink", "steelblue")[data_cleared$Sex]
plot(GE ~ Leptin, data = data_cleared, pch = 16, col = sketch)
legend("topleft", legend = levels(data_cleared$Sex), col = c("pink", "steelblue"), pch = 16)
dev.off()
#women more on the right (more leptin) and higher (slower) - sex and leptin are mixed together

#searching for predictors pairs
r_pred <- r_pearson[rownames(r_pearson) != "GE", colnames(r_pearson) != "GE"]
high <- which(abs(r_pred) > 0.7 & upper.tri(r_pred), arr.ind = TRUE)
data.frame(var1 = rownames(r_pred)[high[, 1]],
           var2 = colnames(r_pred)[high[, 2]],
           r    = round(r_pred[high], 2)) #7 pairs, e.g. insulin-Matsuda -0.98, glucose-HbA1c 0.96

#all variables in the problem
all_vars <- setdiff(names(data_cleared), c("ID", "GE_implausible"))
m_all <- lm(GE ~ ., data = na.omit(data_cleared[, all_vars]))
vif(m_all) #HOMAB ~796, insulin ~656, BMI ~337 - way too high, need one per family

#building a modelling dataset - one variable kept from each family
predictors_model <- c("Sex", "Age", "BMI", "HbA1c", "HOMAB", "DiabetesComplications", "Metformin", "Gastrin", "CCK", "Ghrelin", "Amylin", "Glucagon", "GLP1", "PYY", "Leptin", "CRP", "CalcprotectinFecal", "IFABP")
setdiff(c("GE", predictors_model), names(data_cleared)) #character(0) = all names are ok

dm <- na.omit(data_cleared[, c("GE", predictors_model)])
nrow(dm) #474
head(dm) #just the first rows, not the whole table

#multi regression & results
m1 <- lm(GE ~ ., data = dm)
summary(m1) #R2 = 0.709, adj R2 = 0.698, residual SE 9.68

#results table with confidence intervals
results <- cbind(beta = coef(m1), confint(m1), p = summary(m1)$coefficients[, 4])
round(results, 3)
write.csv(round(results, 3), "output/tables/model_m1_results.csv")

#comparing the predictor levels - effect from 25th to 75th percentile
num_preds <- predictors_model[sapply(dm[predictors_model], is.numeric)]
iqr_x <- sapply(dm[num_preds], IQR)
effect_iqr <- coef(m1)[num_preds] * iqr_x
sort(round(effect_iqr, 2)) #leptin +18.8, GLP1 +11.6, ghrelin -4.5

#does leptin work differently for women vs men?
m_int <- update(m1, . ~ . + Sex:Leptin)
anova(m1, m_int) #we've got p=0.76 - leptin doesn't work differently for them

#do the lines on plots bend?
m_sq <- update(m1, . ~ . + I(GLP1^2) + I(Leptin^2) + I(Ghrelin^2))
anova(m1, m_sq) # p=0.92 == no, they don't

#controlling the results - is the automatic step check going to show the same hormones?
m_step <- step(m1, trace = 0)
formula(m_step) #Sex, Metformin, Ghrelin, GLP1, PYY, Leptin, CRP, IFABP - same main ones

#the role of patient's sex in the GE levels - check for Males and the coef while: taking raw coef between GE and Sex, GE, Sex and Leptin, and in the model m1
coef(lm(GE ~ Sex, data = dm))["SexMale"] #-11.55
coef(lm(GE ~ Sex + Leptin, data = dm))["SexMale"] #+4.95 - flips once leptin is in
coef(m1)["SexMale"] #+8.12

#mechanism
tapply(dm$Leptin, dm$Sex, mean) #women 11.6, men 5.3
coef(m1)["Leptin"] #2.86

#plotting the relation between sex and coefs
png("output/figures/fig1_5_leptin_sex_lines.png", width = 1600, height = 1400, res = 200)
sketch <- c("pink", "steelblue")[dm$Sex]
plot(GE ~ Leptin, data = dm, pch = 16, col = sketch)
abline(lm(GE ~ Leptin, data = dm[dm$Sex == "Female",  ]), col = "pink", lwd =2)
abline(lm(GE ~ Leptin, data = dm[dm$Sex == "Male",  ]), col = "steelblue", lwd =2)
legend("topleft", legend = c("Female", "Male"), col = c("pink", "steelblue"), lwd =2)
dev.off()

#model diagnostics - linearity, independence, normality, equal variance + vif, cook's distance
#first 4 basic plots
png("output/figures/fig1_6_diagnostics_m1.png", width = 2000, height = 2000, res = 200)
par(mfrow = c(2,2))
plot(m1)
dev.off()
par(mfrow = c(1,1))

#shapiro test on residuals
shapiro.test(residuals(m1)) #W = 0.997, p = 0.69 - normal enough
ncvTest(m1) #p = 0.34 - variance stays the same
residualPlots(m1, plot = FALSE)
#hormones all fine (p > 0.4), but CRP p = 0.003, HOMAB p = 0.035 and Tukey p = 0.046 - a bit of curve there

#fitted = FALSE, otherwise there's a 4th panel and ghrelin came out empty
png("output/figures/fig1_7_residualplots.png", width = 2700, height = 1000, res = 200)
residualPlots(m1, terms = ~ GLP1 + Leptin + Ghrelin, fitted = FALSE, layout = c(1, 3),
              ask = FALSE, tests = FALSE)
dev.off()

#checking if the curve in CRP and HOMAB changes anything for the hormones
m_curv <- update(m1, . ~ . + I(CRP^2) + I(HOMAB^2))
anova(m1, m_curv)
key <- c("GLP1", "Leptin", "Ghrelin", "SexMale", "MetforminYes")
round(rbind(m1 = coef(m1)[key], with_curve = coef(m_curv)[key]), 3)

#end model vif
vif(m1) #all below 10, leptin 9.1 the highest because it overlaps with sex and BMI

#observations
cd <- cooks.distance(m1) #what will happen if 1 patient disappears?
sum(cd >4 / nrow(dm)) #patients with flags - 23
max(cd) #0.023 - nowhere near 1, so nobody is pulling the model

png("output/figures/fig1_8_influence.png", width = 1600, height = 1400, res = 200)
influencePlot(m1)
dev.off()

m1_noflags <- lm(GE ~ . , data = dm[cd <= 4 / nrow(dm), ])
round(cbind(all_flags = coef(m1), no_flags = coef(m1_noflags)), 3) #hormones barely move
#residual diagnostics showing no big departures from linearity, normality or constant variance

#model quality assessment - how well can it predict GE times?
summary(m1)$r.squared #0.709
summary(m1)$adj.r.squared #0.698
sigma(m1) #9.68 min - typical miss of the model
sd(dm$GE) #17.6 min - typical miss if we just guessed the mean

#validation
set.seed(2026)
folds <- sample(rep(1:10, length.out = nrow(dm)))

rmse <- function(truth, prediction) sqrt(mean((truth - prediction)^2))
rmse(c(1, 2, 3), c(2, 3, 4)) #check - has to be 1
result <- matrix(NA, nrow = 10, ncol = 4, dimnames = list(NULL, c("linear", "log", "gamma", "mean_only")))

for (k in 1:10) {
  train <- dm[folds !=k, ]
  test <- dm[folds ==k, ]

  fit_lin <- lm(GE ~ ., data = train)
  fit_log <- lm(log(GE) ~ ., data = train)
  fit_gam <- glm(GE ~ ., data = train, family = Gamma(link = "log"))

  result[k, "linear"]    <- rmse(test$GE, predict(fit_lin, test))
  result[k, "log"]       <- rmse(test$GE, exp(predict(fit_log, test)))
  result[k, "gamma"]     <- rmse(test$GE, predict(fit_gam, test, type = "response"))
  result[k, "mean_only"] <- rmse(test$GE, mean(train$GE))
}
round(colMeans(result), 2) #linear 9.92, log 10.81, gamma 10.65, mean_only 17.51 - linear wins

#checking if the log model breaks the assumptions
m_log <- lm(log(GE) ~ ., data = dm)
ncvTest(m_log)
shapiro.test(residuals(m_log))

#sensitivity analysis
# A - with the value GE = 2
none <- is.na(dataset$BMI)
dataset$BMI[none] <- dataset$BW[none] / (dataset$Height[none] / 100)^2
m_a <- lm(GE ~ ., data = na.omit(dataset[, c("GE", predictors_model)]))

# B - Matsuda instead of HOMA-B
preds_b <- replace(predictors_model, predictors_model == "HOMAB", "MatsudaIdx")
m_b <- lm(GE ~ ., data = na.omit(data_cleared[, c("GE", preds_b)]))

# C - IL-6 instead of BMI
preds_c <- replace(predictors_model, predictors_model == "BMI", "IL6")
m_c <- lm(GE ~ ., data = na.omit(data_cleared[, c("GE", preds_c)]))

round(rbind(main = coef(m1)[key], with_GE2 = coef(m_a)[key],
            matsuda = coef(m_b)[key], il6 = coef(m_c)[key]), 3)
#GLP1, leptin, ghrelin and metformin almost the same everywhere, sex moves 7.1-8.1

#mice library and imputation
data_mi <- data_cleared[!is.na(data_cleared$GE), c("GE", predictors_model, "IL6", "InsulinFasting", "MatsudaIdx")]
imp <- mice(data_mi, m = 20, seed = 2026, printFlag = FALSE) #20 copies
fit_mi <- with(imp, lm(GE ~ Sex + Age + BMI + HbA1c + HOMAB + DiabetesComplications +
                         Metformin + Gastrin + CCK + Ghrelin + Amylin + Glucagon +
                         GLP1 + PYY + Leptin + CRP + CalcprotectinFecal + IFABP))
summary(pool(fit_mi), conf.int = TRUE)     # join results for all 20 copies
#the results for GLP, Leptin, Ghrelin stay the same as proved before, only PYY drops to p = 0.055

#how does the model work on a typical patient?
ref <- dm[1, ]
for (v in num_preds) ref[[v]] <- median(dm[[v]])
ref$Sex <- factor("Female", levels = levels(dm$Sex))
ref$Metformin <- factor("No", levels = levels(dm$Metformin))
ref$DiabetesComplications <- factor("No", levels = levels(dm$DiabetesComplications))
ref

#what-if scenarios - low, median and high GLP1

scenario <- ref[rep(1,3), ]
scenario$GLP1 <- c(quantile(dm$GLP1, 0.10), median(dm$GLP1),
quantile(dm$GLP1, 0.90))

round(predict(m1, scenario, interval = "confidence"), 1) #average of patients - 38.3, 48.6, 59.4
round(predict(m1, scenario, interval = "prediction"), 1) #one of patients - same numbers but much wider

#effect plot - predicted GE across the range of one predictor
#other predictors fixed at the reference patient

effect_plot <- function(variable) {
  grid <- ref[rep(1, 50), ]                                      # 50 copies of the reference patient
  grid[[variable]] <- seq(min(dm[[variable]]), max(dm[[variable]]),
                          length.out = 50)                       # vary only this predictor
  ci <- predict(m1, grid, interval = "confidence")               # interval for the mean
  pr <- predict(m1, grid, interval = "prediction")               # interval for one patient
  plot(grid[[variable]], ci[, "fit"], type = "l", lwd = 2, ylim = range(pr),
       xlab = variable, ylab = "Predicted GE t1/2 (min)")
  lines(grid[[variable]], ci[, "lwr"], lty = 2)                  # confidence interval: dashed
  lines(grid[[variable]], ci[, "upr"], lty = 2)
  lines(grid[[variable]], pr[, "lwr"], lty = 3, col = "grey50")  # prediction interval: dotted
  lines(grid[[variable]], pr[, "upr"], lty = 3, col = "grey50")
}

png("output/figures/fig1_9_effect_plots.png", width = 2700, height = 1000, res = 200)
par(mfrow = c(1, 3))
effect_plot("GLP1")
effect_plot("Leptin")
effect_plot("Ghrelin")
dev.off()
par(mfrow = c(1, 1))

# Observed vs predicted GE for all patients in the model
png("output/figures/fig1_10_observed_vs_predicted.png", width = 1600, height = 1400, res = 200)
plot(fitted(m1), dm$GE, pch = 16, col = rgb(0, 0, 0, 0.3),
     xlab = "Predicted GE t1/2 (min)", ylab = "Observed GE t1/2 (min)",
     main = "Observed vs predicted GE")
abline(0, 1, col = "red", lty = 2)
dev.off()
#points nicely around the line from fast to slow patients

list.files("output/figures") #10 plots; to put in the console to generate