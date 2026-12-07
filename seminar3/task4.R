library(tidyverse)
library(ggplot2)

T3 <- read.csv("Data_T3.csv")[, -1]
T4 <- read.csv("Data_T4.csv")[, -1]

colSums(is.na(T3))
colSums(is.na(T4))
sum(duplicated(T3$ID))
sum(duplicated(T4$ID))

data <- merge(subset(T3, TreatmentGroup == "Treatment"), T4, by = "ID")
nrow(data)

#data types to factors - data categories for Sex, ECOG PS and Neutropenia + GFR categories for simplification of data analysis
data$Sex <- factor(data$Sex, levels = c("Female", "Male"))
data$ECOG_PS <- factor(data$ECOG_PS)
data$Neutropenia <- factor(data$Neutropenia, labels = c("No", "Yes"))
data$GFRcat <- cut(data$GFR, c(0, 59, 89, Inf), labels = c("<60", "60-89", ">=90"))

#descriptive and univariable tests 
summary(data)
aggregate(cbind(Age, GFR) ~ Neutropenia, data = data, FUN = mean)
prop.table(table(data$Sex, data$Neutropenia), 1)
prop.table(table(data$ECOG_PS, data$Neutropenia), 1)
prop.table(table(data$GFRcat, data$Neutropenia), 1) #results of GFR proptable show that the patients with Neutropenia tend to have low GFR 

#does the predictor differ by Neutropenia (adverse effect)?
#does the age differ by Neutropenia (adverse effect)?
#rank-sum test to determine
wilcox.test(GFR ~ Neutropenia, data = data) #p-value=3.437e-08 == yes
wilcox.test(Age ~ Neutropenia, data = data) #p-value=0.476 == no   # CHANGED (comment only)
chisq.test(table(data$Sex, data$Neutropenia)) #p-value = 0.07027
chisq.test(table(data$ECOG_PS, data$Neutropenia)) #p-value = 0.9578

# do predictors differ by sex? (confounding check)
wilcox.test(GFR ~ Sex, data = data)
cor(data$Age, data$GFR)
 
## 3. Key plots
ggplot(data, aes(Neutropenia, GFR, fill = Neutropenia)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6) +
  geom_jitter(width = 0.1, alpha = 0.4) +
  facet_wrap(~ Sex) +
  labs(title = "GFR by neutropenia, stratified by sex", x = "Neutropenia") +
  theme(legend.position = "none")
 
ggplot(data, aes(GFRcat, fill = Neutropenia)) +
  geom_bar(position = "fill") +
  scale_y_continuous(labels = scales::percent) +
  labs(title = "Neutropenia by GFR category", x = "GFR", y = "Proportion", fill = "Neutropenia")
 
#Logistic regression
m <- glm(Neutropenia ~ I(GFR/10) + I(Age/10) + Sex + ECOG_PS, family = binomial, data = data)
summary(m)
OR <- exp(cbind(OR = coef(m), confint(m)))
round(OR, 2)
 
#does the effect of GFR differ by sex?
m_int <- update(m, . ~ . + I(GFR/10):Sex)
anova(m, m_int, test = "Chisq")
 
#model fit: vs null model + AUC
anova(update(m, . ~ 1), m, test = "Chisq")
p <- fitted(m); y <- m$y   # CHANGED: m$y is the outcome as 0/1 (data$Neutropenia is a factor)
(sum(rank(p)[y == 1]) - sum(y) * (sum(y) + 1) / 2) / (sum(y) * sum(1 - y))   # AUC
 
#Result plots
fp <- data.frame(var = c("GFR (+10)", "Age (+10 y)", "Male", "ECOG 1", "ECOG 2"),
                 OR = OR[-1, 1], lo = OR[-1, 2], hi = OR[-1, 3])
ggplot(fp, aes(OR, var)) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.2, orientation = "y") +
  geom_point(size = 3, colour = "red") +
  scale_x_log10() +
  labs(title = "Odds ratios (95% CI)", y = NULL)
 
grid <- expand.grid(GFR = 30:120, Sex = levels(data$Sex),
                    Age = median(data$Age), ECOG_PS = "0")
grid$risk <- predict(m, newdata = grid, type = "response")
ggplot(grid, aes(GFR, risk, colour = Sex)) +
  geom_line(linewidth = 1.2) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  labs(title = "Predicted risk of neutropenia", y = "Risk")