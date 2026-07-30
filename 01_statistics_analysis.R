# ==============================================================================
# Statistical and Expression Analysis of lncRNAs (MALAT1, NEAT1, LIPCAR)
# Dataset: Down Syndrome with/without Congenital Heart Disease (DS-CHD vs DS-Control)
# ==============================================================================

# 1. Load Required Libraries
library(openxlsx)
library(ggplot2)
library(ggpubr)
library(dplyr)
library(pROC)

# Create an output directory for saving results
if (!dir.exists("results")) {
  dir.create("results")
}

# 2. Data Loading
data <- read.xlsx("data_sample.xlsx")
View(data)

# 3. Factorize Gender Variable (Mapped to 'gender')
data$gender <- factor(data$gender,
                      levels = c("F", "M"),
                      labels = c("Female", "Male"))

# ==============================================================================
# 3.1. Normality Testing (Shapiro-Wilk Test)
# ==============================================================================

# General Normality Check across the entire dataset
shapiro_malat  <- shapiro.test(data$malat)
shapiro_neat1  <- shapiro.test(data$neat1)
shapiro_lipcar <- shapiro.test(data$LIPCAR)

cat("--- Overall Normality Results (Shapiro-Wilk) ---\n")
print(shapiro_malat)
print(shapiro_neat1)
print(shapiro_lipcar)

# Normality Check Stratified by Disease Group (DS-CHD vs DS-Control)
normality_by_group <- data %>%
  group_by(group) %>%
  summarise(
    MALAT_Shapiro_p  = shapiro.test(malat[!is.na(malat)])$p.value,
    NEAT1_Shapiro_p  = shapiro.test(neat1[!is.na(neat1)])$p.value,
    LIPCAR_Shapiro_p = shapiro.test(LIPCAR[!is.na(LIPCAR)])$p.value
  )

cat("\n--- Normality Results Stratified by Disease Group (p-values) ---\n")
print(normality_by_group)

# Save Normality Test Results
write.csv(normality_by_group, "results/normality_test_results.csv", row.names = FALSE)

# Normality Check Stratified by Gender
normality_by_gender <- data %>%
  group_by(gender) %>%
  summarise(
    MALAT_Shapiro_p  = shapiro.test(malat[!is.na(malat)])$p.value,
    NEAT1_Shapiro_p  = shapiro.test(neat1[!is.na(neat1)])$p.value,
    LIPCAR_Shapiro_p = shapiro.test(LIPCAR[!is.na(LIPCAR)])$p.value
  )

cat("\n--- Normality Results Stratified by Gender (p-values) ---\n")
print(normality_by_gender)

# ==============================================================================
# 4. Gender-based Expression Analysis (Wilcoxon Rank-Sum Test)
# ==============================================================================
wilcox.test(malat ~ gender, data = data, na.action = na.omit)
wilcox.test(neat1 ~ gender, data = data, na.action = na.omit)
wilcox.test(LIPCAR ~ gender, data = data, na.action = na.omit)

# Summary statistics by gender
gender_summary <- data %>%
  group_by(gender) %>%
  summarise(
    MALAT_median  = median(malat, na.rm = TRUE),
    MALAT_IQR     = IQR(malat, na.rm = TRUE),
    NEAT_median   = median(neat1, na.rm = TRUE),
    NEAT_IQR      = IQR(neat1, na.rm = TRUE),
    LIPCAR_median = median(LIPCAR, na.rm = TRUE),
    LIPCAR_IQR    = IQR(LIPCAR, na.rm = TRUE)
  )
print(gender_summary)

# Save Gender Summary Statistics
write.csv(gender_summary, "results/gender_summary_statistics.csv", row.names = FALSE)

# ==============================================================================
# 5. Group-based Expression Analyses & Boxplots (DS-CHD vs DS-Control)
# ==============================================================================

# ------------------------------------------------------------------------------
# 5.1. MALAT1 Analysis & Visualization
# ------------------------------------------------------------------------------
expression_data <- data[!is.na(data$malat), ]
case    <- subset(expression_data, group == 1)
control <- subset(expression_data, group == 2)

summary(case$malat)
summary(control$malat)
wilcox.test(case$malat, control$malat)

p_malat <- ggplot(expression_data, aes(x = factor(group), y = malat, fill = factor(group))) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  labs(x = "", 
       y = expression(atop(bold("MALAT1 Relative Expression"), 
                           bold(group("(", 2^{-Delta*Delta*C[T]}, ")"))))) +
  scale_fill_manual(values = c("1" = "#D55E00", "2" = "#999999"),
                    labels = c("1" = "DS-CHD", "2" = "DS-Control"),
                    name = "Group") +
  scale_x_discrete(labels = c("1" = "DS-CHD (n=13)", "2" = "DS-Control (n=33)")) +
  coord_cartesian(ylim = c(0, 20)) +
  annotate("text", x = 1.5, y = 18, label = "italic(p) == 0.416", size = 5, parse = TRUE) +
  theme_minimal() +
  theme(axis.text.y = element_text(size = 10),
        axis.text.x = element_text(size = 12),
        axis.title.y = element_text(size = 14, vjust = 1.5))

print(p_malat)
ggsave("results/boxplot_MALAT1.png", plot = p_malat, width = 6, height = 5, dpi = 300)

# ------------------------------------------------------------------------------
# 5.2. NEAT1 Analysis & Visualization
# ------------------------------------------------------------------------------
expression_data <- data[!is.na(data$neat1), ]
case    <- subset(expression_data, group == 1)
control <- subset(expression_data, group == 2)

summary(case$neat1)
summary(control$neat1)
wilcox.test(case$neat1, control$neat1)

p_neat1 <- ggplot(expression_data, aes(x = factor(group), y = neat1, fill = factor(group))) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  labs(x = "", 
       y = expression(atop(bold("NEAT1 Relative Expression"), 
                           bold(group("(", 2^{-Delta*Delta*C[T]}, ")"))))) +
  scale_fill_manual(values = c("1" = "#D55E00", "2" = "#999999"),
                    labels = c("1" = "DS-CHD", "2" = "DS-Control"),
                    name = "Group") +
  scale_x_discrete(labels = c("1" = "DS-CHD (n=13)", "2" = "DS-Control (n=33)")) +
  coord_cartesian(ylim = c(0, 10)) +
  annotate("text", x = 1.5, y = 9, label = "italic(p) == 0.249", size = 5, parse = TRUE) +
  theme_minimal() +
  theme(axis.text.y = element_text(size = 10),
        axis.text.x = element_text(size = 12),
        axis.title.y = element_text(size = 14, vjust = 1.5))

print(p_neat1)
ggsave("results/boxplot_NEAT1.png", plot = p_neat1, width = 6, height = 5, dpi = 300)

# ------------------------------------------------------------------------------
# 5.3. LIPCAR Analysis & Visualization
# ------------------------------------------------------------------------------
expression_data <- data[!is.na(data$LIPCAR), ]
case    <- subset(expression_data, group == 1)
control <- subset(expression_data, group == 2)

summary(case$LIPCAR)
summary(control$LIPCAR)
wilcox.test(case$LIPCAR, control$LIPCAR)

p_lipcar <- ggplot(expression_data, aes(x = factor(group), y = LIPCAR, fill = factor(group))) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  labs(x = "", 
       y = expression(atop(bold("LIPCAR Relative Expression"), 
                           bold(group("(", 2^{-Delta*Delta*C[T]}, ")"))))) +
  scale_fill_manual(values = c("1" = "#D55E00", "2" = "#999999"),
                    labels = c("1" = "DS-CHD", "2" = "DS-Control"),
                    name = "Group") +
  scale_x_discrete(labels = c("1" = "DS-CHD (n=13)", "2" = "DS-Control (n=33)")) +
  coord_cartesian(ylim = c(0, 15)) +
  annotate("text", x = 1.5, y = 13, label = "italic(p) == 0.032", size = 5, parse = TRUE) +
  theme_minimal() +
  theme(axis.text.y = element_text(size = 10),
        axis.text.x = element_text(size = 12),
        axis.title.y = element_text(size = 14, vjust = 1.5))

print(p_lipcar)
ggsave("results/boxplot_LIPCAR.png", plot = p_lipcar, width = 6, height = 5, dpi = 300)

# Combined Multi-panel Boxplot
combined_boxplots <- ggarrange(p_malat, p_neat1, p_lipcar, 
                               ncol = 3, nrow = 1, 
                               common.legend = TRUE, legend = "bottom")
ggsave("results/combined_boxplots.png", plot = combined_boxplots, width = 14, height = 5, dpi = 300)

# ==============================================================================
# 6. Receiver Operating Characteristic (ROC) Curve Analysis
# ==============================================================================

# Create binary response variable (DS-CHD = 1, Control = 0)
data$group_binary <- ifelse(data$group == 1, 1, 0)

# Filter complete cases for the multivariate model
analysis_df_clean <- na.omit(data[, c("group_binary", "malat", "neat1", "LIPCAR")])

# Individual ROC curves
roc_malat  <- roc(analysis_df_clean$group_binary, analysis_df_clean$malat, ci = TRUE)
roc_neat1  <- roc(analysis_df_clean$group_binary, analysis_df_clean$neat1, ci = TRUE)
roc_lipcar <- roc(analysis_df_clean$group_binary, analysis_df_clean$LIPCAR, ci = TRUE)

# Plot and Save Individual ROC Curves
png("results/roc_curves_single_markers.png", width = 2000, height = 1800, res = 300)
plot(roc_lipcar, col = "#CC79A7", lwd = 3, legacy.axes = TRUE,
     main = "ROC Curve Analysis for lncRNAs",
     xlab = "1 - Specificity", ylab = "Sensitivity")
plot(roc_malat, col = "#E69F00", lwd = 3, add = TRUE)
plot(roc_neat1, col = "#56B4E9", lwd = 3, add = TRUE)
abline(a = 0, b = 1, lty = 2, col = "gray")

legend("bottomright", 
       legend = c(paste0("LIPCAR AUC: ", round(auc(roc_lipcar), 3)),
                  paste0("MALAT1 AUC: ", round(auc(roc_malat), 3)),
                  paste0("NEAT1 AUC: ", round(auc(roc_neat1), 3))),
       col = c("#CC79A7", "#E69F00", "#56B4E9"), lwd = 3, bty = "n", cex = 0.8)
dev.off()

# Multivariable Binary Logistic Regression Model
combined_model <- glm(group_binary ~ malat + neat1 + LIPCAR,
                      data = analysis_df_clean, family = binomial)

analysis_df_clean$prob_combined <- predict(combined_model, type = "response")
roc_combined <- roc(analysis_df_clean$group_binary, analysis_df_clean$prob_combined, ci = TRUE)

# Plot and Save Combined Model ROC Curve
png("results/roc_curves_combined_model.png", width = 2000, height = 1800, res = 300)
plot(roc_combined, col = "darkred", lwd = 4, legacy.axes = TRUE,
     main = "Diagnostic Performance: Combined vs Single Marker",
     xlab = "1 - Specificity", ylab = "Sensitivity")
plot(roc_lipcar, col = "#CC79A7", lwd = 2, add = TRUE, lty = 2)
abline(0, 1, lty = 2, col = "gray")

legend("bottomright", 
       legend = c(paste("Combined Panel (AUC:", round(auc(roc_combined), 3), ")"),
                  paste("LIPCAR (AUC:", round(auc(roc_lipcar), 3), ")")),
       col = c("darkred", "#CC79A7"), lwd = c(4, 2), bty = "n")
dev.off()

# ==============================================================================
# 7. Summary Performance Metrics Table Generation
# ==============================================================================

get_stats <- function(predictor, response, name) {
  roc_obj <- roc(response, predictor, quiet = TRUE)
  best <- coords(roc_obj, "best", 
                 ret = c("threshold", "specificity", "sensitivity", "accuracy"),
                 transpose = FALSE)
  
  data.frame(
    "Marker"          = name,
    "Threshold"       = round(best$threshold, 3),
    "Sensitivity (%)" = round(best$sensitivity * 100, 1),
    "Specificity (%)" = round(best$specificity * 100, 1),
    "Accuracy (%)"    = round(best$accuracy * 100, 1),
    "AUC (95% CI)"    = paste0(round(auc(roc_obj), 3), " (", 
                               round(ci.auc(roc_obj)[1], 3), "-", 
                               round(ci.auc(roc_obj)[3], 3), ")"),
    check.names = FALSE
  )
}

final_table <- rbind(
  get_stats(analysis_df_clean$malat, analysis_df_clean$group_binary, "MALAT1"),
  get_stats(analysis_df_clean$neat1, analysis_df_clean$group_binary, "NEAT1"),
  get_stats(analysis_df_clean$LIPCAR, analysis_df_clean$group_binary, "LIPCAR"),
  get_stats(analysis_df_clean$prob_combined, analysis_df_clean$group_binary, "Combined Model")
)

print(final_table)

# Save Final Performance Metrics Table
write.csv(final_table, "results/roc_performance_metrics.csv", row.names = FALSE)

cat("\n[INFO] Analysis complete! All output tables and high-resolution plots have been saved to the 'results/' directory.\n")