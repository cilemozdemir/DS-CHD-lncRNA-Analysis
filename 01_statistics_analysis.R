# ==============================================================================
# Circulating lncRNAs (LIPCAR, NEAT1, MALAT1) in children with Down syndrome
# DS-CHD (septal defect) vs DS-Control: exploratory case-control analysis
# 
#
#
#   * the number of valid measurements is reported for every analysis (available-case)
#   * missing-data checks (by group and by sex)
#   * Table 1 uses Fisher's exact test for sex; age computed from years + months
#   * sex sensitivity analyses for all lncRNAs (controls only, females only,
#     sex-stratified permutation test, Firth logistic regression +/- sex, age)
#   * correlations with age and natriuretic peptide (PNP) when available
#   * ROC: available-case AND complete-case, bootstrap CIs, combined model on
#     log10 scale, optimism-corrected AUC and leave-one-out cross-validation
#   * figures: individual points, log scale, sex-coded, n = enrolled
#   * all p-values / n are computed, never typed by hand
# ==============================================================================

# 1. Libraries ------------------------------------------------------------------
# install.packages(c("openxlsx","dplyr","ggplot2","ggpubr","pROC","logistf"))
library(openxlsx)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(pROC)
library(logistf)     # Firth penalised logistic regression

set.seed(2026)
if (!dir.exists("results")) dir.create("results")
n_boot <- 5000       # bootstrap resamples for AUC confidence intervals
n_opt  <- 2000       # bootstrap resamples for optimism correction
n_perm <- 20000      # permutations for the sex-stratified test

# 2. Data -----------------------------------------------------------------------
# Expected columns: group (1 = DS-CHD, 2 = DS-Control), malat, neat1, LIPCAR,
# gender (F/M; Turkish K/E is recoded), optional: age (text such as "7 yaş 10 ay"
# or numeric years) and PNP.
data <- read.xlsx("data_sample.xlsx")
names(data) <- sub("^cinsiyet$", "gender", sub("^yas$", "age", names(data)))

data$gender <- toupper(trimws(as.character(data$gender)))
data$gender <- recode(data$gender, "K" = "F", "E" = "M")
data$gender <- factor(data$gender, levels = c("F", "M"), labels = c("Female", "Male"))

data$case <- ifelse(data$group == 1, 1, 0)                 # DS-CHD = 1
data$grp  <- factor(data$case, levels = c(0, 1), labels = c("DS-Control", "DS-CHD"))

parse_age <- function(x) {
  if (is.numeric(x)) return(x)
  x <- tolower(as.character(x))
  yrs <- ifelse(grepl("[0-9]\\s*y", x), as.numeric(sub(".*?([0-9]+)\\s*y.*", "\\1", x)), 0)
  mon <- ifelse(grepl("[0-9]\\s*ay", x), as.numeric(sub(".*?([0-9]+)\\s*ay.*", "\\1", x)), 0)
  yrs + mon / 12
}
has_age <- "age" %in% names(data)
has_pnp <- "PNP" %in% names(data)
if (has_age) data$age_y <- parse_age(data$age)

markers <- c(MALAT1 = "malat", NEAT1 = "neat1", LIPCAR = "LIPCAR")
n_enrolled <- table(data$grp)
cat("Enrolled: DS-CHD =", n_enrolled["DS-CHD"], "| DS-Control =", n_enrolled["DS-Control"], "\n")

# helpers -----------------------------------------------------------------------
med_iqr <- function(x) sprintf("%.3f (%.3f)", median(x, na.rm = TRUE), IQR(x, na.rm = TRUE))
wt <- function(x, g) suppressWarnings(wilcox.test(x ~ g))$p.value   # default R behaviour

# 3. Valid measurements and missing data -----------------------------------------
valid_n <- do.call(rbind, lapply(names(markers), function(m) {
  v <- markers[[m]]
  miss <- is.na(data[[v]])
  data.frame(
    lncRNA = m,
    n_CHD = sum(!miss & data$case == 1), n_Control = sum(!miss & data$case == 0),
    missing_CHD = sum(miss & data$case == 1), missing_Control = sum(miss & data$case == 0),
    fisher_p_group = fisher.test(table(miss, data$case))$p.value,
    fisher_p_sex   = fisher.test(table(miss, data$gender))$p.value)
}))
complete_idx <- complete.cases(data[, unname(markers)])
cat("\n--- Valid measurements per lncRNA ---\n"); print(valid_n)
cat("Complete cases for all three lncRNAs: CHD =", sum(complete_idx & data$case == 1),
    "| Control =", sum(complete_idx & data$case == 0), "\n")
write.csv(valid_n, "results/valid_measurements.csv", row.names = FALSE)

# 4. Table 1: demographics -------------------------------------------------------
sex_tab <- table(data$grp, data$gender)
table1 <- data.frame(
  Variable = c("Female, n (%)", "Male, n (%)"),
  DS_CHD = sprintf("%d (%.1f)", sex_tab["DS-CHD", ], 100 * sex_tab["DS-CHD", ] / sum(sex_tab["DS-CHD", ])),
  DS_Control = sprintf("%d (%.1f)", sex_tab["DS-Control", ], 100 * sex_tab["DS-Control", ] / sum(sex_tab["DS-Control", ])),
  p = c(sprintf("%.4f (Fisher)", fisher.test(sex_tab)$p.value), ""))
if (has_age) table1 <- rbind(data.frame(Variable = "Age, years, median (IQR)",
                                        DS_CHD = med_iqr(data$age_y[data$case == 1]), DS_Control = med_iqr(data$age_y[data$case == 0]),
                                        p = sprintf("%.3f (Mann-Whitney)", wt(data$age_y, data$grp))), table1)
if (has_pnp) table1 <- rbind(table1, data.frame(Variable = "PNP, median (IQR)",
                                                DS_CHD = paste0(med_iqr(data$PNP[data$case == 1]), "; n=", sum(!is.na(data$PNP[data$case == 1]))),
                                                DS_Control = paste0(med_iqr(data$PNP[data$case == 0]), "; n=", sum(!is.na(data$PNP[data$case == 0]))),
                                                p = sprintf("%.3f (Mann-Whitney)", wt(data$PNP, data$grp))))
cat("\n--- Table 1 ---\n"); print(table1)
write.csv(table1, "results/table1_demographics.csv", row.names = FALSE)

# 5. Normality (descriptive; justifies non-parametric tests) ---------------------
normality <- data %>% group_by(grp) %>% summarise(across(all_of(unname(markers)),
                                                         ~ if (sum(!is.na(.x)) >= 3) shapiro.test(.x[!is.na(.x)])$p.value else NA_real_, .names = "{.col}_Shapiro_p"))
print(normality); write.csv(normality, "results/normality_test_results.csv", row.names = FALSE)

# 6. Table 2: group comparison (available cases, Mann-Whitney) -------------------
table2 <- do.call(rbind, lapply(names(markers), function(m) {
  x <- data[[markers[[m]]]]; d <- !is.na(x)
  data.frame(lncRNA = m,
             n_CHD = sum(d & data$case == 1), `DS-CHD median (IQR)` = med_iqr(x[data$case == 1]),
             n_Control = sum(d & data$case == 0), `DS-Control median (IQR)` = med_iqr(x[data$case == 0]),
             p = round(wt(x[d], data$grp[d]), 3), check.names = FALSE)
}))
cat("\n--- Table 2 ---\n"); print(table2)
write.csv(table2, "results/table2_group_comparison.csv", row.names = FALSE)

# 7. Sex and age sensitivity analyses ---------------------------------------------
# 7.1 Sex effect on each lncRNA: whole cohort, controls only, females only
sex_effects <- do.call(rbind, lapply(names(markers), function(m) {
  x <- data[[markers[[m]]]]
  ctrl <- data$case == 0 & !is.na(x); fem <- data$gender == "Female" & !is.na(x)
  data.frame(lncRNA = m,
             sex_all_p      = wt(x[!is.na(x)], data$gender[!is.na(x)]),
             sex_controls_p = wt(x[ctrl], data$gender[ctrl]),
             male_med_all = median(x[data$gender == "Male"], na.rm = TRUE),
             female_med_all = median(x[data$gender == "Female"], na.rm = TRUE),
             CHD_vs_Ctrl_females_p = wt(x[fem], data$grp[fem]),
             CHD_females_median = median(x[fem & data$case == 1]), Control_females_median = median(x[fem & data$case == 0]))
}))
cat("\n--- Sex effects (all / controls only / females only) ---\n"); print(sex_effects)
write.csv(sex_effects, "results/sex_sensitivity_lncRNAs.csv", row.names = FALSE)

# 7.2 Sex-stratified permutation test (within-sex ranks; case labels permuted within sex)
strat_perm <- function(x, case, sex, B = n_perm) {
  ok <- !is.na(x); x <- x[ok]; case <- case[ok]; sex <- sex[ok]
  r <- ave(x, sex, FUN = rank)
  obs <- sum(r * case)
  perm <- replicate(B, { cp <- ave(case, sex, FUN = function(z) z[sample.int(length(z))]); sum(r * cp) })
  c(statistic = obs, p = (sum(abs(perm - mean(perm)) >= abs(obs - mean(perm))) + 1) / (B + 1))
}
perm_res <- t(sapply(markers, function(v) strat_perm(data[[v]], data$case, data$gender)))
cat("\n--- Sex-stratified permutation test ---\n"); print(perm_res)
write.csv(perm_res, "results/stratified_permutation.csv")

# 7.3 Firth logistic regression for LIPCAR (OR per 1 SD of log10 LIPCAR)
lip <- data[!is.na(data$LIPCAR), ]
lip$zL <- as.numeric(scale(log10(lip$LIPCAR)))
firth_row <- function(formula, label) {
  f <- logistf(formula, data = lip)
  i <- which(names(f$coefficients) == "zL")
  data.frame(Model = label, n_CHD = sum(lip$case == 1), n_Control = sum(lip$case == 0),
             OR = exp(f$coefficients[i]), CI_low = exp(f$ci.lower[i]), CI_high = exp(f$ci.upper[i]),
             p = f$prob[i], row.names = NULL)
}
firth_tab <- firth_row(case ~ zL, "Unadjusted")
firth_tab <- rbind(firth_tab, firth_row(case ~ zL + gender, "+ sex"))
if (has_age) firth_tab <- rbind(firth_tab, firth_row(case ~ zL + gender + age_y, "+ sex + age"))
cat("\n--- Firth logistic regression, LIPCAR ---\n"); print(firth_tab)
write.csv(firth_tab, "results/firth_lipcar.csv", row.names = FALSE)

# 7.4 Females-only AUC for LIPCAR
fem <- data[data$gender == "Female" & !is.na(data$LIPCAR), ]
roc_fem <- roc(fem$case, fem$LIPCAR, levels = c(0, 1), direction = "<", quiet = TRUE)
cat("\nLIPCAR AUC, females only:", round(auc(roc_fem), 3), " (n CHD =", sum(fem$case == 1),
    ", n Control =", sum(fem$case == 0), ")\n")

# 7.5 Correlations with age and natriuretic peptide
cor_one <- function(x, y) { ok <- complete.cases(x, y)
if (sum(ok) < 4) return(c(rho = NA, p = NA, n = sum(ok)))
ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman")); c(rho = unname(ct$estimate), p = ct$p.value, n = sum(ok)) }
cors <- list()
for (m in names(markers)) {
  x <- data[[markers[[m]]]]
  if (has_age) { cors[[paste(m, "age, all")]] <- cor_one(x, data$age_y)
  cors[[paste(m, "age, DS-CHD")]] <- cor_one(x[data$case == 1], data$age_y[data$case == 1]) }
  if (has_pnp) { cors[[paste(m, "PNP, all")]] <- cor_one(x, data$PNP)
  cors[[paste(m, "PNP, DS-CHD")]] <- cor_one(x[data$case == 1], data$PNP[data$case == 1]) }
}
if (length(cors)) { cor_tab <- as.data.frame(do.call(rbind, cors)); cat("\n--- Spearman correlations ---\n"); print(cor_tab)
write.csv(cor_tab, "results/spearman_correlations.csv") }

# 8. ROC analysis ----------------------------------------------------------------
# higher expression is taken as predictive of DS-CHD (direction "<"); AUC < 0.5
# therefore means higher values in controls.
mk_roc <- function(resp, pred) roc(resp, pred, levels = c(0, 1), direction = "<", quiet = TRUE)
boot_ci <- function(r) as.numeric(ci.auc(r, method = "bootstrap", boot.n = n_boot, boot.stratified = TRUE,
                                         progress = "none"))[c(1, 3)]
youden <- function(r) {
  b <- coords(r, "best", best.method = "youden", ret = c("threshold", "sensitivity", "specificity"), transpose = FALSE)
  b[1, ]
}
roc_row <- function(r, label, nc, nk, cutoff = TRUE) {
  ci <- boot_ci(r); y <- if (cutoff) youden(r) else NULL
  data.frame(Marker = label, n_CHD = nc, n_Control = nk,
             AUC_95CI = sprintf("%.2f (%.2f-%.2f)", as.numeric(auc(r)), ci[1], ci[2]),
             Cutoff = if (cutoff) round(y$threshold, 3) else NA,
             Sens_pct = if (cutoff) round(100 * y$sensitivity, 1) else NA,
             Spec_pct = if (cutoff) round(100 * y$specificity, 1) else NA)
}

# 8.1 Available-case ROC per marker
roc_avail <- lapply(markers, function(v) { d <- data[!is.na(data[[v]]), ]; list(roc = mk_roc(d$case, d[[v]]), d = d) })
tab_avail <- do.call(rbind, lapply(names(markers), function(m) {
  o <- roc_avail[[m]]
  roc_row(o$roc, m, sum(o$d$case == 1), sum(o$d$case == 0), cutoff = as.numeric(auc(o$roc)) > 0.5) }))
tab_avail$Set <- "Available cases"

# 8.2 Complete-case ROC and combined model (log10 scale)
cc <- data[complete_idx, ]
cc$lmalat <- log10(cc$malat); cc$lneat1 <- log10(cc$neat1); cc$llipcar <- log10(cc$LIPCAR)
n1 <- sum(cc$case == 1); n0 <- sum(cc$case == 0)
cat("\nComplete cases:", n1, "DS-CHD /", n0, "DS-Control; events per variable =", round(n1 / 3, 1), "\n")

roc_cc <- lapply(markers, function(v) mk_roc(cc$case, cc[[v]]))
tab_cc <- do.call(rbind, lapply(names(markers), function(m)
  roc_row(roc_cc[[m]], m, n1, n0, cutoff = as.numeric(auc(roc_cc[[m]])) > 0.5)))
tab_cc$Set <- "Complete cases"

fit_glm <- function(d) suppressWarnings(glm(case ~ lmalat + lneat1 + llipcar, data = d, family = binomial))
lp <- function(fit, d) as.numeric(predict(fit, newdata = d, type = "link"))
full_fit <- fit_glm(cc)
cc$score <- lp(full_fit, cc)
roc_comb <- mk_roc(cc$case, cc$score)
app_auc <- as.numeric(auc(roc_comb))

# bootstrap optimism correction (Steyerberg et al. 2001)
opt <- replicate(n_opt, {
  i <- c(sample(which(cc$case == 1), replace = TRUE), sample(which(cc$case == 0), replace = TRUE))
  db <- cc[i, ]; fb <- fit_glm(db)
  as.numeric(auc(mk_roc(db$case, lp(fb, db)))) - as.numeric(auc(mk_roc(cc$case, lp(fb, cc))))
})
opt_auc <- app_auc - mean(opt)

# leave-one-out cross-validation
loo <- sapply(seq_len(nrow(cc)), function(i) lp(fit_glm(cc[-i, ]), cc[i, , drop = FALSE]))
cc$loo <- loo
roc_loo <- mk_roc(cc$case, cc$loo)

tab_comb <- rbind(
  { r <- roc_row(roc_comb, "Combined model, apparent", n1, n0, cutoff = TRUE); r },
  data.frame(Marker = "Combined model, optimism-corrected", n_CHD = n1, n_Control = n0,
             AUC_95CI = sprintf("%.2f", opt_auc), Cutoff = NA, Sens_pct = NA, Spec_pct = NA),
  { r <- roc_row(roc_loo, "Combined model, leave-one-out", n1, n0, cutoff = FALSE); r })
tab_comb$Set <- "Complete cases"

table4 <- rbind(tab_avail, tab_cc, tab_comb)
cat("\n--- Table 4 (cut-offs maximise Youden in the same data: optimistic) ---\n"); print(table4)
write.csv(table4, "results/table4_roc_performance.csv", row.names = FALSE)

# 9. Figures -----------------------------------------------------------------------
pal_sex <- c(Female = "#1f77b4", Male = "#d62728")
pt_shape <- c(Female = 21, Male = 24)
x_lab <- c(`DS-Control` = paste0("DS-Control\n(n=", n_enrolled["DS-Control"], ")"),
           `DS-CHD`     = paste0("DS-CHD\n(n=", n_enrolled["DS-CHD"], ")"))

marker_plot <- function(m, panel, first = FALSE) {
  v <- markers[[m]]; d <- data[!is.na(data[[v]]), ]
  p <- wt(d[[v]], d$grp)
  ggplot(d, aes(grp, .data[[v]])) +
    geom_boxplot(outlier.shape = NA, width = 0.5, fill = NA, colour = "black") +
    geom_jitter(aes(shape = gender, fill = gender), width = 0.14, height = 0, size = 2.2, stroke = 0.3, colour = "black") +
    scale_shape_manual(values = pt_shape, name = "Sex") + scale_fill_manual(values = pal_sex, name = "Sex") +
    scale_y_log10() + scale_x_discrete(labels = x_lab) +
    labs(title = sprintf("(%s) %s   p = %.3f", panel, m, p), x = NULL,
         y = if (first) "Relative expression (log scale)" else NULL) +
    theme_classic(base_size = 10) + theme(plot.title = element_text(size = 10))
}
fig1 <- ggarrange(marker_plot("MALAT1", "a", TRUE), marker_plot("NEAT1", "b"), marker_plot("LIPCAR", "c"),
                  ncol = 3, common.legend = TRUE, legend = "bottom")
ggsave("results/Figure1_expression.png", fig1, width = 9.2, height = 3.8, dpi = 300)

roc_df <- function(r, lab) data.frame(fpr = 1 - r$specificities, tpr = r$sensitivities, curve = lab)
a_df <- do.call(rbind, lapply(names(markers), function(m)
  roc_df(roc_avail[[m]]$roc, sprintf("%s (AUC %.2f)", m, as.numeric(auc(roc_avail[[m]]$roc))))))
b_df <- rbind(roc_df(roc_comb, sprintf("Combined, apparent (AUC %.2f)", app_auc)),
              roc_df(roc_loo,  sprintf("Combined, leave-one-out (AUC %.2f)", as.numeric(auc(roc_loo)))),
              roc_df(roc_cc$LIPCAR, sprintf("LIPCAR alone (AUC %.2f)", as.numeric(auc(roc_cc$LIPCAR)))))
roc_plot <- function(df, title) ggplot(df, aes(fpr, tpr, colour = curve, linetype = curve)) +
  geom_step(linewidth = 0.8) + geom_abline(slope = 1, intercept = 0, linetype = "dotted") +
  coord_equal() + labs(title = title, x = "1 - Specificity", y = "Sensitivity", colour = NULL, linetype = NULL) +
  theme_classic(base_size = 10) + theme(legend.position = c(0.97, 0.03), legend.justification = c(1, 0),
                                        legend.text = element_text(size = 7.5), plot.title = element_text(size = 9))
fig2 <- ggarrange(roc_plot(a_df, "(a) Individual lncRNAs (available cases)"),
                  roc_plot(b_df, sprintf("(b) Complete cases (%d DS-CHD / %d DS-Control)", n1, n0)), ncol = 2)
ggsave("results/Figure2_ROC.png", fig2, width = 8.4, height = 4, dpi = 300)

# 10. Session info for reproducibility ------------------------------------------------
writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt")
cat("\n[INFO] Done. Tables (.csv) and figures (.png) are in 'results/'.\n")
