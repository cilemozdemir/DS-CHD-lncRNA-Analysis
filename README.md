# Expression and Diagnostic Performance Analysis of lncRNAs in Down Syndrome with Congenital Heart Disease (DS-CHD)

This repository contains an end-to-end statistical analysis pipeline written in R to evaluate the relative expression levels and diagnostic potential of long non-coding RNAs (**MALAT1**, **NEAT1**, and **LIPCAR**) in Down Syndrome patients with Congenital Heart Disease (DS-CHD) compared to Down Syndrome controls (DS-Control).

---

## 📌 Features & Analysis Workflow

1. **Normality Testing:** Evaluates distribution normality across the full dataset and within subgroups using the **Shapiro-Wilk test**.
2. **Demographic & Group Analyses:** Compares lncRNA expression levels across gender and disease status using the non-parametric **Wilcoxon Rank-Sum test** (Mann-Whitney U).
3. **High-Resolution Data Visualization:** Generates group-wise boxplots with expression values ($2^{-\Delta\Delta C_T}$) and combines them into multi-panel layouts using `ggplot2` and `ggpubr`.
4. **Diagnostic Biomarker Evaluation (ROC Analysis):** Evaluates individual lncRNA sensitivity, specificity, accuracy, and Area Under the Curve (AUC) with 95% Confidence Intervals using `pROC`.
5. **Multivariable Logistic Regression:** Builds a combined diagnostic panel (`glm`) integrating MALAT1, NEAT1, and LIPCAR to assess synergistic predictive accuracy.
6. **Automated Output Generation:** Automatically saves all calculated tables as `.csv` files and generates publication-ready 300 DPI figures in the `results/` directory.