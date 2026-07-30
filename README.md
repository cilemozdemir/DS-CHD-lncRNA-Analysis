# Expression, Bioinformatic ceRNA Network, and Diagnostic Performance Analysis of lncRNAs in Down Syndrome with Congenital Heart Disease (DS-CHD)

This repository contains an end-to-end multi-language (R & Python) analysis pipeline to evaluate the expression levels, diagnostic potential, target gene networks, and functional pathways of long non-coding RNAs (**MALAT1**, **NEAT1**, and **LIPCAR**) in Down Syndrome patients with Congenital Heart Disease (DS-CHD) compared to Down Syndrome controls (DS-Control).

---

## 📌 Features & Analysis Workflow

1. **Statistical & Expression Analysis (`01_statistics_analysis.R`):**
   * **Normality Testing:** Evaluates distribution normality across the full dataset and within subgroups using the **Shapiro-Wilk test**.
   * **Demographic & Group Analyses:** Compares lncRNA expression levels across gender and disease status using the non-parametric **Wilcoxon Rank-Sum test** (Mann-Whitney U).
   * **High-Resolution Data Visualization:** Generates group-wise boxplots ($2^{-\Delta\Delta C_T}$) and multi-panel layouts using `ggplot2` and `ggpubr`.
   * **Diagnostic Biomarker Evaluation (ROC Analysis):** Computes individual lncRNA sensitivity, specificity, accuracy, and Area Under the Curve (AUC) with 95% CIs using `pROC`.
   * **Multivariable Logistic Regression:** Builds a combined diagnostic panel (`glm`) integrating MALAT1, NEAT1, and LIPCAR.

2. **ceRNA Network Reconstruction (`02_fetch_ceRNA_network.py`):**
   * Queries the **ENCORI (StarBase)** API to retrieve downstream target miRNAs for each lncRNA.
   * Filters candidate miRNAs targeting multiple lncRNAs and identifies shared mRNA targets to construct a competing endogenous RNA (**ceRNA**) network.
   * Exports interaction network edges (`ceRNA_network_edges.csv`) and target mRNA lists (`mrna_target_list.txt`).

3. **Functional Enrichment Analysis (`03_functional_enrichment.py`):**
   * Performs Gene Ontology (GO: Biological Process & Molecular Function) and KEGG pathway enrichment analyses on target mRNAs via the **Enrichr API** (`gseapy`).
   * Visualizes top enriched biological pathways with `-log10(Adjusted P-value)` barplots.

4. **Tissue Specificity Analysis (`04_tissue_enrichment_analysis.R`):**
   * Assesses target gene expression enrichment across human tissues using **GTEx** data via the `TissueEnrich` R package.
   * Highlights heart-specific tissue enrichment profiles to contextualize DS-CHD pathogenesis.

---
