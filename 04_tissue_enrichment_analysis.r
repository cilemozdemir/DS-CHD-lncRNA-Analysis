suppressPackageStartupMessages({
  library(TissueEnrich)
  library(GSEABase)
  library(ggplot2)
})

# 1. Load target gene list
if (!file.exists("mrna_target_list.txt")) {
  stop("Error: 'mrna_target_list.txt' not found in current directory.")
}

gene_list <- readLines("mrna_target_list.txt", warn = FALSE)
gene_list <- unique(trimws(gene_list))
gene_list <- gene_list[gene_list != "" & !grepl("^source", gene_list)]

cat(paste0("Loaded ", length(gene_list), " target genes.\n"))

# 2. Build GeneSet object
gs <- GeneSet(
  geneIds = gene_list, 
  organism = "Homo Sapiens", 
  geneIdType = SymbolIdentifier()
)

# 3. Calculate GTEx Tissue Specificity
cat("Running TissueEnrich on GTEx dataset...\n")
te_output <- teEnrichment(
  inputGenes = gs, 
  rnaSeqDataset = 2, 
  tissueSpecificGeneType = 1
)

# 4. Extract results matrix to dataframe
se_results <- te_output[[1]]
enrichment_df <- as.data.frame(assay(se_results))
colnames(enrichment_df) <- colData(se_results)[, 1]
enrichment_df$Tissue <- rowData(se_results)[, 1]

# Convert columns to numeric
enrichment_df$fold.change <- as.numeric(as.character(enrichment_df$fold.change))
enrichment_df$Log10PValue <- as.numeric(as.character(enrichment_df$Log10PValue))

# Sort by Fold Change
enrichment_df <- enrichment_df[order(-enrichment_df$fold.change), ]

# Save full results to CSV
write.csv(enrichment_df, "gtex_tissue_enrichment_results.csv", row.names = FALSE)
cat("Full results saved to 'gtex_tissue_enrichment_results.csv'\n")

# 5. Generate Fold Change Plot (Heart tissues highlighted in red)
p <- ggplot(enrichment_df, aes(x = reorder(Tissue, fold.change), y = fold.change)) +
  geom_bar(
    stat = "identity", 
    fill = ifelse(grepl("Heart", enrichment_df$Tissue, ignore.case = TRUE), "#e74c3c", "#34495e")
  ) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "#c0392b", alpha = 0.7) +
  coord_flip() +
  labs(
    x = "GTEx Tissue Type", 
    y = "Fold Change", 
    title = "Tissue Specificity Fold Change of Target Genes"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    axis.text.y = element_text(size = 9, color = "black")
  )

ggsave("gtex_tissue_fold_change.png", plot = p, width = 8, height = 7, dpi = 300)
cat("Plot successfully saved to 'gtex_tissue_fold_change.png'\n")