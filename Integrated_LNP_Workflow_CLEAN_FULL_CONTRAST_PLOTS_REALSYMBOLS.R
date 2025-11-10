
# =====================================================================
# Integrated_LNP_Workflow_CLEAN_FULL_CONTRAST_PLOTS_REALSYMBOLS.R
# =====================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(dplyr)
  library(GA)
  library(ggplot2)
  library(pheatmap)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(readr)
})

set.seed(123)

# ---- Volcano thresholds (modificabili) ----
if (!exists("VOLC_FC")) VOLC_FC <- 1.0
if (!exists("VOLC_Q"))  VOLC_Q  <- 0.05

# ---- Carica pool di simboli reali dalla validazione ----
val_full_path <- "validation_results/GSE171110/DE_all_results.csv"
if (!file.exists(val_full_path)) {
  stop("Non trovo validation_results/GSE171110/DE_all_results.csv. Esegui prima lo script di validazione per generarlo.")
}
val_full <- readr::read_csv(val_full_path, show_col_types = FALSE)
if (!"gene" %in% names(val_full)) {
  if ("ID" %in% names(val_full)) val_full$gene <- val_full$ID else val_full$gene <- val_full[[1]]
}
gene_pool <- unique(na.omit(toupper(trimws(as.character(val_full$gene)))))

# ---------------------------------------------------------------------
# 1) SYNTHETIC RNA-SEQ
# ---------------------------------------------------------------------
n_genes   <- 20000
n_samples <- 10

expr_matrix <- matrix(rpois(n_genes * n_samples, lambda = 100), nrow = n_genes)
colnames(expr_matrix) <- paste0("sample", 1:n_samples)

# assegna simboli reali (campionamento senza rimpiazzamento)
if (length(gene_pool) < n_genes) {
  warning(sprintf("Gene pool (%d) < n_genes (%d). Userò campionamento CON rimpiazzamento.", length(gene_pool), n_genes))
  rownames(expr_matrix) <- sample(gene_pool, n_genes, replace = TRUE)
} else {
  rownames(expr_matrix) <- sample(gene_pool, n_genes, replace = FALSE)
}

group <- factor(c(rep("pre", 5), rep("post", 5)))
col_data <- data.frame(group = group, row.names = colnames(expr_matrix))

# aggiungi effetti sintetici coerenti
remaining_genes <- rownames(expr_matrix)
up_genes   <- sample(remaining_genes, 30)
down_genes <- sample(setdiff(remaining_genes, up_genes), 30)

expr_matrix[up_genes,   6:10] <- expr_matrix[up_genes,   6:10] + rpois(30 * 5, lambda = 50)
expr_matrix[down_genes, 6:10] <- pmax(0, expr_matrix[down_genes, 6:10] - rpois(30 * 5, lambda = 30))

# ---------------------------------------------------------------------
# 2) DESeq2: contrasto esplicito + export completo
# ---------------------------------------------------------------------
dds <- DESeqDataSetFromMatrix(countData = expr_matrix, colData = col_data, design = ~ group)
dds <- DESeq(dds, minReplicatesForReplace = Inf)
res <- results(dds, contrast = c("group","post","pre"))

res_df <- as.data.frame(res)
# qui i rownames sono già simboli HGNC (assegnati sopra)
res_df$gene <- toupper(rownames(res_df))
res_df <- res_df[, c("gene", setdiff(colnames(res_df), "gene"))]

write.csv(res_df, file = "DESeq2_all_results.csv", row.names = FALSE)
sig_res <- subset(res_df, !is.na(padj) & padj < 0.1 & abs(log2FoldChange) > 1)
write.csv(sig_res, file = "DESeq2_significant_genes.csv", row.names = FALSE)
cat(sprintf("[EXPORT] DESeq2_all_results.csv rows: %d\n", nrow(res_df)))

# MA-plot
png("DESeq2_MAplot.png", width = 1500, height = 1200, res = 150)
plotMA(res, ylim = c(-5,5), main = "DESeq2 MA-plot (post vs pre)")
dev.off()

# Volcano
volc <- res_df
volc$neglog10padj <- -log10(pmax(volc$padj, .Machine$double.xmin))
volc$signif <- with(volc, ifelse(abs(log2FoldChange) > VOLC_FC & padj < VOLC_Q, "significant", "ns"))
png("DESeq2_Volcano.png", width = 1500, height = 1200, res = 150)
print(
  ggplot(volc, aes(x = log2FoldChange, y = neglog10padj)) +
    geom_point(aes(shape = signif), alpha = 0.7) +
    geom_vline(xintercept = c(-VOLC_FC, VOLC_FC), linetype = "dashed") +
    geom_hline(yintercept = -log10(VOLC_Q), linetype = "dashed") +
    labs(title = "Volcano plot (post vs pre)",
         x = "log2FC (post/pre)", y = "-log10(FDR)") +
    theme_minimal(base_size = 14)
)
dev.off()

# ---------------------------------------------------------------------
# 3) (OPZIONALE) validazione con universo realistico
# ---------------------------------------------------------------------
val_script <- "validate_overlap_GSE171110_v6_FULL_universeFIX_PATCHED.R"
if (file.exists(val_script)) {
  cat("\n[INFO] Lancio la validazione con:", val_script, "\n")
  source(val_script)
} else {
  cat("\n[INFO] Script di validazione non trovato in working dir. Eseguilo manualmente dopo questo.\n")
}

cat("\n✅ DONE. Script con simboli reali eseguito.\n")
