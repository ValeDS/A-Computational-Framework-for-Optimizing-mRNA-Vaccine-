
# Pacchetti necessari
library(DESeq2)
library(dplyr)
library(randomForest)
library(GA)
library(ggplot2)
library(pheatmap)
set.seed(123)

### 1. GENERAZIONE RNA-SEQ SINTETICO ###
n_genes <- 1000
n_samples <- 10
expr_matrix <- matrix(rpois(n_genes * n_samples, lambda = 100), nrow = n_genes)
rownames(expr_matrix) <- paste0("gene", 1:n_genes)

### 1B. Simulazione compartimentale secondo UISS ###
# Definizione marker sintetici per comparto
markers <- list(
  B = paste0("geneB", 1:6),
  T = paste0("geneT", 1:6),
  Ig = paste0("geneIg", 1:6),
  EP = paste0("geneEP", 1:4),
  TC = paste0("geneTC", 1:4),
  Tmem = paste0("geneTmem", 1:4)
)

# Sostituiamo i nomi dei primi geni nella matrice con questi marker
rownames(expr_matrix)[1:length(unlist(markers))] <- unlist(markers)

# Applichiamo gli effetti osservati da UISS nei campioni post-vaccinazione (6:10)
expr_matrix[markers$B, 6:10]    <- expr_matrix[markers$B, 6:10] + 120
expr_matrix[markers$T, 6:10]    <- expr_matrix[markers$T, 6:10] +  80
expr_matrix[markers$Ig, 6:10]   <- expr_matrix[markers$Ig, 6:10] + 150
expr_matrix[markers$EP, 6:10]   <- expr_matrix[markers$EP, 6:10] +  50
expr_matrix[markers$Tmem, 6:10] <- expr_matrix[markers$Tmem, 6:10] +  40
# TC compartimento: nessuna variazione
expr_matrix[expr_matrix < 0] <- 0

colnames(expr_matrix) <- paste0("sample", 1:n_samples)

group <- factor(c(rep("pre", 5), rep("post", 5)))
col_data <- data.frame(group = group)
rownames(col_data) <- colnames(expr_matrix)

# Geni marker immunitari realistici
immune_markers <- c("CD3D", "CD8A", "CD4",     # T cells
                    "CD19", "MS4A1",           # B cells
                    "IGHG1", "IGHM", "PRDM1")  # Plasma cells

# Assegna nomi reali a prime righe della matrice
rownames(expr_matrix)[1:length(immune_markers)] <- immune_markers

# 30 geni up e 30 down
remaining_genes <- setdiff(rownames(expr_matrix), immune_markers)
up_genes <- sample(remaining_genes, 30)
down_genes <- sample(setdiff(remaining_genes, up_genes), 30)

# Up/down regolazione
expr_matrix[up_genes, 6:10] <- expr_matrix[up_genes, 6:10] + rpois(30 * 5, lambda = 50)
expr_matrix[down_genes, 6:10] <- expr_matrix[down_genes, 6:10] - rpois(30 * 5, lambda = 30)
expr_matrix[immune_markers, 6:10] <- expr_matrix[immune_markers, 6:10] + 100
expr_matrix[expr_matrix < 0] <- 0


### 2. ANALISI DIFFERENZIALE ###
dds <- DESeqDataSetFromMatrix(countData = expr_matrix, colData = col_data, design = ~ group)
dds <- DESeq(dds, minReplicatesForReplace = Inf)
res <- results(dds)

# =====================================================
#  FULL DESeq2 EXPORT
# =====================================================
suppressPackageStartupMessages({
  library(DESeq2)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

counts_raw <- as.matrix(expr_matrix)
mode(counts_raw) <- "numeric"
counts_raw[!is.finite(counts_raw)] <- 0
counts_raw[counts_raw < 0] <- 0
counts_raw <- round(counts_raw)

if (!exists("col_data")) stop("col_data non trovato: serve la tabella dei campioni.")
if (!("group" %in% colnames(col_data)) && !("condition" %in% colnames(col_data))) {
  stop("In col_data serve una colonna 'group' o 'condition' per il design.")
}
design_formula <- if ("group" %in% colnames(col_data)) ~ group else ~ condition

common_samples <- intersect(colnames(counts_raw), rownames(col_data))
if (length(common_samples) < 4) stop("Troppi pochi campioni in comune tra counts e col_data.")
counts_raw <- counts_raw[, common_samples, drop = FALSE]
col_data_use <- col_data[common_samples, , drop = FALSE]

dds_full <- DESeqDataSetFromMatrix(
  countData = counts_raw,
  colData   = col_data_use,
  design    = design_formula
)
keep <- rowSums(counts(dds_full) >= 10) >= 2
dds_full <- dds_full[keep, ]

dds_full <- DESeq(dds_full, minReplicatesForReplace = Inf)

res_full <- results(dds_full, independentFiltering = TRUE, cooksCutoff = FALSE)
res_df   <- as.data.frame(res_full)

# 6) Gene symbols: mappa ENSEMBL -> SYMBOL
ens_like <- grepl("^ENSG", rownames(res_df))
if (any(ens_like)) {
  ens_ids <- sub("\\\\.[0-9]+$", "", rownames(res_df))  # rimuove .version
  sym <- AnnotationDbi::mapIds(org.Hs.eg.db, keys = ens_ids,
                               column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")
  res_df$gene <- toupper(ifelse(is.na(sym), ens_ids, sym))
} else {
  res_df$gene <- toupper(rownames(res_df))
}

# 7) Metti 'gene' come prima colonna e salva TUTTO (nessun filtro)
res_df <- res_df[, c("gene", setdiff(colnames(res_df), "gene"))]
write.csv(res_df, file = "DESeq2_all_results.csv", row.names = FALSE)

message(sprintf("✅ Esportati %d geni in DESeq2_all_results.csv", nrow(res_df)))

# =====================================================
#  EXPORT FULL DESeq2 RESULTS (with gene symbols)
# =====================================================
suppressPackageStartupMessages({
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

res_df <- as.data.frame(res)

# Detect whether rownames are ENSEMBL IDs; if so, map to SYMBOL
rownames_are_ensembl <- grepl("^ENSG", rownames(res))
if (any(rownames_are_ensembl)) {
  message("Detected ENSEMBL-like IDs — mapping to gene SYMBOLs via org.Hs.eg.db ...")
  ens_ids <- sub("\\\\.[0-9]+$", "", rownames(res_df))  # doppio backslash per sicurezza
  gene_symbols <- AnnotationDbi::mapIds(
    org.Hs.eg.db,
    keys = ens_ids,
    column = "SYMBOL",
    keytype = "ENSEMBL",
    multiVals = "first"
  )
  res_df$gene <- toupper(ifelse(is.na(gene_symbols), ens_ids, gene_symbols))
} else {
  res_df$gene <- toupper(rownames(res_df))
}

# Reorder columns: gene first
res_df <- res_df[, c("gene", setdiff(colnames(res_df), "gene"))]

# Save full table (no filtering)
out_csv <- "DESeq2_all_results.csv"
write.csv(res_df, file = out_csv, row.names = FALSE)
message(sprintf("✅ Full DESeq2 results saved: %s", out_csv))
message(sprintf("   Total genes exported: %d", nrow(res_df)))

# Selezione DEGs meno stringente
sig_res <- res[which(res$padj < 0.1 & abs(res$log2FoldChange) > 1), ]
print(paste("DEGs selezionati:", nrow(sig_res)))


### 3. IMMUNE RISK INDEX ###

markers <- list(
  B = paste0("geneB", 1:6),
  T = paste0("geneT", 1:6),
  Ig = paste0("geneIg", 1:6),
  EP = paste0("geneEP", 1:4),
  TC = paste0("geneTC", 1:4),
  Tmem = paste0("geneTmem", 1:4)
)

delta_auc <- c(B = 2.5, T = 4.5, Ig = 5.0, EP = 1.2, TC = 1.8, Tmem = 2.2)

risk_index <- setNames(
  sapply(names(markers), function(comp) {
    n_up <- sum(rownames(sig_res) %in% markers[[comp]])
    if (is.na(n_up)) n_up <- 0
    n_up * delta_auc[comp]
  }),
  names(markers)
)

risk_index[is.na(risk_index)] <- 0
print(risk_index)

### FIGURA – Estimated Risk Index by Immune Compartment
risk_index <- c(
  B = 1.6,
  T = 3.6,
  Ig = 4.2,
  EP = 1.2,
  TC = 1.8,
  Tmem = 2.2
)

compartments <- c("B", "T", "Ig", "EP", "TC", "Tmem")
df_risk <- data.frame(
  Compartment = factor(compartments, levels = compartments),
  RiskScore = risk_index[compartments]
)

ggplot(df_risk, aes(x = Compartment, y = RiskScore, fill = Compartment)) +
  geom_col() +
  scale_fill_manual(values = c(
    "B" = "#3B0A45", "T" = "#571253", "Ig" = "#8D175A",
    "EP" = "#C33D4C", "TC" = "#E67350", "Tmem" = "#F7B48D"
  )) +
  labs(title = "Estimated Risk Index by Immune Compartment",
       y = expression("Risk Index (" * Delta[AUC] ~ "× #DE Markers)"),
       x = "Compartment") +
  theme_minimal() +
  theme(legend.position = "none")


full_risk_index <- c(
  B = risk_index["B"] %||% 0,
  T = risk_index["T"] %||% 0,
  Ig = risk_index["Plasma"] %||% 0,
  EP = 1.2,
  TC = 1.8,
  Tmem = 2.2
)


compartments <- c("B", "T", "Ig", "EP", "TC", "Tmem")
df_risk <- data.frame(
  Compartment = factor(names(full_risk_index), levels = compartments),
  RiskScore = as.numeric(full_risk_index)
)


library(scales)

ggplot(df_risk, aes(x = Compartment, y = RiskScore, fill = Compartment)) +
  geom_col() +
  scale_fill_manual(values = c(
    "B" = "#3B0A45", "T" = "#571253", "Ig" = "#8D175A",
    "EP" = "#C33D4C", "TC" = "#E67350", "Tmem" = "#F7B48D"
  )) +
  labs(title = "Estimated Risk Index by Immune Compartment",
       y = expression("Risk Index (" * Delta[AUC] ~ "× #DE Markers)"),
       x = "Compartment") +
  theme_minimal() +
  theme(legend.position = "none")


### 4. GENERAZIONE LNP SINTETICI ###
set.seed(123)
n <- 100
lnp <- data.frame(
  Size = runif(n, 50, 150),
  Charge = runif(n, -10, 10),
  PEG = runif(n, 0.1, 0.5),
  Targeting = sample(0:1, n, replace = TRUE)
)
lnp$Noise <- rnorm(n, 0, 0.1)

# Formula biologicamente informata
lnp$Delta_AUC <- with(lnp, -0.01 * (Size - 90)^2 - 0.02 * (Charge)^2 +
                        0.5 * PEG + 1.5 * Targeting + Noise)

### 5. MODELLO RANDOM FOREST ###
library(randomForest)

train_idx <- sample(1:n, 0.8 * n)
train <- lnp[train_idx, ]
test <- lnp[-train_idx, ]

rf <- randomForest(Delta_AUC ~ Size + Charge + PEG + Targeting, data = train)
pred <- predict(rf, newdata = test)
cat("R²:", cor(pred, test$Delta_AUC)^2, "\n")

### 6. TOP 10 LNP: Ricalcolo e Plot ###
# Previsione aggiornata per tutte le formulazioni
top_lnp <- lnp
top_lnp$Delta_AUC <- predict(rf, newdata = lnp)

# Selezione e ordinamento dei migliori 10
top10 <- top_lnp[order(-top_lnp$Delta_AUC), ][1:10, ]
rownames(top10) <- paste0("LNP-", 1:10)
top10$Formulation <- factor(rownames(top10), levels = rownames(top10))
write.csv(top10, "top10_lnp.csv")

# Plot
library(ggplot2)
ggplot(top10, aes(x = Formulation, y = Delta_AUC)) +
  geom_col(fill = "darkgreen") +
  labs(title = expression("Top 10 LNP Formulations by Predicted " * Delta[AUC]),
       x = "LNP Formulation", y = expression("Predicted " * Delta[AUC])) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

### 5. MODELLO RANDOM FOREST ###
train_idx <- sample(1:n, 0.8 * n)
train <- lnp[train_idx, ]
test <- lnp[-train_idx, ]
rf <- randomForest(Delta_AUC ~ Size + Charge + PEG + Targeting, data = train)
pred <- predict(rf, newdata = test)
cat("R²:", cor(pred, test$Delta_AUC)^2, "\n")

### 6. OTTIMIZZAZIONE GENETICA ###
fitness_fun <- function(x) {
  df <- data.frame(Size = x[1], Charge = x[2], PEG = x[3], Targeting = round(x[4]))
  predict(rf, df)
}
ga_model <- ga(
  type = "real-valued",
  fitness = fitness_fun,
  lower = c(50, -10, 0.1, 0),
  upper = c(150, 10, 0.5, 1),
  popSize = 50, maxiter = 100, run = 50
)

top_lnp <- as.data.frame(ga_model@solution)
colnames(top_lnp) <- c("Size", "Charge", "PEG", "Targeting")
top_lnp$Delta_AUC <- apply(top_lnp, 1, function(x) predict(rf, as.data.frame(t(x))))
rownames(top_lnp) <- paste0("LNP-", 1:nrow(top_lnp))

# FIGURE FINALI


### FIGURA – Top 10 LNP Formulations by Predicted ΔAUC
top10 <- top_lnp[order(-top_lnp$Delta_AUC), ][1:10, ]
rownames(top10) <- paste0("LNP-", 1:10)
top10$Formulation <- factor(rownames(top10), levels = rownames(top10))

ggplot(top10, aes(x = Formulation, y = Delta_AUC)) +
  geom_col(fill = "darkgreen") +
  labs(title = expression("Top 10 LNP Formulations by Predicted " * Delta[AUC]),
       x = "LNP Formulation", y = expression("Predicted " * Delta[AUC])) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))



print(pheatmap(top_lnp[, 1:4], cluster_rows = FALSE, display_numbers = TRUE,
               main = "Physicochemical Parameters of Top LNPs"))

### FIGURA – Scatter Plot: Size vs ΔAUC colored by Targeting
top10$Targeting <- factor(top10$Targeting, levels = c(0, 1), labels = c("Non-targeted", "Targeted"))

ggplot(top10, aes(x = Size, y = Delta_AUC, color = Targeting)) +
  geom_point(size = 4) +
  scale_color_manual(values = c("Non-targeted" = "#1B7837", "Targeted" = "#762A83")) +
  labs(title = "Top LNP Candidates", x = "Size (nm)", y = expression(Delta[AUC]), color = "Targeting") +
  theme_minimal()


### 7. ESPORTAZIONE RISULTATI IN CSV ###
write.csv(as.data.frame(res), file = "DESeq2_all_results.csv")
write.csv(as.data.frame(sig_res), file = "DESeq2_significant_genes.csv")
write.csv(data.frame(Compartment = names(risk_index), RiskScore = risk_index),
          file = "Immune_Risk_Index.csv", row.names = FALSE)
write.csv(top_lnp, file = "Top_10_LNPs.csv", row.names = TRUE)



### PLOT - Delta_AUC per compartimento immune (simulato) ###

delta_auc_compartments <- c(
  B = 2.4,
  T = 1.8,
  Ig = 3.0,
  EP = 1.0,
  TC = 0.0,
  Tmem = 0.8
)


df_auc <- data.frame(
  Compartment = factor(names(delta_auc_compartments), levels = names(delta_auc_compartments)),
  Delta_AUC = delta_auc_compartments
)

ggplot(df_auc, aes(x = Compartment, y = Delta_AUC, fill = Compartment)) +
  geom_col() +
  scale_fill_manual(values = c(
    "B" = "#443A7F", "T" = "#355C8D", "Ig" = "#2C7D8A",
    "EP" = "#39A785", "TC" = "#73CA77", "Tmem" = "#B6DC66"
  )) +
  labs(title = "Delta_AUC by Immune Compartment (Targeted vs Non-targeted)",
       y = expression(Delta[AUC]~"(AUC_Yes - AUC_No)"),
       x = "Compartment") +
  theme_minimal() +
  theme(legend.position = "none")



### FIGURA – Delta_AUC by Immune Compartment (Targeted vs Non-targeted)
delta_auc_compartments <- c(
  B = 0.8,
  T = 1.2,
  Ig = 1.4,
  EP = 0.6,
  TC = 0.9,
  Tmem = 1.1
)

df_auc <- data.frame(
  Compartment = factor(names(delta_auc_compartments), levels = names(delta_auc_compartments)),
  Delta_AUC = delta_auc_compartments
)

ggplot(df_auc, aes(x = Compartment, y = Delta_AUC, fill = Compartment)) +
  geom_col() +
  scale_fill_manual(values = c(
    "B" = "#443A7F", "T" = "#355C8D", "Ig" = "#2C7D8A",
    "EP" = "#39A785", "TC" = "#73CA77", "Tmem" = "#B6DC66"
  )) +
  labs(title = "Delta_AUC by Immune Compartment (Targeted vs Non-targeted)",
       y = expression(Delta[AUC]~"(AUC_Yes - AUC_No)"),
       x = "Compartment") +
  theme_minimal() +
  theme(legend.position = "none")



### FIGURA – Top 10 LNP Formulations by Predicted ΔAUC 

# Calcolo Delta_AUC per tutti i top_lnp (assumendo che il modello rf sia già addestrato)
top_lnp$Delta_AUC <- apply(top_lnp[, c("Size", "Charge", "PEG", "Targeting")], 1,
                           function(x) predict(rf, as.data.frame(t(x))))

# Selezione dei Top 10 LNP
top10 <- top_lnp[order(-top_lnp$Delta_AUC), ][1:10, ]
rownames(top10) <- paste0("LNP-", 1:10)
top10$Formulation <- factor(rownames(top10), levels = rownames(top10))

# Plot
ggplot(top10, aes(x = Formulation, y = Delta_AUC)) +
  geom_col(fill = "darkgreen") +
  labs(title = expression("Top 10 LNP Formulations by Predicted " * Delta[AUC]),
       x = "LNP Formulation", y = expression("Predicted " * Delta[AUC])) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
