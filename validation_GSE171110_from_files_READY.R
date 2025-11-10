# =========================================================
# validation_GSE171110_from_files.R
# =========================================================

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(ggplot2)
  library(limma); library(edgeR)
})

# ---- Helpers: string sanitize + smart alignment (auto + manual fallback) ----
sanitize_str <- function(x){
  x <- tolower(trimws(as.character(x)))
  x <- gsub("[^a-z0-9]+", " ", x)
  x <- gsub("\\s+", " ", x)
  x
}

align_to_pd_plus <- function(mat, pd, gse_id = "GSE171110", out_dir = "validation_logs",
                             extra_keys = c("title","source_name_ch1","characteristics_ch1","characteristics_ch2")){
  stopifnot(!is.null(colnames(mat)))
  gsm <- as.character(rownames(pd))
  cols <- as.character(colnames(mat))
  colnames(mat) <- cols <- make.unique(cols)

  # 0) Manual mapping (if present)
  map_path <- file.path(out_dir, sprintf("%s_manual_mapping.csv", gse_id))
  if (file.exists(map_path)) {
    mm <- try(read.csv(map_path, stringsAsFactors = FALSE), silent = TRUE)
    if (!inherits(mm, "try-error") && all(c("matrix_colname","geo_accession") %in% names(mm))) {
      mm <- mm[mm$matrix_colname %in% cols & mm$geo_accession %in% gsm, , drop = FALSE]
      if (nrow(mm) >= 2) {
        mat2 <- mat[, match(mm$matrix_colname, cols), drop = FALSE]
        colnames(mat2) <- mm$geo_accession
        mat2 <- mat2[, match(gsm, colnames(mat2)), drop = FALSE]
        return(mat2)
      }
    }
  }

  # 1) Exact GSM match
  idx <- match(gsm, cols)
  if (all(!is.na(idx))) return(mat[, idx, drop = FALSE])

  # 2) Short-match (before dot)
  gsm_short  <- gsub("\\..*$", "", gsm)
  cols_short <- gsub("\\..*$", "", cols)
  common <- intersect(cols_short, gsm_short)
  if (length(common) >= max(4, floor(length(gsm)*0.5))) {
    pick_cols <- cols[match(common, cols_short)]
    pick_gsm  <- gsm[match(common, gsm_short)]
    out <- mat[, match(pick_cols, cols), drop = FALSE]
    colnames(out) <- pick_cols
    out <- out[, match(pick_gsm, colnames(out)), drop = FALSE]
    colnames(out) <- pick_gsm
    return(out)
  }

  # 3) Match vs phenotype keys (sanitized)
  key_df <- data.frame(geo_accession = gsm, stringsAsFactors = FALSE)
  for (k in extra_keys) if (k %in% names(pd)) key_df[[k]] <- as.character(pd[[k]]) else key_df[[k]] <- NA_character_
  key_long <- unique(na.omit(unlist(key_df[ , setdiff(names(key_df), "geo_accession")])))
  key_long_s <- sanitize_str(key_long)
  cols_s <- sanitize_str(cols)

  # 3a) Exact sanitized intersection
  inter <- intersect(cols_s, key_long_s)
  if (length(inter) >= max(4, floor(length(gsm)*0.5))) {
    map <- lapply(inter, function(z) {
      col_hit <- which(cols_s == z)[1]
      row_idx <- which(apply(sanitize_str(as.matrix(key_df[ , -1, drop = FALSE])), 1, function(v) any(v == z)))[1]
      if (length(row_idx)) c(matrix_colname = cols[col_hit], geo_accession = key_df$geo_accession[row_idx]) else NULL
    })
    map <- do.call(rbind, map)
    map <- as.data.frame(map, stringsAsFactors = FALSE)
    map <- map[!duplicated(map$geo_accession) & !duplicated(map$matrix_colname), ]
    if (nrow(map) >= max(4, floor(length(gsm)*0.5))) {
      mat2 <- mat[, match(map$matrix_colname, cols), drop = FALSE]
      colnames(mat2) <- map$geo_accession
      keep <- intersect(gsm, colnames(mat2))
      mat2 <- mat2[, match(keep, colnames(mat2)), drop = FALSE]
      return(mat2)
    }
  }

  # 4) Fuzzy matching by string distance
  keys_per_row <- apply(pd[ , intersect(names(pd), extra_keys), drop = FALSE], 1, function(v){
    sanitize_str(paste(na.omit(v), collapse = " "))
  })
  names(keys_per_row) <- gsm

  best_map <- lapply(seq_along(cols_s), function(i){
    cs <- cols_s[i]
    d <- adist(cs, keys_per_row, ignore.case = TRUE)
    j <- which.min(d)
    data.frame(matrix_colname = cols[i], geo_accession = names(keys_per_row)[j],
               dist = as.integer(min(d)), stringsAsFactors = FALSE)
  })
  best_map <- do.call(rbind, best_map)
  best_map$rel <- best_map$dist / pmax(nchar(cols_s[match(best_map$matrix_colname, cols)]), 1L)
  best_map <- best_map[order(best_map$rel, best_map$dist), ]
  best_map <- best_map[!duplicated(best_map$matrix_colname) & !duplicated(best_map$geo_accession), ]

  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  prop_path <- file.path(out_dir, sprintf("%s_proposed_mapping.csv", gse_id))
  write.csv(best_map, prop_path, row.names = FALSE)
  message("Proposta di mapping salvata in: ", prop_path)

  thr <- 0.35
  acc <- subset(best_map, rel <= thr)
  if (nrow(acc) >= max(4, floor(length(gsm)*0.5))) {
    mat2 <- mat[, match(acc$matrix_colname, cols), drop = FALSE]
    colnames(mat2) <- acc$geo_accession
    keep <- intersect(gsm, colnames(mat2))
    mat2 <- mat2[, match(keep, colnames(mat2)), drop = FALSE]
    return(mat2)
  }

  # 5) Manual mapping template
  manual <- data.frame(
    matrix_colname = cols,
    geo_accession  = NA_character_,
    note = "Compila questa colonna con il GSM corretto (da pd$geo_accession). Lascia NA se non esiste.",
    stringsAsFactors = FALSE
  )
  write.csv(manual, map_path, row.names = FALSE)
  stop(sprintf("Non riesco ad allineare automaticamente.\nHo creato: %s\nCompila 'geo_accession' per le colonne e rilancia lo script.", map_path))
}

`%||%` <- function(a,b) if (!is.null(a) && !is.na(a)) a else b

# ---- Percorsi (adatta i nomi file se diversi) ----
gse_id   <- "GSE171110"
pheno_csv <- "/Users/valentina/Desktop/FRONTIERS_Special-Issue/COVID19_mRNA_vaccine/validation_logs/GSE171110_ALL_pheno_preview.csv"   # già generato/fornito
raw_path  <- "/Users/valentina/Desktop/FRONTIERS_Special-Issue/GSE171110_Data_RNAseq_raw_counts_geo.txt"   # RAW (preferito se c'è)
norm_path <- "/Users/valentina/Desktop/FRONTIERS_Special-Issue/GSE171110_Data_RNAseq_norm_counts_geo.txt"  # Normalized (fallback)

dir_logs <- "validation_logs"
dir_res  <- file.path("validation_results", gse_id)
dir.create(dir_logs, showWarnings = FALSE, recursive = TRUE)
dir.create(dir_res,  showWarnings = FALSE, recursive = TRUE)

# ---- 1) Carica fenotipo e mappa condition (usa colonne già presenti) ----
pd <- readr::read_csv(pheno_csv, show_col_types = FALSE)
# Assicuriamoci che ci sia 'geo_accession' e 'condition' o 'condition_raw'
stopifnot("geo_accession" %in% names(pd))
if (!"condition" %in% names(pd)) {
  # se non c'è, prova a derivarla da 'condition_raw' con le regole robuste
  normalize_condition <- function(x){
    s <- tolower(trimws(as.character(x)))
    s <- gsub("[^a-z0-9]+"," ", s); s <- gsub("\\s+"," ", s)
    is_noncovid <- grepl("non[- ]?covid|non[- ]?covid[- ]?19", s)
    is_negative <- grepl("\\bnegative\\b|neg\\b|pcr negative|sars ?cov ?2.*negative|covid[- ]?19 negative|covid negative", s)
    is_case <- grepl("covid|sars ?cov ?2|positive|infect(ed)?|icu|severe|moderate|mild", s)
    is_ctrl <- grepl("healthy|control|donor|normal|naive|mock", s) | is_noncovid | is_negative
    out <- ifelse(is_ctrl & !is_case, "control",
                  ifelse(is_case & !is_ctrl, "case", NA_character_))
    both <- which(is_ctrl & is_case)
    if (length(both)){
      out[both] <- ifelse(is_noncovid[both] | is_negative[both], "control", "case")
    }
    out[is.na(out) & grepl("mild|moderate|severe|icu|non ?icu|covid", s)] <- "case"
    factor(out, levels = c("control","case"))
  }
  # prova colonne candidate per la raw
  cand <- c("condition_raw","characteristics_ch1","characteristics_ch2","source_name_ch1","title")
  have <- intersect(cand, names(pd))
  if (length(have) == 0) stop("Manca 'condition' e non trovo campi utili per derivarla.")
  pd$condition <- normalize_condition(apply(pd[have], 1, function(v) paste(na.omit(v), collapse=" | ")))
}
# tieni solo control/case
pd <- pd %>% filter(!is.na(condition)) %>%
  mutate(geo_accession = as.character(geo_accession))
rownames(pd) <- pd$geo_accession

# ---- 2) Funzioni di lettura/allineamento ----
align_to_pd <- function(mat, pd){
  # ordina colonne della matrice nell'ordine dei GSM del fenotipo
  gsm <- rownames(pd)
  cols <- colnames(mat)
  # match esatto
  mi <- match(gsm, cols)
  if (all(!is.na(mi))) return(mat[, mi, drop=FALSE])
  # prova con prefissi (togli dopo il primo punto)
  gsm_short  <- gsub("\\..*$","", gsm)
  cols_short <- gsub("\\..*$","", cols)
  common <- intersect(cols_short, gsm_short)
  if (length(common) >= 4) {
    pick_cols <- cols[match(common, cols_short)]
    pick_gsm  <- gsm[match(common, gsm_short)]
    out <- mat[, match(pick_cols, cols), drop=FALSE]
    colnames(out) <- pick_cols
    out <- out[, match(pick_gsm, colnames(out)), drop=FALSE]
    colnames(out) <- pick_gsm
    return(out)
  }
  stop("Non riesco ad allineare le colonne della matrice ai GSM del fenotipo.")
}

read_matrix_guessing <- function(path){
  # prova separatori comuni; prima col = gene id
  for (delim in c("\t", ",", ";", " ")){
    df <- try(suppressMessages(readr::read_delim(path, delim = delim, guess_max = 1e6)), silent = TRUE)
    if (inherits(df, "try-error") || is.null(df) || ncol(df) < 3) next
    # indovina colonna gene
    nms <- tolower(names(df))
    gcol <- which(nms %in% c("gene","genes","geneid","gene_id","symbol","genesymbol","ensembl","ensembl_id"))
    if (!length(gcol)) gcol <- 1L
    genes <- df[[gcol[1]]]
    mat <- as.matrix(df[,-gcol[1], drop=FALSE])
    mode(mat) <- "numeric"
    rownames(mat) <- make.unique(as.character(genes))
    mat[!is.finite(mat)] <- NA_real_
    keep <- rowSums(is.finite(mat)) > 0
    mat <- mat[keep, , drop=FALSE]
    if (nrow(mat) >= 100 && ncol(mat) >= 4) return(mat)
  }
  stop(sprintf("Impossibile leggere una matrice da: %s", path))
}

looks_like_counts <- function(M){
  v <- as.numeric(M); v <- v[is.finite(v)]
  if (!length(v)) return(FALSE)
  (mean(abs(v - round(v)) < 1e-6) > 0.9) && max(v) > 50
}

# ---- 3) Carica RAW o NORMALIZED (preferisci RAW se disponibile) ----
expr_mat <- NULL; used_source <- NULL; is_counts <- FALSE

if (file.exists(raw_path)) {
  message("Leggo RAW counts: ", raw_path)
  expr_mat <- read_matrix_guessing(raw_path)
  used_source <- "raw"
  is_counts <- TRUE
} else if (file.exists(norm_path)) {
  message("RAW non trovato. Leggo NORMALIZED: ", norm_path)
  expr_mat <- read_matrix_guessing(norm_path)
  used_source <- "normalized"
  is_counts <- FALSE
} else {
  stop("Non trovo né RAW né NORMALIZED file. Posizionali accanto allo script.")
}

# ---- 4bis) Allineamento colonne via codice "NNNN-(V|C)" + check design ----
suppressPackageStartupMessages({ library(dplyr); library(stringr); library(readr) })

extract_code <- function(x) {
  m <- stringr::str_match(x, "(?i)\\b(\\d{1,6})[-_ ]?(V|C)\\b")
  code <- ifelse(!is.na(m[,1]), paste0(m[,2], "-", toupper(m[,3])), NA)
  code
}
sanitize_chr <- function(v) { v <- as.character(v); v[!nzchar(v)] <- NA; v }

# 1) Codice dalle colonne della matrice
mat_cols <- colnames(expr_mat)
mat_code <- extract_code(mat_cols)
map_mat  <- tibble(matrix_colname = mat_cols, code = mat_code)

# 2) Codice dal fenotipo (title → source_name_ch1 → characteristics_*)
pd_code <- rep(NA_character_, nrow(pd))
cand_cols <- c("title","source_name_ch1","characteristics_ch1","characteristics_ch2","characteristics_ch3")
cand_cols <- intersect(cand_cols, names(pd))
for (cc in cand_cols) {
  miss <- is.na(pd_code)
  pd_code[miss] <- extract_code(sanitize_chr(pd[[cc]]) )[miss]
}
pd_codes <- tibble(geo_accession = rownames(pd), code = pd_code)

# 3) Join sul codice
mm <- inner_join(map_mat %>% filter(!is.na(code)),
                 pd_codes %>% filter(!is.na(code)),
                 by = "code") %>%
  distinct(matrix_colname, geo_accession, .keep_all = FALSE)

# 4) Diagnostica mapping
dir.create("validation_logs", showWarnings = FALSE, recursive = TRUE)
readr::write_csv(mm, file.path("validation_logs", sprintf("%s_code_mapping_precheck.csv", gse_id)))
message(sprintf("Mapping via codice: %d colonne mappate su %d", nrow(mm), ncol(expr_mat)))

# 5) Deduplica mapping, verifica copertura e riallinea deterministico
mm <- mm %>%
  dplyr::distinct(matrix_colname, .keep_all = TRUE) %>%   # una sola riga per colonna matrice
  dplyr::distinct(geo_accession,   .keep_all = TRUE)      # una sola riga per GSM

if (nrow(mm) < max(10, floor(ncol(expr_mat) * 0.4))) {
  stop(sprintf("Mapping insufficiente (%d/%d). Vedi validation_logs/%s_code_mapping_precheck.csv",
               nrow(mm), ncol(expr_mat), gse_id))
}

# 6) Allinea la matrice nell'ordine del mapping e rinomina con GSM
expr_mat <- expr_mat[, match(mm$matrix_colname, colnames(expr_mat)), drop = FALSE]
stopifnot(!any(is.na(colnames(expr_mat))))
colnames(expr_mat) <- mm$geo_accession

# 7) Assicurati che 'pd' sia un data.frame con rownames = geo_accession
pd <- as.data.frame(pd)
stopifnot("geo_accession" %in% names(pd))
rownames(pd) <- as.character(pd$geo_accession)

# 8) Restringi 'pd' ai soli GSM presenti nella matrice, nello stesso ordine
pd <- pd[colnames(expr_mat), , drop = FALSE]

# 9) Controllo finale allineamento 1:1 con diagnostica
ok_align <- all(colnames(expr_mat) == rownames(pd))
if (!ok_align) {
  mis1 <- setdiff(colnames(expr_mat), rownames(pd))
  mis2 <- setdiff(rownames(pd), colnames(expr_mat))
  if (length(mis1)) writeLines(mis1, file.path("validation_logs", sprintf("%s_cols_not_in_pd.txt", gse_id)))
  if (length(mis2)) writeLines(mis2, file.path("validation_logs", sprintf("%s_pd_not_in_cols.txt", gse_id)))
  stop("Allineamento non perfetto. Ho salvato le differenze in validation_logs/.")
}

# 10) Check design (case/control con >= 2 campioni ciascuno)
tab <- table(pd$condition)
if (any(tab < 2) || length(tab) < 2) {
  stop("Design non valido: servono >= 2 campioni per gruppo (case/control).")
}
message(sprintf("Design OK → control=%s, case=%s",
                unname(tab["control"]), unname(tab["case"])))
# ---- 5) MDS robusto ----
plot_mds <- file.path(dir_res, "MDS_condition.png")
png(plot_mds, width = 1200, height = 900, res = 150)
try({
  if (is_counts) {
    dge <- DGEList(counts = expr_mat)
    dge <- calcNormFactors(dge)
    keep <- edgeR::filterByExpr(dge, group = pd$condition)
    dge <- dge[keep, , keep.lib.sizes = FALSE]
    if (nrow(dge) >= 3) {
      limma::plotMDS(dge, labels = as.character(pd$condition),
                     col = ifelse(pd$condition=="case","#d95f02","#1b9e77"))
    } else { plot.new(); title("MDS skipped: <3 genes after filtering") }
  } else {
    M <- expr_mat
    M <- M[ rowSums(is.finite(M)) == ncol(M), , drop=FALSE ]
    v <- apply(M, 1, stats::var, na.rm = TRUE)
    M <- M[ v > 0, , drop=FALSE ]
    if (nrow(M) >= 3) {
      limma::plotMDS(M, labels = as.character(pd$condition),
                     col = ifelse(pd$condition=="case","#d95f02","#1b9e77"))
    } else { plot.new(); title("MDS skipped: <3 genes with variance > 0") }
  }
}, silent = TRUE)
dev.off()

# ---- 6) Analisi differenziale ----
# ---- 6) Analisi differenziale (robusta ai livelli) ----
# Assicura che 'condition' sia un factor con i livelli desiderati e senza livelli vuoti
pd$condition <- droplevels(factor(pd$condition, levels = c("control","case")))
if (nlevels(pd$condition) < 2) {
  stop(sprintf("Design non valido: livelli condition = %s", paste(levels(pd$condition), collapse=", ")))
}

# Crea il design usando il data=, così i nomi colonna derivano dai livelli del factor
design <- model.matrix(~ 0 + condition, data = pd)
# Rinomina con i livelli effettivi (control, case) in modo deterministico
colnames(design) <- levels(pd$condition)

# Piccola diagnostica utile
message("Design columns: ", paste(colnames(design), collapse = ", "))

if (is_counts) {
  message("Uso limma-voom (RAW counts).")

  # --- SANITIZZAZIONE CONTI (robusta) ---------------------------------------
  # 1) assicurati che sia una matrice numerica pura
  expr_mat <- as.matrix(expr_mat)
  storage.mode(expr_mat) <- "double"

  # 2) rimuovi righe completamente non numeriche (tutti NA dopo coercizione)
  all_na_rows <- rowSums(is.na(expr_mat)) == ncol(expr_mat)
  if (any(all_na_rows)) {
    message(sprintf("Rimossi %d geni completamente non numerici.", sum(all_na_rows)))
    expr_mat <- expr_mat[!all_na_rows, , drop = FALSE]
  }

  # 3) se rimangono NA sparsi:
  na_tot <- sum(is.na(expr_mat))
  if (na_tot > 0) {
    # prova a droppare i geni con almeno un NA se sono pochi
    keep_rows <- rowSums(is.na(expr_mat)) == 0
    prop_drop <- mean(!keep_rows)
    if (prop_drop <= 0.20) {
      message(sprintf("Rimuovo %d geni con almeno un NA (%.1f%%).", sum(!keep_rows), 100*prop_drop))
      expr_mat <- expr_mat[keep_rows, , drop = FALSE]
    } else {
      message(sprintf("Molti NA (%.1f%% dei geni). Imposto NA a 0 per proseguire.", 100*prop_drop))
      expr_mat[is.na(expr_mat)] <- 0
    }
  }

  # 4) togli eventuali geni totalmente a zero (edgeR li filtra comunque, ma meglio pulire)
  rs <- rowSums(expr_mat)
  if (any(rs == 0)) {
    message(sprintf("Rimossi %d geni con somma di counts = 0.", sum(rs == 0)))
    expr_mat <- expr_mat[rs > 0, , drop = FALSE]
  }

  # 5) controllo finale: nessun NA ammesso da edgeR
  stopifnot(!any(is.na(expr_mat)))

  # --- Pipeline edgeR/voom ---------------------------------------------------
  dge <- edgeR::DGEList(counts = expr_mat)
  dge <- edgeR::calcNormFactors(dge)
  keep <- edgeR::filterByExpr(dge, group = pd$condition)
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  if (nrow(dge) < 3) stop("Troppo pochi geni dopo filterByExpr.")

  v   <- limma::voom(dge, design = design, plot = FALSE)
  fit <- limma::lmFit(v, design)
} else {
  message("Uso limma (matrice normalizzata).")
  M <- expr_mat
  M <- M[ rowSums(is.finite(M)) == ncol(M), , drop=FALSE ]
  v <- apply(M, 1, stats::var, na.rm = TRUE)
  M <- M[ v > 0, , drop=FALSE ]
  if (nrow(M) < 3) stop("Troppi pochi geni con varianza > 0.")
  fit <- limma::lmFit(M, design)
}

# Costruisci il contrasto in modo sicuro, indipendente dall'ordine delle colonne
lev <- colnames(design)
if (!all(c("control","case") %in% lev)) {
  stop(sprintf("Attesi livelli 'control' e 'case' nel design, trovati: %s", paste(lev, collapse=", ")))
}
contr <- limma::makeContrasts( contrasts = paste0("case - control"), levels = design)

fit2  <- limma::eBayes(limma::contrasts.fit(fit, contr))
tt <- limma::topTable(fit2, coef = 1, number = Inf, sort.by = "P")
tt$gene <- rownames(tt)
tt$gene <- rownames(tt)

# ---- 7) Salvataggi ----
readr::write_csv(tt, file.path(dir_res, "DE_case_vs_control.csv"))
readr::write_csv(
  tibble(
    gse_id = gse_id,
    n_control = as.integer(tab["control"]),
    n_case    = as.integer(tab["case"]),
    analysis  = if (is_counts) "limma-voom (RAW)" else "limma (normalized)",
    source_file = used_source
  ),
  file.path(dir_res, "design_counts.csv")
)

# Salva tutti i geni analizzati da limma-voom
write.csv(tt, file = "validation_results/GSE171110/DE_all_results.csv", row.names = TRUE)
# Volcano
volcano_png <- file.path(dir_res, "volcano_case_vs_control.png")
png(volcano_png, width = 1200, height = 900, res = 150)
tt$neglog10P <- -log10(tt$P.Value)
sig <- tt$adj.P.Val < 0.05
gg <- ggplot(tt, aes(x = logFC, y = neglog10P)) +
  geom_point(alpha = 0.6, size = 1) +
  geom_point(data = tt[sig, ], color = "#d95f02", size = 1) +
  geom_vline(xintercept = c(-1,1), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  labs(title = paste0(gse_id, " – Volcano plot (case vs control)"),
       x = "log2 Fold Change", y = "-log10(p-value)") +
  theme_minimal(base_size = 12)
print(gg); dev.off()

message(sprintf("[%s] OK: risultati in %s (fonte: %s)", gse_id, dir_res, used_source))
