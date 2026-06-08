################################################################################
# Supplementary_Code_Submission_Completed.R
#
# Manuscript:
# Transcriptional Decoupling of the TLR4 Recognition Axis from NETosis- and
# DAMP-Associated Programs in Sepsis
#
# Purpose:
# This script reproduces the principal downstream analyses from processed
# gene-symbol expression matrices and sample annotation files.
#
# Expected repository structure:
#   ./Supplementary_Code_Submission_Completed.R
#   ./data/GSE65682_expr_geneSymbol.csv
#   ./data/GSE65682_sample_info_final.csv
#   ./data/GSE95233_expr_geneSymbol.csv
#   ./data/GSE95233_sample_info_main.csv
#   Optional: ./data/MCPcounter_genes.txt or ./data/genes.txt
#
# Outputs:
#   ./results/
#
# Notes:
# 1. The script uses relative paths and is suitable for deposition in Zenodo.
# 2. The workflow starts from processed gene-symbol expression matrices.
# 3. Probe annotation and raw GEO preprocessing are not required for the main
#    reproducibility workflow, but the processed matrices should be provided.
################################################################################

options(stringsAsFactors = FALSE)
set.seed(1234)

################################################################################
# 0. User settings
################################################################################

DATA_DIR <- "data"
RESULTS_DIR <- "results"
FIGURE_DIR <- file.path(RESULTS_DIR, "figures")
TABLE_DIR <- file.path(RESULTS_DIR, "tables")
REPORT_DIR <- file.path(RESULTS_DIR, "reports")

for (d in c(RESULTS_DIR, FIGURE_DIR, TABLE_DIR, REPORT_DIR)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

DISCOVERY_EXPR_FILE <- file.path(DATA_DIR, "GSE65682_expr_geneSymbol.csv")
DISCOVERY_META_FILE <- file.path(DATA_DIR, "GSE65682_sample_info_final.csv")
VALIDATION_EXPR_FILE <- file.path(DATA_DIR, "GSE95233_expr_geneSymbol.csv")
VALIDATION_META_FILE <- file.path(DATA_DIR, "GSE95233_sample_info_main.csv")

# Optional MCP-counter marker file. If not provided, an internal compact marker
# set is used to estimate relative enrichment scores for the three covariates
# used in the manuscript: neutrophils, monocytic-lineage cells, and T cells.
MCP_MARKER_FILE_1 <- file.path(DATA_DIR, "MCPcounter_genes.txt")
MCP_MARKER_FILE_2 <- file.path(DATA_DIR, "genes.txt")

# Analysis thresholds
LOGFC_CUTOFF <- 1
FDR_CUTOFF <- 0.05
GSEA_FDR_CUTOFF <- 0.25

################################################################################
# 1. Install and load packages
################################################################################

install_if_missing <- function(pkg, bioc = FALSE) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (bioc) {
      if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
      BiocManager::install(pkg, ask = FALSE, update = FALSE)
    } else {
      install.packages(pkg, dependencies = TRUE)
    }
  }
}

cran_pkgs <- c(
  "data.table", "dplyr", "tidyr", "ggplot2", "ggpubr", "patchwork",
  "tibble", "stringr", "reshape2", "ppcor", "cocor", "pheatmap"
)
bioc_pkgs <- c("limma", "clusterProfiler", "org.Hs.eg.db", "enrichplot", "DOSE")

for (p in cran_pkgs) install_if_missing(p, bioc = FALSE)
for (p in bioc_pkgs) install_if_missing(p, bioc = TRUE)

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggpubr)
  library(patchwork)
  library(tibble)
  library(stringr)
  library(reshape2)
  library(ppcor)
  library(cocor)
  library(pheatmap)
  library(limma)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(enrichplot)
  library(DOSE)
})

################################################################################
# 2. General helper functions
################################################################################

read_expression_matrix <- function(file) {
  if (!file.exists(file)) stop("Expression file not found: ", file)
  expr_df <- data.table::fread(file, data.table = FALSE, check.names = FALSE)
  if (ncol(expr_df) < 2) stop("Expression file has fewer than two columns: ", file)

  gene_col <- colnames(expr_df)[1]
  expr_df[[gene_col]] <- trimws(as.character(expr_df[[gene_col]]))
  expr_df <- expr_df[!is.na(expr_df[[gene_col]]) & expr_df[[gene_col]] != "", , drop = FALSE]

  # If duplicated gene symbols exist, retain the row with the highest mean expression.
  sample_cols <- setdiff(colnames(expr_df), gene_col)
  expr_numeric <- expr_df[, sample_cols, drop = FALSE]
  expr_numeric[] <- lapply(expr_numeric, function(x) as.numeric(as.character(x)))
  expr_df$MeanExpressionForDedup <- rowMeans(expr_numeric, na.rm = TRUE)
  expr_df <- expr_df[order(expr_df[[gene_col]], -expr_df$MeanExpressionForDedup), , drop = FALSE]
  expr_df <- expr_df[!duplicated(expr_df[[gene_col]]), , drop = FALSE]
  expr_df$MeanExpressionForDedup <- NULL

  rownames(expr_df) <- expr_df[[gene_col]]
  expr_df <- expr_df[, sample_cols, drop = FALSE]
  expr_mat <- as.matrix(expr_df)
  mode(expr_mat) <- "numeric"

  # Remove genes with all missing values or zero variance.
  expr_mat <- expr_mat[rowSums(is.na(expr_mat)) < ncol(expr_mat), , drop = FALSE]
  gene_sd <- apply(expr_mat, 1, sd, na.rm = TRUE)
  expr_mat <- expr_mat[!is.na(gene_sd) & gene_sd > 0, , drop = FALSE]

  # Log2 transform only when values appear unlogged.
  qx <- quantile(as.vector(expr_mat), probs = c(0, 0.25, 0.5, 0.75, 0.99, 1), na.rm = TRUE)
  if (qx[5] > 100 || qx[6] > 1000) {
    expr_mat <- log2(expr_mat + 1)
  }

  return(expr_mat)
}

read_metadata <- function(file) {
  if (!file.exists(file)) stop("Metadata file not found: ", file)
  meta <- data.table::fread(file, data.table = FALSE, check.names = FALSE)
  meta[] <- lapply(meta, function(x) if (is.character(x)) trimws(x) else x)
  return(meta)
}

find_sample_column <- function(meta, expr_mat) {
  sample_candidates <- c("sample", "Sample", "sample_id", "SampleID", "gsm", "GSM", "geo_accession", "ID")
  sample_col <- intersect(sample_candidates, colnames(meta))
  if (length(sample_col) > 0) return(sample_col[1])
  overlap_counts <- sapply(meta, function(x) sum(as.character(x) %in% colnames(expr_mat)))
  sample_col <- names(which.max(overlap_counts))
  if (length(sample_col) == 0 || max(overlap_counts) == 0) stop("Cannot identify sample column in metadata.")
  return(sample_col)
}

find_group_column <- function(meta, sample_col) {
  group_candidates <- c("group", "Group", "condition", "Condition", "phenotype", "Phenotype", "class", "Class", "status", "Status", "Type", "type")
  group_col <- intersect(group_candidates, colnames(meta))
  if (length(group_col) > 0) return(group_col[1])

  uniq_n <- sapply(meta, function(x) length(unique(as.character(x))))
  candidate_cols <- names(uniq_n[uniq_n > 1 & uniq_n <= 10])
  candidate_cols <- setdiff(candidate_cols, sample_col)
  if (length(candidate_cols) == 0) stop("Cannot identify group column in metadata.")
  return(candidate_cols[1])
}

normalize_group_labels <- function(x) {
  x0 <- as.character(x)
  xl <- tolower(x0)
  out <- x0
  out[str_detect(xl, "healthy|control|normal|hc")] <- "Healthy"
  out[str_detect(xl, "sepsis|septic|septic shock|sep")] <- "Sepsis"
  return(out)
}

align_expression_metadata <- function(expr_mat, meta) {
  sample_col <- find_sample_column(meta, expr_mat)
  group_col <- find_group_column(meta, sample_col)

  meta[[sample_col]] <- as.character(meta[[sample_col]])
  common_samples <- intersect(colnames(expr_mat), meta[[sample_col]])
  if (length(common_samples) == 0) stop("No matched samples found between expression matrix and metadata.")

  expr_mat <- expr_mat[, common_samples, drop = FALSE]
  meta <- meta[match(common_samples, meta[[sample_col]]), , drop = FALSE]
  meta$SampleID_for_analysis <- meta[[sample_col]]
  meta$GroupRaw_for_analysis <- meta[[group_col]]
  meta$GroupFinal <- normalize_group_labels(meta[[group_col]])

  keep <- meta$GroupFinal %in% c("Healthy", "Sepsis")
  expr_mat <- expr_mat[, keep, drop = FALSE]
  meta <- meta[keep, , drop = FALSE]
  meta$GroupFinal <- factor(meta$GroupFinal, levels = c("Healthy", "Sepsis"))

  stopifnot(all(colnames(expr_mat) == meta$SampleID_for_analysis))
  return(list(expr = expr_mat, meta = meta, sample_col = sample_col, group_col = group_col))
}

safe_save_plot <- function(plot, filename, width = 7, height = 5, dpi = 600) {
  ggsave(filename = filename, plot = plot, width = width, height = height, dpi = dpi)
}

safe_cor <- function(data, x, y, method = "spearman") {
  d <- data[, c(x, y), drop = FALSE]
  d <- d[complete.cases(d), , drop = FALSE]
  if (nrow(d) < 5) {
    return(data.frame(X = x, Y = y, rho = NA_real_, P = NA_real_, N = nrow(d)))
  }
  ct <- suppressWarnings(cor.test(d[[x]], d[[y]], method = method, exact = FALSE))
  data.frame(X = x, Y = y, rho = as.numeric(ct$estimate), P = as.numeric(ct$p.value), N = nrow(d))
}

partial_spearman <- function(data, x, y, covars) {
  vars <- c(x, y, covars)
  vars <- vars[vars %in% colnames(data)]
  if (!all(c(x, y) %in% vars)) {
    return(data.frame(Gene = y, N = 0, rho = NA_real_, P = NA_real_))
  }

  d <- data[, vars, drop = FALSE]
  d <- d[complete.cases(d), , drop = FALSE]
  if (nrow(d) < 10) {
    return(data.frame(Gene = y, N = nrow(d), rho = NA_real_, P = NA_real_))
  }

  covars2 <- setdiff(vars, c(x, y))
  if (length(covars2) > 0) {
    keep_covars <- sapply(d[, covars2, drop = FALSE], function(z) sd(z, na.rm = TRUE) > 0)
    covars2 <- covars2[keep_covars]
  }

  if (length(covars2) == 0) {
    ct <- suppressWarnings(cor.test(d[[x]], d[[y]], method = "spearman", exact = FALSE))
    return(data.frame(Gene = y, N = nrow(d), rho = as.numeric(ct$estimate), P = as.numeric(ct$p.value)))
  }

  d_rank <- as.data.frame(lapply(d[, c(x, y, covars2), drop = FALSE], rank), check.names = FALSE)
  colnames(d_rank) <- c(x, y, covars2)
  res <- ppcor::pcor.test(
    x = d_rank[[x]],
    y = d_rank[[y]],
    z = d_rank[, covars2, drop = FALSE],
    method = "pearson"
  )
  data.frame(Gene = y, N = nrow(d_rank), rho = as.numeric(res$estimate), P = as.numeric(res$p.value))
}

make_h4_score <- function(expr_mat) {
  h4_candidates <- grep("^H4C[0-9]+$", rownames(expr_mat), value = TRUE, ignore.case = FALSE)
  if (length(h4_candidates) == 0) {
    h4_score <- rep(NA_real_, ncol(expr_mat))
    names(h4_score) <- colnames(expr_mat)
  } else {
    h4_score <- colMeans(expr_mat[h4_candidates, , drop = FALSE], na.rm = TRUE)
  }
  return(list(score = h4_score, genes = h4_candidates))
}

load_mcp_markers <- function() {
  marker_file <- NA_character_
  if (file.exists(MCP_MARKER_FILE_1)) marker_file <- MCP_MARKER_FILE_1
  if (is.na(marker_file) && file.exists(MCP_MARKER_FILE_2)) marker_file <- MCP_MARKER_FILE_2

  if (!is.na(marker_file)) {
    markers <- read.delim(marker_file, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
    symbol_col <- intersect(c("HUGO symbols", "HUGO.symbols", "Gene", "gene", "Symbol", "SYMBOL"), colnames(markers))[1]
    cell_col <- intersect(c("Cell population", "Cell.population", "cell_type", "CellType", "Population"), colnames(markers))[1]
    if (!is.na(symbol_col) && !is.na(cell_col)) {
      out <- split(markers[[symbol_col]], markers[[cell_col]])
      out <- lapply(out, unique)
      return(out)
    }
  }

  # Compact fallback signatures for relative enrichment scoring.
  # These scores are not absolute cell proportions; they are marker-expression scores.
  list(
    "Neutrophils" = c("FCGR3B", "CSF3R", "CXCR2", "S100A8", "S100A9", "MPO", "ELANE", "CEACAM8", "OLFM4", "LCN2"),
    "Monocytic lineage" = c("CD14", "LYZ", "FCN1", "S100A8", "S100A9", "LST1", "MS4A7", "CTSS", "FCGR1A", "VCAN"),
    "T cells" = c("CD3D", "CD3E", "CD3G", "TRAC", "TRBC1", "TRBC2", "CD2", "IL7R", "LCK", "CD247")
  )
}

compute_marker_scores <- function(expr_mat, marker_list) {
  scores <- list()
  retained_markers <- list()
  for (nm in names(marker_list)) {
    genes <- intersect(unique(marker_list[[nm]]), rownames(expr_mat))
    retained_markers[[nm]] <- genes
    if (length(genes) == 0) {
      scores[[nm]] <- rep(NA_real_, ncol(expr_mat))
      names(scores[[nm]]) <- colnames(expr_mat)
    } else {
      scores[[nm]] <- colMeans(expr_mat[genes, , drop = FALSE], na.rm = TRUE)
    }
  }
  score_df <- as.data.frame(t(as.data.frame(scores, check.names = FALSE)))
  # The above orientation can be awkward; rebuild explicitly.
  score_df <- data.frame(SampleID_for_analysis = colnames(expr_mat), check.names = FALSE)
  for (nm in names(scores)) score_df[[nm]] <- as.numeric(scores[[nm]][score_df$SampleID_for_analysis])
  return(list(scores = score_df, retained_markers = retained_markers))
}

make_expression_boxplot <- function(plot_df, genes, title) {
  genes <- genes[genes %in% colnames(plot_df)]
  long_df <- plot_df %>%
    dplyr::select(all_of(c("GroupFinal", genes))) %>%
    tidyr::pivot_longer(cols = all_of(genes), names_to = "Gene", values_to = "Expression")

  ggplot(long_df, aes(x = GroupFinal, y = Expression, fill = GroupFinal)) +
    geom_boxplot(width = 0.6, outlier.shape = NA, alpha = 0.85, linewidth = 0.5) +
    geom_jitter(width = 0.15, size = 0.7, alpha = 0.45) +
    ggpubr::stat_compare_means(method = "wilcox.test", label = "p.format", size = 3.2) +
    facet_wrap(~ Gene, scales = "free_y", nrow = 2) +
    theme_bw(base_size = 13) +
    labs(title = title, x = "", y = "Expression") +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      strip.background = element_rect(fill = "grey90", colour = "black", linewidth = 0.7),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      legend.position = "none"
    )
}

################################################################################
# 3. Differential expression, QC, GO, KEGG, and GSEA
################################################################################

run_deg_enrichment <- function(expr_mat, meta, dataset_name) {
  out_table <- file.path(TABLE_DIR, dataset_name)
  out_fig <- file.path(FIGURE_DIR, dataset_name)
  if (!dir.exists(out_table)) dir.create(out_table, recursive = TRUE)
  if (!dir.exists(out_fig)) dir.create(out_fig, recursive = TRUE)

  group <- factor(meta$GroupFinal, levels = c("Healthy", "Sepsis"))
  design <- model.matrix(~0 + group)
  colnames(design) <- levels(group)

  fit <- limma::lmFit(expr_mat, design)
  contrast_matrix <- limma::makeContrasts(Sepsis_vs_Healthy = Sepsis - Healthy, levels = design)
  fit2 <- limma::contrasts.fit(fit, contrast_matrix)
  fit2 <- limma::eBayes(fit2)
  deg <- limma::topTable(fit2, coef = "Sepsis_vs_Healthy", number = Inf, adjust.method = "BH")
  deg$Gene <- rownames(deg)
  deg <- deg[, c("Gene", setdiff(colnames(deg), "Gene"))]
  deg$Change <- "NotSig"
  deg$Change[deg$adj.P.Val < FDR_CUTOFF & deg$logFC > LOGFC_CUTOFF] <- "Up"
  deg$Change[deg$adj.P.Val < FDR_CUTOFF & deg$logFC < -LOGFC_CUTOFF] <- "Down"

  deg_sig <- deg %>% dplyr::filter(adj.P.Val < FDR_CUTOFF & abs(logFC) > LOGFC_CUTOFF)
  write.csv(deg, file.path(out_table, paste0(dataset_name, "_limma_all_genes.csv")), row.names = FALSE)
  write.csv(deg_sig, file.path(out_table, paste0(dataset_name, "_limma_significant_genes.csv")), row.names = FALSE)

  # QC boxplot
  pdf(file.path(out_fig, paste0(dataset_name, "_expression_boxplot.pdf")), width = 14, height = 6)
  boxplot(expr_mat, outline = FALSE, las = 2, main = paste0(dataset_name, " expression distribution"))
  dev.off()

  # PCA
  pca <- prcomp(t(expr_mat), scale. = TRUE)
  pca_df <- data.frame(SampleID = rownames(pca$x), PC1 = pca$x[, 1], PC2 = pca$x[, 2], Group = group)
  write.csv(pca_df, file.path(out_table, paste0(dataset_name, "_PCA_values.csv")), row.names = FALSE)
  p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Group)) +
    geom_point(size = 2.2, alpha = 0.8) +
    theme_bw(base_size = 13) +
    labs(title = paste0(dataset_name, " PCA"), x = "PC1", y = "PC2")
  safe_save_plot(p_pca, file.path(out_fig, paste0(dataset_name, "_PCA.pdf")), width = 7, height = 5)

  # Volcano
  p_volcano <- ggplot(deg, aes(x = logFC, y = -log10(adj.P.Val), color = Change)) +
    geom_point(size = 1.1, alpha = 0.8) +
    theme_bw(base_size = 13) +
    labs(title = paste0(dataset_name, " volcano plot"), x = "log2 fold change", y = "-log10 adjusted P value")
  safe_save_plot(p_volcano, file.path(out_fig, paste0(dataset_name, "_volcano.pdf")), width = 7, height = 6)

  # Top 50 heatmap
  top_genes <- deg[order(deg$adj.P.Val), "Gene"][1:min(50, nrow(deg))]
  top_genes <- intersect(top_genes, rownames(expr_mat))
  if (length(top_genes) >= 2) {
    annotation_col <- data.frame(Group = group)
    rownames(annotation_col) <- colnames(expr_mat)
    pdf(file.path(out_fig, paste0(dataset_name, "_top50_heatmap.pdf")), width = 10, height = 12)
    pheatmap::pheatmap(expr_mat[top_genes, , drop = FALSE], scale = "row", annotation_col = annotation_col, show_colnames = FALSE, show_rownames = TRUE)
    dev.off()
  }

  # GO and KEGG enrichment based on significant DEGs
  go_res <- data.frame()
  kegg_res <- data.frame()
  ego <- NULL
  ekegg <- NULL

  if (nrow(deg_sig) >= 10) {
    gene_df <- suppressMessages(clusterProfiler::bitr(deg_sig$Gene, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db))
    gene_df <- gene_df[!duplicated(gene_df$SYMBOL), , drop = FALSE]
    entrez_genes <- unique(gene_df$ENTREZID)

    if (length(entrez_genes) >= 10) {
      ego <- enrichGO(
        gene = entrez_genes,
        OrgDb = org.Hs.eg.db,
        keyType = "ENTREZID",
        ont = "BP",
        pAdjustMethod = "BH",
        pvalueCutoff = 0.05,
        qvalueCutoff = 0.2,
        readable = TRUE
      )
      go_res <- as.data.frame(ego)
      write.csv(go_res, file.path(out_table, paste0(dataset_name, "_GO_BP_enrichment.csv")), row.names = FALSE)

      ekegg <- enrichKEGG(
        gene = entrez_genes,
        organism = "hsa",
        pvalueCutoff = 0.05,
        pAdjustMethod = "BH",
        qvalueCutoff = 0.2
      )
      if (!is.null(ekegg) && nrow(as.data.frame(ekegg)) > 0) {
        ekegg <- setReadable(ekegg, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
        kegg_res <- as.data.frame(ekegg)
      }
      write.csv(kegg_res, file.path(out_table, paste0(dataset_name, "_KEGG_enrichment.csv")), row.names = FALSE)

      if (!is.null(ego) && nrow(as.data.frame(ego)) > 0) {
        pdf(file.path(out_fig, paste0(dataset_name, "_GO_dotplot.pdf")), width = 9, height = 7)
        print(dotplot(ego, showCategory = 15, title = paste0(dataset_name, " GO Biological Process")))
        dev.off()
      }
      if (!is.null(ekegg) && nrow(as.data.frame(ekegg)) > 0) {
        pdf(file.path(out_fig, paste0(dataset_name, "_KEGG_dotplot.pdf")), width = 9, height = 7)
        print(dotplot(ekegg, showCategory = 15, title = paste0(dataset_name, " KEGG enrichment")))
        dev.off()
      }
    }
  } else {
    write.csv(go_res, file.path(out_table, paste0(dataset_name, "_GO_BP_enrichment.csv")), row.names = FALSE)
    write.csv(kegg_res, file.path(out_table, paste0(dataset_name, "_KEGG_enrichment.csv")), row.names = FALSE)
  }

  # GSEA using all genes ranked by moderated t statistic
  deg_for_gsea <- deg
  gene_df_all <- suppressMessages(clusterProfiler::bitr(deg_for_gsea$Gene, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db))
  deg2 <- merge(deg_for_gsea, gene_df_all, by.x = "Gene", by.y = "SYMBOL")
  deg2 <- deg2[order(abs(deg2$t), decreasing = TRUE), ]
  deg2 <- deg2[!duplicated(deg2$ENTREZID), ]
  geneList <- deg2$t
  names(geneList) <- deg2$ENTREZID
  geneList <- sort(geneList, decreasing = TRUE)
  write.csv(data.frame(ENTREZID = names(geneList), RankScore = geneList), file.path(out_table, paste0(dataset_name, "_GSEA_ranked_geneList.csv")), row.names = FALSE)

  gsea_go <- NULL
  gsea_kegg <- NULL
  if (length(geneList) >= 100) {
    gsea_go <- gseGO(
      geneList = geneList,
      OrgDb = org.Hs.eg.db,
      ont = "BP",
      keyType = "ENTREZID",
      minGSSize = 10,
      maxGSSize = 500,
      pvalueCutoff = 1,
      pAdjustMethod = "BH",
      verbose = FALSE
    )
    gsea_go_res <- as.data.frame(gsea_go)
    write.csv(gsea_go_res, file.path(out_table, paste0(dataset_name, "_GSEA_GO_BP_results.csv")), row.names = FALSE)

    gsea_kegg <- gseKEGG(
      geneList = geneList,
      organism = "hsa",
      minGSSize = 10,
      maxGSSize = 500,
      pvalueCutoff = 1,
      pAdjustMethod = "BH",
      verbose = FALSE
    )
    gsea_kegg_res <- as.data.frame(gsea_kegg)
    write.csv(gsea_kegg_res, file.path(out_table, paste0(dataset_name, "_GSEA_KEGG_results.csv")), row.names = FALSE)

    if (!is.null(gsea_go) && nrow(as.data.frame(gsea_go)) > 0) {
      pdf(file.path(out_fig, paste0(dataset_name, "_GSEA_GO_dotplot.pdf")), width = 10, height = 8)
      print(dotplot(gsea_go, showCategory = 15, title = paste0(dataset_name, " GSEA GO BP")))
      dev.off()
      top_go <- gsea_go@result$ID[1]
      pdf(file.path(out_fig, paste0(dataset_name, "_GSEA_GO_top1_enrichment.pdf")), width = 10, height = 8)
      print(gseaplot2(gsea_go, geneSetID = top_go, title = gsea_go@result$Description[1]))
      dev.off()
    }

    if (!is.null(gsea_kegg) && nrow(as.data.frame(gsea_kegg)) > 0) {
      pdf(file.path(out_fig, paste0(dataset_name, "_GSEA_KEGG_dotplot.pdf")), width = 10, height = 8)
      print(dotplot(gsea_kegg, showCategory = 15, title = paste0(dataset_name, " GSEA KEGG")))
      dev.off()
      top_kegg <- gsea_kegg@result$ID[1]
      pdf(file.path(out_fig, paste0(dataset_name, "_GSEA_KEGG_top1_enrichment.pdf")), width = 10, height = 8)
      print(gseaplot2(gsea_kegg, geneSetID = top_kegg, title = gsea_kegg@result$Description[1]))
      dev.off()
    }
  }

  return(list(deg = deg, deg_sig = deg_sig, go = go_res, kegg = kegg_res, gsea_go = gsea_go, gsea_kegg = gsea_kegg))
}

################################################################################
# 4. Targeted TLR4-axis, NETosis/DAMP, H4, immune scores, and correlations
################################################################################

run_targeted_analysis <- function(expr_mat, meta, dataset_name) {
  out_table <- file.path(TABLE_DIR, dataset_name)
  out_fig <- file.path(FIGURE_DIR, dataset_name)
  if (!dir.exists(out_table)) dir.create(out_table, recursive = TRUE)
  if (!dir.exists(out_fig)) dir.create(out_fig, recursive = TRUE)

  h4 <- make_h4_score(expr_mat)
  marker_list <- load_mcp_markers()
  marker_scores <- compute_marker_scores(expr_mat, marker_list)

  write.csv(
    data.frame(H4_family_genes = h4$genes),
    file.path(out_table, paste0(dataset_name, "_H4_family_genes_used.csv")),
    row.names = FALSE
  )

  retained_marker_df <- do.call(rbind, lapply(names(marker_scores$retained_markers), function(nm) {
    data.frame(Cell_population = nm, Gene = marker_scores$retained_markers[[nm]])
  }))
  write.csv(retained_marker_df, file.path(out_table, paste0(dataset_name, "_immune_score_markers_retained.csv")), row.names = FALSE)

  target_genes <- c("TLR4", "LY96", "MYD88", "IRAK4", "TRAF6", "IL1B", "CXCL8", "HMGB1", "MPO", "ELANE", "PADI4", "S100A8", "S100A9")
  genes_available <- intersect(target_genes, rownames(expr_mat))
  target_expr <- as.data.frame(t(expr_mat[genes_available, , drop = FALSE]), check.names = FALSE)
  target_expr$SampleID_for_analysis <- rownames(target_expr)
  target_expr$H4_score <- as.numeric(h4$score[target_expr$SampleID_for_analysis])

  plot_df <- meta %>%
    dplyr::select(SampleID_for_analysis, GroupFinal) %>%
    left_join(target_expr, by = "SampleID_for_analysis") %>%
    left_join(marker_scores$scores, by = "SampleID_for_analysis")

  write.csv(plot_df, file.path(out_table, paste0(dataset_name, "_targeted_analysis_matrix.csv")), row.names = FALSE)

  # Expression plots for TLR4 axis and NETosis/DAMP markers
  tlr4_axis_genes <- c("TLR4", "LY96", "MYD88", "IRAK4", "TRAF6", "IL1B", "CXCL8")
  net_damp_genes <- c("TLR4", "H4_score", "HMGB1", "MPO", "ELANE", "PADI4", "S100A8", "S100A9")

  p_axis <- make_expression_boxplot(plot_df, tlr4_axis_genes, paste0(dataset_name, " TLR4-axis expression"))
  safe_save_plot(p_axis, file.path(out_fig, paste0(dataset_name, "_TLR4_axis_expression_boxplot.pdf")), width = 11, height = 6)

  p_net <- make_expression_boxplot(plot_df, net_damp_genes, paste0(dataset_name, " NETosis/DAMP-related transcript expression"))
  safe_save_plot(p_net, file.path(out_fig, paste0(dataset_name, "_NETosis_DAMP_expression_boxplot.pdf")), width = 12, height = 7)

  immune_cols <- intersect(c("Neutrophils", "Monocytic lineage", "T cells"), colnames(plot_df))
  if (length(immune_cols) > 0) {
    p_immune <- make_expression_boxplot(plot_df, immune_cols, paste0(dataset_name, " immune-cell enrichment scores"))
    safe_save_plot(p_immune, file.path(out_fig, paste0(dataset_name, "_immune_enrichment_scores.pdf")), width = 9, height = 5)
  }

  # TLR4-axis correlation matrix
  axis_available <- intersect(tlr4_axis_genes, colnames(plot_df))
  cor_mat <- cor(plot_df[, axis_available, drop = FALSE], method = "spearman", use = "pairwise.complete.obs")
  write.csv(cor_mat, file.path(out_table, paste0(dataset_name, "_TLR4_axis_spearman_correlation_matrix.csv")))
  pdf(file.path(out_fig, paste0(dataset_name, "_TLR4_axis_correlation_heatmap.pdf")), width = 7, height = 6)
  pheatmap::pheatmap(cor_mat, display_numbers = TRUE, main = paste0(dataset_name, " TLR4-axis Spearman correlations"))
  dev.off()

  # Unadjusted correlations with TLR4 in all samples and sepsis-only samples
  correlation_targets <- intersect(c("H4_score", "HMGB1", "MPO", "ELANE", "PADI4", "S100A8", "S100A9"), colnames(plot_df))
  cor_all <- do.call(rbind, lapply(correlation_targets, function(g) safe_cor(plot_df, "TLR4", g, method = "spearman")))
  cor_all$FDR <- p.adjust(cor_all$P, method = "BH")
  cor_all$AnalysisSet <- "All samples"

  plot_df_sepsis <- plot_df %>% filter(GroupFinal == "Sepsis")
  cor_sepsis <- do.call(rbind, lapply(correlation_targets, function(g) safe_cor(plot_df_sepsis, "TLR4", g, method = "spearman")))
  cor_sepsis$FDR <- p.adjust(cor_sepsis$P, method = "BH")
  cor_sepsis$AnalysisSet <- "Sepsis only"

  cor_combined <- rbind(cor_all, cor_sepsis)
  write.csv(cor_combined, file.path(out_table, paste0(dataset_name, "_TLR4_NETosis_DAMP_unadjusted_correlations.csv")), row.names = FALSE)

  # Scatter plots for selected correlations
  scatter_targets <- intersect(c("H4_score", "HMGB1", "MPO", "ELANE", "PADI4", "S100A8"), colnames(plot_df_sepsis))
  scatter_plots <- list()
  for (g in scatter_targets) {
    d <- plot_df_sepsis[, c("TLR4", g), drop = FALSE]
    d <- d[complete.cases(d), , drop = FALSE]
    if (nrow(d) >= 5) {
      ct <- suppressWarnings(cor.test(d$TLR4, d[[g]], method = "spearman", exact = FALSE))
      p <- ggplot(d, aes(x = .data[[g]], y = TLR4)) +
        geom_point(size = 1.6, alpha = 0.75) +
        geom_smooth(method = "lm", se = TRUE, linewidth = 0.8) +
        annotate("text", x = Inf, y = Inf, label = paste0("Spearman r = ", round(as.numeric(ct$estimate), 3), "\nP = ", signif(ct$p.value, 3)), hjust = 1.05, vjust = 1.5, size = 4) +
        theme_classic(base_size = 13) +
        labs(title = paste0(dataset_name, ": ", g, " vs TLR4 in sepsis"), x = g, y = "TLR4")
      scatter_plots[[g]] <- p
      safe_save_plot(p, file.path(out_fig, paste0(dataset_name, "_scatter_", g, "_vs_TLR4_sepsis.pdf")), width = 5.5, height = 4.5)
    }
  }
  if (length(scatter_plots) >= 2) {
    combined <- patchwork::wrap_plots(scatter_plots, ncol = 2) + patchwork::plot_annotation(title = paste0(dataset_name, " TLR4 vs NETosis/DAMP markers in sepsis"))
    safe_save_plot(combined, file.path(out_fig, paste0(dataset_name, "_scatter_TLR4_NETosis_DAMP_combined.pdf")), width = 10, height = 4 * ceiling(length(scatter_plots) / 2))
  }

  # Partial Spearman correlations adjusted for immune-cell enrichment scores
  covars <- intersect(c("Neutrophils", "Monocytic lineage", "T cells"), colnames(plot_df_sepsis))
  adj_res <- do.call(rbind, lapply(correlation_targets, function(g) partial_spearman(plot_df_sepsis, "TLR4", g, covars)))
  adj_res$FDR <- p.adjust(adj_res$P, method = "BH")
  adj_res$Covariates <- paste(covars, collapse = "; ")
  write.csv(adj_res, file.path(out_table, paste0(dataset_name, "_TLR4_NETosis_DAMP_partial_spearman_adjusted.csv")), row.names = FALSE)

  if (nrow(adj_res) > 0) {
    adj_res$Gene <- factor(adj_res$Gene, levels = adj_res$Gene)
    adj_res$P_label <- ifelse(is.na(adj_res$P), "NA", ifelse(adj_res$P < 0.001, "p < 0.001", paste0("p = ", sprintf("%.3f", adj_res$P))))
    p_adj <- ggplot(adj_res, aes(x = Gene, y = rho)) +
      geom_col(width = 0.68) +
      geom_hline(yintercept = 0, linetype = "dashed") +
      geom_text(aes(label = P_label), vjust = ifelse(adj_res$rho >= 0, -0.45, 1.25), size = 3.5) +
      theme_classic(base_size = 13) +
      labs(title = paste0(dataset_name, " cell-composition-adjusted correlations with TLR4"), x = "", y = "Partial Spearman rho") +
      theme(axis.text.x = element_text(angle = 30, hjust = 1), plot.title = element_text(hjust = 0.5, face = "bold"))
    safe_save_plot(p_adj, file.path(out_fig, paste0(dataset_name, "_partial_spearman_barplot.pdf")), width = 8.5, height = 5.5)
  }

  return(list(plot_df = plot_df, h4_genes = h4$genes, immune_markers = marker_scores$retained_markers, unadjusted = cor_combined, adjusted = adj_res))
}

################################################################################
# 5. Correlation comparison analysis: TLR4-MYD88 vs TLR4-MPO/HMGB1
################################################################################

run_correlation_comparison <- function(expr_mat, meta, dataset_name) {
  out_table <- file.path(TABLE_DIR, dataset_name)
  out_fig <- file.path(FIGURE_DIR, dataset_name)
  if (!dir.exists(out_table)) dir.create(out_table, recursive = TRUE)
  if (!dir.exists(out_fig)) dir.create(out_fig, recursive = TRUE)

  required <- c("TLR4", "MYD88", "MPO", "HMGB1")
  missing <- setdiff(required, rownames(expr_mat))
  if (length(missing) > 0) {
    warning(dataset_name, ": missing genes for correlation comparison: ", paste(missing, collapse = ", "))
    return(NULL)
  }

  sepsis_samples <- meta$SampleID_for_analysis[meta$GroupFinal == "Sepsis"]
  expr_sub <- expr_mat[required, sepsis_samples, drop = FALSE]
  dat <- as.data.frame(t(expr_sub), check.names = FALSE) %>% tibble::rownames_to_column("SampleID")
  dat <- dat[complete.cases(dat), , drop = FALSE]
  n <- nrow(dat)
  if (n < 10) {
    warning(dataset_name, ": insufficient sepsis samples for correlation comparison.")
    return(NULL)
  }

  r_tlr4_myd88 <- cor(dat$TLR4, dat$MYD88, method = "pearson")
  r_tlr4_mpo <- cor(dat$TLR4, dat$MPO, method = "pearson")
  r_tlr4_hmgb1 <- cor(dat$TLR4, dat$HMGB1, method = "pearson")
  r_myd88_mpo <- cor(dat$MYD88, dat$MPO, method = "pearson")
  r_myd88_hmgb1 <- cor(dat$MYD88, dat$HMGB1, method = "pearson")

  test_mpo <- cocor::cocor.dep.groups.overlap(
    r.jk = r_tlr4_myd88, r.jh = r_tlr4_mpo, r.kh = r_myd88_mpo,
    n = n, alternative = "two.sided", test = c("steiger1980", "williams1959")
  )
  test_hmgb1 <- cocor::cocor.dep.groups.overlap(
    r.jk = r_tlr4_myd88, r.jh = r_tlr4_hmgb1, r.kh = r_myd88_hmgb1,
    n = n, alternative = "two.sided", test = c("steiger1980", "williams1959")
  )

  fisher_z_test_independent <- function(r1, r2, n1, n2) {
    z1 <- atanh(r1)
    z2 <- atanh(r2)
    se <- sqrt(1 / (n1 - 3) + 1 / (n2 - 3))
    z <- (z1 - z2) / se
    p <- 2 * pnorm(-abs(z))
    c(z = z, p = p)
  }
  fisher_mpo <- fisher_z_test_independent(r_tlr4_myd88, r_tlr4_mpo, n, n)
  fisher_hmgb1 <- fisher_z_test_independent(r_tlr4_myd88, r_tlr4_hmgb1, n, n)

  result <- data.frame(
    Dataset = dataset_name,
    Group = "Sepsis patients",
    N = n,
    Comparison = c("TLR4-MYD88 vs TLR4-MPO", "TLR4-MYD88 vs TLR4-HMGB1"),
    r_TLR4_MYD88 = c(r_tlr4_myd88, r_tlr4_myd88),
    r_TLR4_Target = c(r_tlr4_mpo, r_tlr4_hmgb1),
    r_MYD88_Target = c(r_myd88_mpo, r_myd88_hmgb1),
    Steiger_p = c(test_mpo@steiger1980$p.value, test_hmgb1@steiger1980$p.value),
    Williams_p = c(test_mpo@williams1959$p.value, test_hmgb1@williams1959$p.value),
    Fisher_z = c(fisher_mpo["z"], fisher_hmgb1["z"]),
    Fisher_p = c(fisher_mpo["p"], fisher_hmgb1["p"])
  )
  result$Steiger_FDR <- p.adjust(result$Steiger_p, method = "BH")
  result$Williams_FDR <- p.adjust(result$Williams_p, method = "BH")
  result$Fisher_FDR <- p.adjust(result$Fisher_p, method = "BH")
  result$Decoupling_type <- ifelse(
    sign(result$r_TLR4_MYD88) != sign(result$r_TLR4_Target),
    "directional decoupling",
    ifelse(abs(result$r_TLR4_MYD88) > abs(result$r_TLR4_Target), "attenuated / partial decoupling", "no decoupling")
  )
  result$Conclusion <- ifelse(result$Steiger_FDR < 0.05, paste0("Significant ", result$Decoupling_type), "Not significant after FDR correction")
  write.csv(result, file.path(out_table, paste0(dataset_name, "_correlation_comparison_cocor_results.csv")), row.names = FALSE)

  p1 <- ggpubr::ggscatter(dat, x = "TLR4", y = "MYD88", add = "reg.line", conf.int = TRUE, cor.coef = TRUE, cor.method = "pearson", title = "TLR4-MYD88 axis")
  p2 <- ggpubr::ggscatter(dat, x = "TLR4", y = "MPO", add = "reg.line", conf.int = TRUE, cor.coef = TRUE, cor.method = "pearson", title = "TLR4-MPO / NETosis")
  p3 <- ggpubr::ggscatter(dat, x = "TLR4", y = "HMGB1", add = "reg.line", conf.int = TRUE, cor.coef = TRUE, cor.method = "pearson", title = "TLR4-HMGB1 / DAMP")
  fig <- ggpubr::ggarrange(p1, p2, p3, ncol = 3)
  safe_save_plot(fig, file.path(out_fig, paste0(dataset_name, "_correlation_comparison_scatterplots.pdf")), width = 12, height = 4, dpi = 600)

  return(result)
}

################################################################################
# 6. Main workflow
################################################################################

cat("\nStarting supplementary analysis workflow...\n")
cat("Data directory:", DATA_DIR, "\n")
cat("Results directory:", RESULTS_DIR, "\n\n")

# Discovery cohort: GSE65682
cat("Reading discovery cohort GSE65682...\n")
discovery_expr_raw <- read_expression_matrix(DISCOVERY_EXPR_FILE)
discovery_meta_raw <- read_metadata(DISCOVERY_META_FILE)
discovery_aligned <- align_expression_metadata(discovery_expr_raw, discovery_meta_raw)
discovery_expr <- discovery_aligned$expr
discovery_meta <- discovery_aligned$meta
cat("GSE65682 expression matrix:", paste(dim(discovery_expr), collapse = " x "), "\n")
cat("GSE65682 group distribution:\n")
print(table(discovery_meta$GroupFinal))

cat("Running discovery DEG, GO, KEGG, and GSEA analyses...\n")
discovery_deg <- run_deg_enrichment(discovery_expr, discovery_meta, "GSE65682")

cat("Running discovery targeted TLR4/NETosis/DAMP analyses...\n")
discovery_targeted <- run_targeted_analysis(discovery_expr, discovery_meta, "GSE65682")

cat("Running discovery correlation comparison analyses...\n")
discovery_cocor <- run_correlation_comparison(discovery_expr, discovery_meta, "GSE65682")

# Validation cohort: GSE95233
if (file.exists(VALIDATION_EXPR_FILE) && file.exists(VALIDATION_META_FILE)) {
  cat("\nReading validation cohort GSE95233...\n")
  validation_expr_raw <- read_expression_matrix(VALIDATION_EXPR_FILE)
  validation_meta_raw <- read_metadata(VALIDATION_META_FILE)
  validation_aligned <- align_expression_metadata(validation_expr_raw, validation_meta_raw)
  validation_expr <- validation_aligned$expr
  validation_meta <- validation_aligned$meta
  cat("GSE95233 expression matrix:", paste(dim(validation_expr), collapse = " x "), "\n")
  cat("GSE95233 group distribution:\n")
  print(table(validation_meta$GroupFinal))

  cat("Running validation DEG, GO, KEGG, and GSEA analyses...\n")
  validation_deg <- run_deg_enrichment(validation_expr, validation_meta, "GSE95233")

  cat("Running validation targeted TLR4/NETosis/DAMP analyses...\n")
  validation_targeted <- run_targeted_analysis(validation_expr, validation_meta, "GSE95233")

  cat("Running validation correlation comparison analyses...\n")
  validation_cocor <- run_correlation_comparison(validation_expr, validation_meta, "GSE95233")
} else {
  warning("Validation files were not found. GSE95233 validation analysis was skipped.")
}

################################################################################
# 7. Summary report and session information
################################################################################

summary_file <- file.path(REPORT_DIR, "analysis_summary.txt")
sink(summary_file)
cat("Supplementary analysis summary\n")
cat("==============================\n\n")
cat("Discovery cohort: GSE65682\n")
cat("Expression matrix dimensions: ", paste(dim(discovery_expr), collapse = " x "), "\n", sep = "")
cat("Group distribution:\n")
print(table(discovery_meta$GroupFinal))
cat("\nDiscovery significant DEGs: ", nrow(discovery_deg$deg_sig), "\n", sep = "")
cat("Discovery H4-family genes used:\n")
print(discovery_targeted$h4_genes)
cat("\nDiscovery adjusted partial correlations:\n")
print(discovery_targeted$adjusted)
cat("\nDiscovery correlation comparison results:\n")
print(discovery_cocor)

if (exists("validation_expr")) {
  cat("\n\nValidation cohort: GSE95233\n")
  cat("Expression matrix dimensions: ", paste(dim(validation_expr), collapse = " x "), "\n", sep = "")
  cat("Group distribution:\n")
  print(table(validation_meta$GroupFinal))
  cat("\nValidation significant DEGs: ", nrow(validation_deg$deg_sig), "\n", sep = "")
  cat("Validation H4-family genes used:\n")
  print(validation_targeted$h4_genes)
  cat("\nValidation adjusted partial correlations:\n")
  print(validation_targeted$adjusted)
  cat("\nValidation correlation comparison results:\n")
  print(validation_cocor)
}

cat("\n\nSession information\n")
cat("===================\n")
print(sessionInfo())
sink()

sink(file.path(REPORT_DIR, "sessionInfo.txt"))
print(sessionInfo())
sink()

cat("\nAnalysis completed successfully.\n")
cat("Results saved in:", RESULTS_DIR, "\n")
cat("Summary report:", summary_file, "\n")
