#!/usr/bin/env Rscript
# Step 5: Sample-level QC — PCA and hierarchical clustering
# Run inside container: docker compose run --rm rsv Rscript scripts/05_clustering.R
#
# Also used for Project 2027 (results/Project_2027/06_clustering), just with
# a different vst_counts_all_samples.csv / meta CSV passed as args.
#
# Input:
#   - <out_dir>/vst_counts_all_samples.csv  (VST-normalised, all samples in this batch)
#   - <meta_file>  (this batch's sample sheet)
#
# Output:
#   - pca_samples.pdf          (PCA, all samples in this batch, colored by ORF + shaped by condition)
#   - sample_distance.pdf      (hierarchical clustering heatmap on VST Euclidean distances)
#   - sample_correlation.pdf   (Pearson correlation heatmap)

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(RColorBrewer)
  library(dplyr)
})

cat(format(Sys.time()), ": Starting Step 5 - Sample clustering QC\n")

# ---- Paths ----
args <- commandArgs(trailingOnly = TRUE)
vst_file  <- args[1]
meta_file <- args[2]
out_dir   <- args[3]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Load data ----
cat(format(Sys.time()), ": Loading VST counts...\n")
vst_mat <- as.matrix(read.csv(vst_file, row.names = 1, check.names = FALSE))
cat("  Matrix:", nrow(vst_mat), "genes x", ncol(vst_mat), "samples\n")

meta <- read.csv(meta_file, check.names = FALSE, stringsAsFactors = FALSE)
meta$corrected_sample <- gsub("\\?", "", meta$corrected_sample)

parse_corrected <- function(name) {
  if (grepl("_GFP[+-]", name)) {
    cond_raw <- sub("^.*_(GFP[+-].*)$", "\\1", name)
    rep_set <- sub("^GFP[+-]_rep", "", cond_raw)
    if (rep_set == cond_raw) rep_set <- ""
    cond <- sub("_rep.*$", "", cond_raw)
    orf <- sub(paste0("_", cond_raw), "", name, fixed=TRUE)
    group <- if (nchar(rep_set) == 0) orf else paste0(orf, "_r", rep_set)
    return(data.frame(orf = orf, condition = cond, rep_set = rep_set, group = group, stringsAsFactors = FALSE))
  } else {
    cond_raw <- sub("^.*-", "", name)
    rep_set  <- sub("^[a-z]+", "", cond_raw)
    cond     <- sub("[0-9]+$", "", cond_raw)
    orf      <- sub(paste0("-", cond_raw), "", name, fixed=TRUE)
    group    <- if (nchar(rep_set) == 0) orf else paste0(orf, "_r", rep_set)
    return(data.frame(orf = orf, condition = cond, rep_set = rep_set, group = group, stringsAsFactors = FALSE))
  }
}
parsed         <- do.call(rbind, lapply(meta$corrected_sample, parse_corrected))
meta$orf       <- parsed$orf
meta$condition <- parsed$condition

meta$condition[meta$condition == "GFP+"] <- "expressed"
meta$condition[meta$condition == "GFP-"] <- "control"
meta$orf[meta$orf == "Empty"] <- "pMH_empty"

# Align metadata to VST column order
meta <- meta[match(colnames(vst_mat), meta$corrected_sample), ]
rownames(meta) <- meta$corrected_sample

# ---- Colors ----
orf_levels <- unique(meta$orf)
orf_colors <- setNames(
  colorRampPalette(brewer.pal(8, "Set2"))(length(orf_levels)),
  orf_levels
)
cond_colors <- c(expressed = "#E41A1C", control = "#377EB8")

# ============================================================
# 1. PCA (top 500 most variable genes)
# ============================================================
cat(format(Sys.time()), ": Computing PCA...\n")

rv     <- apply(vst_mat, 1, var)
top500 <- vst_mat[order(rv, decreasing = TRUE)[seq_len(min(500, nrow(vst_mat)))], ]
pca    <- prcomp(t(top500), scale. = FALSE)

pct_var <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
pca_df  <- as.data.frame(pca$x[, 1:2])
pca_df$sample    <- rownames(pca_df)
pca_df$orf       <- meta[pca_df$sample, "orf"]
pca_df$condition <- meta[pca_df$sample, "condition"]

p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2,
                             color = orf, shape = condition, label = sample)) +
  geom_point(size = 4, alpha = 0.9) +
  geom_text_repel(size = 2.8, show.legend = FALSE, max.overlaps = 20) +
  scale_color_manual(values = orf_colors) +
  scale_shape_manual(values = c(expressed = 16, control = 1)) +
  labs(
    title    = sprintf("PCA — all %d RSV samples (top 500 variable genes)", nrow(pca_df)),
    x        = sprintf("PC1 (%s%%)", pct_var[1]),
    y        = sprintf("PC2 (%s%%)", pct_var[2]),
    color    = "ORF",
    shape    = "Condition"
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "right")

# A fixed 8" width is fine for a handful of ORFs (Project 1939), but with
# ~100+ ORFs (Project 2027) the color legend alone can force ggplot2's layout
# to squeeze the plot panel toward zero width, which crashes ggrepel's label
# placement ("Viewport has zero dimension(s)"). Scale canvas width with the
# number of legend entries so this stays robust across batch sizes.
pca_pdf_width <- max(8, length(orf_levels) * 0.15)
pdf(file.path(out_dir, "pca_samples.pdf"), width = pca_pdf_width, height = 6)
print(p_pca)
dev.off()
cat("  Saved pca_samples.pdf\n")

# ============================================================
# 2. Sample distance heatmap (Euclidean on VST)
# ============================================================
cat(format(Sys.time()), ": Computing sample distance heatmap...\n")

sampleDists <- dist(t(vst_mat), method = "euclidean")
distMat     <- as.matrix(sampleDists)

annot_col <- data.frame(
  ORF       = meta$orf,
  Condition = meta$condition,
  row.names = meta$corrected_sample
)
annot_colors <- list(
  ORF       = orf_colors,
  Condition = cond_colors
)

pdf(file.path(out_dir, "sample_distance.pdf"), width = 9, height = 8)
pheatmap(
  distMat,
  clustering_distance_rows    = sampleDists,
  clustering_distance_cols    = sampleDists,
  clustering_method           = "complete",
  annotation_col              = annot_col,
  annotation_row              = annot_col,
  annotation_colors           = annot_colors,
  color                       = colorRampPalette(rev(brewer.pal(9, "Blues")))(100),
  main                        = "Sample Euclidean distances (VST)",
  fontsize                    = 9,
  border_color                = NA
)
dev.off()
cat("  Saved sample_distance.pdf\n")

# ============================================================
# 3. Sample correlation heatmap (Pearson on VST)
# ============================================================
cat(format(Sys.time()), ": Computing sample correlation heatmap...\n")

corMat <- cor(vst_mat, method = "pearson")

pdf(file.path(out_dir, "sample_correlation.pdf"), width = 9, height = 8)
pheatmap(
  corMat,
  clustering_method = "complete",
  annotation_col    = annot_col,
  annotation_row    = annot_col,
  annotation_colors = annot_colors,
  color             = colorRampPalette(brewer.pal(9, "YlOrRd"))(100),
  breaks            = seq(0.85, 1, length.out = 101),
  main              = "Sample Pearson correlation (VST)",
  fontsize          = 9,
  border_color      = NA
)
dev.off()
cat("  Saved sample_correlation.pdf\n")

cat("\n", format(Sys.time()), ": Step 5 complete. Results in", out_dir, "\n")
