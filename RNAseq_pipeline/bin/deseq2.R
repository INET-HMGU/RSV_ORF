#!/usr/bin/env Rscript
# Step 4: tximport + DESeq2 differential expression analysis
# Run inside container: docker exec macrophage Rscript /rsv/scripts/04_deseq2.R
#
# Input:
#   - Kallisto quant: /rsv_data/results/04_kallisto_quant/{fastq_id}/abundance.tsv
#   - Ensembl 115 GTF: /data/reference/Homo_sapiens.GRCh38.115.gtf.gz
#   - Sample metadata: /rsv_data/RSV_transcriptomics_Project_1939_samples.xlsx
#
# Design (two-stage):
#   Stage 1 – dispersion estimation: ~ group + condition  (6 params, 4 residual df)
#   Stage 2 – Wald test:             ~ group + group:condition  (10 params, 0 residual df — saturated)
#   Saturated stage-2 model is expected at n=1 per condition per ORF; dispersions are borrowed
#   across genes via the empirical Bayes trend estimated in stage 1.
# Per-ORF LFC and padj: apeglm-shrunk coefficient group<orf>.conditionexpressed from stage-2 model
#
# Complete pairs included in DEG (orf+rep_set must have both expressed and control):
#   RB_NS1.1, RB_NS2.1, RA_L.11, RB_N.1_r2, pMH_empty
# Excluded (single condition only):
#   RB_L.11-expressed, RB_P.1-expressed, RB_N.1-expressed (no matching control), RB_M2-2.1-control
#
# Output: /rsv_data/results/04_deseq2/
#   - txi.rds                              (tximport object, all 14 samples)
#   - dds.rds                              (DESeqDataSet, complete pairs only)
#   - DEG_{orf}_expressed_vs_control_*.csv (one file per ORF)
#   - vst_counts_all_samples.csv           (VST-normalised matrix, all 14 samples, for PCA/clustering)
#   - deg_summary_*.csv                    (per-ORF DEG counts)

suppressPackageStartupMessages({
  library(tximport)
  library(DESeq2)
  library(dplyr)
})

cat(format(Sys.time()), ": Starting Step 4 - tximport + DESeq2\n")

# ---- Thresholds ----
padj_thresh <- as.numeric(Sys.getenv("PADJ_THRESH", "0.05"))
lfc_thresh  <- as.numeric(Sys.getenv("LFC_THRESH", "1"))  # 2-fold default
cat(sprintf("  Thresholds: padj < %g, |log2FC| > %g\n", padj_thresh, lfc_thresh))
thresh_str <- sprintf("p%g_lfc%g", padj_thresh, lfc_thresh)

# ---- Paths ----
args <- commandArgs(trailingOnly = TRUE)
quant_dir <- args[1]
gtf_file  <- args[2]
meta_file <- args[3]
out_dir   <- args[4]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# 1. Parse metadata
# ============================================================
cat(format(Sys.time()), ": Parsing metadata...\n")
meta <- read.csv(meta_file, check.names = FALSE, stringsAsFactors = FALSE)
meta$corrected_sample <- gsub("\\?", "", meta$corrected_sample)

# Parse corrected_sample → orf, condition, rep_set, group
# Format: {orf}-{condition[digit]}  e.g. RB_N.1-expressed2, RB_M2-2.1-control
# rep_set: trailing digit on condition ("" for first rep, "2" for second, etc.)
# group: orf for rep_set=="", orf_r{digit} otherwise — keeps replicate sets separate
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
meta$rep_set   <- parsed$rep_set
meta$group     <- parsed$group

meta$condition[meta$condition == "GFP+"] <- "expressed"
meta$condition[meta$condition == "GFP-"] <- "control"
meta$group[meta$group == "Empty"] <- "pMH_empty"

cat("  Samples:\n")
print(meta[, c("Sample_Name", "corrected_sample", "orf", "condition", "group")], row.names = FALSE)

# ============================================================
# 2. Build tx2gene from Ensembl 115 GTF
# ============================================================
cat("\n", format(Sys.time()), ": Building tx2gene from GTF...\n")

tx_lines <- system(
  paste0("zcat ", gtf_file, " | awk -F'\\t' '$3==\"transcript\"'"),
  intern = TRUE
)

# Transcript IDs are built WITH their version suffix so they match kallisto's
# target_id exactly (the cDNA FASTA headers are versioned, e.g.
# "ENST00000622028.1"). This matters because the RSV ORF IDs contain dots as
# part of the name (RA_L.1, RB_M2-2.1): with tximport's ignoreTxVersion=TRUE
# every dot-suffix is stripped, so RA_L.1 and RA_L.11 both collapse to "RA_L",
# match nothing in tx2gene, and all 215 viral ORFs are silently dropped from
# the gene-level matrix (only GFP_pMH, which has no dot, survived).
# Exact versioned matching keeps them, and costs nothing: every Ensembl
# transcript present in both the FASTA and the GTF carries the same version.
tx_id_base       <- sub('.*transcript_id "([^"]+)".*',      '\\1', tx_lines)
tx_version       <- sub('.*transcript_version "([^"]+)".*', '\\1', tx_lines)
has_tx_version   <- grepl('transcript_version "', tx_lines, fixed = TRUE)
tx_id            <- ifelse(has_tx_version, paste0(tx_id_base, ".", tx_version), tx_id_base)
gene_id          <- sub('.*gene_id "([^"]+)".*',        '\\1', tx_lines)
gene_name_raw    <- sub('.*gene_name "([^"]+)".*',      '\\1', tx_lines)
gene_biotype_raw <- sub('.*gene_biotype "([^"]+)".*',   '\\1', tx_lines)
has_gene_name    <- grepl('gene_name "',    tx_lines, fixed = TRUE)
has_gene_biotype <- grepl('gene_biotype "', tx_lines, fixed = TRUE)
gene_name        <- ifelse(has_gene_name,    gene_name_raw,    gene_id)
gene_biotype     <- ifelse(has_gene_biotype, gene_biotype_raw, "unknown")

kallisto_sample1 <- file.path(quant_dir, meta$Sample_Name[1], "abundance.tsv")
if (file.exists(kallisto_sample1)) {
  kallisto_data <- read.delim(kallisto_sample1, stringsAsFactors = FALSE)
  custom_tx <- setdiff(kallisto_data$target_id, tx_id)
  # Keep only genuinely non-Ensembl targets (RSV ORFs, GFP). The cDNA FASTA
  # also carries ~19,600 ENST transcripts that are absent from this GTF
  # release; those must stay unmatched so tximport drops them as before,
  # rather than being turned into spurious single-transcript "genes".
  custom_tx <- custom_tx[!grepl("^ENST[0-9]+", custom_tx)]
  if (length(custom_tx) > 0) {
    cat("  Adding", length(custom_tx), "custom transcripts (RSV ORFs, GFP, etc.) to mapping...\n")
    tx_id        <- c(tx_id, custom_tx)
    gene_id      <- c(gene_id, custom_tx)
    gene_name    <- c(gene_name, custom_tx)
    gene_biotype <- c(gene_biotype, rep("protein_coding", length(custom_tx)))
  }
}

tx2gene   <- data.frame(TXNAME = tx_id, GENEID = gene_id, stringsAsFactors = FALSE)
gene_info <- unique(data.frame(GENEID = gene_id, gene_name = gene_name,
                               stringsAsFactors = FALSE))

pc_gene_ids <- unique(gene_id[gene_biotype == "protein_coding"])
cat("  Transcripts:", nrow(tx2gene), "-> Genes:", length(unique(tx2gene$GENEID)),
    "(protein-coding:", length(pc_gene_ids), ")\n")

write.csv(
  data.frame(tx_id = tx2gene$TXNAME, gene_id = tx2gene$GENEID, gene_name = gene_name,
             gene_biotype = gene_biotype, stringsAsFactors = FALSE),
  file.path(out_dir, "tx2gene.csv"), row.names = FALSE
)

# ============================================================
# 3. tximport — all 14 samples (for VST normalised count matrix)
# ============================================================
txi_file <- file.path(out_dir, "txi.rds")
if (file.exists(txi_file)) {
  cat("\n", format(Sys.time()), ": Loading existing txi.rds...\n")
  txi <- readRDS(txi_file)
} else {
  cat("\n", format(Sys.time()), ": Importing kallisto results with tximport...\n")
  files <- file.path(quant_dir, meta$Sample_Name, "abundance.tsv")
  names(files) <- meta$Sample_Name
  existing_files <- files[file.exists(files)]
  txi <- tximport(existing_files, type = "kallisto", tx2gene = tx2gene,
                  ignoreTxVersion = FALSE, countsFromAbundance = "no")
  cat("  Gene-level count matrix:", nrow(txi$counts), "genes x", ncol(txi$counts), "samples\n")
  saveRDS(txi, txi_file)
}

# Ensure meta only contains samples that were successfully imported
meta <- meta[meta$Sample_Name %in% colnames(txi$counts), ]


# Post-quantification filter: retain protein-coding genes only
pc_in_txi <- intersect(pc_gene_ids, rownames(txi$counts))
txi$counts    <- txi$counts[pc_in_txi, ]
txi$abundance <- txi$abundance[pc_in_txi, ]
txi$length    <- txi$length[pc_in_txi, ]
cat("  After protein-coding filter:", length(pc_in_txi), "genes\n")

# ============================================================
# 4. DESeq2 — complete pairs only
# ============================================================
# Complete pairs: groups (orf + rep_set) with both expressed and control present
group_counts    <- table(meta$group, meta$condition)
complete_groups <- rownames(group_counts)[
  group_counts[, "expressed"] >= 1 & group_counts[, "control"] >= 1
]

meta_deg      <- meta[meta$group %in% complete_groups, ]
complete_orfs <- sort(unique(meta_deg$orf))
cat("\n", format(Sys.time()),
    ": ORF pairs for DEG:", paste(complete_orfs, collapse = ", "), "\n")

meta_deg$orf       <- factor(meta_deg$orf)
meta_deg$group     <- factor(meta_deg$group)
meta_deg$group     <- relevel(meta_deg$group, ref = "pMH_empty") # Set empty vector as reference
meta_deg$condition <- factor(meta_deg$condition, levels = c("control", "expressed"))
rownames(meta_deg) <- meta_deg$Sample_Name

cat("  Samples included in DEG analysis:", nrow(meta_deg), "\n")

dds_file <- file.path(out_dir, "dds.rds")
if (file.exists(dds_file)) {
  cat("  Loading existing dds.rds — skipping DESeq2 refit\n")
  dds <- readRDS(dds_file)
  # User explicitly requested to skip DEG fold-change calculations
  # We just need to load txi and jump straight to VST!
}

# ============================================================
# 5. VST-normalised counts for all 14 samples (clustering / PCA)
# ============================================================
cat("\n", format(Sys.time()), ": Computing VST-normalised counts (all samples)...\n")
dds_all <- DESeqDataSetFromTximport(
  list(
    abundance           = txi$abundance,
    counts              = txi$counts,
    length              = txi$length,
    countsFromAbundance = txi$countsFromAbundance
  ),
  colData = meta,
  design  = ~ 1
)
keep_all <- rowSums(counts(dds_all) >= 10) >= 3
dds_all  <- dds_all[keep_all, ]
vst_mat  <- assay(vst(dds_all, blind = TRUE))
colnames(vst_mat) <- meta$corrected_sample[match(colnames(vst_mat), meta$Sample_Name)]
write.csv(as.data.frame(vst_mat), file.path(out_dir, "vst_counts_all_samples.csv"))
cat("  VST matrix:", nrow(vst_mat), "genes x", ncol(vst_mat), "samples\n")

# User explicitly requested to skip DEG fold-change calculations
cat("  Skipping DEG fold-change calculations as requested. Exiting.\n")
quit(save = "no", status = 0)

# ============================================================
# 6. Extracting ORF-specific results and fold changes
# ============================================================
cat("\n", format(Sys.time()), ": Extracting ORF-specific results and fold changes (apeglm)...\n")

summary_rows <- list()

# Helper function to get group name for a given orf
get_group_for_orf <- function(orf_name) {
  unique(meta_deg$group[meta_deg$orf == orf_name])
}

for (orf in complete_orfs) {
  group_name <- get_group_for_orf(orf)
  coef_name  <- paste0("group", group_name, ".conditionexpressed")
  
  cat(sprintf("  Processing %s (coef: %s)...\n", orf, coef_name))
  
  # Run lfcShrink specifically for this ORF's coefficient
  res_raw <- results(dds, name = coef_name, cooksCutoff = FALSE)
  res_orf <- lfcShrink(dds, coef = coef_name, type = "apeglm", res = res_raw, quiet = TRUE)
  
  res_df <- as.data.frame(res_orf) %>%
    tibble::rownames_to_column("gene_id") %>%
    left_join(gene_info, by = c("gene_id" = "GENEID")) %>%
    select(gene_id, gene_name, log2FoldChange, baseMean, pvalue, padj) %>%
    arrange(padj)

  fname <- paste0("DEG_", orf, "_expressed_vs_control_", thresh_str, ".csv")
  write.csv(res_df, file.path(out_dir, fname), row.names = FALSE)

  sig  <- res_df %>% filter(!is.na(padj), padj < padj_thresh, abs(log2FoldChange) > lfc_thresh)
  up   <- sum(sig$log2FoldChange > 0)
  down <- sum(sig$log2FoldChange < 0)
  cat(sprintf("  %-12s  DEGs: %d (%d up, %d down)\n", orf, nrow(sig), up, down))

  summary_rows[[orf]] <- data.frame(
    orf        = orf,
    comparison = "expressed_vs_control",
    total_DEG  = nrow(sig),
    up         = up,
    down       = down,
    stringsAsFactors = FALSE
  )
}

# ============================================================
# 6.5. Comparing all ORF-expressed samples against pMH-empty-expressed
# ============================================================
cat("\n", format(Sys.time()), ": Comparing ORF-expressed samples against pMH_empty-expressed...\n")

# Use all 14 samples to estimate size factors and dispersions under ~ group + condition
meta_all <- meta
meta_all$group <- factor(meta_all$group)
meta_all$condition <- factor(meta_all$condition, levels = c("control", "expressed"))
rownames(meta_all) <- meta_all$Sample_Name
meta_all$group_condition <- factor(paste0(meta_all$group, "_", meta_all$condition))
meta_all$group_condition <- relevel(meta_all$group_condition, ref = "pMH_empty_expressed")

dds_all_groups <- DESeqDataSetFromTximport(txi, colData = meta_all, design = ~ group + condition)
# Pre-filter using same rule: keep genes with >= 10 counts in at least 3 samples
keep_all_groups <- rowSums(counts(dds_all_groups) >= 10) >= 3
dds_all_groups <- dds_all_groups[keep_all_groups, ]
cat("  Genes after filtering for all-samples model:", nrow(dds_all_groups), "\n")

# Estimate size factors and dispersions
dds_all_groups <- estimateSizeFactors(dds_all_groups)
dds_all_groups <- estimateDispersions(dds_all_groups)

# Change design to combined factor and fit coefficients
design(dds_all_groups) <- ~ group_condition
dds_all_groups <- nbinomWaldTest(dds_all_groups)
saveRDS(dds_all_groups, file.path(out_dir, "dds_all_groups.rds"))

# Groups to compare (all groups that have an expressed sample, except pMH_empty itself)
expressed_groups <- setdiff(
  unique(meta_all$group[meta_all$condition == "expressed"]),
  "pMH_empty"
)

# Loop and extract results
for (grp in sort(expressed_groups)) {
  coef_name <- paste0("group_condition_", grp, "_expressed_vs_pMH_empty_expressed")
  
  cat(sprintf("  Comparing %s-expressed vs pMH_empty-expressed (coef: %s)...\n", grp, coef_name))
  
  # Run lfcShrink with apeglm
  res_raw <- results(dds_all_groups, name = coef_name, cooksCutoff = FALSE)
  res_shrunk <- lfcShrink(dds_all_groups, coef = coef_name, type = "apeglm", res = res_raw, quiet = TRUE)
  
  res_df <- as.data.frame(res_shrunk) %>%
    tibble::rownames_to_column("gene_id") %>%
    left_join(gene_info, by = c("gene_id" = "GENEID")) %>%
    select(gene_id, gene_name, log2FoldChange, baseMean, pvalue, padj) %>%
    arrange(padj)

  fname <- paste0("DEG_", grp, "_expressed_vs_pMH_empty_expressed_", thresh_str, ".csv")
  write.csv(res_df, file.path(out_dir, fname), row.names = FALSE)

  sig  <- res_df %>% filter(!is.na(padj), padj < padj_thresh, abs(log2FoldChange) > lfc_thresh)
  up   <- sum(sig$log2FoldChange > 0)
  down <- sum(sig$log2FoldChange < 0)
  cat(sprintf("  %-12s  DEGs: %d (%d up, %d down)\n", grp, nrow(sig), up, down))

  # Add to summary_rows list (use grp as list key to avoid collision with previous orfs)
  summary_rows[[paste0(grp, "_vs_pMH_empty")]] <- data.frame(
    orf        = grp,
    comparison = "expressed_vs_pMH_empty_expressed",
    total_DEG  = nrow(sig),
    up         = up,
    down       = down,
    stringsAsFactors = FALSE
  )
}

# ============================================================
# 7. Summary
# ============================================================
summary_df <- do.call(rbind, summary_rows)
rownames(summary_df) <- NULL
write.csv(summary_df, file.path(out_dir, paste0("deg_summary_", thresh_str, ".csv")),
          row.names = FALSE)

cat("\n========================================\n")
cat(sprintf("DEG Summary (padj < %g, |log2FC| > %g)\n", padj_thresh, lfc_thresh))
cat("========================================\n")
print(summary_df, row.names = FALSE)
cat("\n", format(Sys.time()), ": Step 4 complete. Results in", out_dir, "\n")
