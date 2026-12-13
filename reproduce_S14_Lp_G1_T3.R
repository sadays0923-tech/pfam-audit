#!/usr/bin/env Rscript
# Reproduce one row block of Table S14 (L. perenne G1, T3 contrast) with limma::camera.
#
# Usage:
#   Rscript reproduce_S14_Lp_G1_T3.R <data_dir> [out.csv]
#
# <data_dir> must contain:
#   data_Lper/counts/gene_counts_G1.csv            (gene_id + 6 libraries: 3 T1, 3 T3)
#   data_Lper/pfam/Lper_family_assignment.csv      (gene_id, family, coverage)
#   (optionally) pfam/Lper_family_assignment.csv   (same file, catalogue layout)
#
# Expected output: reproduce/expected_S14_Lp_G1_T3.csv

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("usage: reproduce_S14_Lp_G1_T3.R <data_dir> [out.csv]")
data_dir <- args[1]
out_csv <- if (length(args) >= 2) args[2] else "reproduced_S14_Lp_G1_T3.csv"
suppressPackageStartupMessages(library(limma))

counts_file <- file.path(data_dir, "data_Lper/counts/gene_counts_G1.csv")
fam_file <- file.path(data_dir, "data_Lper/pfam/Lper_family_assignment.csv")
if (!file.exists(fam_file)) fam_file <- file.path(data_dir, "pfam/Lper_family_assignment.csv")
stopifnot(file.exists(counts_file), file.exists(fam_file))

counts <- as.matrix(read.csv(counts_file, row.names = 1, check.names = FALSE))
fam <- read.csv(fam_file, stringsAsFactors = FALSE)
fam <- fam[fam$coverage >= 0.7, ]

# columns: first three T1 libraries, last three T3 libraries
ctrl <- colnames(counts)[1:3]
case <- colnames(counts)[4:6]
x <- counts[, c(ctrl, case)]
x <- x[rowSums(x >= 10) >= 3, , drop = FALSE]
cpm <- log2(t(t(x) / colSums(x) * 1e6) + 1)

grp <- factor(c(rep("ctrl", 3), rep("case", 3)), levels = c("ctrl", "case"))
design <- model.matrix(~ 0 + grp)
colnames(design) <- levels(grp)
cm <- makeContrasts(case - ctrl, levels = design)

idx <- split(fam$gene_id, fam$family)
idx <- lapply(idx, function(z) intersect(z, rownames(cpm)))
idx <- idx[lengths(idx) >= 10]

rows <- list()
for (setting in c("default_0.01", "empirical_NA")) {
  cor <- if (setting == "default_0.01") 0.01 else NA
  cam <- camera(cpm, idx, design, contrast = cm, sort = FALSE, inter.gene.cor = cor)
  if (!"Correlation" %in% names(cam)) cam$Correlation <- if (is.na(cor)) NA else cor
  cam$family <- rownames(cam)
  cam$cor_setting <- setting
  rows[[setting]] <- cam
}
res <- do.call(rbind, rows)
res <- res[, c("cor_setting", "family", "NGenes", "Direction", "PValue", "FDR")]
res <- res[order(res$cor_setting, res$family), ]
write.csv(res, out_csv, row.names = FALSE)
cat("wrote", out_csv, "\n")
print(res)
