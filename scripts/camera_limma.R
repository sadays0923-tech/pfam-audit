#!/usr/bin/env Rscript
# Official limma::camera on the same inputs as pfam-audit, run twice:
#   (1) inter.gene.cor = 0.01  (limma package default)
#   (2) inter.gene.cor = NA    (correlation estimated from the data)
# A small synthetic positive control is run as well, so that a reader can confirm
# the NA estimator is conservative rather than inert.
#
# Usage:
#   Rscript camera_limma.R counts.csv families.csv ctrl1,ctrl2,ctrl3 case1,case2,case3 out.csv
#
# counts.csv   : genes x libraries, first column = gene_id
# families.csv : gene_id, family (optionally coverage; coverage >= 0.7 is applied if present)
# out.csv      : one row per family x correlation setting

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5) {
  stop("usage: camera_limma.R counts.csv families.csv groupA groupB out.csv")
}
suppressPackageStartupMessages(library(limma))

counts <- as.matrix(read.csv(args[1], row.names = 1, check.names = FALSE))
fam <- read.csv(args[2], stringsAsFactors = FALSE)
ga <- strsplit(args[3], ",")[[1]]
gb <- strsplit(args[4], ",")[[1]]
out <- args[5]

# optional coverage filter, matching the manuscript's cov >= 0.7 setting
if ("coverage" %in% names(fam)) {
  fam <- fam[fam$coverage >= 0.7, ]
}

s <- c(ga, gb)
x <- counts[, s, drop = FALSE]
x <- x[rowSums(x >= 10) >= 3, , drop = FALSE]
cpm <- log2(t(t(x) / colSums(x) * 1e6) + 1)

grp <- factor(c(rep("A", length(ga)), rep("B", length(gb))), levels = c("A", "B"))
design <- model.matrix(~ 0 + grp)
colnames(design) <- levels(grp)
cm <- makeContrasts(B - A, levels = design)
fit <- eBayes(contrasts.fit(lmFit(cpm, design), cm))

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
res <- res[, c("cor_setting", "family", "NGenes", "Correlation", "Direction", "PValue", "FDR")]
write.csv(res, out, row.names = FALSE)
cat("written:", out, "\n")

# ---------------------------------------------------------------------------
# Synthetic positive control: 20-gene set, within-set correlation ~0.7,
# +3 log2 shift in the case group. Both settings should detect it; the NA
# setting is expected to be more conservative.
# ---------------------------------------------------------------------------
set.seed(20261213)
n_bg <- 600
n_set <- 20
n_per <- 3
n_samp <- n_per * 2
common <- rnorm(n_samp)
set_mat <- matrix(rep(common, each = n_set), nrow = n_set) * 0.7 +
  matrix(rnorm(n_set * n_samp), nrow = n_set) * sqrt(1 - 0.7^2)
bg <- matrix(rnorm(n_bg * n_samp), nrow = n_bg)
m <- rbind(set_mat, bg)
rownames(m) <- c(paste0("set", 1:n_set), paste0("bg", 1:n_bg))
m[1:n_set, (n_per + 1):n_samp] <- m[1:n_set, (n_per + 1):n_samp] + 3
g2 <- factor(c(rep("A", n_per), rep("B", n_per)), levels = c("A", "B"))
d2 <- model.matrix(~ 0 + g2)
colnames(d2) <- levels(g2)
c2 <- makeContrasts(B - A, levels = d2)
i2 <- list(SET = rownames(m)[1:n_set])
cat("\nSynthetic positive control (20 genes, rho ~ 0.7, +3 log2):\n")
for (cor in c(0.01, NA)) {
  cam <- camera(m, i2, d2, contrast = c2, sort = FALSE, inter.gene.cor = cor)
  lab <- if (is.na(cor)) "NA" else as.character(cor)
  cat("  inter.gene.cor =", lab, " P =", signif(cam[["PValue"]][1], 3), "\n")
}
cat("(the NA setting is expected to give a smaller but still significant P value)\n")
