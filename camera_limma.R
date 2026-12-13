#!/usr/bin/env Rscript
# Standard limma::camera on the same inputs used by pfam-audit, for side-by-side comparison.
# Usage: Rscript camera_limma.R counts.csv families.csv groupA,groupB,groupC groupX,groupY,groupZ out.csv
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5) stop("usage: camera_limma.R counts.csv families.csv groupA groupB out.csv")
suppressPackageStartupMessages(library(limma))

counts <- as.matrix(read.csv(args[1], row.names = 1, check.names = FALSE))
fam <- read.csv(args[2], stringsAsFactors = FALSE)
ga <- strsplit(args[3], ",")[[1]]
gb <- strsplit(args[4], ",")[[1]]
out <- args[5]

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
res <- camera(cpm, idx, design, contrast = cm, sort = FALSE)
res$family <- rownames(res)
write.csv(res, out, row.names = FALSE)
cat("written:", out, "\n")
