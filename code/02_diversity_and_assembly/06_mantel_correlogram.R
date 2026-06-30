#!/usr/bin/env Rscript
#' Function: Execute analysis for 06_mantel_correlogram.R
#'



library(vegan)

WORK <- ".."
OUT <- file.path(WORK, "25_correlogram")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

cat("============================================================\n")
cat("Phase 25: Mantel correlogram\n")
cat("============================================================\n")

# 1. Load distance matrix

bc <- as.matrix(read.delim(file.path(WORK, "04_diversity/bray_curtis_dist.tsv"),
                            row.names = 1, check.names = FALSE))
geo <- as.matrix(read.delim(file.path(WORK, "13_distance_decay/geo_distance_matrix.tsv"),
                             row.names = 1, check.names = FALSE))

# Unify samples
common <- intersect(rownames(bc), rownames(geo))
cat(sprintf("  Common samples: %d\n", length(common)))

bc <- as.dist(bc[common, common])
geo <- as.dist(geo[common, common])

# 2. Mantel correlogram
set.seed(42)
mc <- mantel.correlog(bc, D.geo = geo, nperm = 999, mult = "BH")

# Save
mc_df <- as.data.frame(mc$mantel.res)
write.table(mc_df, file.path(OUT, "mantel_correlogram.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

cat("  Results:\n")
print(mc_df)



cat(sprintf("\n  ✅ %s/mantel_correlogram.tsv\n", OUT))
cat("Done.\n")
