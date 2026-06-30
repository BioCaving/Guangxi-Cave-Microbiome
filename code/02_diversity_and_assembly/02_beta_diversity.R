#!/usr/bin/env Rscript
#' Function: Execute analysis for 02_beta_diversity.R
#'



library(vegan)
library(ape)

WORK <- ".."
dir.create(file.path(WORK, "04_diversity"), showWarnings = FALSE)

abund <- read.delim(file.path(WORK, "02_abundance/genus_abundance.tsv"),
                    row.names = 1, check.names = FALSE)
abund <- t(abund)  # sample × genus

meta_file <- file.path(WORK, "00_data/metadata.tsv")
has_meta <- file.exists(meta_file)
if (has_meta) {
    meta <- read.delim(meta_file, row.names = 1, check.names = FALSE)
    shared <- intersect(rownames(abund), rownames(meta))
    abund <- abund[shared, ]
    meta <- meta[shared, ]
    cat("  :", length(shared), "\n")
}

bc_dist <- vegdist(abund, method = "bray")
write.table(as.matrix(bc_dist),
            file.path(WORK, "04_diversity/bray_curtis_dist.tsv"),
            sep = "\t", quote = FALSE)
cat("  ✅ Bray-Curtis distance saved\n")

# ===== 3. PCoA =====
pcoa_res <- pcoa(bc_dist)
eig <- pcoa_res$values$Eigenvalues
var_exp <- eig / sum(eig) * 100

pcoa_df <- data.frame(
    Sample = rownames(pcoa_res$vectors),
    PCo1 = pcoa_res$vectors[, 1],
    PCo2 = pcoa_res$vectors[, 2]
)

if (has_meta) {
    pcoa_df <- merge(pcoa_df, meta, by.x = "Sample", by.y = "row.names")
}



# NMDS
cat("  NMDS ...\n")
set.seed(42)
nmds <- metaMDS(abund, distance = "bray", k = 2, trymax = 200)

nmds_df <- data.frame(
    Sample = rownames(nmds$points),
    NMDS1 = nmds$points[, 1],
    NMDS2 = nmds$points[, 2]
)
if (has_meta) {
    nmds_df <- merge(nmds_df, meta, by.x = "Sample", by.y = "row.names")
}



# ===== 4. PERMANOVA =====

sink(file.path(WORK, "04_diversity/PERMANOVA_results.txt"))

if (has_meta && "Protected_area" %in% colnames(meta)) {
    cat("========================================\n")
    cat("PERMANOVA: Community ~ Protected_area\n")
    cat("========================================\n")
    set.seed(42)
    perm_prot <- adonis2(bc_dist ~ Protected_area, data = meta,
                         permutations = 999)
    print(perm_prot)

    cat("\n========================================\n")
    cat("Beta Dispersion (betadisper)\n")
    cat("========================================\n")
    bd <- betadisper(bc_dist, meta$Protected_area)
    print(anova(bd))
    print(permutest(bd, permutations = 999))


}

# ANOSIM
if (has_meta && "Protected_area" %in% colnames(meta)) {
    cat("\n========================================\n")
    cat("ANOSIM: Community ~ Protected_area\n")
    cat("========================================\n")
    set.seed(42)
    anosim_res <- anosim(bc_dist, meta$Protected_area, permutations = 999)
    print(anosim_res)
}

if (has_meta) {
    env_vars <- c("Protected_area", "Cave_type", "Temperature", "Humidity",
                  "pH", "Altitude", "Longitude", "Latitude")
    env_vars <- env_vars[env_vars %in% colnames(meta)]

    if (length(env_vars) > 1) {
        cat("\n========================================\n")
        cat(" PERMANOVA\n")
        cat("========================================\n")
        for (v in env_vars) {
            if (all(is.na(meta[[v]]))) next
            keep <- !is.na(meta[[v]])
            if (sum(keep) < 5) next

            sub_dist <- as.dist(as.matrix(bc_dist)[keep, keep])
            sub_meta <- meta[keep, , drop = FALSE]

            cat(sprintf("\n--- %s ---\n", v))
            tryCatch({
                set.seed(42)
                res <- adonis2(sub_dist ~ sub_meta[[v]],
                              permutations = 999)
                print(res)
            }, error = function(e) {
                cat("  Error:", e$message, "\n")
            })
        }
    }
}

sink()

cat("\n✅ Phase 2.2 ！\n")
