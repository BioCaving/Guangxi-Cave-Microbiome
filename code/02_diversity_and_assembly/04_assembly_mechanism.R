#!/usr/bin/env Rscript
#' Function: Execute analysis for 04_assembly_mechanism.R
#'



library(vegan)
library(ape)

WORK <- ".."
dir.create(file.path(WORK, "05_assembly"), showWarnings = FALSE, recursive = TRUE)

abund <- read.delim(file.path(WORK, "02_abundance/genus_abundance.tsv"),
                    row.names = 1, check.names = FALSE)
abund <- t(abund)  # sample × genus

abund <- abund[, colSums(abund) > 0]

cat("  :", nrow(abund), "×", ncol(abund), "\n")

meta_file <- file.path(WORK, "00_data/metadata.tsv")
has_meta <- file.exists(meta_file)
if (has_meta) {
    meta <- read.delim(meta_file, row.names = 1, check.names = FALSE)
}

mags_file <- file.path(WORK, "01_MAG_filter/filtered_MAGs.tsv")
mags <- read.delim(mags_file, check.names = FALSE)

genera <- colnames(abund)
tax_matrix <- matrix(0, nrow = length(genera), ncol = length(genera),
                     dimnames = list(genera, genera))

genus_tax <- unique(mags[, c("genus", "family", "order", "class_", "phylum")])
genus_tax <- genus_tax[!duplicated(genus_tax$genus), ]
rownames(genus_tax) <- genus_tax$genus

for (i in 1:(length(genera) - 1)) {
    for (j in (i + 1):length(genera)) {
        g1 <- genera[i]
        g2 <- genera[j]
        if (g1 %in% rownames(genus_tax) && g2 %in% rownames(genus_tax)) {
            t1 <- genus_tax[g1, ]
            t2 <- genus_tax[g2, ]
            if (!is.na(t1$family) && !is.na(t2$family) && t1$family == t2$family) {
                d <- 1
            } else if (!is.na(t1$order) && !is.na(t2$order) && t1$order == t2$order) {
                d <- 2
            } else if (!is.na(t1$class_) && !is.na(t2$class_) && t1$class_ == t2$class_) {
                d <- 3
            } else if (!is.na(t1$phylum) && !is.na(t2$phylum) && t1$phylum == t2$phylum) {
                d <- 4
            } else {
                d <- 5
            }
        } else {
            d <- 5
        }
        tax_matrix[i, j] <- d
        tax_matrix[j, i] <- d
    }
}

tax_dist <- as.dist(tax_matrix)
phy_tree <- nj(tax_dist)

cat("  ...\n")

calc_bmntd <- function(comm, phylo_dist) {
    n_sites <- nrow(comm)
    bmntd_mat <- matrix(NA, n_sites, n_sites)

    for (i in 1:(n_sites - 1)) {
        for (j in (i + 1):n_sites) {
            spp_i <- colnames(comm)[comm[i, ] > 0]
            spp_j <- colnames(comm)[comm[j, ] > 0]

            if (length(spp_i) == 0 || length(spp_j) == 0) {
                bmntd_mat[i, j] <- NA
                bmntd_mat[j, i] <- NA
                next
            }

            all_spp <- union(spp_i, spp_j)
            valid_spp <- all_spp[all_spp %in% labels(phylo_dist)]
            if (length(valid_spp) < 2) next

            pd_sub <- as.matrix(phylo_dist)[valid_spp, valid_spp]

            # MNTD for i vs j
            spp_i_valid <- spp_i[spp_i %in% valid_spp]
            spp_j_valid <- spp_j[spp_j %in% valid_spp]

            if (length(spp_i_valid) == 0 || length(spp_j_valid) == 0) next

            mntd_ij <- mean(apply(pd_sub[spp_i_valid, spp_j_valid, drop = FALSE],
                                  1, min))
            mntd_ji <- mean(apply(pd_sub[spp_j_valid, spp_i_valid, drop = FALSE],
                                  1, min))
            bmntd_mat[i, j] <- (mntd_ij + mntd_ji) / 2
            bmntd_mat[j, i] <- bmntd_mat[i, j]
        }
    }
    rownames(bmntd_mat) <- rownames(comm)
    colnames(bmntd_mat) <- rownames(comm)
    return(bmntd_mat)
}

obs_bmntd <- calc_bmntd(abund, tax_dist)

# Null model (999 iterations)
n_null <- 999
null_bmntd_list <- list()

set.seed(42)
for (iter in 1:n_null) {
    if (iter %% 100 == 0) cat(sprintf("  Null iteration %d/%d\n", iter, n_null))
    rand_labels <- sample(labels(tax_dist))
    rand_dist <- tax_dist
    attr(rand_dist, "Labels") <- rand_labels
    null_bmntd_list[[iter]] <- calc_bmntd(abund, rand_dist)
}

n_sites <- nrow(abund)
betaNTI <- matrix(NA, n_sites, n_sites)
rownames(betaNTI) <- rownames(abund)
colnames(betaNTI) <- rownames(abund)

for (i in 1:(n_sites - 1)) {
    for (j in (i + 1):n_sites) {
        null_vals <- sapply(null_bmntd_list, function(x) x[i, j])
        null_vals <- null_vals[!is.na(null_vals)]
        if (length(null_vals) > 10 && !is.na(obs_bmntd[i, j]) && sd(null_vals) > 0) {
            betaNTI[i, j] <- (obs_bmntd[i, j] - mean(null_vals)) / sd(null_vals)
            betaNTI[j, i] <- betaNTI[i, j]
        }
    }
}

write.table(betaNTI, file.path(WORK, "05_assembly/betaNTI_matrix.tsv"),
            sep = "\t", quote = FALSE)
cat("  ✅ betaNTI_matrix.tsv\n")

bc_obs <- as.matrix(vegdist(abund, method = "bray"))

n_null_rc <- 999
null_bc_list <- list()
set.seed(42)
for (iter in 1:n_null_rc) {
    if (iter %% 100 == 0) cat(sprintf("  RC null iteration %d/%d\n", iter, n_null_rc))
    rand_comm <- permatfull(abund, fixedmar = "both", times = 1)$perm[[1]]
    null_bc_list[[iter]] <- as.matrix(vegdist(rand_comm, method = "bray"))
}

# RCbray = fraction of null BC values < observed BC
RCbray <- matrix(NA, n_sites, n_sites)
rownames(RCbray) <- rownames(abund)
colnames(RCbray) <- rownames(abund)

for (i in 1:(n_sites - 1)) {
    for (j in (i + 1):n_sites) {
        null_vals <- sapply(null_bc_list, function(x) x[i, j])
        RCbray[i, j] <- (sum(null_vals < bc_obs[i, j]) / n_null_rc - 0.5) * 2
        RCbray[j, i] <- RCbray[i, j]
    }
}

write.table(RCbray, file.path(WORK, "05_assembly/RCbray_matrix.tsv"),
            sep = "\t", quote = FALSE)
cat("  ✅ RCbray_matrix.tsv\n")

counts <- c(
    "Variable selection" = 0,
    "Homogeneous selection" = 0,
    "Dispersal limitation" = 0,
    "Homogenizing dispersal" = 0,
    "Drift" = 0
)

total_pairs <- 0
for (i in 1:(n_sites - 1)) {
    for (j in (i + 1):n_sites) {
        if (is.na(betaNTI[i, j]) || is.na(RCbray[i, j])) next
        total_pairs <- total_pairs + 1

        if (betaNTI[i, j] > 2) {
            counts["Variable selection"] <- counts["Variable selection"] + 1
        } else if (betaNTI[i, j] < -2) {
            counts["Homogeneous selection"] <- counts["Homogeneous selection"] + 1
        } else if (RCbray[i, j] > 0.95) {
            counts["Dispersal limitation"] <- counts["Dispersal limitation"] + 1
        } else if (RCbray[i, j] < -0.95) {
            counts["Homogenizing dispersal"] <- counts["Homogenizing dispersal"] + 1
        } else {
            counts["Drift"] <- counts["Drift"] + 1
        }
    }
}

fractions <- counts / total_pairs * 100

cat("\n===  ===\n")
for (proc in names(counts)) {
    cat(sprintf("  %s: %d (%.1f%%)\n", proc, counts[proc], fractions[proc]))
}

frac_df <- data.frame(
    Process = names(counts),
    Count = as.numeric(counts),
    Fraction = as.numeric(fractions)
)
write.table(frac_df, file.path(WORK, "05_assembly/assembly_fractions.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# β-NTI
betaNTI_vals <- betaNTI[upper.tri(betaNTI)]
betaNTI_vals <- betaNTI_vals[!is.na(betaNTI_vals)]



sink(file.path(WORK, "05_assembly/assembly_stats.txt"))
cat("===  ===\n\n")
cat(sprintf(": %d\n", n_sites))
cat(sprintf(": %d\n", total_pairs))
cat(sprintf("\nβ-NTI :\n"))
cat(sprintf("  Mean: %.3f\n", mean(betaNTI_vals)))
cat(sprintf("  Median: %.3f\n", median(betaNTI_vals)))
cat(sprintf("  SD: %.3f\n", sd(betaNTI_vals)))
cat(sprintf("  Range: [%.3f, %.3f]\n", min(betaNTI_vals), max(betaNTI_vals)))

cat("\n:\n")
cat("   (|β-NTI| > 2):\n")
cat(sprintf("    Variable selection: %d (%.1f%%)\n",
            counts["Variable selection"], fractions["Variable selection"]))
cat(sprintf("    Homogeneous selection: %d (%.1f%%)\n",
            counts["Homogeneous selection"], fractions["Homogeneous selection"]))
cat("   (|β-NTI| ≤ 2):\n")
cat(sprintf("    Dispersal limitation: %d (%.1f%%)\n",
            counts["Dispersal limitation"], fractions["Dispersal limitation"]))
cat(sprintf("    Homogenizing dispersal: %d (%.1f%%)\n",
            counts["Homogenizing dispersal"], fractions["Homogenizing dispersal"]))
cat(sprintf("    Drift: %d (%.1f%%)\n",
            counts["Drift"], fractions["Drift"]))
sink()

cat("\n✅ Phase 11 () ！\n")
cat("⚠️ : , 。\n")
cat("   16S/marker。\n")
