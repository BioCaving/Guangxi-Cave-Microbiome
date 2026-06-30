#!/usr/bin/env Rscript
#' Function: Execute analysis for 05_phylogenetic_betaNTI.R
#'



library(vegan)
library(ape)

WORK <- ".."
BASE <- "../data/binning"
GTDBTK_DIR <- file.path(BASE, "4.Binning/taxon")
OUT <- file.path(WORK, "22_phylo_betaNTI")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

cat("============================================================\n")
cat("Phase 22: Phylogenetic betaNTI recalculation + sensitivity analysis\n")
cat("============================================================\n")

cat("\n[1/6] Loading data...\n")

abund <- read.delim(file.path(WORK, "02_abundance/genus_abundance.tsv"),
                    row.names = 1, check.names = FALSE)
abund <- t(abund)  # sample × genus
abund <- abund[, colSums(abund) > 0]
cat(sprintf("  Abundance matrix: %d samples × %d genera\n", nrow(abund), ncol(abund)))

mags <- read.delim(file.path(WORK, "01_MAG_filter/filtered_MAGs.tsv"),
                   check.names = FALSE)

cat("\n[2/6] Building phylogenetic distance...\n")

# --- Plan A: Try to build tree from GTDB-Tk marker alignment ---
msa_bac <- file.path(GTDBTK_DIR, "gtdbtk.bac120.user_msa.fasta.gz")
msa_ar  <- file.path(GTDBTK_DIR, "gtdbtk.ar53.user_msa.fasta.gz")
msa_bac_alt <- file.path(GTDBTK_DIR, "gtdbtk.bac120.user_msa.fasta")
msa_ar_alt  <- file.path(GTDBTK_DIR, "gtdbtk.ar53.user_msa.fasta")

use_phylo_tree <- FALSE

# Check if marker alignment exists
if (file.exists(msa_bac) || file.exists(msa_bac_alt)) {
    cat("  Found GTDB-Tk marker alignment, attempting to build FastTree...\n")

    # Unzip (if needed)
    msa_file <- if (file.exists(msa_bac_alt)) msa_bac_alt else {
        system(sprintf("gunzip -k %s -c > %s/bac120_msa.fasta", msa_bac, OUT))
        file.path(OUT, "bac120_msa.fasta")
    }

    # Build tree using FastTree (requires fasttree installed)
    tree_file <- file.path(OUT, "phylo_tree.nwk")
    fasttree_cmd <- sprintf("FastTree -lg -gamma -nosupport < %s > %s 2>/dev/null",
                            msa_file, tree_file)
    cat(sprintf("  Running: %s\n", fasttree_cmd))
    ret <- system(fasttree_cmd)

    if (ret == 0 && file.exists(tree_file)) {
        cat("  ✅ FastTree built successfully\n")
        phy_tree <- read.tree(tree_file)

        # Map MAG-level tree to genus-level distance
        # Take representative MAG tip for each genus
        genus_map <- unique(mags[, c("genus", "bin_id")])
        genus_map <- genus_map[!is.na(genus_map$genus) & genus_map$genus != "", ]
        genus_map <- genus_map[!duplicated(genus_map$genus), ]

        tips_in_tree <- phy_tree$tip.label
        genus_map <- genus_map[genus_map$bin_id %in% tips_in_tree, ]

        if (nrow(genus_map) > 10) {
            # Keep representative tip for each genus, remove others
            keep_tips <- genus_map$bin_id
            drop_tips <- setdiff(tips_in_tree, keep_tips)
            if (length(drop_tips) > 0) {
                genus_tree <- drop.tip(phy_tree, drop_tips)
            } else {
                genus_tree <- phy_tree
            }
            # Rename tip to genus name
            tip_to_genus <- setNames(genus_map$genus, genus_map$bin_id)
            genus_tree$tip.label <- tip_to_genus[genus_tree$tip.label]

            phylo_dist <- cophenetic.phylo(genus_tree)
            use_phylo_tree <- TRUE
            cat(sprintf("  Phylogenetic distance matrix: %d genera\n", nrow(phylo_dist)))
        }
    } else {
        cat("  [WARNING] FastTree failed, falling back to Plan B\n")
    }
}

# --- Plan B: Use RED values as continuous distance ---
if (!use_phylo_tree) {
    cat("  Using Plan B: RED continuous distance...\n")

    # Read RED values from GTDB-Tk results
    red_col <- if ("red_value" %in% colnames(mags)) "red_value" else NULL

    if (!is.null(red_col)) {
        # Build distance using RED values: |RED_i - RED_j|
        genus_red <- aggregate(mags[[red_col]], by = list(genus = mags$genus),
                               FUN = mean, na.rm = TRUE)
        rownames(genus_red) <- genus_red$genus
        genera <- colnames(abund)
        genera_with_red <- genera[genera %in% genus_red$genus]

        n_gen <- length(genera_with_red)
        red_mat <- matrix(0, n_gen, n_gen,
                          dimnames = list(genera_with_red, genera_with_red))
        for (i in 1:(n_gen-1)) {
            for (j in (i+1):n_gen) {
                d <- abs(genus_red[genera_with_red[i], "x"] -
                         genus_red[genera_with_red[j], "x"])
                red_mat[i, j] <- d
                red_mat[j, i] <- d
            }
        }
        phylo_dist <- as.dist(red_mat)
        cat(sprintf("  RED distance matrix: %d genera\n", n_gen))
    } else {
        cat("  [FALLBACK] No RED values, using improved taxonomic distance (levels 1/2/3/4/5)\n")
        # Fallback to original taxonomic distance (same as script 11)
        source(file.path(WORK, "../analysis_scripts/11_assembly_mechanism.R"))
        stop("Please run Plan A (install FastTree) or provide RED values first")
    }
}

# ===== 3. Recalculate betaNTI =====
cat("\n[3/6] Recalculate betaNTI (999 iterations)...\n")

# Use the same calc_bmntd function as script 11
calc_bmntd <- function(comm, phylo_dist_mat) {
    n_sites <- nrow(comm)
    bmntd_mat <- matrix(NA, n_sites, n_sites,
                        dimnames = list(rownames(comm), rownames(comm)))
    for (i in 1:(n_sites - 1)) {
        for (j in (i + 1):n_sites) {
            spp_i <- colnames(comm)[comm[i, ] > 0]
            spp_j <- colnames(comm)[comm[j, ] > 0]
            if (length(spp_i) == 0 || length(spp_j) == 0) next

            all_spp <- union(spp_i, spp_j)
            valid_spp <- all_spp[all_spp %in% rownames(phylo_dist_mat)]
            if (length(valid_spp) < 2) next

            pd_sub <- phylo_dist_mat[valid_spp, valid_spp]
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
    return(bmntd_mat)
}

phylo_dist_mat <- as.matrix(phylo_dist)

# Keep only genera that have corresponding distances in the abundance matrix
valid_genera <- intersect(colnames(abund), rownames(phylo_dist_mat))
abund_sub <- abund[, valid_genera]
abund_sub <- abund_sub[rowSums(abund_sub) > 0, ]
cat(sprintf("  Matrix used for calculation: %d samples × %d genera\n",
            nrow(abund_sub), ncol(abund_sub)))

obs_bmntd <- calc_bmntd(abund_sub, phylo_dist_mat)

n_null <- 999
null_bmntd_list <- list()
set.seed(42)
for (iter in 1:n_null) {
    if (iter %% 100 == 0) cat(sprintf("  Null iteration %d/%d\n", iter, n_null))
    rand_labels <- sample(rownames(phylo_dist_mat))
    rand_mat <- phylo_dist_mat
    rownames(rand_mat) <- rand_labels
    colnames(rand_mat) <- rand_labels
    null_bmntd_list[[iter]] <- calc_bmntd(abund_sub, rand_mat)
}

# Calculate betaNTI
n_sites <- nrow(abund_sub)
betaNTI_phylo <- matrix(NA, n_sites, n_sites,
                        dimnames = list(rownames(abund_sub), rownames(abund_sub)))

for (i in 1:(n_sites - 1)) {
    for (j in (i + 1):n_sites) {
        null_vals <- sapply(null_bmntd_list, function(x) x[i, j])
        null_vals <- null_vals[!is.na(null_vals)]
        if (length(null_vals) > 10 && !is.na(obs_bmntd[i, j]) && sd(null_vals) > 0) {
            betaNTI_phylo[i, j] <- (obs_bmntd[i, j] - mean(null_vals)) / sd(null_vals)
            betaNTI_phylo[j, i] <- betaNTI_phylo[i, j]
        }
    }
}

write.table(betaNTI_phylo, file.path(OUT, "betaNTI_phylo_matrix.tsv"),
            sep = "\t", quote = FALSE)

# ===== 4. Reclassify community assembly processes =====
cat("\n[4/6] Classifying community assembly processes (Phylogenetic version)...\n")

# Read existing RCbray (independent of distance type, reusable)
RCbray <- as.matrix(read.delim(file.path(WORK, "05_assembly/RCbray_matrix.tsv"),
                                row.names = 1, check.names = FALSE))

# Unify samples set
common_samples <- intersect(rownames(betaNTI_phylo), rownames(RCbray))

classify_assembly <- function(bNTI_mat, RC_mat, samples) {
    counts <- c("Variable selection" = 0, "Homogeneous selection" = 0,
                "Dispersal limitation" = 0, "Homogenizing dispersal" = 0,
                "Drift" = 0)
    total <- 0
    for (i in 1:(length(samples) - 1)) {
        for (j in (i + 1):length(samples)) {
            si <- samples[i]; sj <- samples[j]
            b <- bNTI_mat[si, sj]; r <- RC_mat[si, sj]
            if (is.na(b) || is.na(r)) next
            total <- total + 1
            if (b > 2) counts["Variable selection"] <- counts["Variable selection"] + 1
            else if (b < -2) counts["Homogeneous selection"] <- counts["Homogeneous selection"] + 1
            else if (r > 0.95) counts["Dispersal limitation"] <- counts["Dispersal limitation"] + 1
            else if (r < -0.95) counts["Homogenizing dispersal"] <- counts["Homogenizing dispersal"] + 1
            else counts["Drift"] <- counts["Drift"] + 1
        }
    }
    fractions <- counts / total * 100
    data.frame(Process = names(counts), Count = as.numeric(counts),
               Fraction = as.numeric(fractions))
}

phylo_frac <- classify_assembly(betaNTI_phylo, RCbray, common_samples)
cat("\n  Phylogenetic community assembly:\n")
print(phylo_frac)

write.table(phylo_frac, file.path(OUT, "assembly_fractions_phylo.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# ===== 5. Sensitivity analysis: exclude caves with <5 MAGs =====
cat("\n[5/6] Sensitivity analysis (exclude caves with <5 MAGs)...\n")

mag_counts <- table(mags$sample)
caves_ge5 <- names(mag_counts[mag_counts >= 5])
cat(sprintf("  Caves with MAG >= 5: %d / %d\n", length(caves_ge5), length(mag_counts)))

sens_samples <- intersect(caves_ge5, common_samples)
if (length(sens_samples) >= 5) {
    sens_frac <- classify_assembly(betaNTI_phylo, RCbray, sens_samples)
    cat("\n  Sensitivity (>=5 MAGs):\n")
    print(sens_frac)
    write.table(sens_frac, file.path(OUT, "sensitivity_min5MAG.tsv"),
                sep = "\t", row.names = FALSE, quote = FALSE)
}

# ===== 6. Compare with original taxonomic distance version =====
cat("\n[6/6] Comparing with original taxonomic distance version...\n")

tax_frac_file <- file.path(WORK, "05_assembly/assembly_fractions.tsv")
if (file.exists(tax_frac_file)) {
    tax_frac <- read.delim(tax_frac_file)
    comparison <- merge(tax_frac, phylo_frac, by = "Process",
                        suffixes = c("_taxonomic", "_phylogenetic"))
    write.table(comparison, file.path(OUT, "comparison_tax_vs_phylo.tsv"),
                sep = "\t", row.names = FALSE, quote = FALSE)
    cat("\n  Comparison:\n")
    print(comparison)
}

# Statistical report
sink(file.path(OUT, "phylo_betaNTI_stats.txt"))
cat("=== Phylogenetic betaNTI Analysis ===\n\n")
cat(sprintf("Distance method: %s\n",
            if (use_phylo_tree) "FastTree phylogenomic tree" else "RED or taxonomic proxy"))
cat(sprintf("Samples used: %d\n", length(common_samples)))
cat(sprintf("Genera used: %d\n\n", ncol(abund_sub)))
cat("--- Assembly fractions (phylogenetic) ---\n")
print(phylo_frac)
if (exists("sens_frac")) {
    cat("\n--- Sensitivity (≥5 MAGs per cave) ---\n")
    print(sens_frac)
}
if (exists("comparison")) {
    cat("\n--- Comparison: taxonomic vs phylogenetic distance ---\n")
    print(comparison)
}
sink()



cat("\n  ✅ All outputs in", OUT, "\n")
cat("Done.\n")
