#!/usr/bin/env Rscript
#' Function: Execute analysis for 03_environmental_drivers.R
#'



library(vegan)

WORK <- ".."
dir.create(file.path(WORK, "06_driver"), showWarnings = FALSE, recursive = TRUE)

abund <- read.delim(file.path(WORK, "02_abundance/genus_abundance.tsv"),
                    row.names = 1, check.names = FALSE)
abund <- t(abund)  # sample × genus

meta_file <- file.path(WORK, "00_data/metadata.tsv")
if (!file.exists(meta_file)) {
    cat("❌ metadata.tsv ! 。\n")
    quit(status = 1)
}

meta <- read.delim(meta_file, check.names = FALSE)
if ("SampleID" %in% colnames(meta)) {
    rownames(meta) <- meta$SampleID
} else {
    rownames(meta) <- meta[, 1]
}

shared <- intersect(rownames(abund), rownames(meta))
abund <- abund[shared, ]
meta <- meta[shared, ]
cat("  :", length(shared), "\n")

env_cols <- c("Longitude", "Latitude", "Altitude", "Temperature",
              "Humidity", "pH", "Cave_length", "Water_depth",
              "Organic_matter", "Total_N", "Total_P", "Total_K")
env_cols <- env_cols[env_cols %in% colnames(meta)]
cat("  :", paste(env_cols, collapse = ", "), "\n")

if (length(env_cols) < 2) {
    cat("⚠️ , \n")
}

env <- meta[, env_cols, drop = FALSE]
env <- data.frame(lapply(env, as.numeric))
rownames(env) <- shared

env <- env[, colSums(!is.na(env)) > nrow(env) * 0.5, drop = FALSE]
complete_rows <- complete.cases(env)
env_clean <- env[complete_rows, , drop = FALSE]
abund_clean <- abund[complete_rows, ]
cat("  NA:", nrow(env_clean), "samples,", ncol(env_clean), "\n")

sink(file.path(WORK, "06_driver/driver_stats.txt"))

# ===== 2. dbRDA =====
if (nrow(env_clean) >= 5 && ncol(env_clean) >= 2) {
    bc_dist <- vegdist(abund_clean, method = "bray")
    env_std <- scale(env_clean)

    # dbRDA
    dbrda_mod <- capscale(bc_dist ~ ., data = as.data.frame(env_std))
    cat("\n=== db-RDA  ===\n")
    print(anova(dbrda_mod, by = "terms", permutations = 999))

    cat("\n=== db-RDA  ===\n")
    print(summary(dbrda_mod)$concont)


} else {
    cat("⚠️ dbRDA\n")
}

# ===== 3. Mantel test =====
cat("\n[3/5] Mantel test ...\n")
if (nrow(env_clean) >= 5) {
    bc_dist_clean <- vegdist(abund_clean, method = "bray")

    mantel_results <- data.frame(
        Variable = character(),
        Mantel_r = numeric(),
        p_value = numeric(),
        stringsAsFactors = FALSE
    )

    cat("\n=== Mantel Tests ===\n")
    for (v in colnames(env_clean)) {
        env_dist <- dist(scale(env_clean[, v, drop = FALSE]))
        mt <- mantel(bc_dist_clean, env_dist, method = "spearman", permutations = 999)
        cat(sprintf("  %s: r=%.4f, p=%.4f\n", v, mt$statistic, mt$signif))
        mantel_results <- rbind(mantel_results,
                                data.frame(Variable = v,
                                           Mantel_r = round(mt$statistic, 4),
                                           p_value = round(mt$signif, 4)))
    }

    write.table(mantel_results,
                file.path(WORK, "06_driver/mantel_results.tsv"),
                sep = "\t", row.names = FALSE, quote = FALSE)
    cat("  ✅ mantel_results.tsv\n")
}

cat("\n[4/5]  ...\n")
tryCatch({
    if (requireNamespace("randomForest", quietly = TRUE) && nrow(env_clean) >= 10) {
        library(randomForest)

        shannon <- diversity(abund_clean, index = "shannon")

        rf_data <- data.frame(Shannon = shannon, env_clean)

        set.seed(42)
        rf_mod <- randomForest(Shannon ~ ., data = rf_data,
                               ntree = 1000, importance = TRUE)

        imp <- importance(rf_mod)
        imp_df <- data.frame(
            Variable = rownames(imp),
            IncMSE = imp[, "%IncMSE"],
            IncNodePurity = imp[, "IncNodePurity"]
        )
        imp_df <- imp_df[order(-imp_df$IncMSE), ]

        cat("\n=== Random Forest Variable Importance ===\n")
        print(imp_df)
        cat(sprintf("\nR² = %.4f\n", mean(rf_mod$rsq)))


    } else {
        cat("  ⚠️ randomForest\n")
        cat("  : install.packages('randomForest')\n")
    }
}, error = function(e) {
    cat("  RF error:", e$message, "\n")
})

cat("\n[5/5] VPA ...\n")
if (nrow(env_clean) >= 10 && ncol(env_clean) >= 4) {
    tryCatch({
        geo_vars <- intersect(c("Longitude", "Latitude", "Altitude"),
                              colnames(env_clean))
        physchem_vars <- intersect(c("Temperature", "Humidity", "pH"),
                                   colnames(env_clean))
        nutrient_vars <- intersect(c("Total_N", "Total_P", "Organic_matter", "Total_K"),
                                   colnames(env_clean))

        if (length(geo_vars) >= 1 && length(physchem_vars) >= 1) {
            hel <- decostand(abund_clean, method = "hellinger")

            parts <- list()
            part_names <- c()
            if (length(geo_vars) >= 1) {
                parts[[length(parts) + 1]] <- env_clean[, geo_vars, drop = FALSE]
                part_names <- c(part_names, "Geographic")
            }
            if (length(physchem_vars) >= 1) {
                parts[[length(parts) + 1]] <- env_clean[, physchem_vars, drop = FALSE]
                part_names <- c(part_names, "Physicochemical")
            }
            if (length(nutrient_vars) >= 1) {
                parts[[length(parts) + 1]] <- env_clean[, nutrient_vars, drop = FALSE]
                part_names <- c(part_names, "Nutrient")
            }

            if (length(parts) >= 2) {
                vp <- varpart(hel, parts)
                cat("\n=== Variance Partitioning ===\n")
                print(vp)


            }
        } else {
            cat("  ⚠️ VPA\n")
        }
    }, error = function(e) {
        cat("  VPA error:", e$message, "\n")
    })
} else {
    cat("  ⚠️ \n")
}

sink()

cat("\n✅ Phase 10 () ！\n")
