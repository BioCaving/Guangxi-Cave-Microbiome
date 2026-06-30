#!/usr/bin/env Rscript
#' Function: Execute analysis for 01_alpha_diversity.R
#'



library(vegan)

WORK <- ".."
dir.create(file.path(WORK, "04_diversity"), showWarnings = FALSE, recursive = TRUE)

abund <- read.delim(file.path(WORK, "02_abundance/genus_abundance.tsv"),
                    row.names = 1, check.names = FALSE)
abund <- t(abund)

meta_file <- file.path(WORK, "00_data/metadata.tsv")
has_meta <- file.exists(meta_file)
if (has_meta) {
    meta <- read.delim(meta_file, row.names = 1, check.names = FALSE)
    cat("  :", nrow(meta), "samples\n")
} else {
    cat("  ⚠️ ，\n")
}

alpha <- data.frame(
    Sample = rownames(abund),
    MAG_Richness = specnumber(abund),
    Shannon = diversity(abund, index = "shannon"),
    Simpson = diversity(abund, index = "simpson"),
    InvSimpson = diversity(abund, index = "invsimpson"),
    stringsAsFactors = FALSE
)
alpha$Pielou <- ifelse(alpha$MAG_Richness > 1,
                       alpha$Shannon / log(alpha$MAG_Richness),
                       0)

if (has_meta) {
    alpha <- merge(alpha, meta, by.x = "Sample", by.y = "row.names", all.x = TRUE)
}

write.csv(alpha, file.path(WORK, "04_diversity/alpha_diversity.csv"), row.names = FALSE)
cat("  ✅ Save: 04_diversity/alpha_diversity.csv\n")

cat("\n=== Alpha ===\n")
for (idx in c("MAG_Richness", "Shannon", "Simpson", "Pielou")) {
    vals <- alpha[[idx]]
    cat(sprintf("  %s: mean=%.3f, sd=%.3f, min=%.3f, max=%.3f\n",
                idx, mean(vals, na.rm=T), sd(vals, na.rm=T),
                min(vals, na.rm=T), max(vals, na.rm=T)))
}

cat("\n[3/3]  ...\n")

sink(file.path(WORK, "04_diversity/alpha_stats.txt"))

if (has_meta && "Protected_area" %in% colnames(alpha)) {
    cat("---  ---\n")


    cat("\n--- Kruskal-Wallis test: Shannon ~ Protection ---\n")
    kw <- kruskal.test(Shannon ~ factor(Protected_area), data = alpha)
    print(kw)

    if (kw$p.value < 0.05) {
        cat("\n--- Pairwise Wilcoxon ---\n")
        pw <- pairwise.wilcox.test(alpha$Shannon,
                                   factor(alpha$Protected_area),
                                   p.adjust.method = "BH")
        print(pw)
    }

    for (idx in c("MAG_Richness", "Shannon", "Simpson", "Pielou")) {
        cat(sprintf("\n--- KW: %s ~ Protection ---\n", idx))
        kw <- kruskal.test(as.formula(paste(idx, "~ factor(Protected_area)")),
                          data = alpha)
        print(kw)
    }
} else {
    cat("，\n")
}

sink()

cat("\n✅ Phase 2.1 ！\n")
