#!/usr/bin/env python3
"""
Function: Execute analysis for 04_ARG_normalization.py
"""

import pandas as pd
import numpy as np
import os

WORK = "../results"
if not os.path.exists(WORK):
    WORK = "../results"

OUT = os.path.join(WORK, "07_protection_ARG")
os.makedirs(OUT, exist_ok=True)

print("=" * 60)
pass
print("=" * 60)

print("\n[1/4] ...")

_corrected_path = os.path.join(WORK, "01_MAG_filter", "filtered_MAGs_corrected.tsv")
_fallback_path = os.path.join(WORK, "01_MAG_filter", "filtered_MAGs.tsv")
if os.path.exists(_corrected_path):
    mags = pd.read_csv(_corrected_path, sep="\t")
    pass
else:
    mags = pd.read_csv(_fallback_path, sep="\t")
    pass
card = pd.read_csv(os.path.join(OUT, "all_card_merged.tsv"), sep="\t")
meta = pd.read_csv(os.path.join(WORK, "00_data", "metadata.tsv"), sep="\t")
arg_summary = pd.read_csv(os.path.join(OUT, "arg_summary_per_sample.tsv"), sep="\t")

print(f"  MAGs: {len(mags)}, ARGs: {len(card)}, Samples: {len(meta)}")

print("\n[2/4] ...")

sample_mag_counts = (
    mags.groupby("sample")
    .agg(
        n_MAGs=("bin_id", "count"),
        total_genome_Mb=("total_length", lambda x: x.sum() / 1e6),
    )
    .reset_index()
)

norm = arg_summary.merge(
    sample_mag_counts, left_on="sample", right_on="sample", how="left"
)
norm = norm.merge(
    meta[["SampleID", "Protected_area"]],
    left_on="sample",
    right_on="SampleID",
    how="left",
)

norm["ARGs_per_MAG"] = norm["total_ARGs"] / norm["n_MAGs"]
norm["ARGs_per_Mb"] = norm["total_ARGs"] / norm["total_genome_Mb"]
norm["ARO_per_MAG"] = norm["unique_ARO_names"] / norm["n_MAGs"]

# Save
norm.to_csv(os.path.join(OUT, "arg_normalized_summary.tsv"), sep="\t", index=False)
pass

print("\n[3/4] ...")

stat_file = os.path.join(OUT, "arg_normalized_stats.txt")
with open(stat_file, "w") as f:
    f.write("=" * 60 + "\n")
    f.write("ARG \n")
    f.write("=" * 60 + "\n\n")

    f.write("---  (mean ± SD) ---\n\n")
    for metric in [
        "ARGs_per_MAG",
        "ARGs_per_Mb",
        "ARO_per_MAG",
        "total_ARGs",
        "n_MAGs",
        "total_genome_Mb",
    ]:
        f.write(f"\n{metric}:\n")
        for prot in sorted(norm["Protected_area"].dropna().unique()):
            sub = norm[norm["Protected_area"] == prot][metric].dropna()
            f.write(
                f"  Level {int(prot)}: {sub.mean():.2f} ± {sub.std():.2f} (n={len(sub)})\n"
            )

    f.write("\n\n--- Kruskal-Wallis  (4) ---\n\n")
    for metric in [
        "ARGs_per_MAG",
        "ARGs_per_Mb",
        "ARO_per_MAG",
        "total_ARGs",
        "unique_ARO_names",
    ]:
        groups = []
        for prot in sorted(norm["Protected_area"].dropna().unique()):
            g = norm[norm["Protected_area"] == prot][metric].dropna().values
            if len(g) >= 1:
                groups.append(g)
        if len(groups) >= 2:
            h, p = stats.kruskal(*groups)
            sig = (
                "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else "ns"
            )
            f.write(f"{metric}: H={h:.3f}, p={p:.4f} {sig}\n")

            if p < 0.05:
                f.write("  Pairwise Wilcoxon (BH):\n")
                levels = sorted(norm["Protected_area"].dropna().unique())
                pvals = []
                pairs = []
                for i in range(len(levels)):
                    for j in range(i + 1, len(levels)):
                        g1 = norm[norm["Protected_area"] == levels[i]][metric].dropna()
                        g2 = norm[norm["Protected_area"] == levels[j]][metric].dropna()
                        if len(g1) >= 2 and len(g2) >= 2:
                            _, pw = stats.mannwhitneyu(g1, g2, alternative="two-sided")
                            pvals.append(pw)
                            pairs.append((levels[i], levels[j]))

                # BH correction
                if pvals:
                    n_tests = len(pvals)
                    sorted_idx = np.argsort(pvals)
                    adjusted = np.zeros(n_tests)
                    for rank, idx in enumerate(sorted_idx):
                        adjusted[idx] = pvals[idx] * n_tests / (rank + 1)
                    adjusted = np.minimum.accumulate(
                        adjusted[np.argsort(sorted_idx)][::-1]
                    )[::-1]
                    adjusted = np.clip(adjusted, 0, 1)
                    adjusted_sorted = np.zeros(n_tests)
                    for rank, idx in enumerate(sorted_idx):
                        adjusted_sorted[idx] = min(
                            pvals[idx] * n_tests / (rank + 1), 1.0
                        )
                    for k, (pair, pv) in enumerate(zip(pairs, pvals)):
                        adj_p = min(pv * n_tests, 1.0)  # Bonferroni as simple approach
                        sig2 = "*" if adj_p < 0.05 else "ns"
                        f.write(
                            f"    Level {int(pair[0])} vs {int(pair[1])}: p={pv:.4f} (adj={adj_p:.4f}) {sig2}\n"
                        )

    f.write("\n\n--- : (Level 1+3+4) vs (Level 0) ---\n\n")
    for metric in ["ARGs_per_MAG", "ARGs_per_Mb", "ARO_per_MAG"]:
        protected = norm[norm["Protected_area"].isin([1, 3, 4])][metric].dropna()
        unprotected = norm[norm["Protected_area"] == 0][metric].dropna()
        if len(protected) >= 2 and len(unprotected) >= 2:
            u, p = stats.mannwhitneyu(protected, unprotected, alternative="two-sided")
            sig = "*" if p < 0.05 else "ns"
            f.write(f"{metric}:\n")
            f.write(
                f"  : {protected.mean():.2f} ± {protected.std():.2f} (n={len(protected)})\n"
            )
            f.write(
                f"  : {unprotected.mean():.2f} ± {unprotected.std():.2f} (n={len(unprotected)})\n"
            )
            f.write(f"  Mann-Whitney U={u:.1f}, p={p:.4f} {sig}\n\n")

    f.write("\n--- Spearman :  ---\n\n")
    for metric in ["total_ARGs", "ARGs_per_MAG", "ARGs_per_Mb"]:
        r, p = stats.spearmanr(norm["n_MAGs"].dropna(), norm[metric].dropna())
        f.write(f"n_MAGs vs {metric}: rho={r:.3f}, p={p:.4f}\n")

pass

print("\n[4/4] ...")





drug_class_file = os.path.join(OUT, "arg_drug_class_matrix.tsv")
if os.path.exists(drug_class_file):
    dc_matrix = pd.read_csv(drug_class_file, sep="\t", index_col=0)
    dc_perMb = dc_matrix.copy()
    for sample in dc_perMb.index:
        total_mb = sample_mag_counts.loc[
            sample_mag_counts["sample"] == sample, "total_genome_Mb"
        ].values
        if len(total_mb) > 0 and total_mb[0] > 0:
            dc_perMb.loc[sample] = dc_perMb.loc[sample] / total_mb[0]

    dc_perMb["Protected_area"] = dc_perMb.index.map(
        lambda x: (
            meta.loc[meta["SampleID"] == x, "Protected_area"].values[0]
            if x in meta["SampleID"].values
            else np.nan
        )
    )
    dc_by_prot = dc_perMb.groupby("Protected_area").mean()



pass
