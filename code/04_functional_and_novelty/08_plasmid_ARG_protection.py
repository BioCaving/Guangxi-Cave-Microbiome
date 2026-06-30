#!/usr/bin/env python3
"""
Function: Execute analysis for 08_plasmid_ARG_protection.py
"""

import pandas as pd
import numpy as np
from scipy import stats
import warnings

warnings.filterwarnings("ignore")

RESULT_DIR = "../results/"
META_FILE = "../metadata_GX.tsv"
OUT_DIR = "../results/17_plasmid_ARG"

import os

os.makedirs(OUT_DIR, exist_ok=True)



stat_file = f"{RESULT_DIR}/stat.xls"
if not os.path.exists(stat_file):
    raise FileNotFoundError(f"Missing required file: {stat_file}. Please ensure stat.xls is generated.")
stat = pd.read_csv(stat_file, sep="\t")
print(f": {len(stat)}")

meta = pd.read_csv(META_FILE, sep="\t")
meta["Group"] = meta["Reads_ID"].str.replace(r"-\d+$", "", regex=True)
prot_map = (
    meta[["Group", "Protected area"]]
    .drop_duplicates()
    .set_index("Group")["Protected area"]
    .to_dict()
)

EXCLUDE = [
    "C250709D01GD",
    "C250710D01HN",
    "C250710D02GD",
    "C250918D01HB",
    "C250925D01HB",
    "XiongD",
]
stat = stat[~stat["Group"].isin(EXCLUDE)].copy()
print(f"GX (GX+XiongD): {len(stat)}")

stat["Protection_Level"] = stat["Group"].map(prot_map)
stat["Protection_Binary"] = stat["Protection_Level"].apply(
    lambda x: "Protected" if x > 0 else "Unprotected"
)

missing = stat[stat["Protection_Level"].isna()]
if len(missing) > 0:
    print(f"⚠️ : {list(missing['Group'])}")
    stat = stat.dropna(subset=["Protection_Level"])

print(f": {len(stat)}")

stat["Pct_Chromosome"] = stat["Chromosome_contigs"] / stat["SARG_contigs"] * 100
stat["Pct_Plasmid"] = stat["Plasmid_contigs"] / stat["SARG_contigs"] * 100
stat["Pct_Unclassified"] = stat["Unclassified_contigs"] / stat["SARG_contigs"] * 100
stat["Pct_Mobile"] = (stat["Plasmid_contigs"]) / stat["SARG_contigs"] * 100

results = []
results.append("=" * 60)
results.append("ARG ×  ")
results.append("=" * 60)

results.append("\n---  ---\n")
for level in sorted(stat["Protection_Level"].unique()):
    sub = stat[stat["Protection_Level"] == level]
    results.append(f"Level {int(level)} (n={len(sub)}):")
    results.append(
        f"  SARG contigs: {sub['SARG_contigs'].mean():.1f} ± {sub['SARG_contigs'].std():.1f}"
    )
    results.append(
        f"  Pct Chromosome: {sub['Pct_Chromosome'].mean():.1f}% ± {sub['Pct_Chromosome'].std():.1f}%"
    )
    results.append(
        f"  Pct Plasmid: {sub['Pct_Plasmid'].mean():.1f}% ± {sub['Pct_Plasmid'].std():.1f}%"
    )
    results.append(
        f"  Pct Unclassified: {sub['Pct_Unclassified'].mean():.1f}% ± {sub['Pct_Unclassified'].std():.1f}%"
    )

results.append("\n--- Kruskal-Wallis (4) ---\n")
for var in ["Pct_Plasmid", "Pct_Chromosome", "Pct_Unclassified", "SARG_contigs"]:
    groups = [g[var].values for _, g in stat.groupby("Protection_Level")]
    groups = [g for g in groups if len(g) >= 2]
    if len(groups) >= 2:
        H, p = stats.kruskal(*groups)
        sig = "*" if p < 0.05 else ("ns ()" if p < 0.1 else "ns")
        results.append(f"{var}: H={H:.3f}, p={p:.4f} {sig}")

results.append("\n--- : (Level 1+3+4) vs (Level 0) ---\n")
prot = stat[stat["Protection_Level"] > 0]
unprot = stat[stat["Protection_Level"] == 0]
results.append(f": n={len(prot)}, : n={len(unprot)}")

for var in ["Pct_Plasmid", "Pct_Chromosome", "Pct_Unclassified", "SARG_contigs"]:
    U, p = stats.mannwhitneyu(prot[var], unprot[var], alternative="two-sided")
    sig = "*" if p < 0.05 else ("ns ()" if p < 0.1 else "ns")
    results.append(f"{var}: U={U:.0f}, p={p:.4f} {sig}")
    results.append(f"  : {prot[var].mean():.1f} ± {prot[var].std():.1f}")
    results.append(f"  : {unprot[var].mean():.1f} ± {unprot[var].std():.1f}")

rho, p = stats.spearmanr(stat["SARG_contigs"], stat["Pct_Plasmid"])
results.append(f"\nSpearman: SARG_contigs vs Pct_Plasmid: rho={rho:.3f}, p={p:.4f}")

results.append(f"\n---  (GX) ---")
total = stat["SARG_contigs"].sum()
chr_total = stat["Chromosome_contigs"].sum()
plas_total = stat["Plasmid_contigs"].sum()
uncl_total = stat["Unclassified_contigs"].sum()
results.append(f"Total SARG contigs: {total}")
results.append(f"  Chromosome: {chr_total} ({chr_total/total*100:.1f}%)")
results.append(f"  Plasmid: {plas_total} ({plas_total/total*100:.1f}%)")
results.append(f"  Unclassified: {uncl_total} ({uncl_total/total*100:.1f}%)")

stat_text = "\n".join(results)
print(stat_text)
with open(f"{OUT_DIR}/plasmid_arg_protection_stats.txt", "w") as f:
    f.write(stat_text)



export_cols = [
    "Group",
    "Protection_Level",
    "Protection_Binary",
    "Assembled_contigs",
    "SARG_contigs",
    "Chromosome_contigs",
    "Plasmid_contigs",
    "Unclassified_contigs",
    "Pct_Chromosome",
    "Pct_Plasmid",
    "Pct_Unclassified",
]
stat[export_cols].to_csv(f"{OUT_DIR}/plasmid_arg_summary.tsv", sep="\t", index=False)

pass
print("  - plasmid_arg_protection_stats.txt")
print("  - plasmid_arg_summary.tsv")
print("  - fig_plasmid_stacked_barplot.pdf")
print("  - fig_plasmid_pct_boxplot.pdf")
print("  - fig_sarg_vs_plasmid_scatter.pdf")
print("  - fig_plasmid_binary_barplot.pdf")
