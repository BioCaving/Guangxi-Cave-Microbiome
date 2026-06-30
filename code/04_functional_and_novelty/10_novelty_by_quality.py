#!/usr/bin/env python3
"""
Function: Execute analysis for 10_novelty_by_quality.py
"""

import pandas as pd
import numpy as np
import os
from scipy import stats

WORK = "../results"
OUT = os.path.join(WORK, "09_novel_species")
os.makedirs(OUT, exist_ok=True)

print("=" * 60)
pass
print("=" * 60)

print("\n[1/4]  MAG ...")
mags = pd.read_csv(f"{WORK}/01_MAG_filter/filtered_MAGs.tsv", sep="\t")
print(f"   MAGs: {len(mags)}")

if "species" in mags.columns:
    mags["is_novel"] = mags["species"].isna() | (mags["species"].str.strip() == "")
elif "novelty_level" in mags.columns:
    mags["is_novel"] = mags["novelty_level"] != "Known species"
else:
    novel_file = f"{WORK}/09_novel_species/novel_MAGs.tsv"
    if os.path.exists(novel_file):
        novel = pd.read_csv(novel_file, sep="\t")
        mags["is_novel"] = mags["bin_id"].isin(novel["bin_id"])
    else:
        print("  [WARNING] ， classification  cols")
        mags["is_novel"] = mags["classification"].apply(
            lambda x: (
                str(x).split(";")[-1].strip().startswith("s__") == False
                if pd.notna(x)
                else True
            )
        )

print(
    f"   MAGs: {mags['is_novel'].sum()} / {len(mags)} "
    f"({mags['is_novel'].mean()*100:.1f}%)"
)

print("\n[2/4]  MAG ...")

def quality_tier(row):
    comp = row.get("completeness", row.get("Completeness", 0))
    conta = row.get("contamination", row.get("Contamination", 100))
    if comp >= 90 and conta < 5:
        return "HQ (≥90%)"
    elif comp >= 70:
        return "MQ-high (70-90%)"
    else:
        return "MQ-low (50-70%)"

mags["quality_tier"] = mags.apply(quality_tier, axis=1)

comp_col = "completeness" if "completeness" in mags.columns else "Completeness"

results = []
for tier in ["HQ (≥90%)", "MQ-high (70-90%)", "MQ-low (50-70%)"]:
    subset = mags[mags["quality_tier"] == tier]
    n_total = len(subset)
    n_novel = subset["is_novel"].sum()
    pct = n_novel / n_total * 100 if n_total > 0 else 0
    results.append(
        {
            "Quality_tier": tier,
            "N_total": n_total,
            "N_novel": n_novel,
            "Novel_pct": round(pct, 1),
            "Completeness_mean": round(subset[comp_col].mean(), 1),
            "Completeness_sd": round(subset[comp_col].std(), 1),
        }
    )

result_df = pd.DataFrame(results)
print("\n  Results:")
print(result_df.to_string(index=False))

print(
    f"\n  : {mags['is_novel'].sum()}/{len(mags)} "
    f"({mags['is_novel'].mean()*100:.1f}%)"
)

print("\n[3/4]  completeness ...")

rho, pval = stats.spearmanr(mags[comp_col], mags["is_novel"].astype(int))
print(f"  Spearman rho = {rho:.3f}, p = {pval:.4f}")

mags["comp_bin"] = pd.cut(mags[comp_col], bins=10)
binned = (
    mags.groupby("comp_bin")
    .agg(
        n=("is_novel", "count"),
        n_novel=("is_novel", "sum"),
    )
    .reset_index()
)
binned["novel_pct"] = binned["n_novel"] / binned["n"] * 100

print("\n[4/4] Save...")

result_df.to_csv(f"{OUT}/novelty_by_quality.tsv", sep="\t", index=False)

with open(f"{OUT}/novelty_by_quality_stats.txt", "w") as f:
    f.write("=== Novelty rate by MAG quality tier ===\n\n")
    f.write(result_df.to_string(index=False))
    f.write(
        f"\n\nOverall: {mags['is_novel'].sum()}/{len(mags)} "
        f"({mags['is_novel'].mean()*100:.1f}%)\n"
    )
    f.write(f"\nSpearman correlation (completeness vs novelty):\n")
    f.write(f"  rho = {rho:.3f}, p = {pval:.4f}\n")
    if pval > 0.05:
        f.write(
            "  => No significant correlation: novelty rate is independent "
            "of MAG completeness.\n"
        )
    else:
        f.write(
            "  => Significant correlation detected. "
            "Interpret novelty claims with caution.\n"
        )



pass
pass
pass
print("\nDone.")
