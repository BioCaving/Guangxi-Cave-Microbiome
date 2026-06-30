#!/usr/bin/env python3
"""
Function: Execute analysis for 03_filter_and_abundance.py
"""

import pandas as pd
import numpy as np
import os

WORK = "../results"
os.makedirs(f"{WORK}/02_abundance", exist_ok=True)

pass
df = pd.read_csv(f"{WORK}/01_MAG_filter/all_bins_info.tsv", sep="\t")
print(f"  bins: {len(df)}")

pass
# HQ: completeness ≥ 90%, contamination < 5%
# MQ: completeness ≥ 50%, contamination < 10%

hq_mask = (df["completeness"] >= 90) & (df["contamination"] < 5)
mq_mask = (df["completeness"] >= 50) & (df["contamination"] < 10) & ~hq_mask
lq_mask = ~hq_mask & ~mq_mask

df.loc[hq_mask, "quality"] = "HQ"
df.loc[mq_mask, "quality"] = "MQ"
df.loc[lq_mask, "quality"] = "LQ"

selected = df[df["quality"].isin(["HQ", "MQ"])].copy()

print(f"  HQ MAGs (comp≥90%, cont<5%):  {hq_mask.sum()}")
print(f"  MQ MAGs (comp≥50%, cont<10%): {mq_mask.sum()}")
print(f"  LQ (excluded):                {lq_mask.sum()}")
print(f"   MAGs: {len(selected)}")
print(f"  : {selected['sample'].nunique()}")

selected.to_csv(f"{WORK}/01_MAG_filter/filtered_MAGs.tsv", sep="\t", index=False)
pass

pass

mag_abund = selected.pivot_table(
    index="bin_id", columns="sample", values="mean_depth", fill_value=0
)
mag_abund.to_csv(f"{WORK}/02_abundance/mag_abundance.tsv", sep="\t")
print(f"  MAG: {mag_abund.shape[0]} MAGs × {mag_abund.shape[1]} samples")

pass

tax_levels = {
    "phylum": "phylum",
    "class": "class_",
    "order": "order",
    "family": "family",
    "genus": "genus",
}

for level_name, col_name in tax_levels.items():
    if col_name not in selected.columns:
        pass
        continue

    tmp = selected[selected[col_name].notna() & (selected[col_name] != "")].copy()

    tax_abund = tmp.groupby(["sample", col_name])["mean_depth"].sum().reset_index()
    tax_matrix = tax_abund.pivot_table(
        index=col_name, columns="sample", values="mean_depth", fill_value=0
    )
    tax_matrix.index.name = level_name
    tax_matrix.to_csv(f"{WORK}/02_abundance/{level_name}_abundance.tsv", sep="\t")

    col_sums = tax_matrix.sum(axis=0)
    rel = tax_matrix.div(col_sums, axis=1) * 100
    rel.to_csv(f"{WORK}/02_abundance/{level_name}_relative_abundance.tsv", sep="\t")

    print(f"  {level_name}: {tax_matrix.shape[0]} taxa × {tax_matrix.shape[1]} samples")

pass
print(f"   : {WORK}/02_abundance/")
