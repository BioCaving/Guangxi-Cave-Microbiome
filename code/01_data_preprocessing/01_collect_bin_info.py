#!/usr/bin/env python3
"""
Function: Execute analysis for 01_collect_bin_info.py
"""

import pandas as pd
import os, sys

BASE = "../data/raw_binning"
WORK = "../results"
os.makedirs(f"{WORK}/01_MAG_filter", exist_ok=True)

pass
detail = pd.read_csv(f"{BASE}/4.Binning/bins.deatil.xls", sep="\t")
#  cols: bin, strategy, n_contigs, total_length, mean_gc, std_gc, mean_depth, std_depth,
#     median_depth, Marker lineage, # genomes, # markers, # marker sets,
#     0, 1, 2, 3, 4, 5+, Completeness, Contamination, Strain heterogeneity
detail = detail.rename(
    columns={
        "bin": "bin_id",
        "strategy": "sample",
        "Completeness": "completeness",
        "Contamination": "contamination",
        "Strain heterogeneity": "strain_heterogeneity",
    }
)

print(f"  bins: {len(detail)}")
print(f"  : {detail['sample'].nunique()}")

pass
bac = pd.read_csv(f"{BASE}/4.Binning/taxon/gtdbtk.bac120.summary.tsv", sep="\t")
ar = pd.read_csv(f"{BASE}/4.Binning/taxon/gtdbtk.ar53.summary.tsv", sep="\t")

gtdbtk = pd.concat([bac, ar], ignore_index=True)
gtdbtk = gtdbtk[
    [
        "user_genome",
        "classification",
        "classification_method",
        "msa_percent",
        "red_value",
    ]
].copy()
gtdbtk = gtdbtk.rename(columns={"user_genome": "bin_id"})

def parse_classification(cls_str):
    """'d__Bacteria;p__X;c__Y;...'"""
    ranks = {
        "domain": "",
        "phylum": "",
        "class_": "",
        "order": "",
        "family": "",
        "genus": "",
        "species": "",
    }
    prefix_map = {
        "d__": "domain",
        "p__": "phylum",
        "c__": "class_",
        "o__": "order",
        "f__": "family",
        "g__": "genus",
        "s__": "species",
    }
    if pd.isna(cls_str):
        return ranks
    for part in str(cls_str).split(";"):
        part = part.strip()
        for prefix, rank in prefix_map.items():
            if part.startswith(prefix):
                val = part[len(prefix) :]
                ranks[rank] = val if val else ""
    return ranks

tax_rows = gtdbtk["classification"].apply(parse_classification).apply(pd.Series)
gtdbtk = pd.concat([gtdbtk, tax_rows], axis=1)

pass
merged = detail.merge(gtdbtk, on="bin_id", how="left")

no_tax = merged[merged["classification"].isna()]
if len(no_tax) > 0:
    pass
    print(f"    {no_tax['bin_id'].tolist()[:10]}...")

out_cols = [
    "bin_id",
    "sample",
    "n_contigs",
    "total_length",
    "mean_gc",
    "mean_depth",
    "median_depth",
    "completeness",
    "contamination",
    "strain_heterogeneity",
    "classification",
    "classification_method",
    "msa_percent",
    "red_value",
    "domain",
    "phylum",
    "class_",
    "order",
    "family",
    "genus",
    "species",
]
out_cols = [c for c in out_cols if c in merged.columns]
result = merged[out_cols].copy()

outfile = f"{WORK}/01_MAG_filter/all_bins_info.tsv"
result.to_csv(outfile, sep="\t", index=False)
pass
print(f"    {len(result)} bins, {result['sample'].nunique()} ")

print(f"\n===  ===")
print(f"MAGs: {len(result)}")
print(
    f" ≥90% &  <5% (HQ): {len(result[(result['completeness']>=90) & (result['contamination']<5)])}"
)
print(
    f" ≥50% &  <10% (MQ+HQ): {len(result[(result['completeness']>=50) & (result['contamination']<10)])}"
)
print(f"\n:")
print(result["domain"].value_counts())
print(f"\n (Top 10):")
print(result["phylum"].value_counts().head(10))
print(f"\n cavesbin:")
print(result.groupby("sample").size().sort_values(ascending=False))
