#!/usr/bin/env python3
"""
Function: Execute analysis for 04_collect_CARD.py
"""

import pandas as pd
import numpy as np
import os, glob

BASE = "../data/raw_binning"
WORK = "../results"
os.makedirs(f"{WORK}/07_protection_ARG", exist_ok=True)

pass
mags = pd.read_csv(f"{WORK}/01_MAG_filter/filtered_MAGs.tsv", sep="\t")
bin_list = mags["bin_id"].tolist()
bin_to_sample = dict(zip(mags["bin_id"], mags["sample"]))
print(f"  MAGs: {len(bin_list)}")

pass

all_card = []
empty_count = 0
missing_count = 0

for bin_id in bin_list:
    card_file = f"{BASE}/4.Binning/annot/{bin_id}/all.card.xls"
    if not os.path.exists(card_file):
        missing_count += 1
        continue

    try:
        df = pd.read_csv(card_file, sep="\t")
        if len(df) == 0:
            empty_count += 1
            continue
        df["bin_id"] = bin_id
        df["sample"] = bin_to_sample.get(bin_id, "Unknown")
        all_card.append(df)
    except Exception as e:
        pass

if not all_card:
    pass
    exit(1)

card = pd.concat(all_card, ignore_index=True)
print(f"  ARG: {len(card)} genes,  {card['bin_id'].nunique()} bins")
print(f"  : {missing_count}, : {empty_count}")

card.to_csv(f"{WORK}/07_protection_ARG/all_card_merged.tsv", sep="\t", index=False)
pass

pass

gene_counts = card.groupby(["sample", "ARO_Name"]).size().reset_index(name="count")
gene_matrix = gene_counts.pivot_table(
    index="sample", columns="ARO_Name", values="count", fill_value=0
)
gene_matrix.to_csv(f"{WORK}/07_protection_ARG/arg_gene_matrix.tsv", sep="\t")
print(f"  ARG: {gene_matrix.shape[0]} samples × {gene_matrix.shape[1]} ARGs")

drug_rows = []
for _, row in card.iterrows():
    if pd.isna(row.get("Drug_Class")):
        continue
    for dc in str(row["Drug_Class"]).split(";"):
        dc = dc.strip()
        if dc:
            drug_rows.append({"sample": row["sample"], "Drug_Class": dc})

drug_df = pd.DataFrame(drug_rows)
drug_counts = drug_df.groupby(["sample", "Drug_Class"]).size().reset_index(name="count")
drug_matrix = drug_counts.pivot_table(
    index="sample", columns="Drug_Class", values="count", fill_value=0
)
drug_matrix.to_csv(f"{WORK}/07_protection_ARG/arg_drug_class_matrix.tsv", sep="\t")
print(f"  Drug Class: {drug_matrix.shape[0]} samples × {drug_matrix.shape[1]} classes")

mech_counts = (
    card.groupby(["sample", "Resistance_Mechanism"]).size().reset_index(name="count")
)
mech_matrix = mech_counts.pivot_table(
    index="sample", columns="Resistance_Mechanism", values="count", fill_value=0
)
mech_matrix.to_csv(f"{WORK}/07_protection_ARG/arg_mechanism_matrix.tsv", sep="\t")
print(f"  : {mech_matrix.shape[0]} samples × {mech_matrix.shape[1]} mechanisms")

summary = (
    card.groupby("sample")
    .agg(
        total_ARGs=("Gene", "count"),
        unique_ARO_names=("ARO_Name", "nunique"),
        unique_drug_classes=(
            "Drug_Class",
            lambda x: len(
                set(
                    dc.strip()
                    for dcs in x.dropna()
                    for dc in str(dcs).split(";")
                    if dc.strip()
                )
            ),
        ),
        unique_mechanisms=("Resistance_Mechanism", "nunique"),
        bins_with_ARGs=("bin_id", "nunique"),
    )
    .reset_index()
)
summary.to_csv(
    f"{WORK}/07_protection_ARG/arg_summary_per_sample.tsv", sep="\t", index=False
)
pass

print(f"\n=== ARG ===")
print(f"ARG: {len(card)}")
print(f"ARO: {card['ARO_Name'].nunique()}")
print(f": {card['sample'].nunique()}")
print(f"\nTop 10 ARO names:")
print(card["ARO_Name"].value_counts().head(10).to_string())
print(f"\n:")
print(card["Resistance_Mechanism"].value_counts().to_string())
print(f"\nDrug class (Top 10):")
if len(drug_df) > 0:
    print(drug_df["Drug_Class"].value_counts().head(10).to_string())

pass
