#!/usr/bin/env python3
"""
Function: Execute analysis for 01_ARG_protection_analysis.py
"""

import pandas as pd
import numpy as np


WORK = "../results"

pass
card = pd.read_csv(f"{WORK}/07_protection_ARG/all_card_merged.tsv", sep="\t")
arg_summary = pd.read_csv(
    f"{WORK}/07_protection_ARG/arg_summary_per_sample.tsv", sep="\t"
)
drug_matrix = pd.read_csv(
    f"{WORK}/07_protection_ARG/arg_drug_class_matrix.tsv", sep="\t", index_col=0
)
gene_matrix = pd.read_csv(
    f"{WORK}/07_protection_ARG/arg_gene_matrix.tsv", sep="\t", index_col=0
)
mech_matrix = pd.read_csv(
    f"{WORK}/07_protection_ARG/arg_mechanism_matrix.tsv", sep="\t", index_col=0
)

meta_file = f"{WORK}/00_data/metadata.tsv"
if not os.path.exists(meta_file):
    pass
    exit(1)

meta = pd.read_csv(meta_file, sep="\t")
if "SampleID" in meta.columns:
    meta = meta.rename(columns={"SampleID": "sample"})
elif meta.columns[0] not in ["sample"]:
    meta = meta.rename(columns={meta.columns[0]: "sample"})

arg_meta = arg_summary.merge(
    meta[["sample", "Protected_area"]].drop_duplicates(), on="sample", how="left"
)

no_info = arg_meta[arg_meta["Protected_area"].isna()]
if len(no_info) > 0:
    pass

all_samples = meta[["sample", "Protected_area"]].drop_duplicates()
arg_meta = all_samples.merge(arg_summary, on="sample", how="left")
arg_meta = arg_meta.fillna(0)

stat_out = open(f"{WORK}/07_protection_ARG/stat_results.txt", "w")

pass

metrics = [
    ("total_ARGs", "Total ARG Count"),
    ("unique_ARO_names", "Unique ARG Types"),
    ("unique_drug_classes", "Drug Classes Targeted"),
]

for col, title in metrics:
    groups = arg_meta.groupby("Protected_area")[col].apply(list).to_dict()

    group_names = sorted(groups.keys())
    data_list = [groups[g] for g in group_names]

    # Mann-Whitney U / Kruskal-Wallis
    if len(data_list) == 2:
        u_stat, p_val = stats.mannwhitneyu(
            data_list[0], data_list[1], alternative="two-sided"
        )
        stat_out.write(f"{col}: MWU U={u_stat:.1f}, p={p_val:.4f}\n")
    elif len(data_list) > 2:
        h_stat, p_val = stats.kruskal(*data_list)
        stat_out.write(f"{col}: KW H={h_stat:.2f}, p={p_val:.4f}\n")
pass

pass

drug_prot = drug_matrix.copy()
drug_prot["Protected_area"] = drug_prot.index.map(
    dict(zip(meta["sample"], meta["Protected_area"]))
)
drug_prot = drug_prot.dropna(subset=["Protected_area"])
drug_group = drug_prot.groupby("Protected_area").mean()

# Top 10 drug classes
top_dc = drug_group.sum(axis=0).sort_values(ascending=False).head(10).index
plot_data = drug_group[top_dc].T


pass

pass

mech_prot = mech_matrix.copy()
mech_prot["Protected_area"] = mech_prot.index.map(
    dict(zip(meta["sample"], meta["Protected_area"]))
)
mech_prot = mech_prot.dropna(subset=["Protected_area"])
mech_group = mech_prot.groupby("Protected_area").mean()


pass

pass

# Top 30 ARGs
top30 = card["ARO_Name"].value_counts().head(30).index
gene_sub = gene_matrix[gene_matrix.columns.intersection(top30)].copy()



stat_out.close()
pass
