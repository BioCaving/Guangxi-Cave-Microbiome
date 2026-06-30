#!/usr/bin/env python3
"""
Function: Execute analysis for 06_nitrogen_protection.py
"""

import pandas as pd
import numpy as np
import os
from scipy import stats

WORK = "../results"
if not os.path.exists(WORK):
    WORK = "../results"

OUT = os.path.join(WORK, "14_nitrogen_protection")
os.makedirs(OUT, exist_ok=True)

print("=" * 60)
pass
print("=" * 60)

print("\n[1/5] ...")

pathway_matrix = pd.read_csv(
    os.path.join(WORK, "08_nitrogen", "nitrogen_pathway_matrix.tsv"),
    sep="\t",
    index_col=0,
)
mags = pd.read_csv(os.path.join(WORK, "01_MAG_filter", "filtered_MAGs.tsv"), sep="\t")
meta = pd.read_csv(os.path.join(WORK, "00_data", "metadata.tsv"), sep="\t")

ngenes_file = os.path.join(WORK, "08_nitrogen", "nitrogen_genes.tsv")
if os.path.exists(ngenes_file):
    ngenes = pd.read_csv(ngenes_file, sep="\t")
    print(f"  : {len(ngenes)} entries")
else:
    ngenes = None
    pass

print(f"  : {pathway_matrix.shape}")
print(f"  MAGs: {len(mags)}, Metadata: {len(meta)}")

sample_prot = dict(zip(meta["SampleID"], meta["Protected_area"]))
sample_mag_count = mags.groupby("sample").size().to_dict()

print("\n[2/5] ...")

norm_data = []
for sample in pathway_matrix.index:
    n_mags = sample_mag_count.get(sample, 1)
    prot = sample_prot.get(sample, np.nan)
    total_n_genes = pathway_matrix.loc[sample].sum()

    row = {
        "sample": sample,
        "Protected_area": prot,
        "n_MAGs": n_mags,
        "total_N_genes": total_n_genes,
        "N_genes_per_MAG": total_n_genes / n_mags if n_mags > 0 else 0,
    }

    for pathway in pathway_matrix.columns:
        row[f"{pathway}_per_MAG"] = (
            pathway_matrix.loc[sample, pathway] / n_mags if n_mags > 0 else 0
        )
        row[f"{pathway}_raw"] = pathway_matrix.loc[sample, pathway]

    norm_data.append(row)

norm_df = pd.DataFrame(norm_data)
norm_df.to_csv(
    os.path.join(OUT, "nitrogen_density_by_protection.tsv"), sep="\t", index=False
)
pass

print("\n[3/5] ...")

pathways = [c for c in pathway_matrix.columns]

completeness_by_prot = {}
for prot in sorted(norm_df["Protected_area"].dropna().unique()):
    sub = norm_df[norm_df["Protected_area"] == prot]
    n = len(sub)
    comp = {}
    for pw in pathways:
        col = f"{pw}_raw"
        if col in sub.columns:
            present = (sub[col] > 0).sum()
            comp[pw] = present / n * 100 if n > 0 else 0
    completeness_by_prot[int(prot)] = comp

print("\n[4/5] ...")

with open(os.path.join(OUT, "nitrogen_protection_stats.txt"), "w") as f:
    f.write("=" * 60 + "\n")
    f.write(" ×  \n")
    f.write("=" * 60 + "\n\n")

    f.write("--- :  (per MAG) ---\n\n")
    f.write(f"{'':>10} {'n':>4} {'Total N genes/MAG':>20} {'SD':>10}\n")
    for prot in sorted(norm_df["Protected_area"].dropna().unique()):
        sub = norm_df[norm_df["Protected_area"] == prot]
        val = sub["N_genes_per_MAG"]
        f.write(
            f"{'Level '+str(int(prot)):>10} {len(sub):>4} {val.mean():>20.2f} {val.std():>10.2f}\n"
        )

    f.write("\n\n--- Kruskal-Wallis:  (per MAG) ~  ---\n")
    groups = []
    for prot in sorted(norm_df["Protected_area"].dropna().unique()):
        g = (
            norm_df[norm_df["Protected_area"] == prot]["N_genes_per_MAG"]
            .dropna()
            .values
        )
        if len(g) >= 1:
            groups.append(g)
    if len(groups) >= 2:
        h, p = stats.kruskal(*groups)
        sig = "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else "ns"
        f.write(f"H={h:.3f}, p={p:.4f} {sig}\n")

    f.write("\n\n---  Kruskal-Wallis:  (per MAG) ~  ---\n\n")
    f.write(f"{'Pathway':>40} {'H':>8} {'p':>10} {'Sig':>5}\n")
    f.write("-" * 65 + "\n")

    sig_pathways = []
    for pw in pathways:
        col = f"{pw}_per_MAG"
        if col not in norm_df.columns:
            continue
        groups_pw = []
        for prot in sorted(norm_df["Protected_area"].dropna().unique()):
            g = norm_df[norm_df["Protected_area"] == prot][col].dropna().values
            if len(g) >= 1:
                groups_pw.append(g)
        if len(groups_pw) >= 2:
            h_pw, p_pw = stats.kruskal(*groups_pw)
            sig_pw = (
                "***"
                if p_pw < 0.001
                else "**" if p_pw < 0.01 else "*" if p_pw < 0.05 else "ns"
            )
            f.write(f"{pw:>40} {h_pw:>8.3f} {p_pw:>10.4f} {sig_pw:>5}\n")
            if p_pw < 0.05:
                sig_pathways.append(pw)

    f.write("\n\n--- : (1+3+4) vs (0) ---\n\n")
    for metric in ["N_genes_per_MAG"] + [f"{pw}_per_MAG" for pw in pathways]:
        if metric not in norm_df.columns:
            continue
        prot_vals = norm_df[norm_df["Protected_area"].isin([1, 3, 4])][metric].dropna()
        unprot_vals = norm_df[norm_df["Protected_area"] == 0][metric].dropna()
        if len(prot_vals) >= 2 and len(unprot_vals) >= 2:
            u, p_mw = stats.mannwhitneyu(
                prot_vals, unprot_vals, alternative="two-sided"
            )
            sig_mw = "*" if p_mw < 0.05 else "ns"
            label = metric.replace("_per_MAG", "")
            f.write(
                f"{label:>40}: U={u:.0f}, p={p_mw:.4f} {sig_mw} "
                f"(={prot_vals.mean():.2f}, ={unprot_vals.mean():.2f})\n"
            )

    f.write("\n\n--- Nitrososphaeria ()  ---\n\n")
    nitro = mags[mags["class_"] == "Nitrososphaeria"]
    f.write(f" Nitrososphaeria MAGs: {len(nitro)}\n")
    for prot in sorted(norm_df["Protected_area"].dropna().unique()):
        samples_in_prot = meta[meta["Protected_area"] == prot]["SampleID"].values
        n_caves = len(samples_in_prot)
        n_nitro = nitro[nitro["sample"].isin(samples_in_prot)].shape[0]
        caves_with = nitro[nitro["sample"].isin(samples_in_prot)]["sample"].nunique()
        f.write(
            f"  Level {int(prot)}: {n_nitro} MAGs in {caves_with}/{n_caves} caves\n"
        )

pass

print("\n[5/5] ...")







pass
