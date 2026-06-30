#!/usr/bin/env python3
"""
Function: Execute analysis for 03_permutation_tests.py
"""

import pandas as pd
import numpy as np
from scipy import stats
import os

np.random.seed(42)
N_PERM = 10000

WORK = "../results"
OUT = os.path.join(WORK, "20_permutation")
os.makedirs(OUT, exist_ok=True)

print("=" * 60)
pass
print("=" * 60)

def permutation_kruskal(groups, n_perm=N_PERM):
    """cols Kruskal-Wallis:"""
    all_vals = np.concatenate(groups)
    group_sizes = [len(g) for g in groups]
    obs_H, _ = stats.kruskal(*groups)

    count = 0
    for _ in range(n_perm):
        perm = np.random.permutation(all_vals)
        perm_groups = []
        idx = 0
        for s in group_sizes:
            perm_groups.append(perm[idx : idx + s])
            idx += s
        perm_H, _ = stats.kruskal(*perm_groups)
        if perm_H >= obs_H:
            count += 1
    return obs_H, count / n_perm

def eta_squared_kw(groups):
    """KW : eta² = (H - k + 1) / (N - k)"""
    all_vals = np.concatenate(groups)
    N = len(all_vals)
    k = len(groups)
    H, _ = stats.kruskal(*groups)
    return (H - k + 1) / (N - k)

def cliffs_delta(x, y):
    """Cliff's delta"""
    nx, ny = len(x), len(y)
    more = sum(1 for xi in x for yi in y if xi > yi)
    less = sum(1 for xi in x for yi in y if xi < yi)
    return (more - less) / (nx * ny)

def permutation_mannwhitney(x, y, n_perm=N_PERM):
    """cols Mann-Whitney U"""
    obs_U, _ = stats.mannwhitneyu(x, y, alternative="two-sided")
    combined = np.concatenate([x, y])
    nx = len(x)
    count = 0
    for _ in range(n_perm):
        perm = np.random.permutation(combined)
        perm_U, _ = stats.mannwhitneyu(perm[:nx], perm[nx:], alternative="two-sided")
        if perm_U >= obs_U:
            count += 1
    return obs_U, count / n_perm

print("\n[1/3] Alpha  cols...")

alpha_file = f"{WORK}/04_diversity/alpha_diversity.csv"
if not os.path.exists(alpha_file):
    alpha_file = f"{WORK}/04_diversity/alpha_diversity.tsv"
alpha = pd.read_csv(alpha_file, sep=None, engine="python")

meta = pd.read_csv(f"{WORK}/00_data/metadata.tsv", sep="\t")

if "protection_level" not in alpha.columns:
    if "sample" in alpha.columns and "sample" in meta.columns:
        alpha = alpha.merge(
            meta[["sample", "protection_level"]], on="sample", how="left"
        )
    elif "cave" in alpha.columns:
        cave_prot = meta.drop_duplicates("sample")[["sample", "protection_level"]]
        pass

alpha = alpha.dropna(subset=["protection_level"])

alpha_results = []
for metric in ["Shannon", "Simpson", "Richness", "Pielou"]:
    if metric not in alpha.columns:
        col_candidates = [c for c in alpha.columns if metric.lower() in c.lower()]
        if col_candidates:
            metric_col = col_candidates[0]
        else:
            continue
    else:
        metric_col = metric

    groups = []
    levels = sorted(alpha["protection_level"].unique())
    for lev in levels:
        vals = alpha.loc[alpha["protection_level"] == lev, metric_col].dropna().values
        if len(vals) > 0:
            groups.append(vals)

    if len(groups) < 2:
        continue

    obs_H, perm_p = permutation_kruskal(groups)
    eta2 = eta_squared_kw(groups)
    _, asymp_p = stats.kruskal(*groups)

    alpha_results.append(
        {
            "Metric": metric,
            "KW_H": round(obs_H, 3),
            "Asymptotic_p": round(asymp_p, 4),
            "Permutation_p": round(perm_p, 4),
            "Eta_squared": round(eta2, 4),
            "N_per_group": "/".join(str(len(g)) for g in groups),
        }
    )
    print(
        f"  {metric}: H={obs_H:.3f}, asymp_p={asymp_p:.4f}, "
        f"perm_p={perm_p:.4f}, eta²={eta2:.4f}"
    )

alpha_df = pd.DataFrame(alpha_results)
alpha_df.to_csv(f"{OUT}/permutation_alpha_diversity.tsv", sep="\t", index=False)

print("\n[2/3]  cols...")

nit_file = f"{WORK}/14_nitrogen_protection/nitrogen_density_by_protection.tsv"
nit_results = []

if os.path.exists(nit_file):
    nit = pd.read_csv(nit_file, sep="\t")

    meta_cols = {
        "sample",
        "cave",
        "protection_level",
        "protection_binary",
        "total_N_genes",
        "N_MAGs",
        "N_genes_per_MAG",
    }
    pathway_cols = [
        c
        for c in nit.columns
        if c not in meta_cols and nit[c].dtype in [float, int, np.float64]
    ]

    prot_col = "protection_level" if "protection_level" in nit.columns else None
    bin_col = "protection_binary" if "protection_binary" in nit.columns else None

    for pathway in pathway_cols[:20]:
        vals = nit[pathway].dropna()
        if len(vals) < 5:
            continue

        # 4-level KW
        if prot_col:
            groups_4 = []
            for lev in sorted(nit[prot_col].dropna().unique()):
                g = nit.loc[nit[prot_col] == lev, pathway].dropna().values
                if len(g) > 0:
                    groups_4.append(g)

            if len(groups_4) >= 2:
                obs_H, perm_p = permutation_kruskal(groups_4)
                eta2 = eta_squared_kw(groups_4)
                _, asymp_p = stats.kruskal(*groups_4)
            else:
                continue
        else:
            continue

        # Binary comparison
        binary_perm_p = np.nan
        delta = np.nan
        if bin_col and bin_col in nit.columns:
            prot_vals = nit.loc[nit[bin_col] == "Protected", pathway].dropna().values
            unprot_vals = (
                nit.loc[nit[bin_col] == "Unprotected", pathway].dropna().values
            )
            if len(prot_vals) >= 2 and len(unprot_vals) >= 2:
                _, binary_perm_p = permutation_mannwhitney(prot_vals, unprot_vals)
                delta = cliffs_delta(prot_vals, unprot_vals)

        nit_results.append(
            {
                "Pathway": pathway,
                "KW_H": round(obs_H, 3),
                "Asymptotic_p": round(asymp_p, 4),
                "Permutation_p_4level": round(perm_p, 4),
                "Eta_squared": round(eta2, 4),
                "Binary_perm_p": (
                    round(binary_perm_p, 4) if not np.isnan(binary_perm_p) else "NA"
                ),
                "Cliffs_delta": round(delta, 3) if not np.isnan(delta) else "NA",
            }
        )

    nit_df = pd.DataFrame(nit_results)
    nit_df.to_csv(f"{OUT}/permutation_nitrogen.tsv", sep="\t", index=False)
    print(f"  {len(nit_results)} ")
else:
    print(f"  [SKIP] {nit_file} ")
    nit_df = pd.DataFrame()

print("\n[3/3] Save...")

with open(f"{OUT}/permutation_stats.txt", "w") as f:
    f.write("=== Permutation tests (N = {:,}) ===\n\n".format(N_PERM))

    f.write("--- Alpha diversity ---\n")
    f.write(alpha_df.to_string(index=False) if len(alpha_df) > 0 else "No results")

    f.write("\n\n--- Nitrogen cycling pathways ---\n")
    f.write(nit_df.to_string(index=False) if len(nit_df) > 0 else "No results")

    f.write("\n\nEffect size interpretation:\n")
    f.write("  Eta²: 0.01=small, 0.06=medium, 0.14=large\n")
    f.write(
        "  Cliff's delta: |d|<0.147=negligible, <0.33=small, <0.474=medium, ≥0.474=large\n"
    )

pass
pass
pass
print("\nDone.")
