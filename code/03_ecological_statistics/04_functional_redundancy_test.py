#!/usr/bin/env python3
"""
Function: Execute analysis for 04_functional_redundancy_test.py
"""

import pandas as pd
import numpy as np

from scipy.spatial.distance import braycurtis, squareform, pdist
from scipy import stats
from skbio.stats.distance import mantel as skbio_mantel
from skbio import DistanceMatrix
import os


np.random.seed(42)

WORK = "../results"
OUT = os.path.join(WORK, "21_functional_redundancy")
os.makedirs(OUT, exist_ok=True)

print("=" * 60)
pass
print("=" * 60)

print("\n[1/5] ...")
tax_abund = pd.read_csv(
    f"{WORK}/02_abundance/genus_abundance.tsv", sep="\t", index_col=0
)
tax_abund = tax_abund.T  # samples × genera
tax_abund = tax_abund.loc[tax_abund.sum(axis=1) > 0]
print(f"  : {tax_abund.shape[0]} samples × {tax_abund.shape[1]} genera")

print("\n[2/5] ...")

ko_file = f"{WORK}/08_nitrogen/nitrogen_pathway_matrix.tsv"
ko_full_file = f"{WORK}/08_nitrogen/nitrogen_genes.tsv"

if os.path.exists(ko_file):
    func_raw = pd.read_csv(ko_file, sep="\t", index_col=0)
    if func_raw.shape[0] < func_raw.shape[1]:
        func_raw = func_raw.T
    print(f"  : {func_raw.shape[0]} × {func_raw.shape[1]}")
else:
    print(f"  [ERROR] {ko_file} , ...")
    if os.path.exists(ko_full_file):
        func_raw = pd.read_csv(ko_full_file, sep="\t", index_col=0)
        if func_raw.shape[0] < func_raw.shape[1]:
            func_raw = func_raw.T
        print(f"  : {func_raw.shape[0]} × {func_raw.shape[1]}")
    else:
        raise FileNotFoundError("")

print("\n[3/5] Unify samples...")
common = sorted(set(tax_abund.index) & set(func_raw.index))
print(f"  Common samples: {len(common)}")

if len(common) < 5:
    print("  [ERROR] , ")
    exit(1)

tax_mat = tax_abund.loc[common].values
func_mat = func_raw.loc[common].values

tax_bc = squareform(pdist(tax_mat, metric="braycurtis"))
func_bc = squareform(pdist(func_mat, metric="braycurtis"))

# Save
tax_dm = DistanceMatrix(tax_bc, ids=common)
func_dm = DistanceMatrix(func_bc, ids=common)

# ===== 4. Mantel test =====
print("\n[4/5] Mantel test...")
coeff, p_mantel, n_mantel = skbio_mantel(
    tax_dm, func_dm, method="spearman", permutations=9999
)
print(f"  Mantel r = {coeff:.4f}, p = {p_mantel:.4f}")

tax_mean = np.mean(squareform(tax_bc))
func_mean = np.mean(squareform(func_bc))
print(f"  Mean taxonomic beta:  {tax_mean:.4f}")
print(f"  Mean functional beta: {func_mean:.4f}")
print(f"  Ratio (func/tax): {func_mean/tax_mean:.4f}")

if func_mean < tax_mean:
    print("  => Functional beta < Taxonomic beta: SUPPORTS functional redundancy")
else:
    print(
        "  => Functional beta >= Taxonomic beta: does NOT support functional redundancy"
    )

# ===== 5. Procrustes =====
print("\n[5/5] Procrustes analysis...")

from skbio.stats.ordination import pcoa

tax_pcoa = pcoa(tax_dm)
func_pcoa = pcoa(func_dm)

tax_coords = tax_pcoa.samples[["PC1", "PC2"]].values
func_coords = func_pcoa.samples[["PC1", "PC2"]].values

# Procrustes rotation
from scipy.spatial import procrustes as scipy_procrustes

mtx1, mtx2, disparity = scipy_procrustes(tax_coords, func_coords)

n_perm = 9999
obs_m2 = disparity
perm_count = 0
for _ in range(n_perm):
    perm_idx = np.random.permutation(len(mtx2))
    _, _, perm_disp = scipy_procrustes(mtx1, func_coords[perm_idx])
    if perm_disp <= obs_m2:
        perm_count += 1
protest_p = (perm_count + 1) / (n_perm + 1)

print(f"  Procrustes M² = {disparity:.4f}")
print(f"  Protest p = {protest_p:.4f}")
print(f"  Correlation = {np.sqrt(1 - disparity):.4f}")

with open(f"{OUT}/mantel_procrustes_stats.txt", "w") as f:
    f.write("=== Functional Redundancy Test ===\n\n")
    f.write(f"Common samples: {len(common)}\n\n")
    f.write(f"--- Mean Beta Diversity ---\n")
    f.write(f"  Taxonomic (Bray-Curtis):  {tax_mean:.4f}\n")
    f.write(f"  Functional (Bray-Curtis): {func_mean:.4f}\n")
    f.write(f"  Ratio (func/tax): {func_mean/tax_mean:.4f}\n")
    if func_mean < tax_mean:
        f.write("  => Functional turnover LOWER than taxonomic turnover\n")
        f.write("     SUPPORTS functional redundancy hypothesis\n")
    else:
        f.write("  => Functional turnover NOT lower than taxonomic turnover\n")
    f.write(f"\n--- Mantel Test ---\n")
    f.write(f"  Spearman r = {coeff:.4f}\n")
    f.write(f"  p = {p_mantel:.4f} (9999 permutations)\n")
    f.write(f"\n--- Procrustes Analysis ---\n")
    f.write(f"  M² (disparity) = {disparity:.4f}\n")
    f.write(f"  Correlation = {np.sqrt(1 - disparity):.4f}\n")
    f.write(f"  Protest p = {protest_p:.4f}\n")

compare_df = pd.DataFrame(
    {
        "Sample_i": [
            common[i] for i in range(len(common)) for j in range(i + 1, len(common))
        ],
        "Sample_j": [
            common[j] for i in range(len(common)) for j in range(i + 1, len(common))
        ],
        "Tax_BC": squareform(tax_bc),
        "Func_BC": squareform(func_bc),
    }
)
compare_df.to_csv(f"{OUT}/func_vs_tax_beta.tsv", sep="\t", index=False)



pass
pass
pass
pass
print("\nDone.")
