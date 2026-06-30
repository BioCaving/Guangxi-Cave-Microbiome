#!/usr/bin/env python3
"""
Function: Execute analysis for 02_distance_decay.py
"""

import pandas as pd
import numpy as np

from scipy import stats
from math import radians, sin, cos, sqrt, atan2
import os



WORK = "../results"
if not os.path.exists(WORK):
    WORK = "../results"

OUT = os.path.join(WORK, "13_distance_decay")
os.makedirs(OUT, exist_ok=True)

print("=" * 60)
pass
print("=" * 60)

def haversine(lon1, lat1, lon2, lat2):
    """Haversine  (km)"""
    R = 6371.0
    lon1, lat1, lon2, lat2 = map(radians, [lon1, lat1, lon2, lat2])
    dlon = lon2 - lon1
    dlat = lat2 - lat1
    a = sin(dlat / 2) ** 2 + cos(lat1) * cos(lat2) * sin(dlon / 2) ** 2
    return R * 2 * atan2(sqrt(a), sqrt(1 - a))

print("\n[1/4] ...")
bc_dist = pd.read_csv(
    os.path.join(WORK, "04_diversity", "bray_curtis_dist.tsv"), sep="\t", index_col=0
)
meta = pd.read_csv(os.path.join(WORK, "00_data", "metadata.tsv"), sep="\t")

sample_coords = {}
sample_prot = {}
for _, row in meta.iterrows():
    sid = row["SampleID"]
    if pd.notna(row["Longitude"]) and pd.notna(row["Latitude"]):
        sample_coords[sid] = (row["Longitude"], row["Latitude"])
        sample_prot[sid] = row["Protected_area"]

common = sorted(set(bc_dist.index) & set(sample_coords.keys()))
print(f"  Bray-Curtis : {bc_dist.shape[0]} samples")
print(f"  : {len(sample_coords)}")
print(f"  : {len(common)}")

bc_sub = bc_dist.loc[common, common]

print("\n[2/4] ...")
n = len(common)
geo_matrix = pd.DataFrame(0.0, index=common, columns=common)

for i in range(n):
    for j in range(i + 1, n):
        d = haversine(*sample_coords[common[i]], *sample_coords[common[j]])
        geo_matrix.iloc[i, j] = d
        geo_matrix.iloc[j, i] = d

geo_matrix.to_csv(os.path.join(OUT, "geo_distance_matrix.tsv"), sep="\t")
print(
    f"  : {geo_matrix.values[np.triu_indices(n, k=1)].min():.1f} — "
    f"{geo_matrix.values[np.triu_indices(n, k=1)].max():.1f} km"
)
pass

print("\n[3/4] Distance-decay ...")

pairs = []
for i in range(n):
    for j in range(i + 1, n):
        geo_d = geo_matrix.iloc[i, j]
        bc_d = bc_sub.iloc[i, j]
        bc_sim = 1 - bc_d  # similarity
        pi = sample_prot.get(common[i], "NA")
        pj = sample_prot.get(common[j], "NA")
        if pi == pj:
            pair_type = f"within_L{int(pi)}" if pd.notna(pi) else "within_NA"
        else:
            pair_type = "between_levels"
        pairs.append(
            {
                "sample_i": common[i],
                "sample_j": common[j],
                "geo_distance_km": geo_d,
                "bray_curtis_dissim": bc_d,
                "bray_curtis_sim": bc_sim,
                "protection_i": pi,
                "protection_j": pj,
                "pair_type": pair_type,
            }
        )

pairs_df = pd.DataFrame(pairs)

with open(os.path.join(OUT, "distance_decay_stats.txt"), "w") as f:
    f.write("=" * 60 + "\n")
    f.write("Distance-Decay \n")
    f.write("=" * 60 + "\n\n")

    f.write(f": {n}\n")
    f.write(f": {len(pairs_df)}\n")
    f.write(
        f": {pairs_df['geo_distance_km'].min():.1f} — "
        f"{pairs_df['geo_distance_km'].max():.1f} km\n\n"
    )

    x = pairs_df["geo_distance_km"].values
    y = pairs_df["bray_curtis_sim"].values
    slope, intercept, r, p, se = stats.linregress(x, y)
    f.write("--- : Bray-Curtis similarity ~ geographic distance ---\n")
    f.write(f"  slope = {slope:.6f}\n")
    f.write(f"  intercept = {intercept:.4f}\n")
    f.write(f"  R² = {r**2:.4f}\n")
    f.write(f"  p = {p:.6f}\n")
    f.write(
        f"  {'*** ' if p < 0.001 else '** ' if p < 0.01 else '* ' if p < 0.05 else ''}\n\n"
    )

    mask = (x > 0) & (y > 0)
    if mask.sum() >= 3:
        log_x = np.log10(x[mask])
        log_y = np.log10(y[mask])
        slope_log, intercept_log, r_log, p_log, se_log = stats.linregress(log_x, log_y)
        f.write("--- Log-log : log10(similarity) ~ log10(distance) ---\n")
        f.write(f"  slope = {slope_log:.4f} (decay rate)\n")
        f.write(f"  intercept = {intercept_log:.4f}\n")
        f.write(f"  R² = {r_log**2:.4f}\n")
        f.write(f"  p = {p_log:.6f}\n")
        f.write(
            f"  {'*** ' if p_log < 0.001 else '** ' if p_log < 0.01 else '* ' if p_log < 0.05 else ''}\n\n"
        )

    # Mantel test (Bray-Curtis vs geo distance)
    bc_vec = []
    geo_vec = []
    for i in range(n):
        for j in range(i + 1, n):
            bc_vec.append(bc_sub.iloc[i, j])
            geo_vec.append(geo_matrix.iloc[i, j])
    bc_vec = np.array(bc_vec)
    geo_vec = np.array(geo_vec)

    r_mantel, _ = stats.pearsonr(bc_vec, geo_vec)
    # Permutation test
    n_perm = 999
    count_ge = 0
    for _ in range(n_perm):
        perm_idx = np.random.permutation(n)
        perm_bc = []
        for i in range(n):
            for j in range(i + 1, n):
                perm_bc.append(bc_sub.iloc[perm_idx[i], perm_idx[j]])
        r_perm, _ = stats.pearsonr(np.array(perm_bc), geo_vec)
        if r_perm >= r_mantel:
            count_ge += 1
    p_mantel = (count_ge + 1) / (n_perm + 1)

    f.write("--- Mantel test (Bray-Curtis dissimilarity ~ geographic distance) ---\n")
    f.write(f"  Mantel r = {r_mantel:.4f}\n")
    f.write(f"  p = {p_mantel:.4f} ({n_perm} permutations)\n")
    f.write(
        f"  {'*** ' if p_mantel < 0.001 else '** ' if p_mantel < 0.01 else '* ' if p_mantel < 0.05 else ''}\n\n"
    )

    f.write(":  Mantel r ， (distance-decay)\n")

pass


pass

pass
