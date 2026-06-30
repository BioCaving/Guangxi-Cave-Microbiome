#!/usr/bin/env python3
"""
Function: Execute analysis for 05_parse_fastani.py
"""

import pandas as pd
import numpy as np
import os

WORK = "../results"
if not os.path.exists(WORK):
    WORK = "../results"

OUT = os.path.join(WORK, "09_novel_species")
FASTANI_FILE = os.path.join(OUT, "fastani_results.txt")
NOVEL_FILE = os.path.join(OUT, "novel_MAGs.tsv")
MAG_FILE = os.path.join(WORK, "01_MAG_filter", "filtered_MAGs.tsv")

print("=" * 60)
pass
print("=" * 60)

print("\n[1/4]  FastANI ...")

if not os.path.exists(FASTANI_FILE):
    pass
    print("   run_fastani.sh")
    exit(1)

ani_records = []
with open(FASTANI_FILE) as fh:
    for line in fh:
        parts = line.strip().split("\t")
        if len(parts) >= 3:
            q = os.path.basename(parts[0]).replace(".fa", "")
            r = os.path.basename(parts[1]).replace(".fa", "")
            ani = float(parts[2])
            ortho = int(parts[3]) if len(parts) > 3 else 0
            frags = int(parts[4]) if len(parts) > 4 else 0
            ani_records.append(
                {
                    "query": q,
                    "reference": r,
                    "ANI": ani,
                    "orthologous_matches": ortho,
                    "total_fragments": frags,
                }
            )

ani_df = pd.DataFrame(ani_records)
print(f"  FastANI : {len(ani_df)}")

all_mags = sorted(set(ani_df["query"].tolist() + ani_df["reference"].tolist()))
print(f"  MAG : {len(all_mags)}")

print("\n[2/4]  ANI ...")

ani_matrix = pd.DataFrame(100.0, index=all_mags, columns=all_mags)
for _, row in ani_df.iterrows():
    ani_matrix.loc[row["query"], row["reference"]] = row["ANI"]

for i in all_mags:
    for j in all_mags:
        if i != j:
            v1 = ani_matrix.loc[i, j]
            v2 = ani_matrix.loc[j, i]
            if v1 == 100.0 and v2 != 100.0:
                ani_matrix.loc[i, j] = v2
            elif v2 == 100.0 and v1 != 100.0:
                ani_matrix.loc[j, i] = v1
            else:
                avg = (v1 + v2) / 2
                ani_matrix.loc[i, j] = avg
                ani_matrix.loc[j, i] = avg

ani_matrix = ani_matrix.replace(100.0, np.nan)
np.fill_diagonal(ani_matrix.values, 100.0)
ani_matrix = ani_matrix.fillna(75.0)  # below detection limit

ani_matrix.to_csv(os.path.join(OUT, "fastani_matrix.tsv"), sep="\t")
pass

print("\n[3/4] ...")

novel_df = pd.read_csv(NOVEL_FILE, sep="\t")
mag_novelty = dict(zip(novel_df["bin_id"], novel_df["novelty"]))
mag_phylum = dict(zip(novel_df["bin_id"], novel_df["phylum"]))

upper_tri = []
for i in range(len(all_mags)):
    for j in range(i + 1, len(all_mags)):
        upper_tri.append(
            {
                "MAG_1": all_mags[i],
                "MAG_2": all_mags[j],
                "ANI": ani_matrix.iloc[i, j],
                "same_phylum": mag_phylum.get(all_mags[i], "")
                == mag_phylum.get(all_mags[j], ""),
            }
        )
tri_df = pd.DataFrame(upper_tri)

with open(os.path.join(OUT, "fastani_summary.txt"), "w") as f:
    f.write("=" * 60 + "\n")
    f.write("FastANI \n")
    f.write("=" * 60 + "\n\n")

    f.write(f" HQ MAGs: {len(all_mags)}\n")
    f.write(f": {len(tri_df)}\n\n")

    detected = tri_df[tri_df["ANI"] > 75]
    f.write(f" ANI : {len(detected)} / {len(tri_df)}\n")
    f.write(f"  Mean ANI: {detected['ANI'].mean():.2f}\n")
    f.write(f"  Median ANI: {detected['ANI'].median():.2f}\n")
    f.write(f"  Range: {detected['ANI'].min():.2f} - {detected['ANI'].max():.2f}\n\n")

    same_species = tri_df[tri_df["ANI"] >= 95.0]
    f.write(f"ANI >= 95%  (): {len(same_species)}\n")
    if len(same_species) > 0:
        f.write("   cols:\n")
        for _, row in same_species.iterrows():
            f.write(f"    {row['MAG_1']} - {row['MAG_2']}: ANI={row['ANI']:.2f}%\n")
            f.write(f"      Phylum 1: {mag_phylum.get(row['MAG_1'], 'NA')}\n")
            f.write(f"      Phylum 2: {mag_phylum.get(row['MAG_2'], 'NA')}\n")
    f.write("\n")

    same_genus = tri_df[(tri_df["ANI"] >= 80.0) & (tri_df["ANI"] < 95.0)]
    f.write(f"ANI 80-95%  (): {len(same_genus)}\n\n")

    below_95 = (tri_df["ANI"] < 95.0).sum()
    f.write(
        f"ANI < 95% : {below_95} / {len(tri_df)} ({below_95/len(tri_df)*100:.1f}%)\n"
    )
    f.write("→  HQ MAGs  ANI < 95%，\n")

pass

print("\n[4/4] ...")





pass
