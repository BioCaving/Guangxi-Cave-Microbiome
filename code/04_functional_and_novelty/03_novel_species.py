#!/usr/bin/env python3
"""
Function: Execute analysis for 03_novel_species.py
"""

import pandas as pd
import numpy as np
import os

BASE = "../data/raw_binning"
WORK = "../results"
os.makedirs(f"{WORK}/09_novel_species/novel_genomes", exist_ok=True)

pass
mags = pd.read_csv(f"{WORK}/01_MAG_filter/filtered_MAGs.tsv", sep="\t")
print(f"  MAGs: {len(mags)}")

bac = pd.read_csv(f"{BASE}/4.Binning/taxon/gtdbtk.bac120.summary.tsv", sep="\t")
ar = pd.read_csv(f"{BASE}/4.Binning/taxon/gtdbtk.ar53.summary.tsv", sep="\t")
gtdbtk_full = pd.concat([bac, ar], ignore_index=True)
gtdbtk_full = gtdbtk_full.rename(columns={"user_genome": "bin_id"})

mags = mags.merge(
    gtdbtk_full[
        [
            "bin_id",
            "closest_genome_reference",
            "closest_genome_ani",
            "closest_genome_af",
            "closest_placement_reference",
            "closest_placement_ani",
            "closest_placement_af",
            "classification_method",
            "note",
            "warnings",
        ]
    ],
    on="bin_id",
    how="left",
    suffixes=("", "_gtdbtk"),
)

pass

def determine_novelty_level(row):
    """
    GTDB-tknovelty:
    - Novel species: species, genus
    - Novel genus: genus, family
    - Novel family: family, order
    - Novel order+: order
    """
    if (
        pd.notna(row.get("species"))
        and row["species"] != ""
        and row["species"] != "Unclassified"
    ):
        return "Known species"
    if (
        pd.notna(row.get("genus"))
        and row["genus"] != ""
        and row["genus"] != "Unclassified"
    ):
        return "Novel species"
    if (
        pd.notna(row.get("family"))
        and row["family"] != ""
        and row["family"] != "Unclassified"
    ):
        return "Novel genus"
    if (
        pd.notna(row.get("order"))
        and row["order"] != ""
        and row["order"] != "Unclassified"
    ):
        return "Novel family"
    return "Novel order+"

mags["novelty"] = mags.apply(determine_novelty_level, axis=1)

print(f"\n  Novelty :")
for level, count in mags["novelty"].value_counts().items():
    print(f"    {level}: {count}")

novel = mags[mags["novelty"] != "Known species"].copy()
print(f"\n  : {len(novel)}")

novel_hq = novel[novel["quality"] == "HQ"]
novel_mq = novel[novel["quality"] == "MQ"]
print(f"    HQ: {len(novel_hq)}")
print(f"    MQ: {len(novel_mq)}")

pass

out_cols = [
    "bin_id",
    "sample",
    "quality",
    "completeness",
    "contamination",
    "n_contigs",
    "total_length",
    "mean_gc",
    "mean_depth",
    "domain",
    "phylum",
    "class_",
    "order",
    "family",
    "genus",
    "species",
    "novelty",
    "classification",
    "closest_genome_ani",
    "closest_genome_af",
    "classification_method",
    "msa_percent",
    "red_value",
]
out_cols = [c for c in out_cols if c in novel.columns]

novel_sorted = novel[out_cols].sort_values(
    ["novelty", "completeness"], ascending=[True, False]
)
novel_sorted.to_csv(f"{WORK}/09_novel_species/novel_MAGs.tsv", sep="\t", index=False)
pass

pass

genome_list = []
for bin_id in novel_hq["bin_id"]:
    fa_path = f"{BASE}/4.Binning/bins/{bin_id}/{bin_id}.fa"
    alt_fa = f"{BASE}/4.Binning/gene/{bin_id}/genome.fna"
    genome_list.append(fa_path)

    link_path = f"{WORK}/09_novel_species/novel_genomes/{bin_id}.fa"
    if not os.path.exists(link_path):
        for src in [fa_path, alt_fa]:
            if os.path.exists(src):
                try:
                    os.symlink(src, link_path)
                except:
                    pass
                break

with open(f"{WORK}/09_novel_species/fastani_input.txt", "w") as f:
    for gpath in genome_list:
        f.write(gpath + "\n")
print(f"  FastANIInput: {len(genome_list)} genomes")

with open(f"{WORK}/09_novel_species/run_fastani.sh", "w") as f:
    f.write("#!/bin/bash\n")
    f.write(f"cd {WORK}/09_novel_species\n")
    f.write(
        "fastANI --ql fastani_input.txt --rl fastani_input.txt -o fastani_results.txt --matrix -t 8\n"
    )
    f.write('\necho "FastANI done!"\n')
pass

pass

novelty_counts = mags["novelty"].value_counts()
order_cats = [
    "Known species",
    "Novel species",
    "Novel genus",
    "Novel family",
    "Novel order+",
]
novelty_counts = novelty_counts.reindex(
    [c for c in order_cats if c in novelty_counts.index]
)


pass


pass

with open(f"{WORK}/09_novel_species/novel_MAGs_summary.txt", "w") as f:
    f.write(f"MAGs: {len(mags)}\n")
    f.write(f"  HQ: {len(mags[mags['quality']=='HQ'])}\n")
    f.write(f"  MQ: {len(mags[mags['quality']=='MQ'])}\n\n")

    for level in order_cats:
        n = len(mags[mags["novelty"] == level])
        pct = n / len(mags) * 100
        f.write(f"  {level}: {n} ({pct:.1f}%)\n")

    f.write(f"\nHQ MAGs:\n")
    for _, row in novel_hq.head(20).iterrows():
        f.write(f"  {row['bin_id']}: {row.get('classification','N/A')[:80]}\n")
        f.write(
            f"    Comp={row['completeness']:.1f}%, Cont={row['contamination']:.1f}%, "
            f"Size={row['total_length']/1e6:.1f}Mb\n"
        )

    f.write(f"\n (novel MAGs):\n")
    for phy, cnt in novel["phylum"].value_counts().head(15).items():
        f.write(f"  {phy}: {cnt}\n")

    f.write(f"\n: {novel['sample'].nunique()}\n")
    f.write(f"novel MAGs:\n")
    for sample, cnt in (
        novel.groupby("sample").size().sort_values(ascending=False).head(10).items()
    ):
        f.write(f"  {sample}: {cnt}\n")

pass
pass
