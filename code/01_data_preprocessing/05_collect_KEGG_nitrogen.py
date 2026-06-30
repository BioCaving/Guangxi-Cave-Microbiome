#!/usr/bin/env python3
"""
Function: Execute analysis for 05_collect_KEGG_nitrogen.py
"""

import pandas as pd
import numpy as np
import os, re

BASE = "../data/raw_binning"
WORK = "../results"
os.makedirs(f"{WORK}/08_nitrogen", exist_ok=True)

NITROGEN_KOS = {
    "K02588": "nifH",
    "K02591": "nifD",
    "K02586": "nifK",
    "K00531": "anfG",
    "K10944": "amoA",
    "K10945": "amoB",
    "K10946": "amoC",  # ammonia monooxygenase
    "K10535": "hao",  # hydroxylamine oxidoreductase
    "K00370": "narG",  # nitrate reductase (used in multiple)
    "K00367": "nasA/narB",  # assimilatory nitrate reductase
    "K00372": "nasB/nasA",
    "K00360": "nasA",
    "K00366": "nirA",  # assimilatory nitrite reductase
    "K00370": "narG",
    "K00371": "narH",
    "K00374": "narI",  # narGHI
    "K02567": "napA",
    "K02568": "napB",  # periplasmic nitrate reductase
    "K00362": "nirB",
    "K00363": "nirD",  # NADH-nitrite reductase
    "K03385": "nrfA",
    "K15876": "nrfH",  # cytochrome c nitrite reductase
    "K00368": "nirK",  # copper nitrite reductase
    "K15864": "nirS",  # cytochrome cd1 nitrite reductase
    "K04561": "norB",
    "K02305": "norC",  # nitric oxide reductase
    "K00376": "nosZ",  # nitrous oxide reductase
    # nrfA (K03385) already included above
    "K20932": "hzsA",
    "K20933": "hzsB",
    "K20934": "hzsC",  # hydrazine synthase
    "K20935": "hdh",  # hydrazine dehydrogenase
    "K01428": "ureC",
    "K01429": "ureA",
    "K01430": "ureB",  # urease
    "K00261": "gdhA",  # glutamate dehydrogenase
    "K01915": "glnA",  # glutamine synthetase
    "K00265": "gltB",
    "K00266": "gltD",  # glutamate synthase
}

N_PATHWAY_GROUPS = {
    "Nitrogen fixation": ["K02588", "K02591", "K02586", "K00531"],
    "Nitrification (AMO)": ["K10944", "K10945", "K10946"],
    "Nitrification (HAO)": ["K10535"],
    "Assimilatory NO3 reduction": ["K00367", "K00372", "K00360", "K00366"],
    "Dissimilatory NO3 reduction (Nar)": ["K00370", "K00371", "K00374"],
    "Dissimilatory NO3 reduction (Nap)": ["K02567", "K02568"],
    "DNRA (Nrf)": ["K03385", "K15876"],
    "DNRA/Diss. NO2 reduction (NirBD)": ["K00362", "K00363"],
    "Denitrification (NirK/S)": ["K00368", "K15864"],
    "Denitrification (NorBC)": ["K04561", "K02305"],
    "Denitrification (NosZ)": ["K00376"],
    "Anammox": ["K20932", "K20933", "K20934", "K20935"],
    "N mineralization (Urease)": ["K01428", "K01429", "K01430"],
    "N assimilation (GS/GOGAT)": ["K01915", "K00265", "K00266", "K00261"],
}

pass
mags = pd.read_csv(f"{WORK}/01_MAG_filter/filtered_MAGs.tsv", sep="\t")
bin_list = mags["bin_id"].tolist()
bin_to_sample = dict(zip(mags["bin_id"], mags["sample"]))
bin_to_tax = dict(zip(mags["bin_id"], mags.get("classification", "")))
print(f"  MAGs: {len(bin_list)}")

pass

all_ko_records = []
missing = 0

for bin_id in bin_list:
    ko_file = f"{BASE}/4.Binning/annot/{bin_id}/all.ko"
    if not os.path.exists(ko_file):
        missing += 1
        continue

    with open(ko_file, "r") as f:
        for line in f:
            line = line.strip()
            if line.startswith("#") or not line:
                continue
            parts = line.split("\t")
            gene_id = parts[0]
            if len(parts) < 2 or not parts[1]:
                continue
            ko_hits = parts[1].split("!")
            best_hit = ko_hits[0]
            fields = best_hit.split("|")
            ko_id = fields[0] if fields else ""
            if ko_id and ko_id.startswith("K"):
                ko_name = fields[-1].split(";")[0].strip() if len(fields) > 1 else ""
                all_ko_records.append(
                    {
                        "gene_id": gene_id,
                        "ko_id": ko_id,
                        "ko_name": ko_name,
                        "bin_id": bin_id,
                        "sample": bin_to_sample.get(bin_id, "Unknown"),
                    }
                )

print(f"  KO: {len(all_ko_records)}")
print(f"  : {missing}")

ko_df = pd.DataFrame(all_ko_records)
ko_df.to_csv(f"{WORK}/08_nitrogen/all_ko_merged.tsv", sep="\t", index=False)

pass

ko_counts = ko_df.groupby(["sample", "ko_id"]).size().reset_index(name="count")
ko_matrix = ko_counts.pivot_table(
    index="sample", columns="ko_id", values="count", fill_value=0
)
ko_matrix.to_csv(f"{WORK}/08_nitrogen/ko_abundance_matrix.tsv", sep="\t")
print(f"  KO: {ko_matrix.shape[0]} samples × {ko_matrix.shape[1]} KOs")

pass

n_ko_ids = set(NITROGEN_KOS.keys())
n_genes = ko_df[ko_df["ko_id"].isin(n_ko_ids)].copy()
n_genes["gene_name"] = n_genes["ko_id"].map(NITROGEN_KOS)

n_genes["classification"] = n_genes["bin_id"].map(bin_to_tax)

n_genes.to_csv(f"{WORK}/08_nitrogen/nitrogen_genes.tsv", sep="\t", index=False)
print(f"  : {len(n_genes)} genes, {n_genes['ko_id'].nunique()} KOs")

n_ko_counts = n_genes.groupby(["sample", "ko_id"]).size().reset_index(name="count")
n_ko_matrix = n_ko_counts.pivot_table(
    index="sample", columns="ko_id", values="count", fill_value=0
)
for ko in n_ko_ids:
    if ko not in n_ko_matrix.columns:
        n_ko_matrix[ko] = 0
n_ko_matrix = n_ko_matrix[sorted(n_ko_matrix.columns)]
n_ko_matrix.to_csv(f"{WORK}/08_nitrogen/nitrogen_ko_matrix.tsv", sep="\t")
print(f"  KO: {n_ko_matrix.shape}")

pathway_matrix = pd.DataFrame(index=n_ko_matrix.index)
for pathway, kos in N_PATHWAY_GROUPS.items():
    cols_present = [k for k in kos if k in n_ko_matrix.columns]
    pathway_matrix[pathway] = (
        n_ko_matrix[cols_present].sum(axis=1) if cols_present else 0
    )

pathway_matrix.to_csv(f"{WORK}/08_nitrogen/nitrogen_pathway_matrix.tsv", sep="\t")
print(f"  : {pathway_matrix.shape}")

print(f"\n===  ===")
print(f": {len(n_genes)}")
print(f"KO: {n_genes['ko_id'].nunique()}")
print(f": {n_genes['sample'].nunique()}")
print(f"\n:")
for pathway, kos in N_PATHWAY_GROUPS.items():
    count = n_genes[n_genes["ko_id"].isin(kos)].shape[0]
    print(f"  {pathway}: {count}")

print(f"\n (Top 10):")
print(
    n_genes.groupby("sample").size().sort_values(ascending=False).head(10).to_string()
)

pass
