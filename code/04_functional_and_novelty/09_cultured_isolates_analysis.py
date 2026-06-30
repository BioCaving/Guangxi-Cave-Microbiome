#!/usr/bin/env python3
"""
Function: Execute analysis for 09_cultured_isolates_analysis.py
"""

"""
18_cultured_isolates_analysis.py
 — MAG
"""

import os
import sys
import csv
import warnings

warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import openpyxl
from collections import defaultdict, Counter



BASE_DIR = "../"
OUT_DIR = os.path.join(BASE_DIR, "results", "18_cultured_isolates")
os.makedirs(OUT_DIR, exist_ok=True)

CAVE_MAP = {
    "C250417D01GX": ("Nongzhongshui Cave", "NongZShuiD"),
    "C250418D01GX": ("Bazhu Cave", "BaZD"),
    "C250420D04GX": ("Nongdeng Cave", "NDD"),
    "C250907D01GX": ("Yanzhu Cave 1", "C250907D01GX"),
    "C250907D02GX": ("Yanzhu Cave 2", "C250907D02GX"),
    "C250907D03GX": ("Longhuang Cave", "C250907D03GX"),
    "C250911D01GX": ("Renliang Cave", "C250911D01GX"),
    "C251130D01GX": ("Chaotianyan Cave", "C250711D01GX"),
}

NCBI2GTDB_PHYLUM = {
    "Firmicutes": "Bacillota",
    "Bacillota": "Bacillota",
    "Proteobacteria": "Pseudomonadota",
    "Actinobacteria": "Actinomycetota",
    "Bacteroidota": "Bacteroidota",
}

# ══════════════════════════════════════════════════════════
# ══════════════════════════════════════════════════════════

def load_isolates():
    """"""
    fpath = os.path.join(BASE_DIR, "TableS16_cultured_isolates.xlsx")
    wb = openpyxl.load_workbook(fpath)
    ws = wb["Sheet"]
    isolates = []
    for row in ws.iter_rows(min_row=2, max_row=ws.max_row, values_only=True):
        if row[0] is None:
            continue
        sample = row[1]
        cave_en, mag_group = CAVE_MAP.get(sample, (sample, sample))
        isolates.append(
            {
                "id": row[2],
                "sample": sample,
                "cave": cave_en,
                "mag_group": mag_group,
                "phylum_ncbi": row[3].strip() if row[3] else "",
                "class_ncbi": row[5].strip() if row[5] else "",
                "genus": row[7].strip() if row[7] else "",
            }
        )
    return pd.DataFrame(isolates)

def load_mags():
    """MAG"""
    fpath = os.path.join(BASE_DIR, "results", "01_MAG_filter", "all_bins_info.tsv")
    df = pd.read_csv(fpath, sep="\t")
    for col in ["phylum", "class_", "order", "family", "genus", "species"]:
        if col in df.columns:
            prefix = col[0] + "__"
            if col == "class_":
                prefix = "c__"
            df[col] = (
                df[col]
                .astype(str)
                .str.replace(prefix, "", regex=False)
                .replace("nan", "")
            )
    return df

def load_nitrogen_genes():
    """"""
    fpath = os.path.join(BASE_DIR, "results", "08_nitrogen", "nitrogen_genes.tsv")
    df = pd.read_csv(fpath, sep="\t")
    n_per_mag = defaultdict(set)
    for _, row in df.iterrows():
        n_per_mag[row["bin_id"]].add(row["gene_name"])
    return n_per_mag

# ══════════════════════════════════════════════════════════
# ══════════════════════════════════════════════════════════

def plot_venn_phylum(iso_df, mag_df):
    """Venn:  vs MAG"""
    iso_phyla = set()
    for p in iso_df["phylum_ncbi"].unique():
        gtdb = NCBI2GTDB_PHYLUM.get(p, p)
        if gtdb:
            iso_phyla.add(gtdb)

    mag_phyla = set(mag_df["phylum"].unique()) - {"", "nan"}

    shared = iso_phyla & mag_phyla
    iso_only = iso_phyla - mag_phyla
    mag_only = mag_phyla - iso_phyla

    return shared, iso_only, mag_only

# ══════════════════════════════════════════════════════════
# ══════════════════════════════════════════════════════════

def plot_chaotianyan_comparison(iso_df, mag_df, n_per_mag):
    """:  vs MAG"""
    ctx_iso = iso_df[iso_df["cave"] == "Chaotianyan Cave"]
    ctx_mag = mag_df[mag_df["sample"] == "C250711D01GX"]



# ══════════════════════════════════════════════════════════
# ══════════════════════════════════════════════════════════

def plot_isolate_composition(iso_df, mag_df):
    """"""
    cave_order = (
        iso_df.groupby("cave").size().sort_values(ascending=False).index.tolist()
    )

    # Top genera across all
    top_genera = iso_df["genus"].value_counts().head(10).index.tolist()

    # Build matrix
    data = []
    mag_counts = []
    for cave in cave_order:
        sub = iso_df[iso_df["cave"] == cave]
        genus_counts = sub["genus"].value_counts()
        row = {}
        for g in top_genera:
            row[g] = genus_counts.get(g, 0)
        row["Others"] = sum(c for g, c in genus_counts.items() if g not in top_genera)
        data.append(row)
        # MAG count
        mag_group = sub.iloc[0]["mag_group"]
        n_mags = len(mag_df[mag_df["sample"] == mag_group])
        mag_counts.append(n_mags)

    df_plot = pd.DataFrame(data, index=cave_order)
    categories = top_genera + ["Others"]
    # Remove empty columns
    categories = [c for c in categories if df_plot[c].sum() > 0]



# ══════════════════════════════════════════════════════════
# ══════════════════════════════════════════════════════════

def plot_functional_heatmap(iso_df, mag_df, n_per_mag):
    """×"""
    func_genera = {
        "Pseudomonas": "Denitrification",
        "Bacillus": "Urease / N-reduction",
        "Cupriavidus": "Heavy metal resistance",
        "Stenotrophomonas": "Intrinsic MDR",
        "Achromobacter": "Denitrification",
        "Variovorax": "Plant growth promotion",
        "Chitinophaga": "Chitin degradation",
        "Brevundimonas": "Oligotrophic adaptation",
        "Paenibacillus": "N-fixation",
        "Sphingopyxis": "Bioremediation",
    }

    genus_to_gtdb_families = {
        "Bacillus": ["Bacillaceae_B", "Amphibacillaceae", "Sporolactobacillaceae"],
        "Chitinophaga": ["Chitinophagaceae"],
        "Cupriavidus": ["Burkholderiaceae"],
        "Brevundimonas": ["Caulobacteraceae"],
        "Sphingopyxis": ["Sphingomonadaceae"],
    }

    rows = []
    for genus, function in func_genera.items():
        n_iso = len(iso_df[iso_df["genus"] == genus])
        n_caves_iso = iso_df[iso_df["genus"] == genus]["cave"].nunique()

        mag_genus_match = mag_df[
            mag_df["genus"].str.contains(genus, case=False, na=False)
        ]
        n_mag_genus = len(mag_genus_match)

        gtdb_fams = genus_to_gtdb_families.get(genus, [])
        mag_fam_match = mag_df[mag_df["family"].isin(gtdb_fams)]
        n_mag_family = len(mag_fam_match)

        # N-cycling genes in matched MAGs
        n_genes_list = []
        for bid in mag_fam_match["bin_id"].values:
            genes = n_per_mag.get(bid, set())
            key_genes = [
                g
                for g in genes
                if g
                in [
                    "narG",
                    "narH",
                    "nirK",
                    "nirS",
                    "norB",
                    "norC",
                    "nosZ",
                    "nifH",
                    "napA",
                    "nrfA",
                    "hao",
                    "amoA",
                    "ureA",
                    "ureB",
                    "ureC",
                ]
            ]
            n_genes_list.extend(key_genes)

        rows.append(
            {
                "Genus": genus,
                "Function": function,
                "Isolates": n_iso,
                "Caves (isolate)": n_caves_iso,
                "MAG genus match": n_mag_genus,
                "MAG family match": n_mag_family,
                "N-cycle genes": len(set(n_genes_list)),
            }
        )

    df_func = pd.DataFrame(rows)



    tsv_out = os.path.join(OUT_DIR, "cultured_vs_MAG_summary.tsv")
    df_func.to_csv(tsv_out, sep="\t", index=False)
    pass
    return df_func

# ══════════════════════════════════════════════════════════
# ══════════════════════════════════════════════════════════

def plot_venn_genus(iso_df, mag_df):
    """Venn"""
    iso_genera = set(iso_df["genus"].unique()) - {""}
    mag_genera = set(mag_df["genus"].unique()) - {"", "nan"}

    mag_genera_base = set()
    for g in mag_genera:
        base = g.split("_")[0] if g else ""
        if base:
            mag_genera_base.add(base)

    shared_strict = iso_genera & mag_genera_base

    iso_only = iso_genera - mag_genera_base
    mag_only = mag_genera_base - iso_genera

    return shared_strict, iso_only, mag_only# ══════════════════════════════════════════════════════════
# ══════════════════════════════════════════════════════════

def main():
    print("=" * 60)
    print(" — MAG")
    print("=" * 60)

    print("\n[1/5] Loading data...")
    iso_df = load_isolates()
    mag_df = load_mags()
    n_per_mag = load_nitrogen_genes()
    print(
        f"  Isolates: {len(iso_df)} strains, {iso_df['genus'].nunique()} genera, "
        f"{iso_df['cave'].nunique()} caves"
    )
    print(f"  MAGs: {len(mag_df)}, {mag_df['genus'].nunique()} genera")

    print("\n[2/5] Fig1: Phylum Venn diagram...")
    shared, iso_only, mag_only = plot_venn_phylum(iso_df, mag_df)
    print(
        f"  Shared: {len(shared)}, Culture-only: {len(iso_only)}, "
        f"MAG-only: {len(mag_only)}"
    )

    print("\n[3/5] Fig2: Chaotianyan Cave comparison...")
    plot_chaotianyan_comparison(iso_df, mag_df, n_per_mag)

    print("\n[4/5] Fig3: Isolate composition by cave...")
    plot_isolate_composition(iso_df, mag_df)

    print("\n[5/5] Fig4: Functional genera heatmap...")
    df_func = plot_functional_heatmap(iso_df, mag_df, n_per_mag)

    # Bonus: genus Venn
    print("\n[Bonus] Fig5: Genus Venn diagram...")
    plot_venn_genus(iso_df, mag_df)

    print(f"\n{'=' * 60}")
    print(f"All outputs saved to: {OUT_DIR}")
    print(f"{'=' * 60}")

    print("\n===  ===")
    print(df_func.to_string(index=False))

if __name__ == "__main__":
    main()
