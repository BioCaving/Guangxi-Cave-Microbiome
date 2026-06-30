#!/usr/bin/env python3
"""
Function: Execute analysis for 02_nitrogen_visualization.py
"""

import pandas as pd
import numpy as np


WORK = "../results"

pass
pathway_matrix = pd.read_csv(
    f"{WORK}/08_nitrogen/nitrogen_pathway_matrix.tsv", sep="\t", index_col=0
)
ko_matrix = pd.read_csv(
    f"{WORK}/08_nitrogen/nitrogen_ko_matrix.tsv", sep="\t", index_col=0
)
n_genes = pd.read_csv(f"{WORK}/08_nitrogen/nitrogen_genes.tsv", sep="\t")
mags = pd.read_csv(f"{WORK}/01_MAG_filter/filtered_MAGs.tsv", sep="\t")

NITROGEN_KO_NAMES = {
    "K02588": "nifH",
    "K02591": "nifD",
    "K02586": "nifK",
    "K00531": "anfG",
    "K10944": "amoA",
    "K10945": "amoB",
    "K10946": "amoC",
    "K10535": "hao",
    "K00367": "nasA",
    "K00372": "nasB",
    "K00360": "nasA",
    "K00366": "nirA",
    "K00370": "narG",
    "K00371": "narH",
    "K00374": "narI",
    "K02567": "napA",
    "K02568": "napB",
    "K00362": "nirB",
    "K00363": "nirD",
    "K03385": "nrfA",
    "K15876": "nrfH",
    "K00368": "nirK",
    "K15864": "nirS",
    "K04561": "norB",
    "K02305": "norC",
    "K00376": "nosZ",
    "K20932": "hzsA",
    "K20933": "hzsB",
    "K20934": "hzsC",
    "K20935": "hdh",
    "K01428": "ureC",
    "K01429": "ureA",
    "K01430": "ureB",
    "K00261": "gdhA",
    "K01915": "glnA",
    "K00265": "gltB",
    "K00266": "gltD",
}

pass

pw_plot = pathway_matrix.loc[:, pathway_matrix.sum(axis=0) > 0]



pass

ko_plot = ko_matrix.loc[:, ko_matrix.sum(axis=0) > 0].copy()
ko_plot.columns = [f"{ko} ({NITROGEN_KO_NAMES.get(ko, '?')})" for ko in ko_plot.columns]



pass

N_PATHWAY_KOS = {
    "Nitrogen fixation": ["K02588", "K02591", "K02586"],
    "Nitrification": ["K10944", "K10945", "K10946", "K10535"],
    "Assimilatory NO3 red.": ["K00367", "K00372", "K00360", "K00366"],
    "Diss. NO3 red. (Nar)": ["K00370", "K00371", "K00374"],
    "Diss. NO3 red. (Nap)": ["K02567", "K02568"],
    "DNRA": ["K03385", "K15876", "K00362", "K00363"],
    "Denitrif. (NirK/S)": ["K00368", "K15864"],
    "Denitrif. (NorBC)": ["K04561", "K02305"],
    "Denitrif. (NosZ)": ["K00376"],
    "Anammox": ["K20932", "K20933", "K20934", "K20935"],
    "Urease": ["K01428", "K01429", "K01430"],
    "GS/GOGAT": ["K01915", "K00265", "K00266", "K00261"],
}

completeness = pd.DataFrame(index=ko_matrix.index)
for pathway, kos in N_PATHWAY_KOS.items():
    detected = ko_matrix[[k for k in kos if k in ko_matrix.columns]].gt(0).sum(axis=1)
    completeness[pathway] = detected / len(kos) * 100

mean_comp = completeness.mean(axis=0).sort_values(ascending=True)


pass

pass

if len(n_genes) > 0:
    mag_n = n_genes.groupby(["bin_id", "ko_id"]).size().reset_index(name="count")
    mag_n_matrix = mag_n.pivot_table(
        index="bin_id", columns="ko_id", values="count", fill_value=0
    )
    mag_n_matrix.columns = [
        f"{ko} ({NITROGEN_KO_NAMES.get(ko, '?')})" for ko in mag_n_matrix.columns
    ]

    n_kos_per_mag = (mag_n_matrix > 0).sum(axis=1)
    top_mags = n_kos_per_mag[n_kos_per_mag >= 3].index



with open(f"{WORK}/08_nitrogen/nitrogen_stats.txt", "w") as f:
    f.write("===  ===\n\n")
    f.write(f": {len(n_genes)}\n")
    f.write(f"KO: {n_genes['ko_id'].nunique()}\n")
    f.write(f": {n_genes['sample'].nunique()}\n")
    f.write(f"MAGs: {n_genes['bin_id'].nunique()}\n\n")
    f.write(":\n")
    for pw, val in mean_comp.sort_values(ascending=False).items():
        f.write(f"  {pw}: {val:.1f}%\n")
    f.write("\nKO:\n")
    ko_freq = n_genes["ko_id"].value_counts()
    for ko, cnt in ko_freq.items():
        f.write(f"  {ko} ({NITROGEN_KO_NAMES.get(ko, '?')}): {cnt}\n")

pass
