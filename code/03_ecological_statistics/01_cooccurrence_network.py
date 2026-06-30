#!/usr/bin/env python3
"""
Function: Execute analysis for 01_cooccurrence_network.py
"""

import pandas as pd
import numpy as np

import networkx as nx
from scipy import stats
from itertools import combinations
import os, warnings

warnings.filterwarnings("ignore")


WORK = "../results"
os.makedirs(f"{WORK}/10_network", exist_ok=True)

MIN_PREVALENCE = 0.3
MIN_MEAN_ABUND = 0.1
CORR_THRESHOLD = 0.6
P_THRESHOLD = 0.05

pass
abund = pd.read_csv(
    f"{WORK}/02_abundance/genus_relative_abundance.tsv", sep="\t", index_col=0
)
abund_t = abund.T

mags = pd.read_csv(f"{WORK}/01_MAG_filter/filtered_MAGs.tsv", sep="\t")
print(f"  : {abund_t.shape[0]} samples × {abund_t.shape[1]} genera")

pass
n_samples = abund_t.shape[0]
prevalence = (abund_t > 0).sum(axis=0) / n_samples
mean_abund_vals = abund_t.mean(axis=0)

keep = (prevalence >= MIN_PREVALENCE) & (mean_abund_vals >= MIN_MEAN_ABUND)
abund_filt = abund_t.loc[:, keep]
print(
    f"  : {abund_filt.shape[1]} genera "
    f"(prevalence≥{MIN_PREVALENCE}, mean≥{MIN_MEAN_ABUND}%)"
)

if abund_filt.shape[1] < 3:
    pass
    MIN_PREVALENCE = 0.2
    MIN_MEAN_ABUND = 0.01
    keep = (prevalence >= MIN_PREVALENCE) & (mean_abund_vals >= MIN_MEAN_ABUND)
    abund_filt = abund_t.loc[:, keep]
    print(f"  : {abund_filt.shape[1]} genera")

pass

genera = abund_filt.columns.tolist()
n_genera = len(genera)
n_pairs = n_genera * (n_genera - 1) // 2

edges = []
rho_vals = []
p_vals = []
pairs = []

for i, j in combinations(range(n_genera), 2):
    rho, pval = stats.spearmanr(abund_filt.iloc[:, i], abund_filt.iloc[:, j])
    rho_vals.append(rho)
    p_vals.append(pval)
    pairs.append((genera[i], genera[j]))

from statsmodels.stats.multitest import multipletests

if len(p_vals) > 0:
    reject, p_adj, _, _ = multipletests(p_vals, method="fdr_bh")
else:
    reject, p_adj = [], []

for idx, ((g1, g2), rho, p_raw, p_corr) in enumerate(
    zip(pairs, rho_vals, p_vals, p_adj)
):
    if abs(rho) >= CORR_THRESHOLD and p_corr < P_THRESHOLD:
        edges.append(
            {
                "Source": g1,
                "Target": g2,
                "Spearman_rho": round(rho, 4),
                "p_value": p_raw,
                "p_adjusted": p_corr,
                "Type": "positive" if rho > 0 else "negative",
            }
        )

print(f"  pair: {n_pairs}")
print(f"   (|ρ|≥{CORR_THRESHOLD}, FDR<{P_THRESHOLD}): {len(edges)}")

if len(edges) == 0:
    pass
    CORR_THRESHOLD = 0.5
    for idx, ((g1, g2), rho, p_raw, p_corr) in enumerate(
        zip(pairs, rho_vals, p_vals, p_adj)
    ):
        if abs(rho) >= CORR_THRESHOLD and p_corr < P_THRESHOLD:
            edges.append(
                {
                    "Source": g1,
                    "Target": g2,
                    "Spearman_rho": round(rho, 4),
                    "p_value": p_raw,
                    "p_adjusted": p_corr,
                    "Type": "positive" if rho > 0 else "negative",
                }
            )
    print(f"  : {len(edges)} ")

edge_df = pd.DataFrame(edges)
edge_df.to_csv(f"{WORK}/10_network/genus_network_edges.tsv", sep="\t", index=False)

pass

if len(edges) == 0:
    pass
    with open(f"{WORK}/10_network/network_stats.txt", "w") as f:
        f.write("No significant correlations found.\n")
    exit(0)

G = nx.Graph()
for _, row in edge_df.iterrows():
    G.add_edge(
        row["Source"],
        row["Target"],
        weight=abs(row["Spearman_rho"]),
        rho=row["Spearman_rho"],
        edge_type=row["Type"],
    )

node_info = []
for node in G.nodes():
    degree = G.degree(node)
    bc = nx.betweenness_centrality(G).get(node, 0)
    cc = nx.closeness_centrality(G).get(node, 0)
    phylum = "Unknown"
    mag_sub = mags[mags["genus"] == node]
    if len(mag_sub) > 0:
        phylum = (
            mag_sub["phylum"].mode().iloc[0]
            if len(mag_sub["phylum"].mode()) > 0
            else "Unknown"
        )

    node_info.append(
        {
            "Genus": node,
            "Degree": degree,
            "Betweenness": round(bc, 4),
            "Closeness": round(cc, 4),
            "Phylum": phylum,
            "Mean_Abundance": round(mean_abund_vals.get(node, 0), 3),
        }
    )

node_df = pd.DataFrame(node_info)
node_df.to_csv(f"{WORK}/10_network/genus_network_nodes.tsv", sep="\t", index=False)


pass

with open(f"{WORK}/10_network/network_stats.txt", "w") as f:
    f.write("===  ===\n\n")
    f.write(f": {G.number_of_nodes()}\n")
    f.write(f": {G.number_of_edges()}\n")
    pos_edges = sum(1 for _, _, d in G.edges(data=True) if d["edge_type"] == "positive")
    neg_edges = G.number_of_edges() - pos_edges
    f.write(f"  : {pos_edges}\n")
    f.write(f"  : {neg_edges}\n")
    f.write(f": {nx.density(G):.4f}\n")
    f.write(f": {np.mean([d for n, d in G.degree()]):.2f}\n")
    f.write(f": {nx.average_clustering(G):.4f}\n")

    if nx.is_connected(G):
        f.write(f": {nx.average_shortest_path_length(G):.2f}\n")
    else:
        components = list(nx.connected_components(G))
        f.write(f": {len(components)}\n")
        largest = max(components, key=len)
        f.write(f": {len(largest)} \n")

    f.write(f"\nHub (Top 10 by degree):\n")
    for _, row in node_df.nlargest(10, "Degree").iterrows():
        f.write(
            f"  {row['Genus']}: degree={row['Degree']}, "
            f"betweenness={row['Betweenness']}, phylum={row['Phylum']}\n"
        )

pass
