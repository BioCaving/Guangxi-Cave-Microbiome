#!/usr/bin/env python3
"""
Function: Execute analysis for 07_plasmid_ARG_analysis.py
"""

import pandas as pd
import numpy as np
import os, sys
from scipy import stats

if os.path.exists(os.path.expanduser("~/cave_microbiome")):
    WORK = "../results"
elif os.path.exists(os.path.expanduser("~/work//results")):
    WORK = "../results"
else:
    WORK = "../results"
    pass

PLASMID_DIR = os.path.join(WORK, "15_plasmid_ARG")
os.makedirs(PLASMID_DIR, exist_ok=True)

PLASFLOW_FILE = os.path.join(PLASMID_DIR, "plasflow_results.tsv")
GENOMAD_DIR = os.path.join(PLASMID_DIR, "genomad_output")
GENE_MAP_FILE = os.path.join(PLASMID_DIR, "gene_to_contig_map.tsv")
CARD_FILE = os.path.join(WORK, "07_protection_ARG", "all_card_merged.tsv")
MAG_FILE = os.path.join(WORK, "01_MAG_filter", "filtered_MAGs.tsv")
META_FILE = os.path.join(WORK, "00_data", "metadata.tsv")

STAT_FILE = os.path.join(PLASMID_DIR, "plasmid_arg_stats.txt")

if not os.path.exists(PLASFLOW_FILE) and not os.path.exists(GENOMAD_DIR):
    raise FileNotFoundError(f"Plasmid prediction outputs missing. Please run 17_plasmid_prediction.sh first.")

stat_fh = None

def log(msg):
    """"""
    print(msg)
    if stat_fh:
        stat_fh.write(msg + "\n")

# =============================================================================
# =============================================================================
print("=" * 60)
pass
print("=" * 60)

print("\n[1/6] ...")
mags = pd.read_csv(MAG_FILE, sep="\t")
bin_to_sample = dict(zip(mags["bin_id"], mags["sample"]))
print(f"  MAGs: {len(mags)}")

meta = pd.read_csv(META_FILE, sep="\t")
sample_to_protection = dict(zip(meta["SampleID"], meta["Protected_area"]))
print(f"  Metadata: {len(meta)} samples")

card = pd.read_csv(CARD_FILE, sep="\t")
print(f"  ARG : {len(card)} genes from {card['bin_id'].nunique()} bins")

if os.path.exists(GENE_MAP_FILE):
    gene_map = pd.read_csv(GENE_MAP_FILE, sep="\t")
    gene_map = gene_map[gene_map["contig_id"] != "NEEDS_MAPPING"]
    gene_to_contig = dict(zip(gene_map["gene_id"], gene_map["contig_id"]))
    gene_to_bin = dict(zip(gene_map["gene_id"], gene_map["bin_id"]))
    print(f"  Gene→contig : {len(gene_to_contig)} entries")
else:
    pass
    print("   Gene ID  contig...")
    gene_to_contig = {}
    gene_to_bin = {}

# =============================================================================
# =============================================================================
print("\n[2/6] ...")

contig_classification = (
    {}
)  # contig_id → {"plasflow": class, "genomad": class, "consensus": class}

if os.path.exists(PLASFLOW_FILE):
    pf = pd.read_csv(PLASFLOW_FILE, sep="\t")
    print(f"  PlasFlow: {len(pf)} contigs")

    label_col = None
    for col in pf.columns:
        if "label" in col.lower() or "prediction" in col.lower():
            label_col = col
            break

    if label_col is None:
        label_col = pf.columns[-1]
        print(f"     cols: '{label_col}'")

    id_col = pf.columns[0]

    for _, row in pf.iterrows():
        contig_id = str(row[id_col]).strip()
        label = str(row[label_col]).strip().lower()

        if "plasmid" in label:
            pf_class = "plasmid"
        elif "chromosome" in label:
            pf_class = "chromosome"
        else:
            pf_class = "unclassified"

        if contig_id not in contig_classification:
            contig_classification[contig_id] = {}
        contig_classification[contig_id]["plasflow"] = pf_class

    pf_stats = pd.Series(
        [v.get("plasflow", "missing") for v in contig_classification.values()]
    )
    print(f"    PlasFlow :")
    for cls, cnt in pf_stats.value_counts().items():
        print(f"      {cls}: {cnt}")
else:
    pass

genomad_plasmid_file = None
for root, dirs, files in os.walk(GENOMAD_DIR):
    for f in files:
        if "plasmid_summary" in f and f.endswith(".tsv"):
            genomad_plasmid_file = os.path.join(root, f)
            break

if genomad_plasmid_file and os.path.exists(genomad_plasmid_file):
    gn = pd.read_csv(genomad_plasmid_file, sep="\t")
    print(f"  geNomad : {len(gn)} contigs predicted as plasmid")

    id_col_gn = gn.columns[0]
    genomad_plasmid_set = set(gn[id_col_gn].astype(str).str.strip())

    for contig_id in contig_classification:
        contig_classification[contig_id]["genomad"] = (
            "plasmid" if contig_id in genomad_plasmid_set else "chromosome"
        )

    for contig_id in genomad_plasmid_set:
        if contig_id not in contig_classification:
            contig_classification[contig_id] = {"genomad": "plasmid"}

    print(f"    geNomad  contig: {len(genomad_plasmid_set)}")
else:
    pass

for contig_id, classes in contig_classification.items():
    pf_cls = classes.get("plasflow", "missing")
    gn_cls = classes.get("genomad", "missing")

    if pf_cls == "plasmid" or gn_cls == "plasmid":
        consensus = "plasmid"
    elif pf_cls == "chromosome" or gn_cls == "chromosome":
        consensus = "chromosome"
    else:
        consensus = "unclassified"

    if pf_cls != "missing" and gn_cls != "missing":
        if pf_cls == gn_cls:
            confidence = "both_agree"
        else:
            confidence = "conflict"
    else:
        confidence = "single_tool"

    classes["consensus"] = consensus
    classes["confidence"] = confidence

print(f"\n  :")
consensus_counts = {}
for v in contig_classification.values():
    c = v.get("consensus", "unknown")
    consensus_counts[c] = consensus_counts.get(c, 0) + 1
for cls, cnt in sorted(consensus_counts.items(), key=lambda x: -x[1]):
    print(f"    {cls}: {cnt}")

# =============================================================================
# =============================================================================
print("\n[3/6]  ARG ...")

arg_carriers = []

for _, row in card.iterrows():
    gene_id = str(row["Gene"]).strip()
    bin_id = str(row["bin_id"]).strip()
    sample = str(row["sample"]).strip()

    contig_id = gene_to_contig.get(gene_id, None)

    if contig_id:
        full_contig_id = f"{bin_id}||{contig_id}"
    else:
        full_contig_id = None

    carrier = "unknown"
    confidence = "no_mapping"

    if full_contig_id and full_contig_id in contig_classification:
        carrier = contig_classification[full_contig_id].get("consensus", "unknown")
        confidence = contig_classification[full_contig_id].get("confidence", "unknown")
    elif contig_id and contig_id in contig_classification:
        carrier = contig_classification[contig_id].get("consensus", "unknown")
        confidence = contig_classification[contig_id].get("confidence", "unknown")

    arg_carriers.append(
        {
            "Gene": gene_id,
            "ARO_Name": row.get("ARO_Name", ""),
            "Drug_Class": row.get("Drug_Class", ""),
            "Resistance_Mechanism": row.get("Resistance_Mechanism", ""),
            "bin_id": bin_id,
            "sample": sample,
            "contig_id": contig_id if contig_id else "unmapped",
            "carrier_type": carrier,
            "confidence": confidence,
            "Protected_area": sample_to_protection.get(sample, "NA"),
        }
    )

arg_df = pd.DataFrame(arg_carriers)
arg_df.to_csv(os.path.join(PLASMID_DIR, "arg_carrier_type.tsv"), sep="\t", index=False)

print(f"  ARG : {len(arg_df)} genes")
print(f"  :")
for ct, cnt in arg_df["carrier_type"].value_counts().items():
    pct = cnt / len(arg_df) * 100
    print(f"    {ct}: {cnt} ({pct:.1f}%)")

# =============================================================================
# =============================================================================
print("\n[4/6] ...")

stat_fh = open(STAT_FILE, "w")

log("=" * 60)
log(" ARG ")
log("=" * 60)

mapped_args = arg_df[arg_df["carrier_type"] != "unknown"]
log(f"\n---  ---")
log(f" ARG : {len(arg_df)}")
log(f": {len(mapped_args)} ({len(mapped_args)/len(arg_df)*100:.1f}%)")
log(f": {len(arg_df) - len(mapped_args)}")

if len(mapped_args) > 0:
    for ct, cnt in mapped_args["carrier_type"].value_counts().items():
        pct = cnt / len(mapped_args) * 100
        log(f"  {ct}: {cnt} ({pct:.1f}%)")

    plasmid_count = (mapped_args["carrier_type"] == "plasmid").sum()
    chromo_count = (mapped_args["carrier_type"] == "chromosome").sum()
    plasmid_frac = (
        plasmid_count / (plasmid_count + chromo_count) * 100
        if (plasmid_count + chromo_count) > 0
        else 0
    )
    log(
        f"\n ARG : {plasmid_frac:.1f}% ({plasmid_count}/{plasmid_count + chromo_count})"
    )

log(f"\n---  ×  ---")
if len(mapped_args) > 0:
    for prot in sorted(mapped_args["Protected_area"].unique()):
        sub = mapped_args[mapped_args["Protected_area"] == prot]
        p_cnt = (sub["carrier_type"] == "plasmid").sum()
        c_cnt = (sub["carrier_type"] == "chromosome").sum()
        total = p_cnt + c_cnt
        p_frac = p_cnt / total * 100 if total > 0 else 0
        log(
            f"  Level {prot}: plasmid={p_cnt} ({p_frac:.1f}%), chromosome={c_cnt}, total={total}"
        )

log(f"\n---  ARG  ---")
sample_plasmid_stats = []
if len(mapped_args) > 0:
    for sample in sorted(mapped_args["sample"].unique()):
        sub = mapped_args[mapped_args["sample"] == sample]
        p_cnt = (sub["carrier_type"] == "plasmid").sum()
        c_cnt = (sub["carrier_type"] == "chromosome").sum()
        total = p_cnt + c_cnt
        p_frac = p_cnt / total if total > 0 else 0
        prot = sample_to_protection.get(sample, "NA")
        sample_plasmid_stats.append(
            {
                "sample": sample,
                "Protected_area": prot,
                "plasmid_ARGs": p_cnt,
                "chromosome_ARGs": c_cnt,
                "total_mapped_ARGs": total,
                "plasmid_fraction": p_frac,
            }
        )
        log(f"  {sample} (Level {prot}): {p_frac*100:.1f}% plasmid ({p_cnt}/{total})")

    sample_stats_df = pd.DataFrame(sample_plasmid_stats)
    sample_stats_df.to_csv(
        os.path.join(PLASMID_DIR, "plasmid_fraction_by_sample.tsv"),
        sep="\t",
        index=False,
    )

log(f"\n---  ---")
if len(sample_plasmid_stats) > 0:
    groups = {}
    for s in sample_plasmid_stats:
        prot = s["Protected_area"]
        if prot not in groups:
            groups[prot] = []
        groups[prot].append(s["plasmid_fraction"])

    group_vals = [v for v in groups.values() if len(v) >= 2]
    if len(group_vals) >= 2:
        h_stat, p_kw = stats.kruskal(*group_vals)
        log(
            f"Kruskal-Wallis (plasmid_fraction ~ Protection): H={h_stat:.3f}, p={p_kw:.4f}"
        )
    else:
        log("， Kruskal-Wallis ")

    protected = [
        s["plasmid_fraction"]
        for s in sample_plasmid_stats
        if s["Protected_area"] in [1, 3, 4]
    ]
    unprotected = [
        s["plasmid_fraction"] for s in sample_plasmid_stats if s["Protected_area"] == 0
    ]
    if len(protected) >= 2 and len(unprotected) >= 2:
        u_stat, p_mw = stats.mannwhitneyu(
            protected, unprotected, alternative="two-sided"
        )
        log(f"Mann-Whitney U ( vs ): U={u_stat:.1f}, p={p_mw:.4f}")
        log(f"   mean: {np.mean(protected):.3f} ± {np.std(protected):.3f}")
        log(f"   mean: {np.mean(unprotected):.3f} ± {np.std(unprotected):.3f}")

log(f"\n---  ARG Drug Class  (Top 10) ---")
if len(mapped_args) > 0:
    plasmid_args = mapped_args[mapped_args["carrier_type"] == "plasmid"]
    if len(plasmid_args) > 0:
        drug_rows = []
        for _, row in plasmid_args.iterrows():
            if pd.notna(row["Drug_Class"]):
                for dc in str(row["Drug_Class"]).split(";"):
                    dc = dc.strip()
                    if dc:
                        drug_rows.append(dc)
        drug_series = pd.Series(drug_rows)
        for dc, cnt in drug_series.value_counts().head(10).items():
            log(f"  {dc}: {cnt}")

stat_fh.close()

# =============================================================================
# =============================================================================
print("\n[5/6] ...")

if len(mapped_args) > 0 and (mapped_args["carrier_type"] != "unknown").sum() > 0:
    plot_df = mapped_args[mapped_args["carrier_type"].isin(["plasmid", "chromosome"])]



else:
    pass

# =============================================================================
# =============================================================================
print("\n[6/6] Save...")

if contig_classification:
    cls_rows = []
    for contig_id, classes in contig_classification.items():
        cls_rows.append(
            {
                "contig_id": contig_id,
                "plasflow": classes.get("plasflow", "NA"),
                "genomad": classes.get("genomad", "NA"),
                "consensus": classes.get("consensus", "NA"),
                "confidence": classes.get("confidence", "NA"),
            }
        )
    cls_df = pd.DataFrame(cls_rows)
    cls_df.to_csv(
        os.path.join(PLASMID_DIR, "plasmid_classification.tsv"), sep="\t", index=False
    )
    pass

pass
pass

print("\n" + "=" * 60)
pass
print("=" * 60)
