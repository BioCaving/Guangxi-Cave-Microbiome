#!/usr/bin/env python3
"""
Function: Execute analysis for 05_sequencing_depth.py
"""

import pandas as pd
import numpy as np

from scipy import stats
import os
import json
import glob



BASE = "../data/raw_binning"
WORK = "../results"
OUT = os.path.join(WORK, "24_seq_depth")
os.makedirs(OUT, exist_ok=True)

print("=" * 60)
pass
print("=" * 60)

# ===== 1. Try to extract depth from fastp log =====
print("\n[1/3] Collecting sequencing depth data...")

depth_data = []

# Method 1: fastp JSON logs
fastp_files = glob.glob(f"{BASE}/1.CleanData/*/fastp_report.json")
if not fastp_files:
    fastp_files = glob.glob(f"{BASE}/1.CleanData/*/*.json")
if not fastp_files:
    fastp_files = glob.glob(f"{BASE}/0.RawData/*/fastp*.json")

if fastp_files:
    print(f"  Found {len(fastp_files)}  fastp logs")
    for jf in fastp_files:
        sample = os.path.basename(os.path.dirname(jf))
        try:
            with open(jf) as f:
                data = json.load(f)
            after = data.get("filtering_result", data.get("summary", {}))
            if "after_filtering" in data.get("summary", {}):
                after_filt = data["summary"]["after_filtering"]
                total_reads = after_filt.get("total_reads", 0)
                total_bases = after_filt.get("total_bases", 0)
            else:
                total_reads = after.get("passed_filter_reads", 0)
                total_bases = total_reads * 150  # estimated
            depth_data.append(
                {
                    "sample": sample,
                    "clean_reads": total_reads,
                    "clean_bases_Gb": round(total_bases / 1e9, 2),
                }
            )
        except Exception as e:
            print(f"  [WARN] Parse failed {jf}: {e}")
else:
    # Method 2: clean_stat.txt or similar
    stat_files = glob.glob(f"{BASE}/1.CleanData/*/clean_stat.txt")
    if not stat_files:
        stat_files = glob.glob(f"{BASE}/1.CleanData/*/stat*.txt")

    if stat_files:
        print(f"  Found {len(stat_files)} stat files")
        for sf in stat_files:
            sample = os.path.basename(os.path.dirname(sf))
            try:
                with open(sf) as f:
                    content = f.read()
                # Try parsing (format may differ)
                lines = content.strip().split("\n")
                for line in lines:
                    if "total" in line.lower() and "read" in line.lower():
                        parts = line.split()
                        for p in parts:
                            try:
                                val = int(p.replace(",", ""))
                                if val > 1000000:
                                    depth_data.append(
                                        {
                                            "sample": sample,
                                            "clean_reads": val,
                                            "clean_bases_Gb": round(val * 150 / 1e9, 2),
                                        }
                                    )
                                    break
                            except ValueError:
                                continue
                        break
            except Exception as e:
                print(f"  [WARN] Parse failed {sf}: {e}")
    else:
        print("  [INFO] Found fastp log")
        print("  Try to extract from metadata...")

        # Method 3: metadata
        meta_file = f"{WORK}/00_data/metadata.tsv"
        if os.path.exists(meta_file):
            meta = pd.read_csv(meta_file, sep="\t")
            read_cols = [
                c
                for c in meta.columns
                if "read" in c.lower()
                or "base" in c.lower()
                or "depth" in c.lower()
                or "data" in c.lower()
            ]
            if read_cols:
                print(f"  Found cols in metadata: {read_cols}")
                for _, row in meta.iterrows():
                    depth_data.append(
                        {
                            "sample": row.get("sample", row.iloc[0]),
                            "clean_reads": row.get(read_cols[0], 0),
                            "clean_bases_Gb": 0,
                        }
                    )

if not depth_data:
    print("\n  [ERROR] Cannot get sequencing depth data")
    print(
        "  Please manually provide: create sequencing_depth.tsv in {WORK}/24_seq_depth/"
    )
    print("  Format: sample\\tclean_reads\\tclean_bases_Gb")

    # Generate template
    mags = pd.read_csv(f"{WORK}/01_MAG_filter/filtered_MAGs.tsv", sep="\t")
    samples = sorted(mags["sample"].unique())
    template = pd.DataFrame(
        {"sample": samples, "clean_reads": 0, "clean_bases_Gb": 0.0}
    )
    template.to_csv(f"{OUT}/sequencing_depth_TEMPLATE.tsv", sep="\t", index=False)
    print(f"  Generated template: {OUT}/sequencing_depth_TEMPLATE.tsv")
    print("  Please fill in and re-run")
    exit(0)

# ===== 2. Merge MAG counts =====
print("\n[2/3] Merge MAG counts...")

depth_df = pd.DataFrame(depth_data)
mags = pd.read_csv(f"{WORK}/01_MAG_filter/filtered_MAGs.tsv", sep="\t")
mag_counts = mags.groupby("sample").size().reset_index(name="n_MAGs")

merged = depth_df.merge(mag_counts, on="sample", how="left")
merged["n_MAGs"] = merged["n_MAGs"].fillna(0).astype(int)
merged.to_csv(f"{OUT}/sequencing_depth.tsv", sep="\t", index=False)

print(f"  Samples: {len(merged)}")
print(
    f"  Sequencing depth (Gb): {merged['clean_bases_Gb'].mean():.1f} ± {merged['clean_bases_Gb'].std():.1f}"
)

# ===== 3. Correlation analysis =====
print("\n[3/3] Sequencing depth vs MAG count correlation...")

valid = merged[merged["clean_bases_Gb"] > 0]
if len(valid) > 5:
    rho, pval = stats.spearmanr(valid["clean_bases_Gb"], valid["n_MAGs"])
    print(f"  Spearman rho = {rho:.3f}, p = {pval:.4f}")

    with open(f"{OUT}/depth_vs_MAG_correlation.txt", "w") as f:
        f.write("=== Sequencing depth vs MAG recovery ===\n\n")
        f.write(f"Samples: {len(valid)}\n")
        f.write(
            f"Depth range: {valid['clean_bases_Gb'].min():.1f} - "
            f"{valid['clean_bases_Gb'].max():.1f} Gb\n"
        )
        f.write(f"MAG range: {valid['n_MAGs'].min()} - {valid['n_MAGs'].max()}\n\n")
        f.write(f"Spearman rho = {rho:.3f}\n")
        f.write(f"p = {pval:.4f}\n")
        if pval < 0.05:
            f.write(
                "\n=> Significant correlation: sequencing depth affects MAG recovery.\n"
            )
            f.write("   MAG yield differences partly reflect technical variation.\n")
        else:
            f.write(
                "\n=> No significant correlation: MAG yield differences likely biological.\n"
            )



    pass
    pass
    pass
else:
    print("  [WARN] Insufficient valid data, skipping correlation analysis")

print("\nDone.")
