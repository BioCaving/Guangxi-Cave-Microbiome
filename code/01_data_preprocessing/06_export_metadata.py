#!/usr/bin/env python3
"""
Function: Execute analysis for 06_export_metadata.py
"""

"""
Export corrected Excel to metadata.tsv for analysis
- Delete columns missing all pH and Soil physicochemistry
- Solidify Cave column as plain text
- Keep only Guangxi samples (GX suffix)
- Merge to cave level by SCAU_ID (for MAG analysis)
"""

import pandas as pd
import sys, os

XLSX = "../data/cave_metadata.xlsx"
OUT_DIR = "../data/metadata"
os.makedirs(OUT_DIR, exist_ok=True)

df = pd.read_excel(XLSX, sheet_name="Data")
print(f"Original: {df.shape[0]} rows × {df.shape[1]} cols")

# 1. Drop all-NA cols
drop_cols = ["pH", "Soil physicochemistry"]
df = df.drop(columns=[c for c in drop_cols if c in df.columns])
print(f"Drop all-NA cols ({', '.join(drop_cols)}): {df.shape[1]} cols")

# 2. Keep only Guangxi samples
df_gx = df[df["SCAU_ID"].str.endswith("GX")].copy()
print(f"Guangxi samples: {df_gx.shape[0]} rows, {df_gx['SCAU_ID'].nunique()} caves")

# 3. Export sample-level metadata (one sample per row)
sample_out = os.path.join(OUT_DIR, "metadata_samples.tsv")
df_gx.to_csv(sample_out, sep="\t", index=False)
print(f"Sample-level: {sample_out}")

# 4. Export cave-level metadata (merged by SCAU_ID)
id_cols = ["No", "Sample Name*", "Reads_ID", "Analysis Sample Name*"]
env_cols = [c for c in df_gx.columns if c not in id_cols]

cave_df = df_gx.groupby("SCAU_ID").first().reset_index()
cave_df = cave_df[env_cols]
cave_out = os.path.join(OUT_DIR, "metadata_caves.tsv")
cave_df.to_csv(cave_out, sep="\t", index=False)
print(f"Cave-level: {cave_out} ({cave_df.shape[0]} caves)")

# 5. Print final cols names
print(f"\nFinal environmental factor cols ({len(env_cols)-2}):")
for c in env_cols:
    if c not in ["SCAU_ID", "Cave"]:
        na = cave_df[c].isna().sum()
        print(f"  {c}" + (f" (missing {na}/{len(cave_df)})" if na > 0 else ""))

pass
