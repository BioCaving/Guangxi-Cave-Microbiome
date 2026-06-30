#!/usr/bin/env python3
"""
Function: Execute analysis for 02_fix_bin_sizes.py
"""

import os, sys, glob
from pathlib import Path
import pandas as pd

PROJECT = Path("..")
BIN_DIR = PROJECT / "data" / "analysis report" / "4.Binning" / "bins"
OUT_DIR = PROJECT / "results" / "00_data"
OUT_DIR.mkdir(parents=True, exist_ok=True)

def parse_fasta(fa_path: Path):
    """A single scan returns the contig length cols table + GC base number."""
    contigs = []
    gc = 0
    at = 0
    with open(fa_path) as f:
        seq_len = 0
        for line in f:
            if line.startswith(">"):
                if seq_len > 0:
                    contigs.append(seq_len)
                seq_len = 0
            else:
                s = line.strip().upper()
                seq_len += len(s)
                gc += s.count("G") + s.count("C")
                at += s.count("A") + s.count("T")
        if seq_len > 0:
            contigs.append(seq_len)
    return contigs, gc, at

def n50(lengths):
    if not lengths:
        return 0
    total = sum(lengths)
    half = total / 2
    cum = 0
    for L in sorted(lengths, reverse=True):
        cum += L
        if cum >= half:
            return L
    return 0

def main():
    fastas = sorted(BIN_DIR.glob("*.fa"))
    pass
    rows = []
    for i, fa in enumerate(fastas, 1):
        if i % 100 == 0:
            print(f"  [{i}/{len(fastas)}]")
        bin_id = fa.stem  # Remove .fa
        sample_raw = bin_id.split(".bin.")[0]
        contigs, gc, at = parse_fasta(fa)
        total = sum(contigs)
        denom = gc + at
        rows.append(
            {
                "bin_id": bin_id,
                "sample_raw": sample_raw,
                "n_contigs_true": len(contigs),
                "total_length_true": total,
                "total_length_true_Mb": round(total / 1e6, 3),
                "mean_gc_true": round(gc / denom, 4) if denom else 0.0,
                "min_contig": min(contigs) if contigs else 0,
                "max_contig": max(contigs) if contigs else 0,
                "n50": n50(contigs),
            }
        )

    df = pd.DataFrame(rows)
    out = OUT_DIR / "bin_true_sizes.tsv"
    df.to_csv(out, sep="\t", index=False)
    print(f"\n[2/2] output → {out}")
    print(f"  {len(df)} bins")

    print("\n=== True distribution (Mb) ===")
    mb = df["total_length_true_Mb"]
    print(
        f"  min={mb.min():.2f}  Q1={mb.quantile(.25):.2f}  "
        f"median={mb.median():.2f}  mean={mb.mean():.2f}  "
        f"Q3={mb.quantile(.75):.2f}  max={mb.max():.2f}"
    )
    print(f"<0.5 Mb (suspicious): {(mb < 0.5).sum()}")
    print(f"0.5–15 Mb (normal): {((mb >= 0.5) & (mb <= 15)).sum()}")
    print(f">15 Mb (Exception): {(mb > 15).sum()}")
    print(
        f"  n_contigs: median={df['n_contigs_true'].median():.0f}, "
        f"max={df['n_contigs_true'].max()}"
    )
    print(f"  N50: median={df['n50'].median():.0f} bp, max={df['n50'].max()} bp")

    # Optional step 3: If all_bins_info.tsv exists, generate a revised version
    claim_path = PROJECT / "results" / "01_MAG_filter" / "all_bins_info.tsv"
    if claim_path.exists():
        print(f"\n[3/3] Merge correction → all_bins_info_corrected.tsv")
        claim = pd.read_csv(claim_path, sep="\t")
        fix = df[
            ["bin_id", "n_contigs_true", "total_length_true", "mean_gc_true", "n50"]
        ].rename(
            columns={
                "n_contigs_true": "n_contigs_fixed",
                "total_length_true": "total_length_fixed",
                "mean_gc_true": "mean_gc_fixed",
                "n50": "n50_fixed",
            }
        )
        merged = claim.merge(fix, on="bin_id", how="left")
        # Keep the original cols as _raw suffix for future reference, then overwrite the main cols with the corrected values
        merged = merged.rename(
            columns={
                "n_contigs": "n_contigs_raw",
                "total_length": "total_length_raw",
                "mean_gc": "mean_gc_raw",
            }
        )
        merged["n_contigs"] = merged["n_contigs_fixed"]
        merged["total_length"] = merged["total_length_fixed"]
        merged["mean_gc"] = merged["mean_gc_fixed"]
        # diagnostic ratio
        merged["length_inflation_factor"] = (
            merged["total_length_raw"] / merged["total_length_fixed"]
        ).round(2)
        out2 = PROJECT / "results" / "01_MAG_filter" / "all_bins_info_corrected.tsv"
        merged.to_csv(out2, sep="\t", index=False)
        pass
        print(
            f"Contamination factor mean={merged['length_inflation_factor'].mean():.2f},"
            f"std={merged['length_inflation_factor'].std():.4f}"
        )
        missing = merged["total_length_fixed"].isna().sum()
        if missing:
            pass

if __name__ == "__main__":
    main()
