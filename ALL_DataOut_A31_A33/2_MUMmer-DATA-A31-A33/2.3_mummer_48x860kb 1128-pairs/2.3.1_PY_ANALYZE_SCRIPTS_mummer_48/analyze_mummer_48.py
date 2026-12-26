import os
import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

BIN_SIZE = 1000
MIN_GAP_BP = 1000
LOW_SNP_THRESH = 2.0
HIGH_SNP_THRESH = 8.0

def get_fasta_length(fasta_path):
    length = 0
    with open(fasta_path) as f:
        for line in f:
            if not line.startswith(">"):
                length += len(line.strip())
    return length

def parse_mummer_snps(filepath):
    if not os.path.exists(filepath) or os.path.getsize(filepath) == 0:
        return []
    df = pd.read_csv(filepath, sep="\t", header=None)
    return df[0].astype(int).tolist()

def get_mummer_gaps(coords_path, seq1_len, min_gap=MIN_GAP_BP):
    if not os.path.exists(coords_path) or os.path.getsize(coords_path) == 0:
        return []
    df = pd.read_csv(coords_path, sep="\t", header=None)
    intervals = [tuple(sorted([int(r[0]), int(r[1])])) for _, r in df.iterrows()]
    intervals.sort()
    merged = []
    for s, e in intervals:
        if not merged or s > merged[-1][1] + 1:
            merged.append([s, e])
        else:
            merged[-1][1] = max(merged[-1][1], e)
    gaps = []
    prev_end = 0
    for s, e in merged:
        if s - prev_end - 1 >= min_gap:
            gaps.append((prev_end + 1, s - 1))
        prev_end = e
    if seq1_len - prev_end >= min_gap:
        gaps.append((prev_end + 1, seq1_len))
    return gaps

def detect_crossover_boundaries(df_bins):
    smoothed = df_bins["MUMmer_SNPs_per_1kb"].rolling(window=5, center=True, min_periods=1).mean()
    states = []
    for val, in_gap in zip(smoothed, df_bins["In_Structural_Break"]):
        if in_gap == "Yes":
            states.append("GAP")
        elif val <= LOW_SNP_THRESH:
            states.append("LOW")
        elif val >= HIGH_SNP_THRESH:
            states.append("HIGH")
        else:
            states.append("MID")

    transitions = []
    last_stable = None
    last_pos = None
    for mid_kb, st in zip(df_bins["Bin_Mid_kb"], states):
        if st in ("LOW", "HIGH"):
            if last_stable is not None and st != last_stable:
                transitions.append(f"{last_pos:.0f}-{mid_kb:.0f}kb ({last_stable}->{st})")
            last_stable = st
            last_pos = mid_kb
    return "; ".join(transitions) if transitions else "None"

os.makedirs("results", exist_ok=True)

with open("pairs.tsv") as f:
    rows_in = [line.strip().split("\t") for line in f if line.strip()]

print(f"Loaded {len(rows_in)} pairs from pairs.tsv. Processing...")

force_plots = "--plots" in sys.argv or len(rows_in) <= 60
summary_stats = []
fasta_len_cache = {}

for idx, row_items in enumerate(rows_in, start=1):
    seq1_path, seq2_path = row_items[0], row_items[1]
    name1 = os.path.splitext(os.path.basename(seq1_path))[0]
    name2 = os.path.splitext(os.path.basename(seq2_path))[0]
    pair = f"{name1}_vs_{name2}"

    if seq1_path not in fasta_len_cache:
        fasta_len_cache[seq1_path] = get_fasta_length(seq1_path)
    seq1_len = fasta_len_cache[seq1_path]

    bins = np.arange(0, seq1_len + BIN_SIZE, BIN_SIZE)
    bin_starts = bins[:-1]
    bin_ends = np.minimum(bins[1:], seq1_len)

    mummer_pos = parse_mummer_snps(f"work_mummer/{pair}.mummer.snps")
    gaps = get_mummer_gaps(f"work_mummer/{pair}.1to1.coords", seq1_len)
    mummer_counts, _ = np.histogram(mummer_pos, bins=bins)

    gap_flag = [
        "Yes" if any(not (be < gs or bs > ge) for gs, ge in gaps) else "No"
        for bs, be in zip(bin_starts + 1, bin_ends)
    ]

    df_bins = pd.DataFrame({
        "Bin_Start_bp": bin_starts + 1,
        "Bin_End_bp": bin_ends,
        "Bin_Mid_kb": (bin_starts + bin_ends) / 2000.0,
        "MUMmer_SNPs_per_1kb": mummer_counts,
        "In_Structural_Break": gap_flag
    })

    xo_str = detect_crossover_boundaries(df_bins)
    gap_str = "; ".join([f"{gs/1000:.1f}-{ge/1000:.1f}kb" for gs, ge in gaps]) if gaps else "None"
    shared_kb = int(sum((mummer_counts <= LOW_SNP_THRESH) & (np.array(gap_flag) == "No")))

    summary_stats.append({
        "Pair": pair,
        "Seq1": name1,
        "Seq2": name2,
        "Seq1_Length_bp": seq1_len,
        "Total_MUMmer_SNPs": len(mummer_pos),
        "Mean_SNPs_per_kb": round(len(mummer_pos) / (seq1_len / 1000.0), 2),
        "Shared_LowSNP_kb": shared_kb,
        "Candidate_XO_Boundaries": xo_str,
        "Structural_Breaks_>=1kb": gap_str
    })

    df_bins.to_csv(f"results/{pair}_mummer_1kb.tsv", sep="\t", index=False)

    if force_plots:
        fig, ax = plt.subplots(figsize=(13, 3.8))
        for gs, ge in gaps:
            ax.axvspan(gs / 1000.0, ge / 1000.0, color="#fdae61", alpha=0.35, zorder=1)
        l1, = ax.plot(df_bins["Bin_Mid_kb"], df_bins["MUMmer_SNPs_per_1kb"],
                      color="#d62728", linewidth=1.1, label="MUMmer4 (1-to-1)", zorder=2)
        ax.set_title(f"{pair} | Total SNPs: {len(mummer_pos)} | Shared Low-SNP: {shared_kb} kb", fontsize=10.5, fontweight="bold")
        ax.set_xlabel(f"{name1} Coordinate (kb, HLA-F to HLA-E)", fontsize=9.5)
        ax.set_ylabel("SNPs per 1 kb", fontsize=9.5)
        ax.set_xlim(0, seq1_len / 1000.0)
        ax.grid(True, linestyle=":", alpha=0.5)
        handles = [l1]
        if gaps:
            handles.append(Patch(facecolor="#fdae61", alpha=0.45, label="Structural Break / Indel (>=1 kb)"))
        ax.legend(handles=handles, loc="upper right", fontsize=8.5)
        plt.tight_layout()
        plt.savefig(f"results/{pair}_mummer_snp_density.png", dpi=300)
        plt.close()

    if idx % 100 == 0 or idx == len(rows_in):
        print(f"Processed {idx}/{len(rows_in)} pairs...")

df_summary = pd.DataFrame(summary_stats)
df_summary.to_csv("results/ALL_1128_MUMmer_Summary.tsv", sep="\t", index=False)
df_summary.to_excel("results/ALL_1128_MUMmer_Summary.xlsx", index=False)

# Also build a 48x48 pairwise distance / shared-kb matrix for clustering or heatmaps
seqs = sorted(list(set(df_summary["Seq1"]).union(set(df_summary["Seq2"]))))
mat_snps = pd.DataFrame(0, index=seqs, columns=seqs)
mat_shared = pd.DataFrame(0, index=seqs, columns=seqs)

for _, r in df_summary.iterrows():
    s1, s2 = r["Seq1"], r["Seq2"]
    mat_snps.loc[s1, s2] = r["Total_MUMmer_SNPs"]
    mat_snps.loc[s2, s1] = r["Total_MUMmer_SNPs"]
    mat_shared.loc[s1, s2] = r["Shared_LowSNP_kb"]
    mat_shared.loc[s2, s1] = r["Shared_LowSNP_kb"]

with pd.ExcelWriter("results/ALL_1128_Pairwise_Matrices.xlsx", engine="openpyxl") as writer:
    mat_snps.to_excel(writer, sheet_name="Total_SNPs_Matrix")
    mat_shared.to_excel(writer, sheet_name="Shared_LowSNP_kb_Matrix")

print("Done! Saved results/ALL_1128_MUMmer_Summary.xlsx and results/ALL_1128_Pairwise_Matrices.xlsx")
