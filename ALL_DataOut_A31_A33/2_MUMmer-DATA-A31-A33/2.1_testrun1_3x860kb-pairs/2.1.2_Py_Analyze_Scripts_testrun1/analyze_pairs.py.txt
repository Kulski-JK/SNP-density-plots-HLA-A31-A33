import os
import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from scipy.stats import pearsonr, spearmanr

BIN_SIZE = 1000
MIN_GAP_BP = 1000  # Minimum unaligned break on Seq1 to shade as a structural indel/gap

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
    """Find unaligned gaps >= min_gap along Seq1 from show-coords -rclTH"""
    if not os.path.exists(coords_path) or os.path.getsize(coords_path) == 0:
        return []
    df = pd.read_csv(coords_path, sep="\t", header=None)
    # Col 0 = S1, Col 1 = E1
    intervals = []
    for _, row in df.iterrows():
        s, e = sorted([int(row[0]), int(row[1])])
        intervals.append((s, e))
    intervals.sort()

    # Merge overlapping intervals
    merged = []
    for s, e in intervals:
        if not merged or s > merged[-1][1] + 1:
            merged.append([s, e])
        else:
            merged[-1][1] = max(merged[-1][1], e)

    # Identify unaligned gaps between merged blocks
    gaps = []
    prev_end = 0
    for s, e in merged:
        if s - prev_end - 1 >= min_gap:
            gaps.append((prev_end + 1, s - 1))
        prev_end = e
    if seq1_len - prev_end >= min_gap:
        gaps.append((prev_end + 1, seq1_len))
    return gaps

def parse_mauve_xmfa(xmfa_path):
    if not os.path.exists(xmfa_path) or os.path.getsize(xmfa_path) == 0:
        return []
    snp_positions = []
    blocks = []
    current_block = {}
    current_seq_id = None

    with open(xmfa_path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            if line == "=":
                if current_block:
                    blocks.append(current_block)
                current_block = {}
                current_seq_id = None
            elif line.startswith(">"):
                m = re.match(r"^>\s*(\d+):(\d+)-(\d+)\s+([+-])", line)
                if m:
                    seq_id = int(m.group(1))
                    current_seq_id = seq_id
                    current_block[seq_id] = {
                        "start": int(m.group(2)),
                        "end": int(m.group(3)),
                        "strand": m.group(4),
                        "seq": []
                    }
            else:
                if current_seq_id is not None:
                    current_block[current_seq_id]["seq"].append(line.upper())

    if current_block:
        blocks.append(current_block)

    for blk in blocks:
        if 1 in blk and 2 in blk:
            seq1 = "".join(blk[1]["seq"])
            seq2 = "".join(blk[2]["seq"])
            pos1 = blk[1]["start"] if blk[1]["strand"] == "+" else blk[1]["end"]
            step1 = 1 if blk[1]["strand"] == "+" else -1

            for b1, b2 in zip(seq1, seq2):
                if b1 != "-":
                    if b2 != "-" and b1 != b2 and b1 in "ACGT" and b2 in "ACGT":
                        snp_positions.append(pos1)
                    pos1 += step1

    return sorted(snp_positions)

summary_stats = []

with open("pairs.tsv") as f:
    rows_in = [line.strip().split("\t") for line in f if line.strip()]

for row_items in rows_in:
    seq1_path = row_items[0]
    seq2_path = row_items[1]
    custom_label = row_items[2] if len(row_items) > 2 else ""

    name1 = os.path.splitext(os.path.basename(seq1_path))[0]
    name2 = os.path.splitext(os.path.basename(seq2_path))[0]
    pair = f"{name1}_vs_{name2}"

    seq1_len = get_fasta_length(seq1_path)
    bins = np.arange(0, seq1_len + BIN_SIZE, BIN_SIZE)
    bin_starts = bins[:-1]
    bin_ends = np.minimum(bins[1:], seq1_len)

    mummer_pos = parse_mummer_snps(f"work_mummer/{pair}.mummer.snps")
    mauve_pos = parse_mauve_xmfa(f"work_mauve/{pair}.xmfa")
    gaps = get_mummer_gaps(f"work_mummer/{pair}.1to1.coords", seq1_len)

    mummer_counts, _ = np.histogram(mummer_pos, bins=bins)
    mauve_counts, _ = np.histogram(mauve_pos, bins=bins)

    r_val, r_p = pearsonr(mummer_counts, mauve_counts)
    rho_val, rho_p = spearmanr(mummer_counts, mauve_counts)
    diff_counts = mummer_counts - mauve_counts

    # Flag bins overlapping structural gaps
    gap_flag = []
    for bs, be in zip(bin_starts + 1, bin_ends):
        in_gap = any(not (be < gs or bs > ge) for gs, ge in gaps)
        gap_flag.append("Yes" if in_gap else "No")

    gap_summary_str = "; ".join([f"{gs/1000:.1f}-{ge/1000:.1f}kb" for gs, ge in gaps]) if gaps else "None"

    summary_stats.append({
        "Pair": pair,
        "Annotation": custom_label,
        "Seq1_Length_bp": seq1_len,
        "Total_MUMmer_SNPs": len(mummer_pos),
        "Total_Mauve_SNPs": len(mauve_pos),
        "Pearson_r": round(r_val, 4),
        "Pearson_p": f"{r_p:.2e}",
        "Spearman_rho": round(rho_val, 4),
        "Spearman_p": f"{rho_p:.2e}",
        "MUMmer_Structural_Breaks_>=1kb": gap_summary_str
    })

    df_bins = pd.DataFrame({
        "Bin_Start_bp": bin_starts + 1,
        "Bin_End_bp": bin_ends,
        "Bin_Mid_kb": (bin_starts + bin_ends) / 2000.0,
        "MUMmer_SNPs_per_1kb": mummer_counts,
        "Mauve_SNPs_per_1kb": mauve_counts,
        "Diff_MUMmer_minus_Mauve": diff_counts,
        "In_Structural_Break": gap_flag
    })

    df_bins.to_csv(f"results/{pair}_snp_bins_1kb.tsv", sep="\t", index=False)
    with pd.ExcelWriter(f"results/{pair}_snp_bins_1kb.xlsx", engine="openpyxl") as writer:
        df_bins.to_excel(writer, sheet_name="1kb_SNP_Bins", index=False)
        pd.DataFrame([summary_stats[-1]]).to_excel(writer, sheet_name="Correlation_Summary", index=False)

    # Publication-ready 2-Panel Figure
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(15.5, 4.6), gridspec_kw={"width_ratios": [3.3, 1]}
    )

    # Shade structural alignment breaks / indels (>= 1 kb)
    for gs, ge in gaps:
        ax1.axvspan(gs / 1000.0, ge / 1000.0, color="#fdae61", alpha=0.35, zorder=1)

    l1, = ax1.plot(df_bins["Bin_Mid_kb"], df_bins["Mauve_SNPs_per_1kb"],
                   label="progressiveMauve", color="#1f77b4", alpha=0.85, linewidth=1.2, zorder=2)
    l2, = ax1.plot(df_bins["Bin_Mid_kb"], df_bins["MUMmer_SNPs_per_1kb"],
                   label="MUMmer (1-to-1)", color="#d62728", alpha=0.80, linewidth=1.2, linestyle="--", zorder=3)

    tag = f" [{custom_label}]" if custom_label else ""
    ax1.set_title(f"{pair}{tag} | r = {r_val:.3f}, rho = {rho_val:.3f}", fontsize=11, fontweight="bold")
    ax1.set_xlabel(f"{name1} Coordinate (kb, HLA-F to HLA-E)", fontsize=10)
    ax1.set_ylabel("SNPs per 1 kb", fontsize=10)
    ax1.set_xlim(0, seq1_len / 1000.0)
    ax1.grid(True, linestyle=":", alpha=0.5)

    handles = [l1, l2]
    if gaps:
        gap_patch = Patch(facecolor="#fdae61", alpha=0.45, label="Structural Break / Indel (>=1 kb)")
        handles.append(gap_patch)
    ax1.legend(handles=handles, loc="upper right", fontsize=9, framealpha=0.9)

    ax2.scatter(df_bins["Mauve_SNPs_per_1kb"], df_bins["MUMmer_SNPs_per_1kb"],
                alpha=0.4, s=16, color="#2ca02c")
    max_val = max(df_bins["Mauve_SNPs_per_1kb"].max(), df_bins["MUMmer_SNPs_per_1kb"].max(), 1)
    ax2.plot([0, max_val], [0, max_val], color="black", linestyle=":", linewidth=1)
    ax2.set_title("Method Concordance", fontsize=11, fontweight="bold")
    ax2.set_xlabel("Mauve (SNPs/kb)", fontsize=10)
    ax2.set_ylabel("MUMmer (SNPs/kb)", fontsize=10)
    ax2.grid(True, linestyle=":", alpha=0.5)

    plt.tight_layout()
    plt.savefig(f"results/{pair}_snp_density_and_corr.png", dpi=300)
    plt.close()

df_summary = pd.DataFrame(summary_stats)
df_summary.to_csv("results/ALL_PAIRS_correlation_summary.tsv", sep="\t", index=False)
df_summary.to_excel("results/ALL_PAIRS_correlation_summary.xlsx", index=False)
print("\n=== SUMMARY TABLE ===")
print(df_summary.to_string(index=False))
