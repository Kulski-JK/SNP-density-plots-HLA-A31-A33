import os
import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

BIN_SIZE = 1000
MIN_ALIGNED_BP = 500      # Exclude bins with <500 aligned bp from normalized density
CHANGEPOINT_PENALTY = 450 # BIC-style L2 penalty controlling segment granularity

def get_fasta_length(fasta_path):
    length = 0
    with open(fasta_path) as f:
        for line in f:
            if not line.startswith(">"):
                length += len(line.strip())
    return length

def parse_mummer_snps_and_cov(snps_path, coords_path, seq1_len):
    snp_pos = []
    if os.path.exists(snps_path) and os.path.getsize(snps_path) > 0:
        df = pd.read_csv(snps_path, sep="\t", header=None)
        snp_pos = df[0].astype(int).tolist()

    cov_mask = np.zeros(seq1_len, dtype=np.int8)
    if os.path.exists(coords_path) and os.path.getsize(coords_path) > 0:
        df_c = pd.read_csv(coords_path, sep="\t", header=None)
        for _, row in df_c.iterrows():
            s, e = sorted([int(row[0]), int(row[1])])
            cov_mask[max(0, s - 1):min(seq1_len, e)] = 1

    return snp_pos, cov_mask

def exact_changepoints_fast(signal, pen=CHANGEPOINT_PENALTY, min_seg_len=5):
    """Vectorized exact penalized L2 changepoint segmentation over 1-kb binned SNP profile."""
    y = np.asarray(signal, dtype=float)
    n = len(y)
    csum = np.concatenate([[0.0], np.cumsum(y)])
    csum2 = np.concatenate([[0.0], np.cumsum(y * y)])

    dp = np.full(n + 1, np.inf)
    dp[0] = -pen
    prev = np.zeros(n + 1, dtype=int)

    for j in range(min_seg_len, n + 1):
        i_idx = np.arange(0, j - min_seg_len + 1)
        lengths = j - i_idx
        s = csum[j] - csum[i_idx]
        s2 = csum2[j] - csum2[i_idx]
        costs = dp[i_idx] + (s2 - (s * s) / lengths) + pen
        best_k = int(np.argmin(costs))
        dp[j] = costs[best_k]
        prev[j] = i_idx[best_k]

    cuts = []
    curr = n
    while curr > 0:
        p = prev[curr]
        cuts.append((p, curr))
        curr = p
    cuts.reverse()

    segments = []
    for s_idx, e_idx in cuts:
        mean_val = float(np.mean(y[s_idx:e_idx]))
        segments.append((s_idx, e_idx - 1, round(mean_val, 2)))
    return segments

with open("pairs.tsv") as f:
    rows_in = [line.strip().split("\t") for line in f if line.strip()]

force_plots = "--plots" in sys.argv or len(rows_in) <= 60
print(f"Running vectorized changepoint & denominator analysis on {len(rows_in)} pairs (plots={force_plots})...")

len_cache = {}
summary_rows = []
segment_rows = []

for idx, row_items in enumerate(rows_in, start=1):
    seq1_path, seq2_path = row_items[0], row_items[1]
    label = row_items[2] if len(row_items) > 2 else ""
    name1 = os.path.splitext(os.path.basename(seq1_path))[0]
    name2 = os.path.splitext(os.path.basename(seq2_path))[0]
    pair = f"{name1}_vs_{name2}"

    if seq1_path not in len_cache:
        len_cache[seq1_path] = get_fasta_length(seq1_path)
    seq1_len = len_cache[seq1_path]

    bins = np.arange(0, seq1_len + BIN_SIZE, BIN_SIZE)
    bin_starts = bins[:-1]
    bin_ends = np.minimum(bins[1:], seq1_len)
    n_bins = len(bin_starts)

    mum_snps, mum_cov = parse_mummer_snps_and_cov(
        f"work_mummer/{pair}.mummer.snps", f"work_mummer/{pair}.1to1.coords", seq1_len
    )
    mum_counts, _ = np.histogram(mum_snps, bins=bins)
    mum_aligned_bp = np.array([int(mum_cov[s:e].sum()) for s, e in zip(bin_starts, bin_ends)])

    # Normalized density (SNPs per 1,000 aligned bp), excluding bins with <500 aligned bp
    valid_mask = mum_aligned_bp >= MIN_ALIGNED_BP
    mum_norm_density = np.where(valid_mask, (mum_counts / np.maximum(mum_aligned_bp, 1)) * 1000.0, np.nan)

    # Interpolate across excluded indel bins so gaps don't force artificial changepoints
    mum_interp = pd.Series(mum_norm_density).interpolate(limit_direction="both").fillna(0).values
    mum_segs = exact_changepoints_fast(mum_interp)

    xo_coords = []
    conserved_kb_total = 0.0
    divergent_kb_total = 0.0

    for s_num, (sb, eb, mean_snp) in enumerate(mum_segs, start=1):
        start_kb = bin_starts[sb] / 1000.0
        end_kb = bin_ends[eb] / 1000.0
        seg_len_kb = round(end_kb - start_kb, 1)
        state = "Conserved_LowSNP" if mean_snp <= 2.5 else "Divergent_HighSNP"

        if state == "Conserved_LowSNP":
            conserved_kb_total += seg_len_kb
        else:
            divergent_kb_total += seg_len_kb

        segment_rows.append({
            "Pair": pair,
            "Seq1": name1,
            "Seq2": name2,
            "Segment_Num": s_num,
            "Start_bp": int(bin_starts[sb] + 1),
            "End_bp": int(bin_ends[eb]),
            "Start_kb": round(start_kb, 1),
            "End_kb": round(end_kb, 1),
            "Segment_Length_kb": seg_len_kb,
            "Mean_SNPs_per_aligned_kb": mean_snp,
            "Classification": state
        })
        if s_num > 1:
            xo_coords.append(f"{start_kb:.1f}kb->{state}")

    excluded_bins = int((~valid_mask).sum())
    mean_collinear_snp_kb = round(float(np.nanmean(mum_norm_density)), 2) if valid_mask.any() else 0.0

    summary_rows.append({
        "Pair": pair,
        "Seq1": name1,
        "Seq2": name2,
        "Total_Bins_1kb": n_bins,
        "Collinear_Bins_Included": int(valid_mask.sum()),
        "Excluded_Indel_Bins_(<500bp_aligned)": excluded_bins,
        "Total_MUMmer_SNPs": len(mum_snps),
        "Mean_SNPs_per_aligned_kb": mean_collinear_snp_kb,
        "Num_Changepoint_Segments": len(mum_segs),
        "Total_Conserved_Segment_kb": round(conserved_kb_total, 1),
        "Total_Divergent_Segment_kb": round(divergent_kb_total, 1),
        "Algorithmic_XO_Boundaries": "; ".join(xo_coords) if xo_coords else "None"
    })

    if force_plots:
        fig, ax = plt.subplots(figsize=(13.5, 4.0))
        for sb, eb, mean_snp in mum_segs:
            ax.hlines(mean_snp, bin_starts[sb] / 1000.0, bin_ends[eb] / 1000.0,
                      colors="black", linestyles="-", linewidth=2.0, zorder=4,
                      label="Algorithmic Changepoint Mean" if sb == 0 else "")
            if sb > 0:
                ax.axvline(bin_starts[sb] / 1000.0, color="#555555", linestyle=":", linewidth=1.1, zorder=3)
        mid_kb = (bin_starts + bin_ends) / 2000.0
        ax.plot(mid_kb, mum_norm_density, color="#d62728", alpha=0.8, linewidth=1.1,
                label="MUMmer (SNPs / aligned kb)")
        ax.set_title(f"{pair} | Algorithmic Changepoints & Denominator-Normalized Density", fontsize=10.5, fontweight="bold")
        ax.set_xlabel(f"{name1} Coordinate (kb)", fontsize=9.5)
        ax.set_ylabel("SNPs per 1,000 aligned bp", fontsize=9.5)
        ax.set_xlim(0, seq1_len / 1000.0)
        ax.grid(True, linestyle=":", alpha=0.45)
        ax.legend(loc="upper right", fontsize=8.5)
        plt.tight_layout()
        plt.savefig(f"results/{pair}_changepoints.png", dpi=300)
        plt.close()

    if idx % 100 == 0 or idx == len(rows_in):
        print(f"Processed {idx}/{len(rows_in)} pairs...")

df_sum = pd.DataFrame(summary_rows)
df_seg = pd.DataFrame(segment_rows)

df_sum.to_csv("results/ALL_1128_Changepoint_Summary.tsv", sep="\t", index=False)
df_seg.to_csv("results/ALL_1128_Changepoint_Segments.tsv", sep="\t", index=False)

with pd.ExcelWriter("results/ALL_1128_Changepoints_and_Denominators.xlsx", engine="openpyxl") as writer:
    df_sum.to_excel(writer, sheet_name="Pair_Summary", index=False)
    df_seg.to_excel(writer, sheet_name="All_Changepoint_Segments", index=False)

print("Done! Saved results/ALL_1128_Changepoints_and_Denominators.xlsx")
