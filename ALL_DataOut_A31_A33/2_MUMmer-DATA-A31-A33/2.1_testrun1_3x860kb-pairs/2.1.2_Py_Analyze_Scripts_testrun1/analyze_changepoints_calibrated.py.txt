import os
import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

BIN_SIZE = 1000
MIN_ALIGNED_BP = 500
LOG_PENALTY = 1.8        # Calibrated BIC-like penalty on log1p(SNPs/kb) scale
CONSERVED_THRESH = 0.50  # True conserved ancestral modules sit at <=0.50 SNPs/aligned kb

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

def exact_changepoints_log1p(raw_signal, pen=LOG_PENALTY, min_seg_len=8):
    raw = np.asarray(raw_signal, dtype=float)
    y = np.log1p(raw)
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
        mean_raw = float(np.mean(raw[s_idx:e_idx]))
        segments.append((s_idx, e_idx - 1, round(mean_raw, 2)))
    return segments

with open("pairs.tsv") as f:
    rows_in = [line.strip().split("\t") for line in f if line.strip()]

segment_rows = []
summary_rows = []

for row_items in rows_in:
    seq1_path, seq2_path = row_items[0], row_items[1]
    label = row_items[2] if len(row_items) > 2 else ""
    name1 = os.path.splitext(os.path.basename(seq1_path))[0]
    name2 = os.path.splitext(os.path.basename(seq2_path))[0]
    pair = f"{name1}_vs_{name2}"

    seq1_len = get_fasta_length(seq1_path)
    bins = np.arange(0, seq1_len + BIN_SIZE, BIN_SIZE)
    bin_starts = bins[:-1]
    bin_ends = np.minimum(bins[1:], seq1_len)

    mum_snps, mum_cov = parse_mummer_snps_and_cov(
        f"work_mummer/{pair}.mummer.snps", f"work_mummer/{pair}.1to1.coords", seq1_len
    )
    mum_counts, _ = np.histogram(mum_snps, bins=bins)
    mum_aligned_bp = np.array([int(mum_cov[s:e].sum()) for s, e in zip(bin_starts, bin_ends)])

    valid_mask = mum_aligned_bp >= MIN_ALIGNED_BP
    mum_norm_density = np.where(valid_mask, (mum_counts / np.maximum(mum_aligned_bp, 1)) * 1000.0, np.nan)
    mum_interp = pd.Series(mum_norm_density).interpolate(limit_direction="both").fillna(0).values

    segs = exact_changepoints_log1p(mum_interp)

    conserved_list = []
    del_list = []
    for s_num, (sb, eb, mean_snp) in enumerate(segs, start=1):
        start_kb = round(bin_starts[sb] / 1000.0, 1)
        end_kb = round(bin_ends[eb] / 1000.0, 1)
        seg_len_kb = round(end_kb - start_kb, 1)

        # Check if >50% of bins in this segment are unaligned structural deletion/break bins
        frac_excluded = float((~valid_mask[sb:eb + 1]).mean())
        if frac_excluded > 0.5:
            state = "Structural_Deletion_or_Break"
            del_list.append(f"{start_kb:.0f}-{end_kb:.0f} kb ({seg_len_kb:.0f} kb)")
        elif mean_snp <= CONSERVED_THRESH:
            state = "Conserved_LowSNP"
            conserved_list.append(f"{start_kb:.0f}-{end_kb:.0f} kb ({seg_len_kb:.0f} kb)")
        else:
            state = "Divergent_or_ModerateSNP"

        segment_rows.append({
            "Pair": pair,
            "Annotation": label,
            "Segment_Num": s_num,
            "Start_kb": start_kb,
            "End_kb": end_kb,
            "Segment_Length_kb": seg_len_kb,
            "Pct_Aligned_Bins": round((1.0 - frac_excluded) * 100.0, 1),
            "Mean_SNPs_per_aligned_kb": mean_snp if frac_excluded <= 0.5 else np.nan,
            "Classification": state
        })

    summary_rows.append({
        "Pair": pair,
        "Annotation": label,
        "Algorithmic_Conserved_Segments": "; ".join(conserved_list) if conserved_list else "None",
        "Algorithmic_Structural_Breaks": "; ".join(del_list) if del_list else "None"
    })

    fig, ax = plt.subplots(figsize=(13.5, 4.0))
    for sb, eb, mean_snp in segs:
        frac_excl = float((~valid_mask[sb:eb + 1]).mean())
        if frac_excl > 0.5:
            ax.axvspan(bin_starts[sb] / 1000.0, bin_ends[eb] / 1000.0, color="#fdae61", alpha=0.35, zorder=1)
        else:
            ax.hlines(mean_snp, bin_starts[sb] / 1000.0, bin_ends[eb] / 1000.0,
                      colors="black", linestyles="-", linewidth=2.0, zorder=4)
        if sb > 0:
            ax.axvline(bin_starts[sb] / 1000.0, color="#555555", linestyle=":", linewidth=1.1, zorder=3)

    mid_kb = (bin_starts + bin_ends) / 2000.0
    ax.plot(mid_kb, mum_norm_density, color="#d62728", alpha=0.8, linewidth=1.1,
            label="MUMmer (SNPs / aligned kb)")
    ax.set_title(f"{pair} [{label}] | Calibrated Log1p Changepoints", fontsize=10.5, fontweight="bold")
    ax.set_xlabel(f"{name1} Coordinate (kb)", fontsize=9.5)
    ax.set_ylabel("SNPs per 1,000 aligned bp", fontsize=9.5)
    ax.set_xlim(0, seq1_len / 1000.0)
    ax.grid(True, linestyle=":", alpha=0.45)
    ax.legend(loc="upper right", fontsize=8.5)
    plt.tight_layout()
    plt.savefig(f"results/{pair}_calibrated_changepoints.png", dpi=300)
    plt.close()

df_sum = pd.DataFrame(summary_rows)
df_seg = pd.DataFrame(segment_rows)

with pd.ExcelWriter("results/Calibrated_Changepoints_Summary.xlsx", engine="openpyxl") as writer:
    df_sum.to_excel(writer, sheet_name="Conserved_Block_Comparison", index=False)
    df_seg.to_excel(writer, sheet_name="All_Calibrated_Segments", index=False)

print(df_sum.to_string(index=False))
