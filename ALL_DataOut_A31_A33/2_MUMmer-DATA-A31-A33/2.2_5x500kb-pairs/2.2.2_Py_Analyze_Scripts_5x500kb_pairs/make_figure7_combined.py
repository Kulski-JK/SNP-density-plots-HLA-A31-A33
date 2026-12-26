import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from scipy.stats import pearsonr, spearmanr

with open("pairs.tsv") as f:
    rows_in = [line.strip().split("\t") for line in f if line.strip()]

panel_letters = ["A", "B", "C", "D", "E"]

fig, axes = plt.subplots(
    nrows=len(rows_in),
    ncols=2,
    figsize=(13.5, 13.5),
    gridspec_kw={"width_ratios": [3.5, 1.0], "hspace": 0.34, "wspace": 0.22}
)

for idx, row_items in enumerate(rows_in):
    seq1_path, seq2_path = row_items[0], row_items[1]
    label = row_items[2] if len(row_items) > 2 else ""

    name1 = os.path.splitext(os.path.basename(seq1_path))[0]
    name2 = os.path.splitext(os.path.basename(seq2_path))[0]
    pair = f"{name1}_vs_{name2}"

    tsv_path = f"results/{pair}_snp_bins_1kb.tsv"
    if not os.path.exists(tsv_path):
        raise FileNotFoundError(f"Missing {tsv_path}. Make sure analyze_pairs.py ran in this folder.")

    df = pd.read_csv(tsv_path, sep="\t")
    r_val, _ = pearsonr(df["MUMmer_SNPs_per_1kb"], df["Mauve_SNPs_per_1kb"])
    rho_val, _ = spearmanr(df["MUMmer_SNPs_per_1kb"], df["Mauve_SNPs_per_1kb"])

    ax_track = axes[idx, 0]
    ax_corr = axes[idx, 1]

    in_gap = df["In_Structural_Break"] == "Yes"
    if in_gap.any():
        gap_groups = (in_gap != in_gap.shift()).cumsum()
        for _, grp in df[in_gap].groupby(gap_groups):
            gs = grp["Bin_Start_bp"].min() / 1000.0
            ge = grp["Bin_End_bp"].max() / 1000.0
            ax_track.axvspan(gs, ge, color="#fdae61", alpha=0.35, zorder=1)

    l1, = ax_track.plot(
        df["Bin_Mid_kb"], df["Mauve_SNPs_per_1kb"],
        label="progressiveMauve", color="#1f77b4", alpha=0.85, linewidth=1.15, zorder=2
    )
    l2, = ax_track.plot(
        df["Bin_Mid_kb"], df["MUMmer_SNPs_per_1kb"],
        label="MUMmer4 (1-to-1)", color="#d62728", alpha=0.80, linewidth=1.15, linestyle="--", zorder=3
    )

    pletter = panel_letters[idx] if idx < len(panel_letters) else str(idx + 1)
    disp1 = name1.replace("_500kb", "")
    disp2 = name2.replace("_500kb", "")
    tag_str = f" - {label}" if label else ""

    ax_track.set_title(
        f"({pletter}) {disp1} vs. {disp2}{tag_str}  |  r = {r_val:.3f}, rho = {rho_val:.3f}",
        loc="left", fontsize=10, fontweight="bold", pad=5
    )
    ax_track.set_ylabel("SNPs / kb", fontsize=9)
    ax_track.set_xlim(0, df["Bin_End_bp"].max() / 1000.0)
    ax_track.grid(True, linestyle=":", alpha=0.45)
    ax_track.tick_params(labelsize=8.5)

    if idx == len(rows_in) - 1:
        ax_track.set_xlabel("HG02011.1 (HLA-A*31) Coordinate (kb, HLA-F to HLA-E region)", fontsize=10, fontweight="bold")

    ax_corr.scatter(
        df["Mauve_SNPs_per_1kb"], df["MUMmer_SNPs_per_1kb"],
        alpha=0.4, s=12, color="#2ca02c", edgecolors="none"
    )
    max_v = max(df["Mauve_SNPs_per_1kb"].max(), df["MUMmer_SNPs_per_1kb"].max(), 1)
    ax_corr.plot([0, max_v], [0, max_v], color="black", linestyle=":", linewidth=1.0)
    ax_corr.set_ylabel("MUMmer4", fontsize=8.5)
    ax_corr.grid(True, linestyle=":", alpha=0.45)
    ax_corr.tick_params(labelsize=8)

    if idx == 0:
        ax_corr.set_title("Method Concordance", fontsize=9.5, fontweight="bold", pad=5)
    if idx == len(rows_in) - 1:
        ax_corr.set_xlabel("progressiveMauve (SNPs/kb)", fontsize=9, fontweight="bold")

gap_patch = Patch(facecolor="#fdae61", alpha=0.45, label="Structural Break / Indel (>=1 kb)")
fig.legend(
    handles=[l1, l2, gap_patch],
    loc="upper center",
    bbox_to_anchor=(0.5, 0.995),
    ncol=3,
    frameon=True,
    fontsize=10
)

plt.subplots_adjust(top=0.94, bottom=0.055, left=0.06, right=0.98)

out_png = "results/Figure_7_Combined_Mauve_vs_MUMmer_5Panels.png"
plt.savefig(out_png, dpi=300)
plt.close()
print(f"Saved publication Figure 7: {out_png}")
