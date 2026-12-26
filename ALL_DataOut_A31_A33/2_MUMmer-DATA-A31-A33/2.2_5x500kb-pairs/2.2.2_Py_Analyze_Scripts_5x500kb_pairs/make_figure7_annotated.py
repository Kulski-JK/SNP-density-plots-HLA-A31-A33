import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from scipy.stats import pearsonr, spearmanr

with open("pairs.tsv") as f:
    rows_in = [line.strip().split("\t") for line in f if line.strip()]

# -------------------------------------------------------------------------
# 1. EXACT GENE LANDMARKS (anchored to 1_HG02011.1 500 kb frame)
# -------------------------------------------------------------------------
GENE_LANDMARKS = [
    (3,   "F"),
    (71,  "V"),
    (78,  "P"),
    (106, "G"),
    (166, "H"),
    (176, "T"),
    (205, "K"),
    (218, "A"),
    (231, "W"),
    (293, "Y"),
    (302, "R"),
    (347, "J"),
    (404, "PO"),
    (450, "T31"),
    (482, "T40"),
]

# Panel-specific annotations: (conserved_box_tuple_or_None, list_of_(kb, xo_label), formatted_title_tag)
PANEL_ANNOTATIONS = [
    # Panel A: 1 v 11 (A*31 vs A*01, no conserved segment, ~65 kb HLA-Y/R deletion at 261-334 kb)
    (None, [], "A*31 vs. A*01 (no conserved segment)"),
    # Panel B: 1 v 9 (A*31 vs A*31, 332 kb)
    ((129, 466), [(129, "XO-4"), (466, "XO-15")], "A*31 vs. A*31 (332 kb)"),
    # Panel C: 1 v 3 (A*31 vs A*33, 276 kb)
    ((109, 386), [(109, "XO-3"), (386, "XO-11")], "A*31 vs. A*33 (276 kb)"),
    # Panel D: 1 v 4 (A*31 vs A*33, 291 kb)
    ((92, 384),  [(92, "XO-2"),  (384, "XO-11")], "A*31 vs. A*33 (291 kb)"),
    # Panel E: 1 v 2 (A*31 vs A*33, 343 kb)
    ((44, 387),  [(44, "XO-1b"), (387, "XO-11")], "A*31 vs. A*33 (343 kb)"),
]

panel_letters = ["A", "B", "C", "D", "E"]

fig, axes = plt.subplots(
    nrows=len(rows_in),
    ncols=2,
    figsize=(14.5, 15.2),
    gridspec_kw={"width_ratios": [3.4, 1.0], "hspace": 0.42, "wspace": 0.24}
)

for idx, row_items in enumerate(rows_in):
    seq1_path, seq2_path = row_items[0], row_items[1]
    name1 = os.path.splitext(os.path.basename(seq1_path))[0]
    name2 = os.path.splitext(os.path.basename(seq2_path))[0]
    pair = f"{name1}_vs_{name2}"

    tsv_path = f"results/{pair}_snp_bins_1kb.tsv"
    df = pd.read_csv(tsv_path, sep="\t")
    r_val, _ = pearsonr(df["MUMmer_SNPs_per_1kb"], df["Mauve_SNPs_per_1kb"])
    rho_val, _ = spearmanr(df["MUMmer_SNPs_per_1kb"], df["Mauve_SNPs_per_1kb"])

    ax_track = axes[idx, 0]
    ax_corr = axes[idx, 1]

    # Shade structural breaks / indels (>= 1 kb) in light orange
    in_gap = df["In_Structural_Break"] == "Yes"
    if in_gap.any():
        gap_groups = (in_gap != in_gap.shift()).cumsum()
        for _, grp in df[in_gap].groupby(gap_groups):
            gs = grp["Bin_Start_bp"].min() / 1000.0
            ge = grp["Bin_End_bp"].max() / 1000.0
            ax_track.axvspan(gs, ge, color="#fdae61", alpha=0.35, zorder=1)

    l1, = ax_track.plot(
        df["Bin_Mid_kb"], df["Mauve_SNPs_per_1kb"],
        label="progressiveMauve", color="#1f77b4", alpha=0.85, linewidth=1.3, zorder=2
    )
    l2, = ax_track.plot(
        df["Bin_Mid_kb"], df["MUMmer_SNPs_per_1kb"],
        label="MUMmer4 (1-to-1)", color="#d62728", alpha=0.80, linewidth=1.3, linestyle="--", zorder=3
    )

    ymax = max(df["Mauve_SNPs_per_1kb"].max(), df["MUMmer_SNPs_per_1kb"].max()) * 1.22
    ax_track.set_ylim(-ymax * 0.04, ymax)

    # Apply panel-specific red boxes, XO labels, and Panel A double red arrow
    box_span, xo_markers, title_tag = PANEL_ANNOTATIONS[idx]

    if idx == 0:
        arrow_y = ymax * 0.72
        ax_track.annotate(
            "", xy=(334, arrow_y), xytext=(261, arrow_y),
            arrowprops=dict(arrowstyle="<->", color="red", lw=2.0), zorder=5
        )
        ax_track.text(
            297.5, arrow_y + ymax * 0.05, "~65 kb del (HLA-Y/R)",
            color="red", fontsize=10.5, fontweight="bold", ha="center", va="bottom", zorder=5
        )

    if box_span is not None:
        bx_start, bx_end = box_span
        rect = patches.Rectangle(
            (bx_start, -ymax * 0.02),
            bx_end - bx_start,
            ymax * 0.28,
            linewidth=1.8,
            edgecolor="red",
            facecolor="none",
            zorder=5
        )
        ax_track.add_patch(rect)

    for xo_kb, xo_name in xo_markers:
        ax_track.text(
            xo_kb, ymax * 0.31, xo_name,
            color="#b30000", fontsize=10.5, fontweight="bold", ha="center", va="bottom",
            bbox=dict(boxstyle="round,pad=0.15", facecolor="white", edgecolor="none", alpha=0.80),
            zorder=6
        )

    pletter = panel_letters[idx]
    disp1 = name1.replace("_500kb", "")
    disp2 = name2.replace("_500kb", "")

    ax_track.set_title(
        f"({pletter}) {disp1} vs. {disp2} - {title_tag}  |  r = {r_val:.3f}, rho = {rho_val:.3f}",
        loc="left", fontsize=12.2, fontweight="bold", pad=6
    )
    ax_track.set_ylabel("SNPs / kb", fontsize=11.5, fontweight="bold")
    ax_track.set_xlim(0, df["Bin_End_bp"].max() / 1000.0)
    ax_track.grid(True, linestyle=":", alpha=0.45)
    ax_track.tick_params(labelsize=11)

    # Bottom panel: Add gene landmarks and x-axis title
    if idx == len(rows_in) - 1:
        for g_kb, g_sym in GENE_LANDMARKS:
            ax_track.axvline(g_kb, color="#666666", linestyle=":", linewidth=0.8, alpha=0.5, zorder=1)
            ax_track.text(
                g_kb, -ymax * 0.25, g_sym,
                fontsize=10.5, fontweight="bold", color="#111111", ha="center", va="top", clip_on=False
            )
        ax_track.set_xlabel(
            "1_A*31 (HG02011.1) Coordinate (kb) and Gene Landmarks",
            fontsize=12.5, fontweight="bold", labelpad=24
        )

    # Right column: Concordance scatter plot
    ax_corr.scatter(
        df["Mauve_SNPs_per_1kb"], df["MUMmer_SNPs_per_1kb"],
        alpha=0.4, s=16, color="#2ca02c", edgecolors="none"
    )
    max_v = max(df["Mauve_SNPs_per_1kb"].max(), df["MUMmer_SNPs_per_1kb"].max(), 1)
    ax_corr.plot([0, max_v], [0, max_v], color="black", linestyle=":", linewidth=1.2)
    ax_corr.set_ylabel("MUMmer4", fontsize=11, fontweight="bold")
    ax_corr.grid(True, linestyle=":", alpha=0.45)
    ax_corr.tick_params(labelsize=10.5)

    if idx == 0:
        ax_corr.set_title("Method Concordance", fontsize=12, fontweight="bold", pad=6)
    if idx == len(rows_in) - 1:
        ax_corr.set_xlabel("progressiveMauve (SNPs/kb)", fontsize=11.5, fontweight="bold", labelpad=10)

# Shared top legend
gap_patch = patches.Patch(facecolor="#fdae61", alpha=0.45, label="Structural Break / Indel (>=1 kb)")
red_box_patch = patches.Patch(edgecolor="red", facecolor="none", linewidth=1.8, label="Conserved Low-SNP Segment")
fig.legend(
    handles=[l1, l2, gap_patch, red_box_patch],
    loc="upper center",
    bbox_to_anchor=(0.5, 0.995),
    ncol=4,
    frameon=True,
    fontsize=11.5
)

plt.subplots_adjust(top=0.935, bottom=0.085, left=0.065, right=0.985)

out_png = "results/Figure_7_Annotated_Mauve_vs_MUMmer.png"
plt.savefig(out_png, dpi=300)
plt.close()
print(f"Saved larger-font annotated Figure 7: {out_png}")
