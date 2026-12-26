import os
import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

xlsx_path = "results/ALL_1128_Calibrated_Changepoints_and_Denominators.xlsx"
if not os.path.exists(xlsx_path):
    raise FileNotFoundError(f"Could not find {xlsx_path}. Make sure analyze_changepoints_48_calibrated.py finished.")

df_seg = pd.read_excel(xlsx_path, sheet_name="All_Calibrated_Segments")

# -------------------------------------------------------------------------
# EDITABLE GENE LANDMARKS (kb across the ~860 kb HLA-F to HLA-E interval)
# Adjust any coordinate below if needed to match your exact annotation
# -------------------------------------------------------------------------
GENE_LANDMARKS_F_TO_E = [
    (16,  "F"),
    (128, "G"),
    (175, "H"),
    (228, "A"),
    (360, "J"),
    (418, "PO"),
    (460, "T31"),
    (486, "T40"),
    (597, "L"),
    (730, "N"),
    (848, "E"),
]

def extract_hla_a(seq_name):
    m = re.search(r"(?:^|_)A(\d{1,2})(?:_|\.|$)", str(seq_name))
    return f"A*{m.group(1).zfill(2)}" if m else "Unknown"

df_seg["Allele_1"] = df_seg["Seq1"].apply(extract_hla_a)
df_seg["Allele_2"] = df_seg["Seq2"].apply(extract_hla_a)
df_seg["Allele_Pair"] = [
    f"{min(a1, a2)} vs {max(a1, a2)}" for a1, a2 in zip(df_seg["Allele_1"], df_seg["Allele_2"])
]

xo_records = []
for pair, grp in df_seg.groupby("Pair", sort=False):
    grp = grp.sort_values("Segment_Num").reset_index(drop=True)
    ap = grp.loc[0, "Allele_Pair"]
    for i in range(len(grp) - 1):
        c1 = grp.loc[i, "Classification"]
        c2 = grp.loc[i + 1, "Classification"]
        if {c1, c2} == {"Conserved_LowSNP", "Divergent_or_ModerateSNP"}:
            xo_kb = float(grp.loc[i + 1, "Start_kb"])
            direction = "Conserved -> Divergent" if c1 == "Conserved_LowSNP" else "Divergent -> Conserved"
            xo_records.append({
                "Pair": pair,
                "Allele_Pair": ap,
                "XO_Coordinate_kb": xo_kb,
                "Transition_Direction": direction
            })

df_xo = pd.DataFrame(xo_records)

BIN_WIDTH = 5.0
max_kb = np.ceil(df_seg["End_kb"].max() / BIN_WIDTH) * BIN_WIDTH
bins = np.arange(0, max_kb + BIN_WIDTH, BIN_WIDTH)
bin_mids = (bins[:-1] + bins[1:]) / 2.0

all_counts, _ = np.histogram(df_xo["XO_Coordinate_kb"], bins=bins)
c_a31_a33, _ = np.histogram(df_xo[df_xo["Allele_Pair"] == "A*31 vs A*33"]["XO_Coordinate_kb"], bins=bins)
c_a33_a33, _ = np.histogram(df_xo[df_xo["Allele_Pair"] == "A*33 vs A*33"]["XO_Coordinate_kb"], bins=bins)
c_a31_a31, _ = np.histogram(df_xo[df_xo["Allele_Pair"] == "A*31 vs A*31"]["XO_Coordinate_kb"], bins=bins)

df_hist = pd.DataFrame({
    "Bin_Start_kb": bins[:-1],
    "Bin_End_kb": bins[1:],
    "Bin_Mid_kb": bin_mids,
    "All_1128_Pairs_XO_Count": all_counts,
    "A31_vs_A33_XO_Count": c_a31_a33,
    "A33_vs_A33_XO_Count": c_a33_a33,
    "A31_vs_A31_XO_Count": c_a31_a31
})

# Select non-overlapping top peaks (minimum 25 kb separation between annotated peaks)
sorted_peaks = df_hist.sort_values("All_1128_Pairs_XO_Count", ascending=False)
selected_peaks = []
for _, r in sorted_peaks.iterrows():
    if r["All_1128_Pairs_XO_Count"] <= 0:
        continue
    if all(abs(r["Bin_Mid_kb"] - p["Bin_Mid_kb"]) >= 25.0 for p in selected_peaks):
        selected_peaks.append(r)
    if len(selected_peaks) == 7:
        break

# Sort selected peaks left-to-right so we can alternate vertical heights cleanly if any are within 55 kb
selected_peaks.sort(key=lambda x: x["Bin_Mid_kb"])

fig, (ax1, ax2) = plt.subplots(
    2, 1, figsize=(14.0, 8.2), sharex=True, gridspec_kw={"hspace": 0.24}
)

# Panel A: Combined XO boundary counts
ax1.bar(bin_mids, all_counts, width=BIN_WIDTH * 0.88, color="#2b5c8f", edgecolor="none", alpha=0.92, zorder=2)
ax1.set_ylabel("Crossover Boundary Count\n(All 1,128 Pairs)", fontsize=11, fontweight="bold")
ax1.set_title(
    f"Cohort-Wide Algorithmic Crossover (XO) Boundary Distribution Across 48 MHC Haplotypes (N = {len(df_xo):,} transitions)",
    fontsize=12, fontweight="bold", pad=12
)
ax1.grid(True, linestyle=":", alpha=0.5, zorder=1)
ax1.set_xlim(0, max_kb)

ymax1 = all_counts.max() * 1.28
ax1.set_ylim(0, ymax1)

prev_x = -999
stagger_up = False
for r in selected_peaks:
    x_pos = r["Bin_Mid_kb"]
    y_val = r["All_1128_Pairs_XO_Count"]
    if x_pos - prev_x < 60.0:
        stagger_up = not stagger_up
    else:
        stagger_up = False

    y_text = y_val + (ymax1 * 0.11 if stagger_up else ymax1 * 0.025)
    ax1.annotate(
        f"{r['Bin_Start_kb']:.0f}-{r['Bin_End_kb']:.0f} kb\n(n={int(y_val)})",
        xy=(x_pos, y_val),
        xytext=(x_pos, y_text),
        ha="center", va="bottom",
        fontsize=8.5, fontweight="bold", color="#1a365d",
        arrowprops=dict(arrowstyle="-", color="#666666", lw=0.7) if stagger_up else None,
        bbox=dict(boxstyle="round,pad=0.15", facecolor="white", edgecolor="none", alpha=0.8),
        zorder=5
    )
    prev_x = x_pos

# Panel B: Stratified by HLA-A lineage comparison
ax2.bar(bin_mids, c_a31_a33, width=BIN_WIDTH * 0.88, label="HLA-A*31 vs. HLA-A*33 (n=527 pairs)", color="#d95f02", alpha=0.9, zorder=2)
ax2.bar(bin_mids, c_a33_a33, width=BIN_WIDTH * 0.88, bottom=c_a31_a33, label="HLA-A*33 vs. HLA-A*33 (n=465 pairs)", color="#1b9e77", alpha=0.85, zorder=2)
ax2.bar(bin_mids, c_a31_a31, width=BIN_WIDTH * 0.88, bottom=c_a31_a33 + c_a33_a33, label="HLA-A*31 vs. HLA-A*31 (n=136 pairs)", color="#7570b3", alpha=0.85, zorder=2)

ax2.set_ylabel("Crossover Boundary Count\n(By Lineage Comparison)", fontsize=11, fontweight="bold")
ax2.grid(True, linestyle=":", alpha=0.5, zorder=1)
ax2.legend(loc="upper right", fontsize=10, frameon=True)

ymax2 = (c_a31_a33 + c_a33_a33 + c_a31_a31).max() * 1.12
ax2.set_ylim(0, ymax2)

# Overlay HLA-F to HLA-E gene landmarks across both panels and label along bottom x-axis
for g_kb, g_sym in GENE_LANDMARKS_F_TO_E:
    ax1.axvline(g_kb, color="#555555", linestyle=":", linewidth=0.8, alpha=0.55, zorder=1)
    ax2.axvline(g_kb, color="#555555", linestyle=":", linewidth=0.8, alpha=0.55, zorder=1)
    ax2.text(
        g_kb, -ymax2 * 0.085, g_sym,
        fontsize=9.5, fontweight="bold", color="#111111", ha="center", va="top", clip_on=False
    )

ax2.set_xlabel(
    "Reference Haplotype Coordinate (kb, HLA-F to HLA-E) and Gene Landmarks",
    fontsize=11.5, fontweight="bold", labelpad=24
)

plt.subplots_adjust(top=0.93, bottom=0.11, left=0.075, right=0.98)

out_png = "results/Cohort_48_XO_Boundary_Hotspots.png"
plt.savefig(out_png, dpi=300)
plt.close()
print(f"Saved updated 300 DPI hotspot histogram: {out_png}")
