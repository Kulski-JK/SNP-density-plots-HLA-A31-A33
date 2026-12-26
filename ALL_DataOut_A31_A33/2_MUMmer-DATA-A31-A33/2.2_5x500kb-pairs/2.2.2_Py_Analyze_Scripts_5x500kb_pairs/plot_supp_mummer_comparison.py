import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

DIR = "1_A31_HG02011.1_vs_11_A01_HG00096.2"
COMP_FILE = f"{DIR}/snps_per_kb_comparison.tsv"
RAW_COORDS = f"{DIR}/raw_coords.tsv"
FILT_COORDS = f"{DIR}/filt_coords.tsv"
STRICT_COORDS = f"{DIR}/strict_coords.tsv"
STRICT_SNPS = f"{DIR}/strict_snps.tsv"
OUT_PNG = f"{DIR}/Supp_Fig_MUMmer_3Regimes_1_A31_vs_11_A01.png"
OUT_PDF = f"{DIR}/Supp_Fig_MUMmer_3Regimes_1_A31_vs_11_A01.pdf"

df = pd.read_csv(COMP_FILE, sep="\t")
x_kb = df["bin_kb"] + 0.5

# Load strict SNPs (-CIlrTH has no header lines)
strict_df = pd.read_csv(STRICT_SNPS, sep="\t", header=None)
strict_bins = ((strict_df[0] - 1) // 1000).value_counts().reindex(range(500), fill_value=0)
df["strict_snps_per_kb"] = strict_bins.values

def get_covered_bins(coords_path, skiprows=4, n_bins=500):
    covered = np.zeros(n_bins, dtype=bool)
    coords = pd.read_csv(coords_path, sep="\t", skiprows=skiprows, header=None)
    for _, row in coords.iterrows():
        s_bin = max(0, (int(row[0]) - 1) // 1000)
        e_bin = min(n_bins - 1, (int(row[1]) - 1) // 1000)
        covered[s_bin : e_bin + 1] = True
    return covered

raw_cov = get_covered_bins(RAW_COORDS, skiprows=4)
filt_cov = get_covered_bins(FILT_COORDS, skiprows=4)
strict_cov = get_covered_bins(STRICT_COORDS, skiprows=0)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 9.5,
    "axes.linewidth": 1.0
})

fig, (ax1, ax2, ax3, ax_cov) = plt.subplots(
    4, 1, figsize=(11, 8.2), sharex=True,
    gridspec_kw={"height_ratios": [2.8, 2.8, 2.8, 1.2], "hspace": 0.22}
)

# Panel A: Default nucmer (unfiltered)
ax1.fill_between(x_kb, df["raw_snps_per_kb"], color="#d95f02", alpha=0.35, step="mid")
ax1.plot(x_kb, df["raw_snps_per_kb"], color="#d95f02", linewidth=1.0, drawstyle="steps-mid",
         label="A. Default nucmer (unfiltered .delta): retains HLA-A, inflates paralog/repeat SNPs")
ax1.set_ylabel("SNPs / kb", fontsize=10, fontweight="bold")
ax1.set_title("Sensitivity of MUMmer4 SNP Density to Seeding & Filtering Parameters (1_A31 vs. 11_A01, 500 kb)",
              fontsize=11.5, fontweight="bold", pad=10)

# Panel B: Default nucmer + delta-filter -1
ax2.fill_between(x_kb, df["filt_snps_per_kb"], color="#1b9e77", alpha=0.35, step="mid")
ax2.plot(x_kb, df["filt_snps_per_kb"], color="#1b9e77", linewidth=1.0, drawstyle="steps-mid",
         label="B. Default nucmer + delta-filter -1: retains HLA-A (208-230 kb), removes paralog stacking")
ax2.set_ylabel("SNPs / kb", fontsize=10, fontweight="bold")

# Panel C: Strict retroelement-suppressed pipeline
ax3.fill_between(x_kb, df["strict_snps_per_kb"], color="#7570b3", alpha=0.35, step="mid")
ax3.plot(x_kb, df["strict_snps_per_kb"], color="#7570b3", linewidth=1.0, drawstyle="steps-mid",
         label="C. Strict nucmer (-maxmatch -l 100 -c 500) + delta-filter (-1 -i 90 -l 1000): drops HLA-A (208-230 kb)")
ax3.set_ylabel("SNPs / kb", fontsize=10, fontweight="bold")

for ax in (ax1, ax2, ax3):
    ax.legend(loc="upper right", fontsize=8.5, frameon=True, facecolor="white", framealpha=0.92)
    ax.grid(axis="y", linestyle="--", alpha=0.35)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

for ax in (ax1, ax2, ax3, ax_cov):
    ax.axvspan(208, 230, color="#377eb8", alpha=0.14, lw=0)
    ax.axvspan(270, 317, color="#ff7f00", alpha=0.16, lw=0)

ymax1 = ax1.get_ylim()[1]
ax1.text(219, ymax1 * 0.90, "HLA-A\n(208-230 kb)", ha="center", va="top",
         fontsize=8.5, fontweight="bold", color="#1f4e78")
ax1.text(293.5, ymax1 * 0.90, "Genuine Deletion\n(270-317 kb; ~65 kb)", ha="center", va="top",
         fontsize=8.5, fontweight="bold", color="#a63603")

# Panel D: Alignment Coverage Tracks
for i in range(500):
    if raw_cov[i]:
        ax_cov.add_patch(mpatches.Rectangle((i, 0.70), 1, 0.24, color="#d95f02", lw=0))
    if filt_cov[i]:
        ax_cov.add_patch(mpatches.Rectangle((i, 0.38), 1, 0.24, color="#1b9e77", lw=0))
    if strict_cov[i]:
        ax_cov.add_patch(mpatches.Rectangle((i, 0.06), 1, 0.24, color="#7570b3", lw=0))

ax_cov.set_ylim(0, 1)
ax_cov.set_yticks([0.18, 0.50, 0.82])
ax_cov.set_yticklabels(["C. Strict 1-to-1", "B. Default 1-to-1", "A. Unfiltered"], fontsize=8.5, fontweight="bold")
ax_cov.set_xlabel("Position along 1_A31_HG02011.1 reference interval (kb)", fontsize=10.5, fontweight="bold")
ax_cov.set_xlim(0, 500)
ax_cov.spines["top"].set_visible(False)
ax_cov.spines["right"].set_visible(False)

hla_patch = mpatches.Patch(color="#377eb8", alpha=0.25, label="HLA-A (208-230 kb; retained in A & B, lost in C)")
del_patch = mpatches.Patch(color="#ff7f00", alpha=0.25, label="Genuine deletion (270-317 kb; ~65 kb structural indel)")
ax_cov.legend(handles=[hla_patch, del_patch], loc="upper left", ncol=2, fontsize=8.2, frameon=True, facecolor="white")

plt.tight_layout()
plt.savefig(OUT_PNG, dpi=300, bbox_inches="tight")
plt.savefig(OUT_PDF, bbox_inches="tight")
print(f"Saved 3-regime comparison:\n  {OUT_PNG}\n  {OUT_PDF}")
