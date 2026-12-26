import pandas as pd
import numpy as np
from scipy.stats import pearsonr, spearmanr
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

DIR = "1_A31_HG02011.1_vs_11_A01_HG00096.2"
ALL4_FILE = f"{DIR}/snps_per_kb_all4_methods.tsv"
RAW_COORDS = f"{DIR}/raw_coords.tsv"
FILT_COORDS = f"{DIR}/filt_coords.tsv"
STRICT_COORDS = f"{DIR}/strict_coords.tsv"
XMFA_FILE = "work_mauve/1_A31_HG02011.1_500kb_vs_11_A1_HG00096.2_500kb.xmfa"

OUT_PNG = f"{DIR}/Supp_Fig_MUMmer_vs_Mauve_1_A31_vs_11_A01.png"
OUT_PDF = f"{DIR}/Supp_Fig_MUMmer_vs_Mauve_1_A31_vs_11_A01.pdf"

df = pd.read_csv(ALL4_FILE, sep="\t")
x_kb = df["bin_kb"] + 0.5

def get_covered_bins(coords_path, skiprows=4, n_bins=500):
    covered = np.zeros(n_bins, dtype=bool)
    coords = pd.read_csv(coords_path, sep="\t", skiprows=skiprows, header=None)
    for _, row in coords.iterrows():
        s_bin = max(0, (int(row[0]) - 1) // 1000)
        e_bin = min(n_bins - 1, (int(row[1]) - 1) // 1000)
        covered[s_bin : e_bin + 1] = True
    return covered

def get_mauve_cov(xmfa_path, n_bins=500):
    mauve_cov = np.zeros(n_bins, dtype=bool)
    blocks, current_block, current_seq_idx = [], {}, None
    with open(xmfa_path, "r") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            if line == "=":
                if current_block:
                    blocks.append(current_block)
                    current_block = {}
                current_seq_idx = None
            elif line.startswith(">"):
                header_part = line[1:].strip().split()[0]
                seq_idx = int(header_part.split(":")[0])
                start_bp, end_bp = map(int, header_part.split(":")[1].split("-"))
                strand = line.split()[2]
                current_seq_idx = seq_idx
                current_block[seq_idx] = {"start": start_bp, "end": end_bp, "strand": strand, "seq": []}
            elif current_seq_idx is not None:
                current_block[current_seq_idx]["seq"].append(line)
    if current_block:
        blocks.append(current_block)
    for blk in blocks:
        if 1 not in blk or 2 not in blk or (blk[1]["start"] == 0 and blk[1]["end"] == 0):
            continue
        seq1, seq2 = "".join(blk[1]["seq"]).upper(), "".join(blk[2]["seq"]).upper()
        ref_pos = blk[1]["start"] if blk[1]["strand"] == "+" else blk[1]["end"]
        step = 1 if blk[1]["strand"] == "+" else -1
        for b1, b2 in zip(seq1, seq2):
            if b1 != "-":
                bin_idx = (ref_pos - 1) // 1000
                if 0 <= bin_idx < n_bins and b2 != "-":
                    mauve_cov[bin_idx] = True
                ref_pos += step
    return mauve_cov

raw_cov = get_covered_bins(RAW_COORDS, skiprows=4)
filt_cov = get_covered_bins(FILT_COORDS, skiprows=4)
strict_cov = get_covered_bins(STRICT_COORDS, skiprows=0)
mauve_cov = get_mauve_cov(XMFA_FILE)

# Compute Pearson r and Spearman rho vs progressiveMauve
tracks = [
    ("A. Unfiltered nucmer", "raw_snps_per_kb", raw_cov),
    ("B. Default 1-to-1 nucmer", "filt_snps_per_kb", filt_cov),
    ("C. Strict 1-to-1 nucmer", "strict_snps_per_kb", strict_cov),
]

stats = {}
print("\n=== Correlation with progressiveMauve (SNPs/kb across 1 kb bins) ===")
for name, col, cov in tracks:
    # 1. All 500 bins
    r_all, p_r_all = pearsonr(df[col], df["mauve_snps_per_kb"])
    rho_all, p_rho_all = spearmanr(df[col], df["mauve_snps_per_kb"])
    
    # 2. Shared aligned bins (both Mauve and MUMmer track aligned)
    shared = cov & mauve_cov
    r_sh, p_r_sh = pearsonr(df.loc[shared, col], df.loc[shared, "mauve_snps_per_kb"])
    rho_sh, p_rho_sh = spearmanr(df.loc[shared, col], df.loc[shared, "mauve_snps_per_kb"])
    
    stats[col] = (r_all, rho_all, r_sh, rho_sh, int(shared.sum()))
    print(f"{name}:")
    print(f"  All 500 bins:           Pearson r = {r_all:.4f} (p={p_r_all:.2e}), Spearman rho = {rho_all:.4f} (p={p_rho_all:.2e})")
    print(f"  Shared aligned (n={shared.sum()}): Pearson r = {r_sh:.4f} (p={p_r_sh:.2e}), Spearman rho = {rho_sh:.4f} (p={p_rho_sh:.2e})")
print("==================================================================\n")

# Plot 5-Panel Figure with Correlation Annotations
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 9.5,
    "axes.linewidth": 1.0
})

fig, (ax1, ax2, ax3, ax4, ax_cov) = plt.subplots(
    5, 1, figsize=(11.5, 10.0), sharex=True,
    gridspec_kw={"height_ratios": [2.6, 2.6, 2.6, 2.6, 1.35], "hspace": 0.22}
)

rA, rhoA, rA_s, rhoA_s, nA = stats["raw_snps_per_kb"]
rB, rhoB, rB_s, rhoB_s, nB = stats["filt_snps_per_kb"]
rC, rhoC, rC_s, rhoC_s, nC = stats["strict_snps_per_kb"]

# Panel A
ax1.fill_between(x_kb, df["raw_snps_per_kb"], color="#d95f02", alpha=0.35, step="mid")
ax1.plot(x_kb, df["raw_snps_per_kb"], color="#d95f02", linewidth=1.0, drawstyle="steps-mid",
         label=f"A. Default nucmer (unfiltered .delta) | vs. Mauve: r = {rA:.3f}, rho = {rhoA:.3f}")
ax1.set_title("Comparison of MUMmer4 Alignment Regimes vs. progressiveMauve (1_A31 vs. 11_A01, 500 kb)",
              fontsize=11.5, fontweight="bold", pad=10)

# Panel B
ax2.fill_between(x_kb, df["filt_snps_per_kb"], color="#1b9e77", alpha=0.35, step="mid")
ax2.plot(x_kb, df["filt_snps_per_kb"], color="#1b9e77", linewidth=1.0, drawstyle="steps-mid",
         label=f"B. Default nucmer + delta-filter -1 | vs. Mauve: r = {rB:.3f}, rho = {rhoB:.3f}")

# Panel C
ax3.fill_between(x_kb, df["strict_snps_per_kb"], color="#7570b3", alpha=0.35, step="mid")
ax3.plot(x_kb, df["strict_snps_per_kb"], color="#7570b3", linewidth=1.0, drawstyle="steps-mid",
         label=f"C. Strict nucmer (-l 100 -c 500) + delta-filter (-i 90 -l 1000) | vs. Mauve: r = {rC:.3f}, rho = {rhoC:.3f}")

# Panel D
ax4.fill_between(x_kb, df["mauve_snps_per_kb"], color="#e7298a", alpha=0.35, step="mid")
ax4.plot(x_kb, df["mauve_snps_per_kb"], color="#e7298a", linewidth=1.0, drawstyle="steps-mid",
         label="D. progressiveMauve (.xmfa LCBs): reference baseline (retains HLA-A without paralog inflation)")

for ax in (ax1, ax2, ax3, ax4):
    ax.set_ylabel("SNPs / kb", fontsize=9.5, fontweight="bold")
    ax.legend(loc="upper right", fontsize=8.3, frameon=True, facecolor="white", framealpha=0.92)
    ax.grid(axis="y", linestyle="--", alpha=0.35)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

for ax in (ax1, ax2, ax3, ax4, ax_cov):
    ax.axvspan(208, 230, color="#377eb8", alpha=0.14, lw=0)
    ax.axvspan(270, 317, color="#ff7f00", alpha=0.16, lw=0)

ymax1 = ax1.get_ylim()[1]
ax1.text(219, ymax1 * 0.90, "HLA-A\n(208-230 kb)", ha="center", va="top",
         fontsize=8.3, fontweight="bold", color="#1f4e78")
ax1.text(293.5, ymax1 * 0.90, "Genuine Deletion\n(270-317 kb; ~65 kb)", ha="center", va="top",
         fontsize=8.3, fontweight="bold", color="#a63603")

# Panel E: Alignment Coverage Tracks
for i in range(500):
    if raw_cov[i]:
        ax_cov.add_patch(mpatches.Rectangle((i, 0.76), 1, 0.19, color="#d95f02", lw=0))
    if filt_cov[i]:
        ax_cov.add_patch(mpatches.Rectangle((i, 0.52), 1, 0.19, color="#1b9e77", lw=0))
    if strict_cov[i]:
        ax_cov.add_patch(mpatches.Rectangle((i, 0.28), 1, 0.19, color="#7570b3", lw=0))
    if mauve_cov[i]:
        ax_cov.add_patch(mpatches.Rectangle((i, 0.04), 1, 0.19, color="#e7298a", lw=0))

ax_cov.set_ylim(0, 1)
ax_cov.set_yticks([0.135, 0.375, 0.615, 0.855])
ax_cov.set_yticklabels(["D. Mauve", "C. Strict 1-to-1", "B. Default 1-to-1", "A. Unfiltered"], fontsize=8.2, fontweight="bold")
ax_cov.set_xlabel("Position along 1_A31_HG02011.1 reference interval (kb)", fontsize=10.5, fontweight="bold")
ax_cov.set_xlim(0, 500)
ax_cov.spines["top"].set_visible(False)
ax_cov.spines["right"].set_visible(False)

hla_patch = mpatches.Patch(color="#377eb8", alpha=0.25, label="HLA-A (208-230 kb; lost in C, retained in A, B, D)")
del_patch = mpatches.Patch(color="#ff7f00", alpha=0.25, label="Genuine deletion (270-317 kb; ~65 kb structural indel)")
ax_cov.legend(handles=[hla_patch, del_patch], loc="upper left", ncol=2, fontsize=8.0, frameon=True, facecolor="white")

plt.tight_layout()
plt.savefig(OUT_PNG, dpi=300, bbox_inches="tight")
plt.savefig(OUT_PDF, bbox_inches="tight")
print(f"Updated figure saved:\n  {OUT_PNG}\n  {OUT_PDF}")
