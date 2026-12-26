import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.cluster.hierarchy import linkage, leaves_list
from scipy.spatial.distance import squareform

excel_path = "results/ALL_1128_Pairwise_Matrices.xlsx"
summary_path = "results/ALL_1128_MUMmer_Summary.xlsx"

if not os.path.exists(excel_path):
    raise FileNotFoundError(f"Could not find {excel_path}. Make sure you are in ~/Desktop/mhc_48_mummer.")

mat_shared = pd.read_excel(excel_path, sheet_name="Shared_LowSNP_kb_Matrix", index_col=0).astype(float)
mat_snps = pd.read_excel(excel_path, sheet_name="Total_SNPs_Matrix", index_col=0).astype(float)

# Set diagonal of Shared_LowSNP_kb to each sequence's full length in kb (from summary table)
if os.path.exists(summary_path):
    df_sum = pd.read_excel(summary_path)
    len_map = dict(zip(df_sum["Seq1"], df_sum["Seq1_Length_bp"] / 1000.0))
    for seq in mat_shared.index:
        mat_shared.loc[seq, seq] = round(len_map.get(seq, mat_shared.max().max()), 1)
else:
    np.fill_diagonal(mat_shared.values, mat_shared.max().max())

np.fill_diagonal(mat_snps.values, 0)

def plot_clustered_heatmap(df_mat, title, cbar_label, cmap, out_png, use_distance_from_sim=False):
    vals = df_mat.values.astype(float)
    # Ensure exact symmetry
    vals = (vals + vals.T) / 2.0

    if use_distance_from_sim:
        max_v = np.max(vals)
        dist_mat = np.maximum(0.0, max_v - vals)
        np.fill_diagonal(dist_mat, 0.0)
    else:
        dist_mat = vals.copy()
        np.fill_diagonal(dist_mat, 0.0)

    # Hierarchical clustering (average linkage / UPGMA)
    condensed = squareform(dist_mat, checks=False)
    Z = linkage(condensed, method="average")
    order = leaves_list(Z)

    ordered_labels = [df_mat.index[i] for i in order]
    ordered_vals = vals[np.ix_(order, order)]

    fig, ax = plt.subplots(figsize=(14, 12.5))
    im = ax.imshow(ordered_vals, cmap=cmap, aspect="equal", interpolation="nearest")

    ax.set_xticks(np.arange(len(ordered_labels)))
    ax.set_yticks(np.arange(len(ordered_labels)))
    ax.set_xticklabels(ordered_labels, rotation=90, fontsize=7.5)
    ax.set_yticklabels(ordered_labels, fontsize=7.5)

    # Subtle grid lines between cells
    ax.set_xticks(np.arange(-0.5, len(ordered_labels), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(ordered_labels), 1), minor=True)
    ax.grid(which="minor", color="white", linestyle="-", linewidth=0.35, alpha=0.5)
    ax.tick_params(which="minor", bottom=False, left=False)

    cbar = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
    cbar.set_label(cbar_label, fontsize=10, fontweight="bold")

    ax.set_title(title, fontsize=12, fontweight="bold", pad=14)
    plt.tight_layout()
    plt.savefig(out_png, dpi=300)
    plt.close()
    print(f"Saved: {out_png}")

# 1. Heatmap of Shared Low-SNP Sequence ( highlights conserved modular blockskb) 
plot_clustered_heatmap(
    mat_shared,
    title="48 MHC Haplotypes (HLA-F to HLA-E): Shared Low-SNP Sequence (kb, <=2 SNPs/kb)",
    cbar_label="Shared Conserved Sequence (kb)",
    cmap="YlGnBu",
    out_png="results/Heatmap_48x48_Shared_LowSNP_kb.png",
    use_distance_from_sim=True
)

# 2. Heatmap of Total Pairwise Substitution SNPs
plot_clustered_heatmap(
    mat_snps,
    title="48 MHC Haplotypes (HLA-F to HLA-E): Pairwise Substitution SNPs (MUMmer4 1-to-1)",
    cbar_label="Total Substitution SNPs",
    cmap="YlOrRd",
    out_png="results/Heatmap_48x48_Total_SNPs.png",
    use_distance_from_sim=False
)
