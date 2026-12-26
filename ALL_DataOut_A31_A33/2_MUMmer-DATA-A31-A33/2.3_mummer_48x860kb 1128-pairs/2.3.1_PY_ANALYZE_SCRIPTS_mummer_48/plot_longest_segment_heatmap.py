import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.cluster.hierarchy import linkage, leaves_list
from scipy.spatial.distance import squareform

mat_path = "results/Matrix_48x48_Longest_Calibrated_Segment_kb.xlsx"
sum_path = "results/ALL_1128_MUMmer_Summary.xlsx"

if not os.path.exists(mat_path):
    raise FileNotFoundError(f"Could not find {mat_path}. Make sure analyze_changepoints_48_calibrated.py finished.")

df_mat = pd.read_excel(mat_path, index_col=0).astype(float)

# Set diagonal to each sequence's full length in kb
if os.path.exists(sum_path):
    df_sum = pd.read_excel(sum_path)
    len_map = dict(zip(df_sum["Seq1"], df_sum["Seq1_Length_bp"] / 1000.0))
    for seq in df_mat.index:
        df_mat.loc[seq, seq] = round(len_map.get(seq, df_mat.max().max()), 1)
else:
    np.fill_diagonal(df_mat.values, df_mat.max().max())

vals = df_mat.values.astype(float)
vals = (vals + vals.T) / 2.0

# Convert similarity (longest shared segment in kb) to distance for UPGMA clustering
max_v = np.max(vals)
dist_mat = np.maximum(0.0, max_v - vals)
np.fill_diagonal(dist_mat, 0.0)

condensed = squareform(dist_mat, checks=False)
Z = linkage(condensed, method="average")
order = leaves_list(Z)

ordered_labels = [df_mat.index[i] for i in order]
ordered_vals = vals[np.ix_(order, order)]

fig, ax = plt.subplots(figsize=(14, 12.5))
im = ax.imshow(ordered_vals, cmap="YlGnBu", aspect="equal", interpolation="nearest")

ax.set_xticks(np.arange(len(ordered_labels)))
ax.set_yticks(np.arange(len(ordered_labels)))
ax.set_xticklabels(ordered_labels, rotation=90, fontsize=7.5)
ax.set_yticklabels(ordered_labels, fontsize=7.5)

ax.set_xticks(np.arange(-0.5, len(ordered_labels), 1), minor=True)
ax.set_yticks(np.arange(-0.5, len(ordered_labels), 1), minor=True)
ax.grid(which="minor", color="white", linestyle="-", linewidth=0.35, alpha=0.5)
ax.tick_params(which="minor", bottom=False, left=False)

cbar = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
cbar.set_label("Longest Contiguous Conserved Segment (kb, <=0.50 SNPs/aligned kb)", fontsize=10, fontweight="bold")

ax.set_title("48 MHC Haplotypes (HLA-F to HLA-E): Longest Algorithmic Conserved Module (kb)", fontsize=11.5, fontweight="bold", pad=14)
plt.tight_layout()

out_png = "results/Heatmap_48x48_Longest_Calibrated_Segment_kb.png"
plt.savefig(out_png, dpi=300)
plt.close()
print(f"Saved 300 DPI heatmap: {out_png}")
