import os
import glob
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

N_PERMUTATIONS = 10000
SEQ_LEN_BP = 500000

# 1. Locate the RepeatMasker Excel file on Desktop
rm_matches = sorted(glob.glob(os.path.expanduser("~/Desktop/*RM2_1_A31_HG02011.1_500kb*.xlsx")))
if not rm_matches:
    raise FileNotFoundError("Could not find b.RM2_1_A31_HG02011.1_500kb...xlsx on Desktop.")
rm_xlsx = rm_matches[0]
print(f"Loading RepeatMasker Excel table: {rm_xlsx}")

df_rm_raw = pd.read_excel(rm_xlsx)

rm_intervals = []
for _, row in df_rm_raw.iterrows():
    try:
        s = int(float(row.iloc[5]))
        e = int(float(row.iloc[6]))
        rclass_full = str(row.iloc[10]).strip()
        if pd.isna(row.iloc[10]) or rclass_full in ("nan", "", "class/family"):
            continue
        rclass_major = rclass_full.split("/")[0].replace("?", "")
        rm_intervals.append((min(s, e), max(s, e), rclass_major))
    except (ValueError, TypeError):
        continue

print(f"Parsed {len(rm_intervals):,} RepeatMasker intervals in 0-500 kb.")

# 2. Load all 48-haplotype calibrated segments
seg_xlsx = "results/ALL_1128_Calibrated_Changepoints_and_Denominators.xlsx"
df_seg = pd.read_excel(seg_xlsx, sheet_name="All_Calibrated_Segments")

# Check which Seq1 anchors have the most pairs (note: in all-vs-all combinations, the 1st sorted FASTA has 47 Seq1 pairs)
seq1_counts = df_seg.groupby("Seq1")["Pair"].nunique().sort_values(ascending=False)
print("\nTop Seq1 coordinate-anchored haplotypes in mhc_48_mummer:")
print(seq1_counts.head(5).to_string())

# Prefer HG02011 if present as Seq1, otherwise use the primary Seq1 anchor (47 pairs)
hg_seq1 = [s for s in seq1_counts.index if "HG02011" in str(s)]
anchor_seq1 = hg_seq1[0] if hg_seq1 else seq1_counts.index[0]
df_anchor = df_seg[df_seg["Seq1"] == anchor_seq1].copy()
n_pairs = df_anchor["Pair"].nunique()
print(f"\nUsing Seq1 coordinate anchor: '{anchor_seq1}' ({n_pairs} anchored pairs)")

# Note: Full-length ~860 kb MHC sequences start ~18.5 kb telomeric to the 500 kb sub-extract (1_HG02011.1_500kb).
# Check whether anchor_seq1 is ~860 kb (full length) or ~500 kb so coordinates align cleanly to the RepeatMasker table!
max_coord_kb = df_anchor["End_kb"].max()
offset_bp = 18500 if max_coord_kb > 600 else 0
if offset_bp > 0:
    print(f"Full-length (~{max_coord_kb:.0f} kb) anchor detected; shifting coordinates by -{offset_bp/1000:.1f} kb to align with the 500 kb RepeatMasker extract.")

xo_bp_list = []
for pair, grp in df_anchor.groupby("Pair", sort=False):
    grp = grp.sort_values("Segment_Num").reset_index(drop=True)
    for i in range(len(grp) - 1):
        c1 = grp.loc[i, "Classification"]
        c2 = grp.loc[i + 1, "Classification"]
        if {c1, c2} == {"Conserved_LowSNP", "Divergent_or_ModerateSNP"}:
            xo_bp = int(round(float(grp.loc[i + 1, "Start_kb"]) * 1000)) - offset_bp
            if 1 <= xo_bp <= SEQ_LEN_BP:
                xo_bp_list.append(xo_bp)

xo_positions = np.array(xo_bp_list, dtype=int)
unique_xo_positions = np.unique(xo_positions)
print(f"Extracted {len(xo_positions)} algorithmic XO transitions ({len(unique_xo_positions)} unique coordinates) within 0-500 kb across {n_pairs} pairs.")

if len(xo_positions) == 0:
    raise RuntimeError("No XO transitions found in 0-500 kb for this anchor.")

# 3. Run circular-shift permutation tests for both +/-100 bp and +/-500 bp windows
rng = np.random.default_rng(42)

def run_window_test(flank_bp, intervals, positions, seq_len=SEQ_LEN_BP, n_perm=N_PERMUTATIONS):
    mask = np.zeros(seq_len + 1, dtype=bool)
    for s, e, _ in intervals:
        s_pad = max(1, s - flank_bp)
        e_pad = min(seq_len, e + flank_bp)
        mask[s_pad:e_pad + 1] = True

    cov_pct = (mask.sum() / seq_len) * 100.0
    obs_hits = int(mask[positions].sum())
    shifts = rng.integers(1, seq_len, size=n_perm)
    null_hits = np.empty(n_perm, dtype=int)
    for idx, sh in enumerate(shifts):
        shifted = ((positions - 1 + sh) % seq_len) + 1
        null_hits[idx] = int(mask[shifted].sum())

    m_null = float(np.mean(null_hits))
    sd_null = float(np.std(null_hits))
    fold = obs_hits / m_null if m_null > 0 else np.nan
    z = (obs_hits - m_null) / sd_null if sd_null > 0 else np.nan
    p_val = (int(np.sum(null_hits >= obs_hits)) + 1) / (n_perm + 1)

    return {
        "Window": f"+/-{flank_bp} bp",
        "Mask_Coverage_Pct": round(cov_pct, 1),
        "Total_XOs": len(positions),
        "Observed_Overlaps": obs_hits,
        "Observed_Pct": round((obs_hits / len(positions)) * 100.0, 1),
        "Null_Mean": round(m_null, 2),
        "Null_SD": round(sd_null, 2),
        "Fold_Enrichment": round(fold, 2),
        "Z_Score": round(z, 2),
        "Empirical_p_value": f"{p_val:.2e}"
    }, null_hits

categories = [
    ("All RepeatMasker Elements", rm_intervals),
    ("Transposable Elements Only (LINE+SINE+LTR+DNA)", [x for x in rm_intervals if x[2] in ("LINE", "SINE", "LTR", "DNA")]),
    ("LINE", [x for x in rm_intervals if x[2] == "LINE"]),
    ("SINE (Alu/MIR)", [x for x in rm_intervals if x[2] == "SINE"]),
    ("LTR (ERV)", [x for x in rm_intervals if x[2] == "LTR"]),
    ("DNA Transposons", [x for x in rm_intervals if x[2] == "DNA"]),
    ("Simple_repeat / Low_complexity", [x for x in rm_intervals if x[2] in ("Simple_repeat", "Low_complexity")]),
]

all_rows = []
plot_data = {}

for flank in 100, 500:
    for cname, ivals in categories:
        if not ivals:
            continue
        res, null_arr = run_window_test(flank, ivals, xo_positions)
        res_full = {"Repeat_Category": cname, "Num_Elements": len(ivals), **res}
        all_rows.append(res_full)
        if cname.startswith("Transposable Elements Only"):
            plot_data[flank] = (res_full, null_arr)

df_out = pd.DataFrame(all_rows)
print("\n=== 47-PAIR REPEATMASKER PERMUTATION COMPARISON (+/-100 bp vs +/-500 bp) ===")
print(df_out.to_string(index=False))

out_xlsx = "results/Anchor_47Pairs_RepeatMasker_Permutation_100vs500bp.xlsx"
df_out.to_excel(out_xlsx, index=False)

fig, axes = plt.subplots(1, 2, figsize=(13.5, 4.6))
for ax, flank, p_let in [(axes[0], 100, "A"), (axes[1], 500, "B")]:
    res, null_arr = plot_data[flank]
    ax.hist(null_arr, bins=30, color="#8da0cb", edgecolor="white", alpha=0.85, label="Circular-Shift Null (10,000 perms)")
    ax.axvline(res["Null_Mean"], color="#333333", linestyle="--", linewidth=1.4, label=f"Null Mean ({res['Null_Mean']:.1f})")
    ax.axvline(res["Observed_Overlaps"], color="#d62728", linestyle="-", linewidth=2.2,
               label=f"Observed ({res['Observed_Overlaps']}/{res['Total_XOs']}; {res['Fold_Enrichment']:.2f}x)")
    ax.set_title(
        f"({p_let}) +/-{flank} bp Window (TE Coverage = {res['Mask_Coverage_Pct']}%)\n"
        f"Fold = {res['Fold_Enrichment']:.2f}x, Z = {res['Z_Score']:.2f}, p = {res['Empirical_p_value']}",
        fontsize=10.5, fontweight="bold"
    )
    ax.set_xlabel(f"XO Transitions Within +/-{flank} bp of TEs ({n_pairs} pairs)", fontsize=9.5, fontweight="bold")
    ax.set_ylabel("Permutation Frequency", fontsize=9.5, fontweight="bold")
    ax.grid(True, linestyle=":", alpha=0.45)
    ax.legend(loc="upper left", fontsize=8.5)

plt.tight_layout()
out_png = "results/Anchor_47Pairs_TE_Permutation_100vs500bp.png"
plt.savefig(out_png, dpi=300)
plt.close()
print(f"\nSaved plot: {out_png}")
print(f"Saved Excel table: {out_xlsx}")
