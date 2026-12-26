import os
import glob
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

N_PERMUTATIONS = 10000
FLANK_BP = 500        # +/- 500 bp tolerance around 1-kb binned changepoint boundaries
SEQ_LEN_BP = 500000   # 500 kb reference length (1_A31_HG02011.1_500kb)

# 1. Locate the RepeatMasker Excel file on Desktop
rm_matches = sorted(glob.glob(os.path.expanduser("~/Desktop/*RM2_1_A31_HG02011.1_500kb*.xlsx")))
if not rm_matches:
    raise FileNotFoundError("Could not find b.RM2_1_A31_HG02011.1_500kb...xlsx on Desktop.")
rm_xlsx = rm_matches[0]
print(f"Loading RepeatMasker Excel table: {rm_xlsx}")

df_rm_raw = pd.read_excel(rm_xlsx)

# Extract begin (col 5), end (col 6), and class/family (col 10)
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

print(f"Parsed {len(rm_intervals):,} valid RepeatMasker intervals.")

# 2. Load algorithmic changepoint XO coordinates from Calibrated_Changepoints_Summary.xlsx
seg_xlsx = "results/Calibrated_Changepoints_Summary.xlsx"
if not os.path.exists(seg_xlsx):
    raise FileNotFoundError(f"Could not find {seg_xlsx} in {os.getcwd()}")

df_seg = pd.read_excel(seg_xlsx, sheet_name="All_Calibrated_Segments")

xo_bp_list = []
for pair, grp in df_seg.groupby("Pair", sort=False):
    grp = grp.sort_values("Segment_Num").reset_index(drop=True)
    for i in range(len(grp) - 1):
        c1 = grp.loc[i, "Classification"]
        c2 = grp.loc[i + 1, "Classification"]
        if {c1, c2} == {"Conserved_LowSNP", "Divergent_or_ModerateSNP"}:
            xo_bp = int(round(float(grp.loc[i + 1, "Start_kb"]) * 1000))
            if 1 <= xo_bp <= SEQ_LEN_BP:
                xo_bp_list.append(xo_bp)

xo_positions = np.array(xo_bp_list, dtype=int)
unique_xo_positions = np.unique(xo_positions)
print(f"Loaded {len(xo_positions)} algorithmic XO transitions ({len(unique_xo_positions)} unique coordinates) in 0-500 kb.")

# 3. Circular-shift permutation test across repeat categories
rng = np.random.default_rng(42)

def test_category(cat_name, intervals, positions, seq_len=SEQ_LEN_BP, n_perm=N_PERMUTATIONS):
    mask = np.zeros(seq_len + 1, dtype=bool)
    for s, e, _ in intervals:
        s_pad = max(1, s - FLANK_BP)
        e_pad = min(seq_len, e + FLANK_BP)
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
        "Repeat_Category": cat_name,
        "Num_Elements": len(intervals),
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

results_list = []
te_only_null = None
te_only_res = None

for cname, ivals in categories:
    if not ivals:
        continue
    res_dict, null_arr = test_category(cname, ivals, xo_positions)
    results_list.append(res_dict)
    if cname.startswith("Transposable Elements Only"):
        te_only_res = res_dict
        te_only_null = null_arr

df_res = pd.DataFrame(results_list)
print("\n=== REPEATMASKER CIRCULAR-SHIFT PERMUTATION RESULTS (10,000 PERMS, +/-500 bp WINDOW) ===")
print(df_res.to_string(index=False))

out_xlsx = "results/RepeatMasker_XO_Permutation_Summary.xlsx"
df_res.to_excel(out_xlsx, index=False)

# Plot null distribution for Transposable Elements Only
if te_only_res is not None:
    fig, ax = plt.subplots(figsize=(7.5, 4.5))
    ax.hist(te_only_null, bins=25, color="#8da0cb", edgecolor="white", alpha=0.85, label="Circular-Shift Null (10,000 perms)")
    ax.axvline(te_only_res["Null_Mean"], color="#333333", linestyle="--", linewidth=1.4, label=f"Null Mean ({te_only_res['Null_Mean']:.1f})")
    ax.axvline(te_only_res["Observed_Overlaps"], color="#d62728", linestyle="-", linewidth=2.2,
               label=f"Observed ({te_only_res['Observed_Overlaps']}/{te_only_res['Total_XOs']}; {te_only_res['Fold_Enrichment']:.2f}x)")
    ax.set_title(
        f"Algorithmic XO Boundary Overlap with Transposable Elements (1_A*31, 500 kb)\n"
        f"Fold Enrichment = {te_only_res['Fold_Enrichment']:.2f}x, Z = {te_only_res['Z_Score']:.2f}, p = {te_only_res['Empirical_p_value']}",
        fontsize=10.5, fontweight="bold"
    )
    ax.set_xlabel("Number of Algorithmic XO Boundaries Within +/-500 bp of TEs", fontsize=9.5, fontweight="bold")
    ax.set_ylabel("Permutation Frequency", fontsize=9.5, fontweight="bold")
    ax.grid(True, linestyle=":", alpha=0.45)
    ax.legend(loc="upper left", fontsize=8.5)
    plt.tight_layout()
    out_png = "results/RepeatMasker_TE_Permutation_Plot.png"
    plt.savefig(out_png, dpi=300)
    plt.close()
    print(f"\nSaved plot: {out_png}")

print(f"Saved Excel table: {out_xlsx}")
