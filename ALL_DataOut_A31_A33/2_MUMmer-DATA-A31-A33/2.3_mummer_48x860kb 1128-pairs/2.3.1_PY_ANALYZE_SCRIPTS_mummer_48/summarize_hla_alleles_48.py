import os
import re
import numpy as np
import pandas as pd

xlsx_path = "results/ALL_1128_Calibrated_Changepoints_and_Denominators.xlsx"
if not os.path.exists(xlsx_path):
    raise FileNotFoundError(f"Could not find {xlsx_path}. Make sure analyze_changepoints_48_calibrated.py finished.")

df_sum = pd.read_excel(xlsx_path, sheet_name="Pair_Summary")

def extract_hla_a(seq_name):
    """Extract HLA-A allele token (e.g., A31, A33, A01, A02, A24) from filename"""
    # Matches tokens like _A31_, _A01_, _A33_, or _A1_ -> normalized to A01
    m = re.search(r"(?:^|_)A(\d{1,2})(?:_|\.|$)", seq_name)
    if m:
        num = m.group(1).zfill(2)
        return f"A*{num}"
    return "Unknown"

df_sum["Allele_1"] = df_sum["Seq1"].apply(extract_hla_a)
df_sum["Allele_2"] = df_sum["Seq2"].apply(extract_hla_a)

# Create canonical sorted allele pair label (e.g., A*31 vs A*33 regardless of order)
def make_allele_pair(a1, a2):
    pair_sorted = sorted([a1, a2])
    return f"{pair_sorted[0]} vs {pair_sorted[1]}"

df_sum["Allele_Pair"] = [make_allele_pair(a1, a2) for a1, a2 in zip(df_sum["Allele_1"], df_sum["Allele_2"])]

# 1. Extract all A*31 vs A*33 pairs
df_a31_a33 = df_sum[df_sum["Allele_Pair"] == "A*31 vs A*33"].copy()
df_a31_a33 = df_a31_a33.sort_values(by="Longest_Conserved_Segment_kb", ascending=False)

# Summary stats specifically for A*31 vs A*33
a31_a33_stats = pd.DataFrame([{
    "Comparison_Group": "All HLA-A*31 vs HLA-A*33 Pairs",
    "Num_Pairs": len(df_a31_a33),
    "Longest_Seg_Mean_kb": round(df_a31_a33["Longest_Conserved_Segment_kb"].mean(), 1) if len(df_a31_a33) else np.nan,
    "Longest_Seg_SD_kb": round(df_a31_a33["Longest_Conserved_Segment_kb"].std(), 1) if len(df_a31_a33) else np.nan,
    "Longest_Seg_Median_kb": round(df_a31_a33["Longest_Conserved_Segment_kb"].median(), 1) if len(df_a31_a33) else np.nan,
    "Longest_Seg_Min_kb": round(df_a31_a33["Longest_Conserved_Segment_kb"].min(), 1) if len(df_a31_a33) else np.nan,
    "Longest_Seg_Max_kb": round(df_a31_a33["Longest_Conserved_Segment_kb"].max(), 1) if len(df_a31_a33) else np.nan,
    "Total_Conserved_Mean_kb": round(df_a31_a33["Total_Conserved_Segment_kb"].mean(), 1) if len(df_a31_a33) else np.nan,
    "Total_Conserved_Median_kb": round(df_a31_a33["Total_Conserved_Segment_kb"].median(), 1) if len(df_a31_a33) else np.nan,
    "Mean_SNPs_per_aligned_kb": round(df_a31_a33["Mean_SNPs_per_aligned_kb"].mean(), 2) if len(df_a31_a33) else np.nan,
}])

# 2. Summary breakdown across ALL HLA-A allele-group pairs in the 48-haplotype dataset
group_rows = []
for ap, grp in df_sum.groupby("Allele_Pair"):
    q25, q75 = np.percentile(grp["Longest_Conserved_Segment_kb"], [25, 75])
    group_rows.append({
        "Allele_Group_Comparison": ap,
        "Num_Pairs": len(grp),
        "Longest_Seg_Mean_kb": round(grp["Longest_Conserved_Segment_kb"].mean(), 1),
        "Longest_Seg_SD_kb": round(grp["Longest_Conserved_Segment_kb"].std(), 1) if len(grp) > 1 else 0.0,
        "Longest_Seg_Median_kb": round(grp["Longest_Conserved_Segment_kb"].median(), 1),
        "Longest_Seg_IQR_kb": f"{q25:.1f}-{q75:.1f}",
        "Longest_Seg_Range_kb": f"{grp['Longest_Conserved_Segment_kb'].min():.1f}-{grp['Longest_Conserved_Segment_kb'].max():.1f}",
        "Total_Conserved_Mean_kb": round(grp["Total_Conserved_Segment_kb"].mean(), 1),
        "Total_Conserved_Median_kb": round(grp["Total_Conserved_Segment_kb"].median(), 1),
        "Mean_SNPs_per_aligned_kb": round(grp["Mean_SNPs_per_aligned_kb"].mean(), 2)
    })

df_groups = pd.DataFrame(group_rows).sort_values(by=["Longest_Seg_Median_kb", "Num_Pairs"], ascending=[False, False])

# Also summarize individual haplotype counts per HLA-A allele in the 48-sequence set
seq_alleles = pd.concat([
    df_sum[["Seq1", "Allele_1"]].rename(columns={"Seq1": "Haplotype", "Allele_1": "HLA_A_Allele"}),
    df_sum[["Seq2", "Allele_2"]].rename(columns={"Seq2": "Haplotype", "Allele_2": "HLA_A_Allele"})
]).drop_duplicates().sort_values(["HLA_A_Allele", "Haplotype"])

allele_counts = seq_alleles["HLA_A_Allele"].value_counts().reset_index()
allele_counts.columns = ["HLA_A_Allele", "Haplotype_Count"]

out_xlsx = "results/HLA_Allele_Group_Conserved_Segments_Summary.xlsx"
with pd.ExcelWriter(out_xlsx, engine="openpyxl") as writer:
    a31_a33_stats.to_excel(writer, sheet_name="A31_vs_A33_Overview", index=False)
    df_a31_a33.to_excel(writer, sheet_name="A31_vs_A33_All_Pairs", index=False)
    df_groups.to_excel(writer, sheet_name="All_HLA_A_Group_Summary", index=False)
    allele_counts.to_excel(writer, sheet_name="Cohort_Allele_Counts", index=False)

print("=== COHORT HLA-A ALLELE COUNTS (N=48) ===")
print(allele_counts.to_string(index=False))

print("\n=== HLA-A*31 vs HLA-A*33 OVERVIEW ===")
print(a31_a33_stats.to_string(index=False))

print("\n=== TOP 15 HLA-A ALLELE GROUP COMPARISONS (BY MEDIAN LONGEST CONSERVED SEGMENT) ===")
print(df_groups.head(15).to_string(index=False))
print(f"\nSaved full workbook to: {out_xlsx}")
