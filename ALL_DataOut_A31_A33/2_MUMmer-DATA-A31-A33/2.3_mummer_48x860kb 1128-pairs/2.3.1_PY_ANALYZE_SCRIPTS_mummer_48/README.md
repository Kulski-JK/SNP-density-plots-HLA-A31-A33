README.md — 2.3.1_PY_ANALYZE_SCRIPTS_mummer_48

2.3.1_PY_ANALYZE_SCRIPTS_mummer_48


Overview

This directory contains the input pair list (pairs.tsv) and the native Apple Silicon MUMmer4 + Python pipeline used to run all 1,128 pairwise comparisons across 48 complete HLA-F to HLA-E haplotypes, perform vectorized exact \(\ln(1 + x)\) changepoint segmentation, generate 48 × 48 clustered heatmaps, map cohort-wide crossover hotspots, and run RepeatMasker permutation controls.

Input & Script Descriptions

1. pairs.tsv & generate_pairs.py
	• Purpose: generate_pairs.py scans the input FASTA directory and generates pairs.tsv for either all-versus-all unique combinations (python3 generate_pairs.py all; 48 × 47 / 2 = 1,128 pairs) or one-versus-all reference comparisons (python3 generate_pairs.py ref).
2. run_mummer_48.sh
	• Purpose: Batch-executes native MUMmer4 (nucmer --maxmatch -l 100 -c 500, delta-filter -1 -i 90 -l 1000, show-snps -CIlrTH, show-coords -rclTH) across all 1,128 pairs in pairs.tsv and cleans up raw unfiltered .delta intermediates.
	• Outputs: Writes .1to1.delta, .1to1.coords, and .mummer.snps to 2.3.3_work_mummer/.
3. analyze_mummer_48.py
	• Purpose: Bins reciprocal one-to-one substitution differences into 1 kb windows across all 1,128 pairs, identifies unaligned structural breaks (≥ 1 kb) and rolling-window crossover candidates, and builds symmetric 48 × 48 matrices of total substitution differences and cumulative conserved sequence (≤ 2.0 SNPs/kb).
	• Outputs: ALL_1128_MUMmer_Summary.xlsx / .tsv (Table S13), ALL_1128_Pairwise_Matrices.xlsx (Table S12), and individual *_mummer_1kb.tsv files.
4. analyze_changepoints_48.py
	• Purpose: Initial uncalibrated vectorized penalized L2 changepoint segmentation script (pen = 450 on raw normalized densities) with explicit per-bin aligned-base denominator tracking (\(L_{\text{aligned}}\), excluding bins with < 500 bp aligned coverage). Retained for methodological reference prior to \(\ln(1 + x)\) variance stabilization.
5. analyze_changepoints_48_calibrated.py
	• Purpose: Final vectorized exact penalized least-squares Optimal Partitioning script (β = 1.8, minimum segment length = 8 kb) applied to variance-stabilized \(\ln(1 + x)\) coverage-normalized SNP densities across all 1,128 pairs. Back-calculates segment means on the original scale, classifies conserved low-divergence modules (≤ 0.50 SNPs per 1,000 aligned bp) and structural breaks (> 50% unaligned bins), and exports the symmetric 48 × 48 longest conserved segment matrix.
	• Outputs: ALL_1128_Calibrated_Changepoints_and_Denominators.xlsx / .tsv and Matrix_48x48_Longest_Calibrated_Segment_kb.xlsx (Table S11).
6. summarize_hla_alleles_48.py
	• Purpose: Parses HLA-A allelic designations (A*31, A*33) from sequence headers and compiles cohort-wide descriptive statistics (mean, SD, median, IQR, range) across all HLA-A*31 vs. HLA-A*33 (n = 527), HLA-A*33 vs. HLA-A*33 (n = 465), and HLA-A*31 vs. HLA-A*31 (n = 136) comparisons.
	• Output: HLA_Allele_Group_Conserved_Segments_Summary.xlsx (Table S14).
7. plot_longest_segment_heatmap.py
	• Purpose: Performs average-linkage (UPGMA) hierarchical clustering (scipy.cluster.hierarchy) on Matrix_48x48_Longest_Calibrated_Segment_kb.xlsx (converting similarity \(S_{ij}\) to distance \(D_{ij} = \max(S) - S_{ij}\)) and renders the 300 DPI cohort heatmap (Figure 8).
	• Output: Heatmap_48x48_Longest_Calibrated_Segment_kb.png.
8. plot_48_heatmaps.py
	• Purpose: Performs UPGMA hierarchical clustering and renders 300 DPI heatmaps for cumulative conserved sequence (Heatmap_48x48_Shared_LowSNP_kb.png) and total pairwise substitution counts (Heatmap_48x48_Total_SNPs.png) from ALL_1128_Pairwise_Matrices.xlsx.
9. plot_cohort_xo_histogram.py
	• Purpose: Extracts all algorithmic crossover transitions between conserved (≤ 0.50 SNPs/aligned kb) and divergent blocks across all 1,128 comparisons, bins them into 5 kb intervals across HLA-F to HLA-E, overlays gene landmarks (F to E), and plots both combined and lineage-stratified hotspot histograms.
	• Outputs: Cohort_48_XO_Hotspot_Counts_5kb.xlsx (Table S15) and Cohort_48_XO_Boundary_Hotspots.png.
10. run_rmsk_permutation_47pairs.py
	• Purpose: Executes 10,000 circular-shift permutations across the 500 kb HLA-A*31 α-block interval annotated with RepeatMasker (v4.1.8) to evaluate co-localization of the 182 algorithmic crossover transitions from 47 anchored comparisons within ±100 bp and ±500 bp repeat-padding windows.
	• Outputs: Anchor_47Pairs_RepeatMasker_Permutation_100vs500bp.xlsx (Table S8) and Anchor_47Pairs_TE_Permutation_100vs500bp.png.

Software Requirements

• MUMmer4 (nucmer, delta-filter, show-snps, show-coords)
• RepeatMasker (v4.1.8; for repeat annotation input)
• Python 3 with NumPy, pandas, SciPy, Matplotlib, and openpyxl
