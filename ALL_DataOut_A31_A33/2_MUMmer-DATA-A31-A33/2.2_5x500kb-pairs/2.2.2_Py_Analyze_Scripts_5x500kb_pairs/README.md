README.md — 2.2.2_Py_Analyze_Scripts_5x500kb_pairs

2.2.2_Py_Analyze_Scripts_5x500kb_pairs


Overview

This folder contains the Bash and Python scripts used to align, analyze, validate, and plot the five focal ~500 kb pangenomic MHC α-block comparisons anchored to 1_A31_HG02011.1_500kb (Figure 7, Figure S4 Panels A–E, and Supplementary TE Permutation Panel A).

Script Descriptions

1. run_pairwise_compare.sh
	• Purpose: Executes global pairwise alignments for all five pairs in 2.2.1_pairs.tsv using native Apple Silicon MUMmer4 (nucmer --maxmatch -l 100 -c 500, delta-filter -1 -i 90 -l 1000, show-snps -CIlrTH, show-coords -rclTH) and command-line progressiveMauve (v2.4.0).
	• Outputs: Writes .1to1.delta, .1to1.coords, and .mummer.snps to 2.2.5_work_mummer/ and .xmfa alignments to 2.2.4_work_mauve/.
2. analyze_pairs.py
	• Purpose: Parses MUMmer4 and progressiveMauve outputs, bins substitution differences into non-overlapping 1 kb windows across 1_HG02011.1, identifies structural breaks (\(\ge 1\text{ kb}\)), computes Pearson (\(r\)) and Spearman (\(\rho \)) correlations, and generates individual 2-panel density/concordance plots.
	• Outputs: ALL_PAIRS_correlation_summary.xlsx / .tsv, *_snp_bins_1kb.xlsx / .tsv, and *_snp_density_and_corr.png.
3. analyze_changepoints_48.py
	• Purpose: Initial uncalibrated penalized L2 dynamic-programming changepoint segmentation script (pen = 450 on raw normalized densities) with explicit per-bin aligned-base denominator tracking (\(L_{\text{aligned}}\), excluding bins with \(< 500\text{ bp}\) aligned coverage). Retained for methodological comparison prior to \(\ln(1 + x)\) variance stabilization.
4. analyze_changepoints_calibrated.py
	• Purpose: Final calibrated changepoint script applying exact penalized least-squares Optimal Partitioning (\(\beta = 1.8\), minimum segment length = 8 kb) to variance-stabilized \(\ln(1 + x)\) coverage-normalized SNP densities. Back-calculates segment means on the original scale, classifies conserved low-divergence modules (\(\le 0.50\text{ SNPs per } 1,000\text{ aligned bp}\)) and structural breaks (\(> 50\%\) unaligned bins), and renders step-function overlays.
	• Outputs: Calibrated_Changepoints_Summary.xlsx, *_denominators_and_bins.tsv, and *_calibrated_changepoints.png (Figure S4 Panels A–E).
5. make_figure7_combined.py
	• Purpose: Stacks the five 1 kb binned progressiveMauve vs. MUMmer4 SNP-density tracks and method concordance scatter plots into a unified 5-panel 300 DPI figure (Figure_7_Combined_Mauve_vs_MUMmer_5Panels.png) with shared top legend and amber structural-indel shading.
6. make_figure7_annotated.py
	• Purpose: Generates the final annotated publication Figure 7 (Figure_7_Annotated_Mauve_vs_MUMmer.png, 300 DPI) by overlaying exact gene landmarks (F, V, P, G, H, T, K, A, W, Y, R, J, PO, T31, T40), crossover labels (XO-1b to XO-4, XO-11, XO-15), red bounding boxes around conserved segments, and the horizontal double-headed red arrow marking the ~65 kb HLA-Y/HLA-R deletion in Panel A.
7. plot_supp_mummer_comparison.py & plot_supp_mummer_vs_mauve.py
	• Purpose: Auxiliary formatting scripts used to export clean supplementary layout panels (2.2.6_Supp_Fig.pdf.plots/) comparing MUMmer4 and progressiveMauve profiles.
8. run_rmsk_permutation.py
	• Purpose: Performs a 10,000-iteration circular-shift permutation test evaluating the overlap of the 14 algorithmic crossover transitions in the five focal comparisons with RepeatMasker (v4.1.8) transposable elements and simple repeats across 1_HG02011.1 (±500 bp padding window).
	• Outputs: RepeatMasker_XO_Permutation_Summary.xlsx and RepeatMasker_TE_Permutation_Plot.png (Supplementary TE Permutation Panel A).

Software Requirements

• MUMmer4 (nucmer, delta-filter, show-snps, show-coords)
• progressiveMauve (v2.4.0)
• RepeatMasker (v4.1.8; for repeat annotation input)
• Python 3 with NumPy, pandas, SciPy, Matplotlib, and openpyxl
