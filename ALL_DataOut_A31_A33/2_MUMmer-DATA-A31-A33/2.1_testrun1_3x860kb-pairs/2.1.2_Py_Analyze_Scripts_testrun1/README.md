README.md — 2.1.2_Py_Analyze_Scripts_testrun1

2.1.2_Py_Analyze_Scripts_testrun1


Overview

This folder contains the command-line Bash and Python scripts used to run the dual-aligner validation (MUMmer4 vs. progressiveMauve), calculate coverage-normalized SNP-density denominators, perform exact penalized \(\ln(1 + x)\) changepoint segmentation, and render 300 DPI manuscript figures for the three ~860 kb HLA-F to HLA-E benchmark comparisons.
(Note: Scripts are archived with a .txt extension for direct browser viewing on GitHub. To run them locally on macOS/Linux, remove the .txt suffix—e.g., mv analyze_pairs.py.txt analyze_pairs.py.)

Script Descriptions

1. run_pairwise_compare.sh.txt (run_pairwise_compare.sh)
	• Purpose: Executes pairwise global alignments for every pair listed in pairs.tsv using both native Apple Silicon MUMmer4 (nucmer --maxmatch -l 100 -c 500, delta-filter -1 -i 90 -l 1000, show-snps -CIlrTH, show-coords -rclTH) and command-line progressiveMauve (v2.4.0).
	• Outputs: Writes filtered 1-to-1 .snps and .coords files to work_mummer/ and .xmfa alignment files to work_mauve/.
2. analyze_pairs.py.txt (analyze_pairs.py)
	• Purpose: Parses MUMmer4 .snps/.coords and progressiveMauve .xmfa alignments, bins substitution differences into non-overlapping 1 kb windows anchored to Sequence 1, flags structural breaks (\(\ge 1\text{ kb}\)), computes Pearson (\(r\)) and Spearman (\(\rho \)) correlation coefficients, and generates individual 2-panel density and concordance plots.
	• Outputs: ALL_PAIRS_correlation_summary.xlsx / .tsv, *_snp_bins_1kb.xlsx / .tsv, and *_snp_density_and_corr.png.
3. analyze_changepoints_48.py.txt (analyze_changepoints_48.py)
	• Purpose: Initial uncalibrated penalized L2 dynamic-programming changepoint segmentation script (pen = 450 on raw normalized densities) with explicit per-bin aligned-base denominator tracking (\(L_{\text{aligned}}\), excluding bins with \(< 500\text{ bp}\) aligned coverage). Retained for methodological reference prior to \(\ln(1 + x)\) variance stabilization.
4. analyze_changepoints_calibrated.py.txt (analyze_changepoints_calibrated.py)
	• Purpose: Final calibrated changepoint script applying exact penalized least-squares Optimal Partitioning (\(\beta = 1.8\), minimum segment length = 8 kb) to variance-stabilized \(\ln(1 + x)\) coverage-normalized SNP densities. Back-calculates segment means on the original scale, classifies conserved modules (\(\le 0.50\text{ SNPs per } 1,000\text{ aligned bp}\)) and structural breaks (\(> 50\%\) unaligned bins), and plots step-function overlays.
	• Outputs: Calibrated_Changepoints_Summary.xlsx and *_calibrated_changepoints.png.
5. make_figureS2_combined.py.txt (make_figureS2_combined.py)
	• Purpose: Combines the three 1 kb binned SNP-density tracks and method concordance scatter plots into a single publication-grade 300 DPI 3-panel figure (Figure S2) with shared top legend and amber shading for structural indels.
	• Output: Figure_S2_Combined_Mauve_vs_MUMmer_3Panels.png.

Software Requirements

• MUMmer4 (nucmer, delta-filter, show-snps, show-coords)
• progressiveMauve (v2.4.0)
• Python 3 with NumPy, pandas, SciPy, Matplotlib, and openpyxl
