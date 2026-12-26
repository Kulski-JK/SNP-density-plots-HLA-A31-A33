README.md — 2.1_testrun1_3x860kb-pairs

2.1_testrun1_3x860kb-pairs


Overview

This directory contains the dual-aligner validation (progressiveMauve vs. MUMmer4), coverage-normalized SNP-density tables, penalized \(\ln(1 + x)\) changepoint segmentation outputs, and publication figures (Figure S2 and Figure S4 Panels F–H) for three benchmark HLA-A*31 vs. HLA-A*33 haplotype comparisons spanning the full ~859 kb class I interval from HLA-F to HLA-E.
(Note: Raw .fas sequence files are omitted from this repository; sequences are available from the Human Pangenome Reference Consortium [HPRC] / HGSVC public archives under the sample identifiers listed below.)

Haplotype Pairs Evaluated

All comparisons span ~858–860 kb from HLA-F to HLA-E:
1. 1_NA18945_2_A31_HLA-FtoE-1 vs. 22_HG03831_1_A33_HLA-FtoE-22 (HLA-A*31 vs. HLA-A*33): Highlights the polymorphic ~5.7 kb HERVK9 retroelement insertion/deletion break at 172.9–178.6 kb (r = 0.847, ρ = 0.928; primary conserved α-block segment = 197 kb [208–405 kb]).
2. 1_NA18945_2_A31_HLA-FtoE-1 vs. 27_HG02080_1_A33_HLA-FtoE-27 (HLA-A*31 vs. HLA-A*33): Structurally collinear comparison (r = 0.993, ρ = 0.998; primary conserved segment = 264 kb [141–405 kb]).
3. 18_HG02818_1_A33_HLA-FtoE-18 vs. 2_HG02886_2_A31_HLA-FtoE-2 (HLA-A*33 vs. HLA-A*31): Structurally collinear comparison (r = 0.994, ρ = 0.998; primary conserved segment = 334 kb [128–462 kb]).

Directory Contents

• pairs.tsv: Tab-separated list of the three reference-to-query haplotype pairs and manuscript annotations.
• 2.1.1_results/ (or results/):
	• ALL_PAIRS_correlation_summary.xlsx / .tsv: Summary table of total MUMmer4 and progressiveMauve substitution counts, Pearson linear (\(r\)) and Spearman rank (\(\rho \)) correlations, p-values, and structural break coordinates.
	• *_snp_bins_1kb.xlsx / .tsv: Non-overlapping 1 kb binned single-nucleotide difference counts for both aligners across reference coordinates.
	• *_denominators_and_bins.tsv: Per-bin gap-free aligned base denominators (\(L_{\text{aligned}}\)), coverage-normalized densities (SNPs per 1,000 aligned bp), and indel exclusion flags (\(L_{\text{aligned}} < 500\text{ bp}\)).
	• Calibrated_Changepoints_Summary.xlsx: Objective penalized least-squares \(\ln(1 + x)\) changepoint segment coordinates and lengths (\(\beta = 1.8\); conserved threshold \(\le 0.50\text{ SNPs per } 1,000\text{ aligned bp}\)).
	• Figure_S2_Combined_Mauve_vs_MUMmer_3Panels.png: 300 DPI 3-panel dual-aligner SNP-density overlay and concordance scatter plot.
	• *_calibrated_changepoints.png: 300 DPI step-function plots showing algorithmic changepoint segmentations (used in Figure S4 Panels F–H).
• 2.1.2_Py_Analyze_Scripts_testrun1/: Bash and Python source scripts used to execute the alignments, compute denominators and changepoints, and generate all figures (see inner README.md).