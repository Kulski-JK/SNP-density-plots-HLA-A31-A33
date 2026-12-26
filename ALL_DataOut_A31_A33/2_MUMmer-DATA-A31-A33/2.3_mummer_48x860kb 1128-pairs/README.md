README.md — 2.3_mummer_48x860kb 1128-pairs

2.3_mummer_48x860kb 1128-pairs


Overview

This directory contains the all-versus-all native MUMmer4 comparative genomics dataset, coverage-normalized 1 kb SNP-density summaries, exact penalized \(\ln(1 + x)\) changepoint segmentations, symmetric 48 × 48 cohort matrices, hierarchically clustered heatmaps (Figure 8 and Supplementary Figure SXa–b), cohort-wide crossover hotspot distributions (Supplementary Figure SX and Table S15), RepeatMasker permutation controls (Table S8 and Supplementary TE Permutation Panels B–C), and lineage summary tables (Table S11–S14) across 48 complete HLA-F to HLA-E haplotype sequences (~858–862 kb; 31 HLA-A*33 and 17 HLA-A*31 haplotypes; n = 1,128 unique pairwise comparisons).
(Note: Raw .fas sequence files are omitted from this repository; sequences are available from the Human Pangenome Reference Consortium [HPRC] / HGSVC public archives under the sample identifiers listed in 2.3.1_PY_ANALYZE_SCRIPTS_mummer_48/pairs.tsv.)

Cohort Comparison Breakdown (n = 1,128 Unique Pairs)

• Inter-lineage HLA-A*31 vs. HLA-A*33 (n = 527 pairs): Longest contiguous conserved α-block segment (≤ 0.50 SNPs per 1,000 aligned bp) averaged 236.9 ± 72.1 kb (median 276.0 kb, IQR 198.0--277.0 kb; cumulative conserved sequence mean 346.0 kb; mean collinear divergence 2.35 SNPs per 1,000 aligned bp).
• Within-lineage HLA-A*33 vs. HLA-A*33 (n = 465 pairs): Longest conserved segment averaged 413.9 ± 222.5 kb (median 449.0 kb, IQR 267.0--465.0 kb; mean collinear divergence 1.60 SNPs per 1,000 aligned bp).
• Within-lineage HLA-A*31 vs. HLA-A*31 (n = 136 pairs): Longest conserved segment averaged 386.1 ± 209.6 kb (median 342.5 kb, IQR 204.0--566.0 kb; mean collinear divergence 1.52 SNPs per 1,000 aligned bp).

Directory Contents

• 2.3.1_PY_ANALYZE_SCRIPTS_mummer_48/: Bash and Python source scripts plus pairs.tsv used to execute all 1,128 alignments, compute calibrated changepoints and 48 × 48 matrices, run RepeatMasker permutation controls, and generate all figures (see inner README.md).
• 2.3.2_results/:
	• Matrix_48x48_Longest_Calibrated_Segment_kb.xlsx (Table S11) & Heatmap_48x48_Longest_Calibrated_Segment_kb.png (Figure 8): Symmetric 48 × 48 matrix and 300 DPI UPGMA-clustered heatmap of the longest unbroken conserved segment (kb) per pair.
	• ALL_1128_Pairwise_Matrices.xlsx (Table S12), Heatmap_48x48_Shared_LowSNP_kb.png, & Heatmap_48x48_Total_SNPs.png: Symmetric 48 × 48 matrices and 300 DPI clustered heatmaps of cumulative conserved sequence (kb; ≤ 2.0 SNPs/kb) and total reciprocal substitution differences.
	• ALL_1128_MUMmer_Summary.xlsx / .tsv (Table S13): Pairwise alignment metrics, rolling-window crossover boundaries, and structural breaks (≥ 1 kb) across all 1,128 comparisons.
	• ALL_1128_Calibrated_Changepoints_and_Denominators.xlsx / .tsv: Coverage-normalized SNP densities (\(L_{\text{aligned}}\)) and penalized \(\ln(1 + x)\) changepoint segment coordinates across all 1,128 comparisons.
	• HLA_Allele_Group_Conserved_Segments_Summary.xlsx (Table S14): Multi-sheet summary comparing conserved segment lengths and collinear divergence across HLA-A*31 vs. HLA-A*33, HLA-A*33 vs. HLA-A*33, and HLA-A*31 vs. HLA-A*31 groups.
	• Cohort_48_XO_Hotspot_Counts_5kb.xlsx (Table S15) & Cohort_48_XO_Boundary_Hotspots.png: 5 kb binned crossover transition counts and 300 DPI cohort-wide hotspot distribution histogram overlaid with HLA-F to HLA-E gene landmarks.
	• Anchor_47Pairs_RepeatMasker_Permutation_100vs500bp.xlsx (Table S8) & Anchor_47Pairs_TE_Permutation_100vs500bp.png: 10,000-iteration circular-shift permutation test results across 47 anchored comparisons within ±100 bp and ±500 bp repeat-padding windows.
	• *_mummer_1kb.tsv: Individual 1 kb binned MUMmer4 SNP tables for all 1,128 pairs.
• 2.3.3_work_mummer/: Filtered reciprocal one-to-one MUMmer4 alignment outputs (.1to1.delta, .1to1.coords, and .mummer.snps) for all 1,128 comparisons.