README.md — 2_MUMmer-DATA-A31-A33 (Top-Level)

2_MUMmer-DATA-A31-A33


Overview

This directory archives the MUMmer4 reciprocal one-to-one alignment datasets, progressiveMauve dual-aligner concordance validations, coverage-normalized SNP-density denominators, exact penalized \(\ln(1 + x)\) changepoint segmentations, RepeatMasker circular-shift permutation controls, and custom Bash/Python analysis pipelines supporting:
Kulski, J. K., et al. Mosaic evolution preserves conserved ancestral haplotypic frameworks shared by HLA-A*31 and HLA-A*33 within the MHC α-block. International Journal of Immunogenetics (Revised Manuscript).

Subdirectory Structure

• 2.1_testrun1_3x860kb-pairs/: Dual-aligner validation (progressiveMauve vs. MUMmer4), coverage-normalized 1 kb tables, calibrated changepoint segmentations, and 300 DPI figures (Figure S2 and Figure S4 Panels F–H) across three ~859 kb HLA-F to HLA-E HLA-A*31 vs. HLA-A*33 comparisons.
• 2.2_5x500kb-pairs/: Dual-aligner validation, calibrated changepoint segmentations, RepeatMasker permutation controls, and 300 DPI figures (Figure 7, Figure S4 Panels A–E, and Supplementary TE Permutation Panel A) across five ~500 kb pangenomic MHC α-block comparisons anchored to 1_HG02011.1 (HLA-A*31).
• 2.3_mummer_48x860kb 1128-pairs/: All-versus-all native MUMmer4 alignments, calibrated \(\ln(1 + x)\) changepoint segmentations, symmetric 48 × 48 cohort matrices, UPGMA-clustered heatmaps (Figure 8 and Supplementary Figure SX), cohort-wide crossover hotspot histograms (Table S15), RepeatMasker permutation controls (Table S8), and allele-group summary tables (Tables S11–S14) across 48 complete HLA-F to HLA-E haplotypes (31 HLA-A*33 and 17 HLA-A*31; n = 1,128 unique comparisons).