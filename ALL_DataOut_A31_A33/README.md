README.md — ALL_DataOut_A31_A33 (Master Repository)

ALL_DataOut_A31_A33


Overview

This repository archives the complete comparative genomics datasets, progressiveMauve multiple-sequence alignments, native MUMmer4 reciprocal one-to-one validations, coverage-normalized 1 kb SNP-density tables, exact penalized \(\ln(1 + x)\) changepoint segmentations, RepeatMasker circular-shift permutation controls, and R/Python analysis pipelines supporting:
Kulski, J. K., et al. Mosaic evolution preserves conserved ancestral haplotypic frameworks shared by HLA-A*31 and HLA-A*33 within the MHC α-block. International Journal of Immunogenetics (Revised Manuscript).
(Note: Raw .fas / .fasta sequence files are omitted from this repository; sequences are publicly accessible from the International Histocompatibility Working Group [IHWG] / NCBI GenBank cell-line records and the Human Pangenome Reference Consortium [HPRC] / HGSVC archives.)

Top-Level Architecture

• 1_MAUVE-DATA-SETS-A31-A33/: Primary progressiveMauve (v2.4.0) multiple-sequence alignments, guide trees, exported .snps tables, R-generated capped (30 SNPs/kb) multi-sequence heatmaps, stacked SNP-density line plots, and pairwise summary statistics across both the lymphoblastoid cell-line dataset (10 samples) and human pangenome assemblies (63 sequences).
• 2_MUMmer-DATA-A31-A33/: Independent command-line MUMmer4 vs. progressiveMauve concordance validations, gap-free aligned-base denominators (\(L_{\text{aligned}}\)), exact penalized \(\ln(1 + x)\) changepoint segmentations, RepeatMasker v4.1.8 circular-shift permutation controls, and all-versus-all 48 × 48 cohort matrices and heatmaps (n = 1,128 comparisons).README