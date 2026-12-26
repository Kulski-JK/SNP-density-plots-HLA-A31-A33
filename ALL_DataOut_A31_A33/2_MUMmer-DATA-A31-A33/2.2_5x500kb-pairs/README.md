README.md — 2.2_5x500kb-pairs

2.2_5x500kb-pairs


Overview

This directory contains the dual-aligner validation (progressiveMauve vs. MUMmer4), coverage-normalized SNP-density tables, penalized \(\ln(1 + x)\) changepoint segmentations, RepeatMasker circular-shift permutation controls, and publication figures (Figure 7, Figure S4 Panels A–E, and Supplementary TE Permutation Panel A) for five focal ~500 kb pangenomic MHC α-block comparisons anchored to the HLA-A*31 reference haplotype 1_HG02011.1.
(Note: Raw .fas sequence files are omitted from this repository; sequences are available from the Human Pangenome Reference Consortium [HPRC] / HGSVC public archives under the sample identifiers listed below.)

Haplotype Pairs Evaluated (Anchored to 1_A31_HG02011.1_500kb)

1. 1_A31_HG02011.1_500kb vs. 11_A1_HG00096.2_500kb (HLA-A*31 vs. HLA-A*01; no conserved α-block segment): Exhibits three large structural breaks (154.1–159.2 kb, 211.0–229.5 kb, and 268.5–326.9 kb), including the ~65 kb deletion encompassing the duplicated HLA-Y and HLA-R segments (r = 0.683, ρ = 0.809).
2. 1_A31_HG02011.1_500kb vs. 9_A31_NA18939.1_500kb (HLA-A*31 vs. HLA-A*31): Shares a 332 kb manual / 337 kb algorithmic (129–466 kb) conserved α-block segment (r = 0.952, ρ = 0.953).
3. 1_A31_HG02011.1_500kb vs. 3_A33_HG02587.1_500kb (HLA-A*31 vs. HLA-A*33): Shares a 276 kb manual / 277 kb algorithmic (109–386 kb) conserved α-block segment (r = 0.985, ρ = 0.992).
4. 1_A31_HG02011.1_500kb vs. 4_A33_HG02666.2_500kb (HLA-A*31 vs. HLA-A*33): Shares a 291 kb manual / 292 kb algorithmic (92–384 kb) conserved α-block segment (r = 0.986, ρ = 0.993).
5. 1_A31_HG02011.1_500kb vs. 2_A31_HG02554.2_500kb (HLA-A*31 vs. HLA-A*33): Shares a 343 kb manual / 343 kb algorithmic (44–387 kb) conserved α-block segment (r = 0.980, ρ = 0.989).

Directory Contents

• 2.2.1_pairs.tsv: Tab-separated list of the five reference-to-query haplotype pairs and segment-length annotations.
• 2.2.2_Py_Analyze_Scripts_5x500kb_pairs/: Bash and Python scripts used for alignment, binning, correlation analysis, changepoint segmentation, RepeatMasker permutation testing, and figure generation (see inner README.md).
• 2.2.3_results/:
	• ALL_PAIRS_correlation_summary.xlsx / .tsv: Summary of substitution counts, Pearson (\(r\)) and Spearman (\(\rho \)) correlations, p-values, and structural breaks across all five comparisons.
	• *_snp_bins_1kb.xlsx / .tsv: Non-overlapping 1 kb binned SNP counts for progressiveMauve and MUMmer4 across 1_HG02011.1 coordinates.
	• *_denominators_and_bins.tsv: Per-bin gap-free aligned base denominators (\(L_{\text{aligned}}\)), coverage-normalized densities (SNPs per 1,000 aligned bp), and indel exclusion flags (\(L_{\text{aligned}} < 500\text{ bp}\)).
	• Calibrated_Changepoints_Summary.xlsx: Objective penalized least-squares \(\ln(1 + x)\) changepoint segment coordinates and lengths (\(\beta = 1.8\); conserved threshold \(\le 0.50\text{ SNPs per } 1,000\text{ aligned bp}\)).
	• RepeatMasker_XO_Permutation_Summary.xlsx & RepeatMasker_TE_Permutation_Plot.png: 10,000-permutation circular-shift test results across RepeatMasker v4.1.8 element families (±500 bp padding window).
	• Figure_7_Annotated_Mauve_vs_MUMmer.png & Figure_7_Combined_Mauve_vs_MUMmer_5Panels.png: 300 DPI publication Figure 7 (annotated with gene landmarks, crossover labels, red bounding boxes, structural break shading, and method concordance scatter plots).
	• *_calibrated_changepoints.png: Individual 300 DPI step-function changepoint plots compiled into Figure S4 Panels A–E.
• 2.2.4_work_mauve/: Pairwise progressiveMauve alignment files (.xmfa and .bbcols).
• 2.2.5_work_mummer/: Filtered reciprocal one-to-one MUMmer4 delta files (.1to1.delta), coordinate tables (.1to1.coords), and substitution SNP calls (.mummer.snps).
• 2.2.6_Supp_Fig.pdf.plots/: Assembled multi-panel supplementary figure PDFs and high-resolution layout exports.
