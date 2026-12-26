README.md — 1.4_multiseq_SNPdensityPLOTS_Rscripts

1.4_multiseq_SNPdensityPLOTS_Rscripts


Overview

This directory contains the R scripts used to process multi-sequence progressiveMauve SNP export files (*-snps.txt), compute pairwise 1 kb single-nucleotide difference densities anchored to the primary reference sequence, and render capped (30 SNPs/kb) heatmaps, stacked line profiles, and pairwise summary tables.
(Note: Scripts are archived with a .txt suffix for direct browser viewing on GitHub. To run locally in R/RStudio, remove the .txt extension.)

Script Descriptions

1. MULTISEQ_SNPplot FINAL.R.txt (MULTISEQ_SNPplot FINAL.R)
	• Purpose: Complete production R pipeline (ggplot2, openxlsx, dplyr, tidyr, cowplot) that parses progressiveMauve SNP.pattern columns, excludes rows containing ambiguous bases (N) or alignment gaps (-) in either sequence of a pair, bins pairwise differences into non-overlapping 1 kb windows (bin_width = 1000) anchored to sequence_1_PosInContg, caps visualization values at max_snp_kb = 30, and aligns all pairwise tracks onto a common genomic coordinate grid.
	• Outputs (saved to <input_name>_Rplots_cappedSNPs/):
		• snp_bins_<ref>v<target>.txt & .xlsx: Per-pair 1 kb bin coordinates, raw SNPs_kb, and capped SNPs_kb_capped.
		• SNPs_lines_<ref>v<target>.png & .pdf: Individual 300 DPI pairwise SNP-density line plots.
		• <input_name>_heatmap.png & .pdf: 300 DPI multi-pair tile heatmap (scale_fill_gradient capped at 30 SNPs/kb).
		• <input_name>_stacked_lines.png & .pdf: 300 DPI vertically faceted multi-pair SNP-density line plots.
		• <input_name>_pairwise_summary.txt & .xlsx: Summary table of Reference, Target, Avg_SNPs_per_kb, Total_SNPs, and Distance_kb.
2. MULTISEQ_SNPplot_v2_Lite_v1.1_notes.R.txt (MULTISEQ_SNPplot_v2_Lite_v1.1_notes.R)
	• Purpose: Streamlined and annotated variant of the core pairwise binning and plotting pipeline with inline usage notes for batch execution across multi-haplotype Mauve exports.
3. MULTISEQ_SNPplot_v3_Lite.R.txt (MULTISEQ_SNPplot_v3_Lite.R)
	• Purpose: Lightweight third-iteration script optimized for rapid generation of capped 1 kb SNP-density heatmaps and stacked line profiles without optional combined PDF overhead.

R Package Dependencies

• ggplot2
• openxlsx
• dplyr
• tidyr
• cowplot (optional, required only when create_combined_pdf <- TRUE)