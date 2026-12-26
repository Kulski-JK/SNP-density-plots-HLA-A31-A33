README.md — 1.3_PANGEN_DATASET-2_48_seq

1.3_PANGEN_DATASET-2_48_seq


Overview

This directory contains the progressiveMauve (v2.4.0) multiple-sequence alignments, backbone/column coordinate tables, guide trees, and R-generated 1 kb SNP-density visualizations (capped at 30 SNPs/kb) for the 48-sequence pangenome dataset (Dataset 2), comprising 31 HLA-A*33 and 17 HLA-A*31 haplotypes spanning the ~858–862 kb HLA-F to HLA-E class I region.

Directory Contents

• progressiveMauve Alignment Archives:
	• Alignment files, .backbone LCB coordinate tables, .bbcols column conservation files, .guide_tree Newick trees, and LCB alignment snapshots (*.jpg) across subsets of the 48 HLA-A*31 and HLA-A*33 haplotypes.
• Exported SNP Tables (*-snps.txt) & R Plotting Outputs (*_Rplots_cappedSNPs30/):
	• Tab-delimited progressiveMauve substitution pattern exports (SNP.pattern and reference coordinates) processed with MULTISEQ_SNPplot FINAL.R / Lite scripts (bin_width = 1000, max_snp_kb = 30).
	• Per-pair 1 kb binned SNP tables (snp_bins_*.txt / .xlsx), individual pairwise line plots (SNPs_lines_*.png/.pdf), capped heatmaps (*_heatmap.png/.pdf), stacked line profiles (*_stacked_lines.png/.pdf), and pairwise summary statistics (*_pairwise_summary.txt/.xlsx).
(Note: For the complete all-versus-all 1,128-pair reciprocal one-to-one validation, coverage-normalized denominators, penalized \(\ln(1 + x)\) changepoint boundaries, and symmetric 48 × 48 cohort matrices across these 48 haplotypes, see 2_MUMmer-DATA-A31-A33/2.3_mummer_48x860kb 1128-pairs/.)