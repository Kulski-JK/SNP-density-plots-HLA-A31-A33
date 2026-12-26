README.md — 1_MAUVE-DATA-SETS-A31-A33

1_MAUVE-DATA-SETS-A31-A33


Overview

This directory contains the primary progressiveMauve (v2.4.0) multiple-sequence alignments, backbone/column alignment files, Newick guide trees, exported SNP pattern tables (*-snps.txt), and R-generated 1 kb SNP-density visualizations (capped at 30 SNPs/kb) across the MHC class I α-block (~500 kb to ~860 kb) and extended MHC (~4 Mb).

Subdirectory Structure

• 1.1_CELL-LINES DATASET-9-samples/: progressiveMauve alignments and R SNP-density plots for the lymphoblastoid cell-line haplotypes (~4 Mb extended MHC and ~500 kb α-block subsets; see inner README.md).
• 1.2_PANGEN_DATASET-1 14_seq/: progressiveMauve alignments, guide trees, and R-generated 1 kb SNP-density heatmaps and stacked line plots for the 14-sequence pangenome subset.
• 1.3_PANGEN_DATASET-2_48_seq/: progressiveMauve alignments, guide trees, and R-generated 1 kb SNP-density plots across the 48-sequence pangenome HLA-A*31 and HLA-A*33 dataset.
• 1.4_multiseq_SNPdensityPLOTS_Rscripts/: R scripts (MULTISEQ_SNPplot FINAL.R, MULTISEQ_SNPplot_v2_Lite_v1.1_notes.R, and MULTISEQ_SNPplot_v3_Lite.R) used to parse progressiveMauve *-snps.txt exports, bin pairwise single-nucleotide differences into 1 kb windows, and render capped heatmaps and stacked line plots (see inner README.md).