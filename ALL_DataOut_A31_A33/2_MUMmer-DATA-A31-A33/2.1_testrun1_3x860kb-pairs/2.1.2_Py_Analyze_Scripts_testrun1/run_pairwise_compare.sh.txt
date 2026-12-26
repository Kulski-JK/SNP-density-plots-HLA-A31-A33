#!/bin/bash
set -e

mkdir -p work_mummer work_mauve results

MAUVE_BIN="/Applications/Mauve.app/Contents/MacOS/progressiveMauve"

while IFS=$'\t' read -r SEQ1 SEQ2 LABEL; do
    [ -z "$SEQ1" ] && continue

    BASE1="${SEQ1##*/}"
    NAME1="${BASE1%.*}"
    BASE2="${SEQ2##*/}"
    NAME2="${BASE2%.*}"

    PAIR="${NAME1}_vs_${NAME2}"
    echo "=== Running Pair: $PAIR ==="

    # 1. MUMmer 1-to-1 Global Alignment
    nucmer --maxmatch -l 100 -c 500 -p "work_mummer/${PAIR}" "$SEQ1" "$SEQ2"
    delta-filter -1 -i 90 -l 1000 "work_mummer/${PAIR}.delta" > "work_mummer/${PAIR}.1to1.delta"

    # Extract SNPs and 1-to-1 alignment block coordinates (to map structural gaps/indels)
    show-snps -CIlrTH "work_mummer/${PAIR}.1to1.delta" > "work_mummer/${PAIR}.mummer.snps"
    show-coords -rclTH "work_mummer/${PAIR}.1to1.delta" > "work_mummer/${PAIR}.1to1.coords"

    # 2. progressiveMauve Pairwise Alignment
    "$MAUVE_BIN" --output="work_mauve/${PAIR}.xmfa" "$SEQ1" "$SEQ2"

done < pairs.tsv
