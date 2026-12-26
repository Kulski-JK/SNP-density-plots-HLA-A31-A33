#!/bin/bash
set -e

mkdir -p work_mummer results

if [ ! -f pairs.tsv ]; then
    echo "Error: pairs.tsv not found. Run generate_pairs.py first."
    exit 1
fi

TOTAL=$(wc -l < pairs.tsv | tr -d ' ')
COUNT=0

while IFS=$'\t' read -r SEQ1 SEQ2 LABEL; do
    [ -z "$SEQ1" ] && continue
    COUNT=$((COUNT + 1))

    BASE1="${SEQ1##*/}"
    NAME1="${BASE1%.*}"
    BASE2="${SEQ2##*/}"
    NAME2="${BASE2%.*}"
    PAIR="${NAME1}_vs_${NAME2}"

    echo "[$COUNT/$TOTAL] Aligning $PAIR..."

    # Native Apple Silicon MUMmer4 (tuned for MHC class I alpha-block repeats)
    nucmer --maxmatch -l 100 -c 500 -p "work_mummer/${PAIR}" "$SEQ1" "$SEQ2"
    delta-filter -1 -i 90 -l 1000 "work_mummer/${PAIR}.delta" > "work_mummer/${PAIR}.1to1.delta"

    # Extract substitution SNPs (-CIlrTH) and 1-to-1 block coordinates (-rclTH)
    show-snps -CIlrTH "work_mummer/${PAIR}.1to1.delta" > "work_mummer/${PAIR}.mummer.snps"
    show-coords -rclTH "work_mummer/${PAIR}.1to1.delta" > "work_mummer/${PAIR}.1to1.coords"

    # Remove raw unfiltered .delta files to save disk space on large 48-way runs
    rm -f "work_mummer/${PAIR}.delta"

done < pairs.tsv

echo "All $TOTAL MUMmer4 alignments complete!"
