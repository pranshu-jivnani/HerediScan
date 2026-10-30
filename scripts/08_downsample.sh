#!/usr/bin/env bash
# Part 21: make lower-depth copies of the HG002 reads for the depth test.
# Each copy keeps a random fraction of the read pairs (seqtk sample). The same seed is used
# for R1 and R2, so the same pairs are kept in both files. 5 target depths x 3 seeds = 15 read pairs.
set -euo pipefail

IN=/mnt/c/HerediScan/data/hg002
OUT=/mnt/c/HerediScan/data/depth_test
FULL_DEPTH=291.2          # mean depth over the six gene spans with all reads (mosdepth, Part 7)
DEPTHS="100 50 30 20 10"
SEEDS="1 2 3"

mkdir -p "$OUT"
echo -e "sample\ttarget_depth\tseed\tfraction\tread_pairs" > "$OUT/samples.tsv"

for depth in $DEPTHS; do
    fraction=$(awk -v d="$depth" -v f="$FULL_DEPTH" 'BEGIN { printf "%.4f", d / f }')
    for seed in $SEEDS; do
        name="HG002_d${depth}x_s${seed}"
        echo "$name: keeping a fraction of $fraction of the read pairs (seed $seed)"
        seqtk sample -s "$seed" "$IN/HG002_panel_R1.fastq.gz" "$fraction" | gzip > "$OUT/${name}_R1.fastq.gz"
        seqtk sample -s "$seed" "$IN/HG002_panel_R2.fastq.gz" "$fraction" | gzip > "$OUT/${name}_R2.fastq.gz"

        # check: R1 and R2 must hold the same number of reads, or the pairs are broken
        r1=$(( $(zcat "$OUT/${name}_R1.fastq.gz" | wc -l) / 4 ))
        r2=$(( $(zcat "$OUT/${name}_R2.fastq.gz" | wc -l) / 4 ))
        if [ "$r1" -ne "$r2" ]; then
            echo "ERROR: $name R1 has $r1 reads but R2 has $r2"
            exit 1
        fi
        echo "  $r1 read pairs"
        echo -e "${name}\t${depth}\t${seed}\t${fraction}\t${r1}" >> "$OUT/samples.tsv"
    done
done
echo "Done: 15 read pairs in $OUT (list in samples.tsv)"

