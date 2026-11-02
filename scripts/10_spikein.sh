#!/usr/bin/env bash
# Part 25: spike-in test. Insert 13 ClinVar Pathogenic variants (50%, heterozygous) into the HG002
# alignment with BAMSurgeon 1.4.1, then turn the edited alignment back into paired FASTQ files that
# `herediscan run` can analyse from the start. Run with the herediscan environment active
# (samtools, bcftools); BAMSurgeon runs in its own 'bamsurgeon' environment.
set -euo pipefail

CODE=/mnt/c/HerediScan/code
KEY=$CODE/assets/spikein/spikein_variants.tsv                          # answer key (13 variants)
WORK=/mnt/c/HerediScan/data/spikein/full
REF=/mnt/c/HerediScan/data/reference/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna
SOURCE=/mnt/c/HerediScan/results/hg002_300x/alignment/HG002_panel.md.bam   # HG002 full depth (reads after fastp)
CONDA=${CONDA_EXE:-conda}                                               # the conda program, also inside scripts
PICARD=$($CONDA run -n bamsurgeon bash -c 'ls $CONDA_PREFIX/share/picard*/picard.jar')
BS="$CONDA run -n bamsurgeon --no-capture-output"
OPTIONS="--aligner mem --picardjar $PICARD --seed 1 --tagreads"

mkdir -p "$WORK"
cd "$WORK"
rm -rf addsnv.tmp addindel.tmp addsnv_logs_* addindel_logs_*            # leftovers from an earlier try (this folder only)

echo "== 1. Copy and index the HG002 alignment   $(date +%H:%M)"
cp "$SOURCE" input.bam
samtools index input.bam

echo "== 2. Insert the 9 SNVs (addsnv.py)   $(date +%H:%M)"
$BS addsnv.py -v "$CODE/assets/spikein/spikein_snv.txt" -f input.bam -r "$REF" -o snv.bam $OPTIONS
samtools sort -o snv.sorted.bam snv.bam
samtools index snv.sorted.bam

echo "== 3. Insert the 4 indels (addindel.py)   $(date +%H:%M)"
$BS addindel.py -v "$CODE/assets/spikein/spikein_indel.txt" -f snv.sorted.bam -r "$REF" -o spiked.bam $OPTIONS
samtools sort -o spiked.sorted.bam spiked.bam                         # BAMSurgeon output is not always in order
samtools index spiked.sorted.bam

echo "== 4. Back to paired FASTQ (primary reads only; same read name in R1 and R2)   $(date +%H:%M)"
mkdir -p fastq
samtools collate -u -O spiked.sorted.bam | samtools fastq -n -F 0x900 \
    -1 fastq/HG002_spikein_R1.fastq.gz -2 fastq/HG002_spikein_R2.fastq.gz -0 /dev/null -s /dev/null -

echo "== 5. Check: R1 and R2 hold the same number of reads"
r1=$(( $(zcat fastq/HG002_spikein_R1.fastq.gz | wc -l) / 4 ))
r2=$(( $(zcat fastq/HG002_spikein_R2.fastq.gz | wc -l) / 4 ))
echo "  R1: $r1 reads, R2: $r2 reads (HG002 after trimming: 542068 pairs)"
if [ "$r1" -ne "$r2" ]; then
    echo "ERROR: R1 and R2 differ, so the pairs are broken"
    exit 1
fi

echo "== 6. Check: are all 13 variants in the reads? (bcftools, compared with the answer key)"
awk -F'\t' -v OFS='\t' 'NR > 1 {print $5, $6 - 5, $6 + 5}' "$KEY" > regions.txt
bcftools mpileup -f "$REF" -R regions.txt -a AD,DP -d 1000 -L 1000 spiked.sorted.bam 2>/dev/null \
    | bcftools call -mv 2>/dev/null | bcftools norm -f "$REF" 2>/dev/null \
    | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%GT\t%AD]\n' > found.txt
awk -F'\t' 'NR == FNR {found[$1 ":" $2 ":" $3 ":" $4] = $5 " (ref,alt reads " $6 ")"; next}
            FNR > 1 {key = $5 ":" $6 ":" $7 ":" $8
                     printf "  %-3s %-6s %-12s %s:%s %s>%s  %s\n", $1, $2, $3, $5, $6, $7, $8,
                            (key in found ? "FOUND " found[key] : "MISSING")}' found.txt "$KEY"
echo "Done   $(date +%H:%M). FASTQ files: $WORK/fastq"
