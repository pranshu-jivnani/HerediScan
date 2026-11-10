#!/usr/bin/env bash
# HerediScan extra result B: a second GIAB benchmark sample, HG005 (Han Chinese son, NA24631).
# Same kind of data as HG002 (NHGRI Illumina 300x, GRCh38) and the same steps as scripts/02_download_data.sh:
#   1. GIAB v4.2.1 truth set for HG005 + its confident regions inside the six genes
#   2. the six gene spans (+/- 5 kb) sliced from the remote 300x BAM (no full download), back to paired FASTQ
# Run in the background so it keeps going if the terminal closes:
#   nohup bash /mnt/c/HerediScan/code/scripts/18_download_hg005.sh > /mnt/c/HerediScan/logs/hg005_download.txt 2>&1 &
# Progress:  tail -f /mnt/c/HerediScan/logs/hg005_download.txt
set -euo pipefail

# shellcheck disable=SC1091
source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda activate herediscan

PROJECT=/mnt/c/HerediScan
GENES="$PROJECT/code/assets/panels/hbo6_gene_spans_grch38.bed"
READS="$PROJECT/data/hg005"
TRUTH_DIR="$PROJECT/data/truth_hg005"
LOGS="$PROJECT/logs"
THREADS=4
GIAB="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab"
BAM="$GIAB/data/ChineseTrio/HG005_NA24631_son/HG005_NA24631_son_HiSeq_300x/NHGRI_Illumina300X_Chinesetrio_novoalign_bams/HG005.GRCh38_full_plus_hs38d1_analysis_set_minus_alts.300x.bam"
TRUTH="$GIAB/release/ChineseTrio/HG005_NA24631_son/NISTv4.2.1/GRCh38"
TRUTH_VCF="HG005_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"
mkdir -p "$READS" "$TRUTH_DIR" "$LOGS"

log() { echo "[$(date '+%F %T')] $*"; }
get() { wget -c --tries=20 --timeout=120 --waitretry=30 -nv -O "$2" "$1"; }

# ---------- 1. HG005 truth set ----------
cd "$TRUTH_DIR"
log "1. GIAB HG005 v4.2.1 truth set"
get "$TRUTH/$TRUTH_VCF"     "$TRUTH_VCF"
get "$TRUTH/$TRUTH_VCF.tbi" "$TRUTH_VCF.tbi"
# confident regions: the 'noinconsistent' file if GIAB provides one for HG005, otherwise the standard one
if ! get "$TRUTH/HG005_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed" truth_regions.bed; then
    rm -f truth_regions.bed
    get "$TRUTH/HG005_GRCh38_1_22_v4.2.1_benchmark.bed" truth_regions.bed
fi
bedtools intersect -a "$GENES" -b truth_regions.bed > panel_confident_regions.bed
{
    echo "HG005 truth variants inside the six gene spans AND GIAB confident regions"
    echo "  all:    $(bcftools view -H -R panel_confident_regions.bed "$TRUTH_VCF" | wc -l)"
    echo "  SNVs:   $(bcftools view -H -v snps   -R panel_confident_regions.bed "$TRUTH_VCF" | wc -l)"
    echo "  indels: $(bcftools view -H -v indels -R panel_confident_regions.bed "$TRUTH_VCF" | wc -l)"
} | tee "$LOGS/hg005_truth_counts.txt"

# ---------- 2. HG005 reads for the six genes (+/- 5 kb), sliced from the remote BAM ----------
cd "$READS"
log "2. Slicing the HG005 300x GRCh38 BAM to the six genes (remote, no full download)"
get "$BAM.bai" HG005.300x.bam.bai
samtools view -H -X "$BAM" HG005.300x.bam.bai > source_header.sam
if grep -q 'SN:chr17' source_header.sam; then PFX=chr; else PFX=; fi
awk -v p="$PFX" 'BEGIN{OFS="\t"} {c=$1; sub(/^chr/,"",c); s=$2-5000; if(s<0)s=0; print p c, s, $3+5000, $4}' \
    "$GENES" > slice_regions.bed
samtools view -@ "$THREADS" -b -M -L slice_regions.bed -X "$BAM" HG005.300x.bam.bai -o HG005_panel.source.bam
# back to paired FASTQ (secondary/supplementary dropped; duplicates kept on purpose), as for HG002
samtools collate -@ "$THREADS" -u -O HG005_panel.source.bam tmp_collate \
  | samtools fastq -@ "$THREADS" -n -1 HG005_panel_R1.fastq.gz -2 HG005_panel_R2.fastq.gz -0 /dev/null -s /dev/null -
{
    echo "HG005 panel slice (source: $(basename "$BAM"))"
    echo "  read pairs R1/R2: $(( $(zcat HG005_panel_R1.fastq.gz | wc -l) / 4 )) / $(( $(zcat HG005_panel_R2.fastq.gz | wc -l) / 4 ))"
} | tee "$LOGS/hg005_slice_counts.txt"
log "Finished. Reads: $READS/HG005_panel_R{1,2}.fastq.gz  Truth: $TRUTH_DIR"
