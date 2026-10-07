#!/usr/bin/env bash
# HerediScan - Week 1/2: download and prepare all input data.
# Everything is saved under C:\HerediScan (seen from Ubuntu as /mnt/c/HerediScan).
# Designed to run overnight and to resume if interrupted:
#     nohup bash /mnt/c/HerediScan/code/scripts/02_download_data.sh > /mnt/c/HerediScan/logs/download_progress.txt 2>&1 &
# Progress:  tail -f /mnt/c/HerediScan/logs/download_progress.txt
# Each finished step leaves a .done marker, so re-running skips it.
set -euo pipefail

# shellcheck disable=SC1091
source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda activate herediscan

# Project layout: C:\HerediScan\{code,data,results,figures,logs,writing}
PROJECT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"   # /mnt/c/HerediScan
REPO="$PROJECT/code"
DATA="$PROJECT/data"
LOGS="$PROJECT/logs"
SCRATCH="$HOME/herediscan_scratch"        # temporary sort space inside Ubuntu (fast); emptied after use
THREADS="${THREADS:-4}"
VEP_RELEASE=116                            # Ensembl/VEP release; cache and VEP must match
TODAY="$(date +%F)"
INV="$LOGS/data_inventory.tsv"
mkdir -p "$DATA"/{reference,hg002,truth,clinvar,revel,vep_cache} "$LOGS" "$SCRATCH"

NCBI_REF="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids"
REF="GCA_000001405.15_GRCh38_no_alt_analysis_set"
GIAB="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab"
HG002_BAM="$GIAB/data/AshkenazimTrio/HG002_NA24385_son/NIST_HiSeq_HG002_Homogeneity-10953946/NHGRI_Illumina300X_AJtrio_novoalign_bams/HG002.GRCh38.300x.bam"
TRUTH="$GIAB/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38"
TRUTH_VCF="HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"
TRUTH_BED="HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed"
CLINVAR="https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38"
REVEL_URL="https://rothsj06.dmz.hpc.mssm.edu/revel-v1.3_all_chromosomes.zip"
VEP_URL="https://ftp.ensembl.org/pub/release-${VEP_RELEASE}/variation/indexed_vep_cache/homo_sapiens_vep_${VEP_RELEASE}_GRCh38.tar.gz"

GENES="$REPO/assets/panels/hbo6_gene_spans_grch38.bed"

# ---------- helpers ----------
log()  { echo "[$(date '+%F %T')] $*"; }
get()  { wget -c --tries=20 --timeout=120 --waitretry=30 -nv -O "$2" "$1"; }
done_() { [ -f "$1.done" ]; }
mark() { date -Is > "$1.done"; }
# record <file> <source url> <version/note>
record() {
  [ -f "$INV" ] || printf "file\tsource\tversion_or_note\tsize\tmd5\tdate\n" > "$INV"
  local f="$1"; local size; size=$(du -h "$f" | cut -f1)
  local md5; md5=$(md5sum "$f" | cut -d' ' -f1)
  printf "%s\t%s\t%s\t%s\t%s\t%s\n" "$(basename "$f")" "$2" "$3" "$size" "$md5" "$TODAY" >> "$INV"
}

log "Data directory: $DATA"
df -h "$DATA" | tail -n1

# ---------- 1. HG002 truth set (small, fast) ----------
cd "$DATA/truth"
if ! done_ truth; then
  log "1. GIAB HG002 v4.2.1 truth set"
  get "$TRUTH/$TRUTH_VCF"     "$TRUTH_VCF"
  get "$TRUTH/$TRUTH_VCF.tbi" "$TRUTH_VCF.tbi"
  get "$TRUTH/$TRUTH_BED"     "$TRUTH_BED"
  record "$TRUTH_VCF" "$TRUTH/$TRUTH_VCF" "GIAB NISTv4.2.1 GRCh38"
  record "$TRUTH_BED" "$TRUTH/$TRUTH_BED" "GIAB NISTv4.2.1 GRCh38 confident regions"
  # Early check of how many truth variants fall in the six genes
  bedtools intersect -a "$GENES" -b "$TRUTH_BED" > panel_confident_regions.bed
  {
    echo "Truth variants inside the six gene spans AND GIAB confident regions"
    echo "  all:    $(bcftools view -H -R panel_confident_regions.bed "$TRUTH_VCF" | wc -l)"
    echo "  SNVs:   $(bcftools view -H -v snps   -R panel_confident_regions.bed "$TRUTH_VCF" | wc -l)"
    echo "  indels: $(bcftools view -H -v indels -R panel_confident_regions.bed "$TRUTH_VCF" | wc -l)"
    echo "  confident bp covered: $(awk '{s+=$3-$2} END{print s}' panel_confident_regions.bed)"
  } | tee "$LOGS/truth_variant_counts.txt"
  mark truth
fi

# ---------- 2. ClinVar (frozen copy) ----------
cd "$DATA/clinvar"
if ! done_ clinvar; then
  log "2. ClinVar GRCh38 VCF"
  get "$CLINVAR/clinvar.vcf.gz"     clinvar.vcf.gz
  get "$CLINVAR/clinvar.vcf.gz.tbi" clinvar.vcf.gz.tbi
  CV_DATE=$(bcftools view -h clinvar.vcf.gz | grep -m1 '^##fileDate' | cut -d= -f2) || true
  record clinvar.vcf.gz "$CLINVAR/clinvar.vcf.gz" "ClinVar fileDate=$CV_DATE"
  {
    echo "ClinVar fileDate: $CV_DATE"
    echo "Expert-panel BRCA1/BRCA2 records: $(bcftools view -H \
      -i 'INFO/CLNREVSTAT=="reviewed_by_expert_panel" && INFO/GENEINFO~"^BRCA[12]:"' \
      clinvar.vcf.gz | wc -l)"
  } | tee "$LOGS/clinvar_counts.txt"
  mark clinvar
fi

# ---------- 3. HG002 reads for the panel genes only ----------
cd "$DATA/hg002"
if ! done_ hg002; then
  log "3. Slicing HG002 300x GRCh38 BAM to the panel genes (remote, no full download)"
  get "$HG002_BAM.bai" HG002.GRCh38.300x.bam.bai
  samtools view -H -X "$HG002_BAM" HG002.GRCh38.300x.bam.bai > source_header.sam
  if grep 'SN:chr17' source_header.sam >/dev/null; then PFX=chr; else PFX=; fi
  log "   contig names in source BAM use prefix: '${PFX:-none}'"
  # gene span +/- 5 kb
  awk -v p="$PFX" 'BEGIN{OFS="\t"} {c=$1; sub(/^chr/,"",c); s=$2-5000; if(s<0)s=0; print p c, s, $3+5000, $4}' \
      "$GENES" > slice_regions.bed
  samtools view -@ "$THREADS" -b -M -L slice_regions.bed \
      -X "$HG002_BAM" HG002.GRCh38.300x.bam.bai -o HG002_panel_300x.source.bam
  # back to paired FASTQ (secondary/supplementary dropped; duplicates kept on purpose)
  samtools collate -@ "$THREADS" -u -O HG002_panel_300x.source.bam tmp_collate \
    | samtools fastq -@ "$THREADS" -n \
        -1 HG002_panel_R1.fastq.gz -2 HG002_panel_R2.fastq.gz \
        -0 /dev/null -s /dev/null -
  R1=$(( $(zcat HG002_panel_R1.fastq.gz | wc -l) / 4 ))
  R2=$(( $(zcat HG002_panel_R2.fastq.gz | wc -l) / 4 ))
  RLEN=$(zcat HG002_panel_R1.fastq.gz | awk 'NR%4==2{s+=length($0); n++} n==10000{exit} END{printf "%.0f", s/n}') || true
  {
    echo "HG002 panel slice (source: HG002.GRCh38.300x.bam, NHGRI Illumina 300x, GIAB)"
    echo "  read pairs R1/R2: $R1 / $R2"
    echo "  mean read length (first 10k): $RLEN"
  } | tee "$LOGS/hg002_slice_counts.txt"
  record HG002_panel_R1.fastq.gz "$HG002_BAM" "panel slice +/-5kb, R1"
  record HG002_panel_R2.fastq.gz "$HG002_BAM" "panel slice +/-5kb, R2"
  mark hg002
fi

# ---------- 4. GRCh38 reference (no-alt analysis set) + BWA index ----------
cd "$DATA/reference"
if ! done_ reference; then
  log "4. GRCh38 no-alt analysis set + prebuilt BWA index"
  get "$NCBI_REF/$REF.fna.gz" "$REF.fna.gz"
  record "$REF.fna.gz" "$NCBI_REF/$REF.fna.gz" "GRCh38 no-alt analysis set (GIAB-compatible)"
  [ -f "$REF.fna" ] || gunzip -k "$REF.fna.gz"
  samtools faidx "$REF.fna"
  samtools dict "$REF.fna" -o "${REF}.dict"
  if get "$NCBI_REF/$REF.fna.bwa_index.tar.gz" "$REF.fna.bwa_index.tar.gz"; then
    tar -xzf "$REF.fna.bwa_index.tar.gz"
    record "$REF.fna.bwa_index.tar.gz" "$NCBI_REF/$REF.fna.bwa_index.tar.gz" "prebuilt BWA index"
  else
    log "   prebuilt index not available; it will be built with 'bwa index' in week 3"
  fi
  ls -lh | tee "$LOGS/reference_files.txt"
  mark reference
fi

# ---------- 5. REVEL scores (for PP3/BP4), prepared for the VEP plugin ----------
cd "$DATA/revel"
if ! done_ revel; then
  log "5. REVEL v1.3 (download ~0.5 GB, unzipped ~6 GB, then sorted for GRCh38)"
  get "$REVEL_URL" revel-v1.3_all_chromosomes.zip
  record revel-v1.3_all_chromosomes.zip "$REVEL_URL" "REVEL v1.3 (non-commercial licence)"
  # unzip and sort inside Ubuntu (much faster than on C:), write the final file to data/revel
  unzip -o revel-v1.3_all_chromosomes.zip -d "$SCRATCH"
  tr ',' '\t' < "$SCRATCH/revel_with_transcript_ids" | sed '1s/.*/#&/' > "$SCRATCH/revel_tab.tsv"
  head -n1 "$SCRATCH/revel_tab.tsv" > "$SCRATCH/header.tsv"
  tail -n +2 "$SCRATCH/revel_tab.tsv" | awk '$3 != "."' \
    | sort -S 3G -T "$SCRATCH" -k1,1 -k3,3n \
    | cat "$SCRATCH/header.tsv" - | bgzip -@ "$THREADS" -c > revel_v1.3_grch38.tsv.gz
  tabix -f -s 1 -b 3 -e 3 revel_v1.3_grch38.tsv.gz
  rm -f "$SCRATCH/revel_tab.tsv" "$SCRATCH/header.tsv" "$SCRATCH/revel_with_transcript_ids"
  record revel_v1.3_grch38.tsv.gz "derived from $REVEL_URL" "sorted on GRCh38 position for VEP REVEL plugin"
  mark revel
fi

# ---------- 6. VEP cache (largest download, ~25-30 GB) ----------
cd "$DATA/vep_cache"
if ! done_ vep; then
  log "6. Ensembl VEP cache release $VEP_RELEASE GRCh38 (includes gnomAD v4.1 frequencies)"
  get "$VEP_URL" "homo_sapiens_vep_${VEP_RELEASE}_GRCh38.tar.gz"
  record "homo_sapiens_vep_${VEP_RELEASE}_GRCh38.tar.gz" "$VEP_URL" "Ensembl $VEP_RELEASE indexed cache"
  tar -xzf "homo_sapiens_vep_${VEP_RELEASE}_GRCh38.tar.gz"
  mark vep
fi

# ---------- 7. VEP Docker image matching the cache ----------
if ! done_ "$DATA/vep_cache/docker"; then
  log "7. Pulling VEP Docker image (release $VEP_RELEASE)"
  for tag in "release_${VEP_RELEASE}.2" "release_${VEP_RELEASE}.1" "release_${VEP_RELEASE}.0"; do
    if docker pull "ensemblorg/ensembl-vep:$tag"; then
      echo "vep docker: ensemblorg/ensembl-vep:$tag" >> "$LOGS/tool_versions_${TODAY}.txt"
      mark "$DATA/vep_cache/docker"; break
    fi
  done
fi

log "ALL DONE. Disk use:"
du -sh "$DATA"/* | tee "$LOGS/data_disk_use.txt"
log "Inventory: $INV"
