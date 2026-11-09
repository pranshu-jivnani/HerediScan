#!/usr/bin/env bash
# HerediScan extra result A: ClinVar expert-panel validation set for TP53, ATM and PALB2
# (the same steps as script 05 for BRCA1/BRCA2; CHEK2 has no expert-panel variants in this release).
# Makes (1) an answer key with the experts' labels and (2) a label-free VCF for the classifier.
# Run in Ubuntu with the herediscan environment:  bash scripts/15_clinvar_other_genes.sh
set -euo pipefail

CLINVAR=/mnt/c/HerediScan/data/clinvar/clinvar.vcf.gz      # same ClinVar release as script 05 (2026-10-04, GRCh38)
OUT=/mnt/c/HerediScan/data/clinvar_validation_other
mkdir -p "$OUT"

# 1. TP53/ATM/PALB2 records reviewed by an expert panel; -V ref skips records with no change.
#    'ATM:' also matches the gene GATM (chromosome 15), so ATM records must also be on chromosome 11
bcftools view \
    -i 'INFO/CLNREVSTAT="reviewed_by_expert_panel" && (INFO/GENEINFO~"TP53:" || INFO/GENEINFO~"PALB2:" || (INFO/GENEINFO~"ATM:" && CHROM="11"))' \
    -V ref -Oz -o "$OUT/expert_other_full.vcf.gz" "$CLINVAR"
COUNT=$(bcftools view -H "$OUT/expert_other_full.vcf.gz" | wc -l)
if [ "$COUNT" -eq 0 ]; then
    echo "Error: no variants selected - check the filter before running validation.nf" >&2
    exit 1
fi

# 2. Answer key: position, alleles, ClinVar ID and the experts' label (never given to the classifier)
echo -e "chrom\tpos\tref\talt\tclinvar_id\tgene_info\tclinvar_label" > "$OUT/expert_labels.tsv"
bcftools query -f 'chr%CHROM\t%POS\t%REF\t%ALT\t%ID\t%INFO/GENEINFO\t%INFO/CLNSIG\n' \
    "$OUT/expert_other_full.vcf.gz" >> "$OUT/expert_labels.tsv"

# 3. Label-free VCF for the classifier: remove ID and all INFO, rename 11/16/17 -> chr11/chr16/chr17
printf "11\tchr11\n16\tchr16\n17\tchr17\n" > "$OUT/chr_names.txt"
bcftools annotate -x ID,INFO --rename-chrs "$OUT/chr_names.txt" \
    -Oz -o "$OUT/expert_other_blind.vcf.gz" "$OUT/expert_other_full.vcf.gz"
bcftools index --tbi "$OUT/expert_other_blind.vcf.gz"

# 4. Summary
echo "Variants in the blind VCF: $(bcftools view -H "$OUT/expert_other_blind.vcf.gz" | wc -l)"
echo "Variants per gene:"
tail -n +2 "$OUT/expert_labels.tsv" | cut -f6 | cut -d: -f1 | sort | uniq -c
echo "Experts' labels:"
tail -n +2 "$OUT/expert_labels.tsv" | cut -f7 | sort | uniq -c
