#!/usr/bin/env bash
# HerediScan Part 15: build the ClinVar expert-panel BRCA1/BRCA2 validation set.
# Makes (1) an answer key with the experts' labels and (2) a label-free VCF for the classifier.
# Run in Ubuntu with the herediscan environment:  bash scripts/05_clinvar_validation_set.sh
set -euo pipefail

CLINVAR=/mnt/c/HerediScan/data/clinvar/clinvar.vcf.gz      # ClinVar release 2026-10-04 (GRCh38)
OUT=/mnt/c/HerediScan/data/clinvar_validation
mkdir -p "$OUT"

# 1. BRCA1/BRCA2 records reviewed by the expert panel (ENIGMA); -V ref skips records with no change
bcftools view \
    -i 'INFO/CLNREVSTAT="reviewed_by_expert_panel" && INFO/GENEINFO~"BRCA[12]:"' \
    -V ref -Oz -o "$OUT/expert_brca_full.vcf.gz" "$CLINVAR"

# 2. Answer key: position, alleles, ClinVar ID and the experts' label (never given to the classifier)
echo -e "chrom\tpos\tref\talt\tclinvar_id\tgene_info\tclinvar_label" > "$OUT/expert_labels.tsv"
bcftools query -f 'chr%CHROM\t%POS\t%REF\t%ALT\t%ID\t%INFO/GENEINFO\t%INFO/CLNSIG\n' \
    "$OUT/expert_brca_full.vcf.gz" >> "$OUT/expert_labels.tsv"

# 3. Label-free VCF for the classifier: remove ID and all INFO, rename 13 -> chr13 and 17 -> chr17
printf "13\tchr13\n17\tchr17\n" > "$OUT/chr_names.txt"
bcftools annotate -x ID,INFO --rename-chrs "$OUT/chr_names.txt" \
    -Oz -o "$OUT/expert_brca_blind.vcf.gz" "$OUT/expert_brca_full.vcf.gz"
bcftools index --tbi "$OUT/expert_brca_blind.vcf.gz"

# 4. Summary
echo "Variants in the blind VCF: $(bcftools view -H "$OUT/expert_brca_blind.vcf.gz" | wc -l)"
echo "Experts' labels:"
tail -n +2 "$OUT/expert_labels.tsv" | cut -f7 | sort | uniq -c

