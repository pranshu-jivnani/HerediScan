"""Make the HerediScan exon panel (BED file).

Takes the MANE Select coding exons (CDS) of the six genes from the
MANE v1.5 GTF and adds 20 bases on each side to include splice sites.
"""
import gzip
from pathlib import Path

# ---- Settings ----
GTF = Path("/mnt/c/HerediScan/data/mane/MANE.GRCh38.v1.5.ensembl_genomic.gtf.gz")
OUT = Path("/mnt/c/HerediScan/code/assets/panels/hbo6_mane_cds20_grch38.bed")
GENES = ["BRCA1", "BRCA2", "PALB2", "TP53", "ATM", "CHEK2"]
PAD = 20          # bases added on each side of every coding exon
FEATURE = "CDS"   # "CDS" = coding exons (option A); "exon" = all exons incl. UTRs (option B)

# ---- 1. Read the GTF and keep the coding exons of our six genes ----
regions = []   # each item will be: [chromosome, start, end, name]
with gzip.open(GTF, "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue                              # skip comment lines
        cols = line.rstrip("\n").split("\t")      # a GTF line has 9 columns separated by tabs
        chrom, feature, info = cols[0], cols[2], cols[8]
        start, end = int(cols[3]), int(cols[4])
        if feature != FEATURE or 'tag "MANE_Select"' not in info:
            continue                              # not a coding exon of a MANE Select transcript
        gene = info.split('gene_name "')[1].split('"')[0]
        if gene not in GENES:
            continue                              # not one of our six genes
        exon = info.split("exon_number ")[1].split(";")[0]
        # GTF counts from 1, BED counts from 0: subtract 1 from the start
        regions.append([chrom, start - 1 - PAD, end + PAD, f"{gene}_ex{exon}"])

# ---- 2. Sort the exons by position and save them as a BED file ----
regions.sort(key=lambda r: (r[0], r[1]))
OUT.parent.mkdir(parents=True, exist_ok=True)
with open(OUT, "w") as out:
    for chrom, start, end, name in regions:
        out.write(f"{chrom}\t{start}\t{end}\t{name}\n")

# ---- 3. Print a summary for each gene, to check against known numbers ----
print(f"Saved {len(regions)} regions to {OUT}")
for gene in GENES:
    rows = [r for r in regions if r[3].startswith(gene + "_")]
    coding_bp = sum(r[2] - r[1] - 2 * PAD for r in rows)
    print(f"{gene}\t{len(rows)} coding exons\t{coding_bp:,} coding bases\t{coding_bp // 3:,} codons")       