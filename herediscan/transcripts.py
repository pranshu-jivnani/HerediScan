"""Transcript facts for the ClinGen PVS1 decision tree (Abou Tayoun et al. 2018).

Answers one question: is a premature stop expected to ESCAPE nonsense-mediated decay (NMD)?
It escapes if it lies in the last exon, or in the last 50 bases of the second-last exon.
"""

# DNA strand of each gene's MANE transcript ('-' = read from right to left on the chromosome)
STRAND = {"BRCA1": "-", "BRCA2": "+", "PALB2": "-", "TP53": "-", "ATM": "+", "CHEK2": "-"}
PAD = 20   # the exon panel adds 20 bases on each side of every coding exon (Part 7)


def load_exons(bed_path):
    """Read the exon panel into {(gene, exon number): (first base, last base)}, VCF counting (from 1)."""
    exons = {}
    with open(bed_path) as f:
        for line in f:
            chrom, start, end, name = line.rstrip("\n").split("\t")[:4]
            gene, number = name.split("_ex")
            exons[(gene, int(number))] = (int(start) + PAD + 1, int(end) - PAD)
    return exons


def escapes_nmd(variant, exons):
    """True if a stop or frameshift is expected to escape NMD (see the file description)."""
    exon = variant["exon"]
    if not exon or "/" not in exon:
        return False                                   # not inside an exon
    number, total = exon.split("/")
    number, total = int(number.split("-")[0]), int(total)
    if number == total:
        return True                                    # last exon
    if number == total - 1 and (variant["gene"], number) in exons:
        first, last = exons[(variant["gene"], number)]
        # distance to the exon's 3' end: the right end on '+' genes, the left end on '-' genes
        if STRAND[variant["gene"]] == "+":
            distance = last - variant["pos"]
        else:
            distance = variant["pos"] - first
        return distance < 50                           # last 50 bases of the second-last exon
    return False