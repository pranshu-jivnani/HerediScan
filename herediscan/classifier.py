"""Combine ACMG evidence codes into one of five labels.

Uses the ClinGen-endorsed points system (Tavtigian et al. 2020): each code gives points,
pathogenic codes add and benign codes subtract, and the total decides the label.
"""
from herediscan.rules import evaluate, population_af
from herediscan.transcripts import escapes_nmd

POINTS = {"Supporting": 1, "Moderate": 2, "Strong": 4, "VeryStrong": 8}

# strength of each code when it is written without a suffix (e.g. 'BP4' rather than 'BP4_Moderate')
DEFAULT_STRENGTH = {"PVS1": "VeryStrong", "BS1": "Strong", "PP3": "Supporting", "BP4": "Supporting", "BP7": "Supporting"}


def code_points(code):
    """Points for one evidence code: positive = pathogenic, negative = benign.

    Examples: 'PVS1' -> +8, 'PP3_Moderate' -> +2, 'PM2_Supporting' -> +1, 'BS1' -> -4, 'BP4' -> -1.
    """
    name, _, strength = code.partition("_")
    if not strength:
        strength = DEFAULT_STRENGTH[name]
    points = POINTS[strength]
    return points if name.startswith("P") else -points


def classify(codes):
    """Return (label, total points) for a list of evidence codes. BA1 alone means Benign."""
    if "BA1" in codes:
        return "Benign", None
    total = sum(code_points(code) for code in codes)
    if total >= 10:
        label = "Pathogenic"
    elif total >= 6:
        label = "Likely pathogenic"
    elif total >= 0:
        label = "VUS"
    elif total >= -6:
        label = "Likely benign"
    else:
        label = "Benign"
    return label, total

# ---- Reporting region (the exon panel) ----

def load_regions(bed_path):
    """Read a BED file into {chromosome: [(start, end), ...]}. BED starts count from 0."""
    regions = {}
    with open(bed_path) as f:
        for line in f:
            chrom, start, end = line.split("\t")[:3]
            regions.setdefault(chrom, []).append((int(start), int(end)))
    return regions


def in_regions(chrom, pos, regions):
    """True if a VCF position (counted from 1) falls inside any region on that chromosome."""
    return any(start < pos <= end for start, end in regions.get(chrom, []))


# ---- Classify every variant in a table ----

OUTSIDE = "Not classified (outside reporting region)"


def classify_table(variants, regions, exons=None):
    """Add gnomad_af, in_panel, escapes_nmd, evidence, points and label columns to the table from vcf_reader.

    gnomad_af is the frequency the population rules (BA1, BS1, PM2) use: the higher of gnomAD exomes
    and genomes, or empty when the variant is absent from both.

    exons (from transcripts.load_exons) enables the 'last 50 bases of the second-last exon' NMD rule;
    without it, only the last-exon rule is used.
    """
    table = variants.copy()
    table["gnomad_af"] = [population_af(row) for _, row in table.iterrows()]
    table["in_panel"] = [in_regions(c, p, regions) for c, p in zip(table["chrom"], table["pos"])]
    table["escapes_nmd"] = [escapes_nmd(row, exons or {}) for _, row in table.iterrows()]
    table["evidence"] = table.apply(evaluate, axis=1)
    results = [classify(codes) if inside else (OUTSIDE, None)
               for codes, inside in zip(table["evidence"], table["in_panel"])]
    table["label"] = [label for label, _ in results]
    table["points"] = [points for _, points in results]
    return table

