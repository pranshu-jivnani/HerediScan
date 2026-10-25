"""ACMG/AMP evidence rules used by HerediScan (Richards et al. 2015, with ClinGen SVI refinements).

Each rule looks at ONE variant (one row of the table from vcf_reader) and returns the
evidence code it meets, for example 'PP3_Moderate', or None if the rule does not apply.
ClinVar labels are never used here.
"""
import pandas as pd

# ---- Thresholds (all explained in the Methods chapter) ----
BA1_AF = 0.05           # stand-alone benign: more common than 5% in gnomAD
BS1_AF = 0.01           # strong benign: more common than 1% in gnomAD

# REVEL calibration for missense variants (Pejaver et al. 2022), strongest level first
PP3_REVEL = [(0.932, "PP3_Strong"), (0.773, "PP3_Moderate"), (0.644, "PP3")]
BP4_REVEL = [(0.016, "BP4_Strong"), (0.183, "BP4_Moderate"), (0.290, "BP4")]

# consequences that are expected to destroy the gene's function (loss of function)
LOF_CONSEQUENCES = {"stop_gained", "frameshift_variant", "splice_donor_variant",
                    "splice_acceptor_variant", "start_lost"}


def population_af(variant):
    """Overall gnomAD v4.1 frequency: the higher of exomes and genomes, or None if absent from both."""
    values = [v for v in (variant["gnomad_exomes_af"], variant["gnomad_genomes_af"]) if not pd.isna(v)]
    return max(values) if values else None


# ---- Population frequency rules ----

def ba1(variant):
    """BA1 (stand-alone benign): more common in gnomAD than a rare disease gene variant can be."""
    af = population_af(variant)
    if af is not None and af > BA1_AF:
        return "BA1"
    return None


def bs1(variant):
    """BS1 (strong benign): common, but not common enough for BA1."""
    af = population_af(variant)
    if af is not None and BS1_AF < af <= BA1_AF:
        return "BS1"
    return None


def pm2(variant):
    """PM2_Supporting (pathogenic, supporting): never seen in gnomAD (ClinGen SVI downgraded PM2 to Supporting)."""
    if population_af(variant) is None:
        return "PM2_Supporting"
    return None


# ---- Variant effect rules ----

def _consequences(variant):
    """VEP joins several consequences with '&', e.g. 'splice_region_variant&intron_variant'."""
    return set(variant["consequence"].split("&"))


def pvs1(variant):
    """PVS1 (very strong pathogenic): the variant is expected to destroy the gene's function.

    Reduced to PVS1_Moderate in the last exon, where the faulty message may escape
    nonsense-mediated decay (e.g. BRCA2 p.Lys3326Ter, a known benign last-exon stop).
    """
    if not _consequences(variant) & LOF_CONSEQUENCES:
        return None
    exon = variant["exon"]                     # e.g. '27/27' = exon 27 of 27
    if exon and "/" in exon:
        number, total = exon.split("/")
        if number == total:
            return "PVS1_Moderate"
    return "PVS1"


def pp3(variant):
    """PP3 (pathogenic, computational): high REVEL score for a missense variant."""
    revel = variant["revel"]
    if "missense_variant" not in _consequences(variant) or pd.isna(revel):
        return None
    for threshold, code in PP3_REVEL:
        if revel >= threshold:
            return code
    return None


def bp4(variant):
    """BP4 (benign, computational): low REVEL score for a missense variant."""
    revel = variant["revel"]
    if "missense_variant" not in _consequences(variant) or pd.isna(revel):
        return None
    for threshold, code in BP4_REVEL:
        if revel <= threshold:
            return code
    return None


SPLICE_CONSEQUENCES = {"splice_region_variant", "splice_donor_region_variant", "splice_donor_5th_base_variant",
                       "splice_polypyrimidine_tract_variant", "splice_donor_variant", "splice_acceptor_variant"}


def bp7(variant):
    """BP7 (benign, supporting): synonymous variant that is not in or near a splice site.

    ACMG also asks for a splicing prediction; HerediScan has none (no SpliceAI), so any variant
    that VEP flags as in or near a splice region is excluded instead (a conservative substitute).
    """
    consequences = _consequences(variant)
    if "synonymous_variant" in consequences and not consequences & SPLICE_CONSEQUENCES:
        return "BP7"
    return None


# ---- Run all rules on one variant ----

RULES = [ba1, bs1, pm2, pvs1, pp3, bp4, bp7]


def evaluate(variant):
    """Return the list of evidence codes this variant meets, e.g. ['BS1', 'BP4']."""
    codes = []
    for rule in RULES:
        code = rule(variant)
        if code is not None:
            codes.append(code)
    return codes