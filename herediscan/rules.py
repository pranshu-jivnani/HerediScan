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

# PVS1 method: True = ClinGen decision tree (tested, git tag v0.3-pvs1-tree);
# False = simpler last-exon rule (chosen for the final classifier, see Methods)
USE_PVS1_TREE = False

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
    """PVS1 (pathogenic): the variant is expected to destroy the gene's function.

    Follows the ClinGen PVS1 decision tree (Abou Tayoun et al. 2018), simplified:
    - stop/frameshift that undergoes nonsense-mediated decay (NMD)  -> PVS1
    - stop/frameshift that escapes NMD and removes > 10% of the protein -> PVS1_Strong
    - stop/frameshift that escapes NMD and removes <= 10% of the protein -> PVS1_Moderate
    - start codon lost -> PVS1_Moderate
    - canonical splice site (+/-1, 2) -> PVS1 (exon-skipping effects not modelled: limitation)
    The tree's "is the removed region critical?" question needs gene-specific knowledge and is not used.
    """
    consequences = _consequences(variant)
    if not consequences & LOF_CONSEQUENCES:
        return None
    if not USE_PVS1_TREE:                      # simpler rule chosen for the final classifier
        exon = variant["exon"]
        if exon and "/" in exon and exon.split("/")[0] == exon.split("/")[1]:
            return "PVS1_Moderate"             # last exon
        return "PVS1"
    if "start_lost" in consequences:
        return "PVS1_Moderate"
    if consequences & {"splice_donor_variant", "splice_acceptor_variant"}:
        return "PVS1"
    if not variant.get("escapes_nmd", False):
        return "PVS1"
    position, length = variant.get("protein_position"), variant.get("protein_length")
    if not pd.isna(position) and not pd.isna(length) and (length - position) / length > 0.10:
        return "PVS1_Strong"
    return "PVS1_Moderate"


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