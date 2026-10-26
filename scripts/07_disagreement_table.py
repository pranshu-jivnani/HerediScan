"""Group the ClinVar disagreements into categories, each with a count, an example and a reason (Part 18).

Input:  results/clinvar_validation/classification/clinvar_validation_disagreements.tsv (from script 06)
Output: results/clinvar_validation/classification/disagreement_categories.tsv  (Discussion table)
Run from the code folder:  python scripts/07_disagreement_table.py
"""
from pathlib import Path

import pandas as pd

OUT_DIR = Path("/mnt/c/HerediScan/results/clinvar_validation/classification")

GROUP = {"Pathogenic": "P/LP", "Likely_pathogenic": "P/LP", "Likely pathogenic": "P/LP",
         "Benign": "B/LB", "Likely_benign": "B/LB", "Likely benign": "B/LB",
         "Uncertain_significance": "VUS", "VUS": "VUS"}

# VEP words meaning "in or near a splice site, or in an intron"
NEAR_SPLICE = ("splice_region", "splice_donor_region", "splice_donor_5th_base",
               "splice_polypyrimidine_tract", "intron_variant")

REASONS = {
    "LoF in a region with in-frame isoform rescue":
        "Experts use gene-specific PVS1 rules: naturally occurring in-frame isoforms (e.g. BRCA1 exons 9-10) "
        "can rescue function; HerediScan's generic PVS1 cannot know this",
    "Missense near a splice site, experts cautious":
        "Only computational benign evidence (BP4); experts keep VUS because the variant may affect splicing",
    "Pathogenic missense, computational evidence only":
        "HerediScan has only REVEL (PP3) and PM2; experts add functional assay results and BayesDel",
    "Pathogenic truncation near the protein end":
        "Simple last-exon rule gives only PVS1_Moderate; experts know the protein's end regions are critical",
    "Pathogenic near-splice variant":
        "No splice prediction (no SpliceAI) and no RNA evidence, so only PM2_Supporting or nothing",
    "Benign synonymous absent from gnomAD":
        "BP7 (-1) and PM2_Supporting (+1) cancel out to 0 points",
    "Benign missense, weak or no evidence":
        "REVEL in the uncertain middle or above the PP3 cut-off; experts add functional, co-occurrence and family data",
    "Benign near-splice or intronic variant":
        "No benign evidence is available without splice prediction",
    "Other":
        "In-frame insertions/deletions or UTR variants, which no HerediScan rule covers",
}

def category(row):
    """Put one disagreement into a category, using the expert's group, ours, the consequence and the evidence."""
    expert, ours = row["expert_group"], row["herediscan_group"]
    consequence, evidence = row["consequence"], str(row["evidence"])
    if ours == "P/LP":
        return "LoF in a region with in-frame isoform rescue"
    if expert == "VUS":
        return "Missense near a splice site, experts cautious"
    if expert == "P/LP":
        if "missense" in consequence:
            return "Pathogenic missense, computational evidence only"
        if "PVS1_Moderate" in evidence:
            return "Pathogenic truncation near the protein end"
        if any(word in consequence for word in NEAR_SPLICE):
            return "Pathogenic near-splice variant"
        return "Other"
    if "BP7" in evidence:
        return "Benign synonymous absent from gnomAD"
    if "missense" in consequence:
        return "Benign missense, weak or no evidence"
    if any(word in consequence for word in NEAR_SPLICE):
        return "Benign near-splice or intronic variant"
    return "Other"


# ---- Read the disagreements and categorise each one ----
table = pd.read_csv(OUT_DIR / "clinvar_validation_disagreements.tsv", sep="\t")
table["expert_group"] = table["clinvar_label"].map(GROUP)
table["herediscan_group"] = table["label"].map(GROUP)
table["category"] = table.apply(category, axis=1)
table["example"] = table["gene"] + " " + table["hgvsc"]

# ---- One row per category: count, one example, and the reason ----
summary = (table.groupby(["expert_group", "herediscan_group", "category"])
                .agg(variants=("category", "size"), example=("example", "first"))
                .reset_index()
                .sort_values("variants", ascending=False))
summary["reason"] = summary["category"].map(REASONS)

summary.to_csv(OUT_DIR / "disagreement_categories.tsv", sep="\t", index=False)
table.to_csv(OUT_DIR / "clinvar_validation_disagreements_categorised.tsv", sep="\t", index=False)
print(summary[["expert_group", "herediscan_group", "category", "variants", "example"]].to_string(index=False))
print(f"\nTotal disagreements: {summary['variants'].sum()}")

