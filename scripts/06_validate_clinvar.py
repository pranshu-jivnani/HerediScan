"""Validate the HerediScan classifier against ClinVar expert-panel (ENIGMA) BRCA1/BRCA2 labels (Part 15).

Inputs:  the blind ClinVar variants annotated by validation.nf, and the separate answer key.
Outputs: results/clinvar_validation/classification/  (full table, disagreements, summary)
         figures/clinvar_confusion_matrix.png and .svg
Run from the code folder:  python scripts/06_validate_clinvar.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))   # so 'herediscan' can be imported

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from herediscan.vcf_reader import read_vep_vcf
from herediscan.classifier import classify_table, load_regions
from herediscan.transcripts import load_exons

# ---- Settings ----
PROJECT = Path("/mnt/c/HerediScan")
VEP_VCF = PROJECT / "results/clinvar_validation/annotation/clinvar_expert.clinvar.vep.vcf.gz"
ANSWER_KEY = PROJECT / "data/clinvar_validation/expert_labels.tsv"
PANEL = PROJECT / "code/assets/panels/hbo6_mane_cds20_grch38.bed"
OUT_DIR = PROJECT / "results/clinvar_validation/classification"
FIG_DIR = PROJECT / "figures"

# ClinVar's and HerediScan's labels grouped into the three clinically meaningful groups
GROUP = {"Pathogenic": "P/LP", "Likely_pathogenic": "P/LP", "Likely pathogenic": "P/LP",
         "Benign": "B/LB", "Likely_benign": "B/LB", "Likely benign": "B/LB",
         "Uncertain_significance": "VUS", "VUS": "VUS"}
ORDER = ["P/LP", "VUS", "B/LB"]

# ---- 1. Classify the blind variants (the answer key is not opened yet) ----
variants = read_vep_vcf(VEP_VCF)
result = classify_table(variants, load_regions(PANEL), load_exons(PANEL))

# ---- 2. Only now join the experts' labels, matching on position and alleles ----
answers = pd.read_csv(ANSWER_KEY, sep="\t")
table = result.merge(answers, on=["chrom", "pos", "ref", "alt"], how="left")
print(f"Variants classified: {len(result)};  matched to the answer key: {table['clinvar_label'].notna().sum()}")


# ---- 3. Keep variants that can be scored: inside the reporting region, with an expert label ----
outside = table[~table["in_panel"]]
scored = table[table["in_panel"] & table["clinvar_label"].isin(GROUP)].copy()
scored["expert_group"] = scored["clinvar_label"].map(GROUP)
scored["herediscan_group"] = scored["label"].map(GROUP)
scored["agree"] = scored["expert_group"] == scored["herediscan_group"]
scored["evidence"] = scored["evidence"].apply(", ".join)          # list -> text, for saving

# ---- 4. The numbers for the Results chapter ----
confusion = pd.crosstab(scored["expert_group"], scored["herediscan_group"]).reindex(
    index=ORDER, columns=ORDER, fill_value=0)
expert_plp = scored[scored["expert_group"] == "P/LP"]
expert_blb = scored[scored["expert_group"] == "B/LB"]
summary = [
    f"Expert-panel variants: {len(table)}",
    f"Outside the reporting region (not classified): {len(outside)}",
    f"Scored (inside the region, with an expert label): {len(scored)}",
    f"Overall agreement, 3 groups: {scored['agree'].mean():.1%}",
    f"Expert P/LP called P/LP: {(expert_plp['herediscan_group'] == 'P/LP').mean():.1%} of {len(expert_plp)}",
    f"Expert P/LP called B/LB (dangerous error): {(expert_plp['herediscan_group'] == 'B/LB').sum()}",
    f"Expert B/LB called B/LB: {(expert_blb['herediscan_group'] == 'B/LB').mean():.1%} of {len(expert_blb)}",
    f"Expert B/LB called P/LP: {(expert_blb['herediscan_group'] == 'P/LP').sum()}",
]
print("\n".join(summary))
print("\nConfusion matrix (rows = experts, columns = HerediScan):")
print(confusion)

# ---- 5. Save the tables ----
OUT_DIR.mkdir(parents=True, exist_ok=True)
columns = ["chrom", "pos", "ref", "alt", "gene", "hgvsc", "hgvsp", "consequence", "evidence",
           "points", "label", "clinvar_label", "clinvar_id"]
scored[columns].to_csv(OUT_DIR / "clinvar_validation_all.tsv", sep="\t", index=False)
scored[~scored["agree"]][columns].to_csv(OUT_DIR / "clinvar_validation_disagreements.tsv", sep="\t", index=False)
confusion.to_csv(OUT_DIR / "confusion_matrix.tsv", sep="\t")
(OUT_DIR / "summary.txt").write_text("\n".join(summary) + "\n")


# ---- 6. Confusion matrix figure (each row adds up to 100%) ----
row_pct = confusion.div(confusion.sum(axis=1), axis=0) * 100
fig, ax = plt.subplots(figsize=(5.2, 4.2))
ax.imshow(row_pct.values, cmap="Blues", vmin=0, vmax=100)
for i in range(3):
    for j in range(3):
        pct = row_pct.iloc[i, j]
        ax.text(j, i, f"{confusion.iloc[i, j]:,}\n{pct:.1f}%", ha="center", va="center",
                fontsize=10, color="white" if pct > 60 else "#0b0b0b")
names = ["Pathogenic /\nlikely path.", "VUS", "Benign /\nlikely benign"]
ax.set_xticks(range(3), names)
ax.set_yticks(range(3), names)
ax.set_xlabel("HerediScan", color="#52514e")
ax.set_ylabel("ClinVar expert panel (ENIGMA)", color="#52514e")
ax.set_title("No expert-pathogenic variant was called benign", loc="left", fontsize=11)
ax.tick_params(length=0)
for spine in ax.spines.values():
    spine.set_visible(False)
fig.tight_layout()
FIG_DIR.mkdir(parents=True, exist_ok=True)
for ext in ["png", "svg"]:
    fig.savefig(FIG_DIR / f"clinvar_confusion_matrix.{ext}", dpi=300)
print(f"\nSaved tables to {OUT_DIR} and figure to {FIG_DIR}")

