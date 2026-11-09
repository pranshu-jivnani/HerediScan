"""Extra result A, step 2: validate the classifier against ClinVar expert-panel labels for TP53, ATM and PALB2.

The same method as script 06 (BRCA1/BRCA2): classify the blind variants first, only then join the answer key.
Inputs:  results/clinvar_validation_other/annotation/clinvar_expert.clinvar.vep.vcf.gz (from validation.nf)
         data/clinvar_validation_other/expert_labels.tsv (the answer key, from script 15)
Outputs: results/clinvar_validation_other/classification/ (all variants, disagreements, per-gene table, summary)
         figures/clinvar_other_confusion_matrix.png and .svg (one matrix per gene)
Run from the code folder:  python scripts/16_validate_clinvar_other.py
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
VEP_VCF = PROJECT / "results/clinvar_validation_other/annotation/clinvar_expert.clinvar.vep.vcf.gz"
ANSWER_KEY = PROJECT / "data/clinvar_validation_other/expert_labels.tsv"
PANEL = PROJECT / "code/assets/panels/hbo6_mane_cds20_grch38.bed"
OUT_DIR = PROJECT / "results/clinvar_validation_other/classification"
FIG_DIR = PROJECT / "figures"
GENES = ["TP53", "ATM", "PALB2"]

# ClinVar's and HerediScan's labels grouped into the three clinically meaningful groups (as in script 06)
GROUP = {"Pathogenic": "P/LP", "Likely_pathogenic": "P/LP", "Likely pathogenic": "P/LP",
         "Pathogenic/Likely_pathogenic": "P/LP",
         "Benign": "B/LB", "Likely_benign": "B/LB", "Likely benign": "B/LB", "Benign/Likely_benign": "B/LB",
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


def gene_row(name, part):
    """One row of the per-gene table: agreement and the clinically important errors."""
    plp = part[part["expert_group"] == "P/LP"]
    blb = part[part["expert_group"] == "B/LB"]
    vus = part[part["expert_group"] == "VUS"]
    share = lambda rows, group: round(100 * (rows["herediscan_group"] == group).mean(), 1) if len(rows) else None
    return {"gene": name, "scored": len(part), "agreement_pct": round(100 * part["agree"].mean(), 1),
            "expert_plp": len(plp), "plp_called_plp_pct": share(plp, "P/LP"),
            "plp_called_blb": int((plp["herediscan_group"] == "B/LB").sum()),
            "expert_vus": len(vus), "vus_called_vus_pct": share(vus, "VUS"),
            "expert_blb": len(blb), "blb_called_blb_pct": share(blb, "B/LB"),
            "blb_called_plp": int((blb["herediscan_group"] == "P/LP").sum())}


# ---- 4. The numbers for the Results chapter, per gene and together ----
per_gene = pd.DataFrame([gene_row(gene, scored[scored["gene"] == gene]) for gene in GENES]
                        + [gene_row("All three", scored)])
outside_per_gene = outside["gene"].value_counts().reindex(GENES, fill_value=0)
summary = [f"Expert-panel variants: {len(table)}",
           f"Outside the reporting region (not classified): {len(outside)} "
           f"({', '.join(f'{g} {n}' for g, n in outside_per_gene.items())})",
           f"Scored (inside the region, with an expert label): {len(scored)}",
           f"Expert P/LP called B/LB (dangerous error): {int(per_gene.iloc[-1]['plp_called_blb'])}",
           f"Expert B/LB called P/LP: {int(per_gene.iloc[-1]['blb_called_plp'])}"]
print("\n".join(summary))
print("\nPer gene:")
print(per_gene.to_string(index=False))

# ---- 5. Save the tables ----
OUT_DIR.mkdir(parents=True, exist_ok=True)
columns = ["chrom", "pos", "ref", "alt", "gene", "hgvsc", "hgvsp", "consequence", "evidence",
           "points", "label", "clinvar_label", "clinvar_id"]
scored[columns].to_csv(OUT_DIR / "clinvar_other_all.tsv", sep="\t", index=False)
scored[~scored["agree"]][columns].to_csv(OUT_DIR / "clinvar_other_disagreements.tsv", sep="\t", index=False)
per_gene.to_csv(OUT_DIR / "per_gene.tsv", sep="\t", index=False)
(OUT_DIR / "summary.txt").write_text("\n".join(summary) + "\n\n" + per_gene.to_string(index=False) + "\n")

# ---- 6. Figure: one confusion matrix per gene (each row adds up to 100%) ----
names = ["Pathogenic /\nlikely path.", "VUS", "Benign /\nlikely benign"]
fig, axes = plt.subplots(1, len(GENES), figsize=(13, 4.4))
for ax, gene in zip(axes, GENES):
    part = scored[scored["gene"] == gene]
    confusion = pd.crosstab(part["expert_group"], part["herediscan_group"]).reindex(
        index=ORDER, columns=ORDER, fill_value=0)
    row_pct = confusion.div(confusion.sum(axis=1).replace(0, 1), axis=0) * 100
    ax.imshow(row_pct.values, cmap="Blues", vmin=0, vmax=100)
    for i in range(3):
        for j in range(3):
            pct = row_pct.iloc[i, j]
            ax.text(j, i, f"{confusion.iloc[i, j]:,}\n{pct:.0f}%", ha="center", va="center",
                    fontsize=10, color="white" if pct > 60 else "#0b0b0b")
    ax.set_xticks(range(3), names, fontsize=9)
    ax.set_yticks(range(3), names if gene == GENES[0] else [""] * 3, fontsize=9)
    ax.set_xlabel("HerediScan", color="#52514e")
    ax.set_title(f"{gene} (n = {len(part)})", loc="left", fontsize=11)
    ax.tick_params(length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)
axes[0].set_ylabel("ClinVar expert panel", color="#52514e")
fig.tight_layout()
FIG_DIR.mkdir(parents=True, exist_ok=True)
for ext in ["png", "svg"]:
    fig.savefig(FIG_DIR / f"clinvar_other_confusion_matrix.{ext}", dpi=300, bbox_inches="tight")
print(f"\nSaved tables to {OUT_DIR} and figure to {FIG_DIR}")
