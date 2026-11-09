"""Extra result C: agreement with the ClinVar expert panels by gene and by variant type, for all five genes.

Inputs:  results/clinvar_validation/classification/clinvar_validation_all.tsv (BRCA1/BRCA2, script 06)
         results/clinvar_validation_other/classification/clinvar_other_all.tsv (TP53/ATM/PALB2, script 16)
Outputs: results/clinvar_breakdown/agreement_by_gene_and_type.tsv (counts, agreement, errors per cell)
         figures/clinvar_agreement_by_gene_and_type.png and .svg (heatmap)
No new classification is done: this only regroups the two validation tables.
Run from the code folder:  python scripts/17_agreement_by_gene_and_type.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

PROJECT = Path("/mnt/c/HerediScan")
TABLES = [PROJECT / "results/clinvar_validation/classification/clinvar_validation_all.tsv",
          PROJECT / "results/clinvar_validation_other/classification/clinvar_other_all.tsv"]
OUT_DIR = PROJECT / "results/clinvar_breakdown"
FIG_DIR = PROJECT / "figures"
GENES = ["BRCA1", "BRCA2", "PALB2", "ATM", "TP53"]
TYPES = ["Truncating", "Canonical splice", "Missense", "In-frame", "Synonymous", "Intronic / near splice"]
MIN_N = 5                     # cells with fewer variants are shown as counts only, without a percentage

GROUP = {"Pathogenic": "P/LP", "Likely_pathogenic": "P/LP", "Likely pathogenic": "P/LP",
         "Pathogenic/Likely_pathogenic": "P/LP",
         "Benign": "B/LB", "Likely_benign": "B/LB", "Likely benign": "B/LB", "Benign/Likely_benign": "B/LB",
         "Uncertain_significance": "VUS", "VUS": "VUS"}


def variant_type(consequence):
    """VEP consequence (e.g. 'missense_variant&splice_region_variant') -> one variant type, most severe first."""
    terms = set(consequence.split("&"))
    if terms & {"frameshift_variant", "stop_gained", "start_lost"}:
        return "Truncating"
    if terms & {"splice_acceptor_variant", "splice_donor_variant"}:
        return "Canonical splice"
    if "missense_variant" in terms:
        return "Missense"
    if terms & {"inframe_deletion", "inframe_insertion", "protein_altering_variant"}:
        return "In-frame"
    if "synonymous_variant" in terms:
        return "Synonymous"
    return "Intronic / near splice"


table = pd.concat([pd.read_csv(path, sep="\t") for path in TABLES], ignore_index=True)
table["type"] = table["consequence"].map(variant_type)
table["expert"] = table["clinvar_label"].map(GROUP)
table["herediscan"] = table["label"].map(GROUP)
table["agree"] = table["expert"] == table["herediscan"]
table["plp_called_blb"] = (table["expert"] == "P/LP") & (table["herediscan"] == "B/LB")
table["blb_called_plp"] = (table["expert"] == "B/LB") & (table["herediscan"] == "P/LP")

# one row per gene x type, plus 'All genes' rows and 'All types' columns
rows = []
for gene in GENES + ["All genes"]:
    for kind in TYPES + ["All types"]:
        part = table[((table["gene"] == gene) | (gene == "All genes")) & ((table["type"] == kind) | (kind == "All types"))]
        rows.append({"gene": gene, "type": kind, "variants": len(part),
                     "agreement_pct": round(100 * part["agree"].mean(), 1) if len(part) else None,
                     "expert_plp": int((part["expert"] == "P/LP").sum()),
                     "plp_called_blb": int(part["plp_called_blb"].sum()),
                     "blb_called_plp": int(part["blb_called_plp"].sum())})
breakdown = pd.DataFrame(rows)
OUT_DIR.mkdir(parents=True, exist_ok=True)
breakdown.to_csv(OUT_DIR / "agreement_by_gene_and_type.tsv", sep="\t", index=False)

print(f"Variants: {len(table)} (BRCA1/BRCA2 and TP53/ATM/PALB2 validation sets together)")
print("\nAgreement % (variants) by gene and type:")
show = breakdown.assign(cell=[f"{p:.0f}% ({n})" if n >= MIN_N else (f"n={n}" if n else "-")
                              for p, n in zip(breakdown["agreement_pct"].fillna(0), breakdown["variants"])])
print(show.pivot(index="gene", columns="type", values="cell").reindex(index=GENES + ["All genes"],
                                                                   columns=TYPES + ["All types"]).to_string())
errors = breakdown[(breakdown["gene"] == "All genes") & (breakdown["type"] != "All types")]
print("\nExpert P/LP called B/LB, by type:", ", ".join(f"{t} {n}" for t, n in zip(errors["type"], errors["plp_called_blb"])))
print("Expert B/LB called P/LP, by type:", ", ".join(f"{t} {n}" for t, n in zip(errors["type"], errors["blb_called_plp"])))

# heatmap: agreement % per cell; cells with fewer than MIN_N variants are left grey with their count
pct = breakdown.pivot(index="gene", columns="type", values="agreement_pct").reindex(
    index=GENES + ["All genes"], columns=TYPES + ["All types"])
count = breakdown.pivot(index="gene", columns="type", values="variants").reindex(
    index=GENES + ["All genes"], columns=TYPES + ["All types"])
shown = pct.where(count >= MIN_N)
fig, ax = plt.subplots(figsize=(11, 4.8))
ax.imshow(shown.values.astype(float), cmap="Blues", vmin=0, vmax=100, aspect="auto")
for i in range(len(shown.index)):
    for j in range(len(shown.columns)):
        n = int(count.iloc[i, j])
        if n >= MIN_N:
            value = shown.iloc[i, j]
            ax.text(j, i, f"{value:.0f}%\nn={n:,}", ha="center", va="center", fontsize=9,
                    color="white" if value > 60 else "#0b0b0b")
        else:
            ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, color="#ececec"))
            ax.text(j, i, f"n={n}" if n else "-", ha="center", va="center", fontsize=9, color="#6b6a66")
ax.set_xticks(range(len(shown.columns)), [c.replace(" / ", " /\n").replace("Canonical ", "Canonical\n")
                                         for c in shown.columns], fontsize=9)
ax.set_yticks(range(len(shown.index)), shown.index, fontsize=10)
ax.axhline(len(GENES) - 0.5, color="white", linewidth=3)
ax.axvline(len(TYPES) - 0.5, color="white", linewidth=3)
ax.set_title("Agreement with ClinVar expert panels (3 groups), by gene and variant type", loc="left", fontsize=11)
ax.tick_params(length=0)
for spine in ax.spines.values():
    spine.set_visible(False)
fig.tight_layout()
FIG_DIR.mkdir(parents=True, exist_ok=True)
for ext in ["png", "svg"]:
    fig.savefig(FIG_DIR / f"clinvar_agreement_by_gene_and_type.{ext}", dpi=300, bbox_inches="tight")
print(f"\nSaved: {OUT_DIR / 'agreement_by_gene_and_type.tsv'}")
print(f"Saved: {FIG_DIR / 'clinvar_agreement_by_gene_and_type.png'} (and .svg)")
