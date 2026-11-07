"""Part 26b, step 1: choose the variants for the evaluation of the LLM explanations.

Input:  results/clinvar_validation/classification/clinvar_validation_all.tsv (HerediScan's classification
        of the 6,609 ClinVar expert-panel BRCA1/BRCA2 variants, from script 06)
Output: results/llm_eval/eval_set.tsv (one row per chosen variant)

Every combination of evidence codes that HerediScan gave in that set is a "pattern" (e.g. 'PM2_Supporting, PVS1').
Up to 2 variants are picked at random (seed 42) from each pattern, so every kind of evidence is explained at
least once and the common patterns do not crowd out the rare ones.
The 28 spike-in variants were used to develop the prompt, so they are removed first: testing on them
would flatter the results (like testing a student on the questions they practised with).
Run from the code folder:  python scripts/11_llm_eval_set.py
"""
from pathlib import Path

import pandas as pd

PROJECT = Path("/mnt/c/HerediScan")
CLINVAR = PROJECT / "results" / "clinvar_validation" / "classification" / "clinvar_validation_all.tsv"
DEVELOPMENT = PROJECT / "results" / "spikein" / "classification" / "HG002_spikein.dv.vep.classified.tsv"
OUT_DIR = PROJECT / "results" / "llm_eval"
PER_PATTERN = 2          # variants picked from each evidence pattern
SEED = 42                # fixed, so the same variants are picked every time

table = pd.read_csv(CLINVAR, sep="\t")
table["pattern"] = table["evidence"].fillna("none")        # variants with no evidence form their own pattern

# remove the variants already used to develop the prompt (same gene and cDNA change)
development = pd.read_csv(DEVELOPMENT, sep="\t")
used = set(zip(development["gene"], development["hgvsc"]))
is_used = [(gene, hgvsc) in used for gene, hgvsc in zip(table["gene"], table["hgvsc"])]
table = table[[not flag for flag in is_used]]

# shuffle all rows (seed 42), then keep the first 2 rows of each pattern = 2 random variants per pattern
shuffled = table.sample(frac=1, random_state=SEED)
chosen = (shuffled.groupby("pattern").head(PER_PATTERN)
                  .sort_values(["pattern", "gene", "pos"])
                  .reset_index(drop=True))
chosen.insert(0, "eval_id", [f"E{number:02d}" for number in range(1, len(chosen) + 1)])

OUT_DIR.mkdir(parents=True, exist_ok=True)
chosen.to_csv(OUT_DIR / "eval_set.tsv", sep="\t", index=False)

print(f"ClinVar variants removed because they were used to develop the prompt: {sum(is_used)}")
print(f"Evidence patterns: {table['pattern'].nunique()}")
print(f"Variants chosen: {len(chosen)}")
print("\nBy HerediScan label:")
print(chosen["label"].value_counts().to_string())
print("\nBy gene:")
print(chosen["gene"].value_counts().to_string())
print(f"\nSaved: {OUT_DIR / 'eval_set.tsv'}")