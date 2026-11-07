"""Part 26b, step 4: summarise the evaluation of the LLM explanations.

Inputs (results/llm_eval/): marking_sheet.csv (the hand marks), run1.jsonl and run2.jsonl (answers and automatic checks)
Outputs: results/llm_eval/eval_per_variant.tsv (one row per answer: hand marks, automatic result, stability)
         results/llm_eval/eval_summary.tsv (one row per measure, for the Results chapter)
Run from the code folder:  python scripts/13_llm_eval_summary.py
"""
import json
from pathlib import Path

import pandas as pd

PROJECT = Path("/mnt/c/HerediScan")
EVAL_DIR = PROJECT / "results" / "llm_eval"
MARKS = ["label_ok", "evidence_ok", "added_facts", "overall", "notes"]
# kinds of problem, found by words in the notes (one answer can have more than one)
ISSUES = {"codes called points": "calls",
          "strength of a code not stated": "strength not stated",
          "'no points for or against' when +1 and -1 cancel": "no points for or against",
          "_Moderate read as the size of the effect": "confuses",
          "wrong reason or contradiction (misleading)": "wrong reason"}


def read_log(name):
    """One dictionary per answer, in the same order as the evaluation set."""
    with open(EVAL_DIR / name, encoding="utf-8") as log:
        return [json.loads(line) for line in log]


marks = pd.read_csv(EVAL_DIR / "marking_sheet.csv", encoding="utf-8-sig")
marks.columns = list(marks.columns[:-5]) + MARKS                      # short names for the 5 marking columns
for column in MARKS[:4]:
    marks[column] = marks[column].str.strip().str.lower()
marks["notes"] = marks["notes"].fillna("")
run1, run2 = read_log("run1.jsonl"), read_log("run2.jsonl")

# safety check: the logs and the sheet must list the same variants in the same order
assert [entry["variant"] for entry in run1] == list(marks["gene"] + " " + marks["hgvsc"])

marks["auto_passed"] = [entry["checks"]["passed"] for entry in run1]
marks["auto_failed_checks"] = [", ".join(name for name, ok in entry["checks"].items() if not ok and name != "passed")
                               for entry in run1]
marks["identical_in_run2"] = [first["answer"] == second["answer"] for first, second in zip(run1, run2)]
marks["same_auto_result_in_run2"] = [first["checks"]["passed"] == second["checks"]["passed"]
                                     for first, second in zip(run1, run2)]
keep = ["eval_id", "gene", "hgvsc", "evidence", "points", "label"] + MARKS + \
       ["auto_passed", "auto_failed_checks", "identical_in_run2", "same_auto_result_in_run2"]
marks[keep].to_csv(EVAL_DIR / "eval_per_variant.tsv", sep="\t", index=False)

# the summary: one row per measure
total = len(marks)
rows = [("Label stated correctly (hand)", (marks["label_ok"] == "y").sum()),
        ("Evidence explained correctly (hand)", (marks["evidence_ok"] == "y").sum())]
rows += [(f"Added facts: {value}", (marks["added_facts"] == value).sum()) for value in ["none", "harmless", "misleading"]]
rows += [(f"Overall: {value}", (marks["overall"] == value).sum()) for value in ["good", "minor", "misleading"]]
rows += [(f"Issue: {issue}", marks["notes"].str.contains(words, case=False).sum()) for issue, words in ISSUES.items()]
rows += [("Passed the automatic checks (run 1)", marks["auto_passed"].sum()),
         ("Misleading answers that the automatic checks flagged",
          (~marks["auto_passed"] & (marks["overall"] == "misleading")).sum()),
         ("Identical text in run 2", marks["identical_in_run2"].sum()),
         ("Same automatic result in run 2", marks["same_auto_result_in_run2"].sum())]
summary = pd.DataFrame(rows, columns=["measure", "count"])
summary["out_of"] = total
summary.loc[summary["measure"].str.startswith("Misleading answers"), "out_of"] = (marks["overall"] == "misleading").sum()
summary["percent"] = (100 * summary["count"] / summary["out_of"]).round(1)
summary.to_csv(EVAL_DIR / "eval_summary.tsv", sep="\t", index=False)

seconds = [entry["seconds"] for entry in run1 + run2]
print(summary.to_string(index=False))
print("\nHand mark (overall) against the automatic checks (run 1):")
print(pd.crosstab(marks["overall"], marks["auto_passed"].map({True: "passed", False: "flagged"})).to_string())
print(f"\nAnswers flagged by the automatic checks: {', '.join(marks.loc[~marks['auto_passed'], 'eval_id']) or 'none'}")
print(f"Answers marked misleading by hand: {', '.join(marks.loc[marks['overall'] == 'misleading', 'eval_id']) or 'none'}")
print(f"Time per answer: median {pd.Series(seconds).median():.1f} s (range {min(seconds):.1f}-{max(seconds):.1f} s)")
print(f"\nSaved: {EVAL_DIR / 'eval_per_variant.tsv'}")
print(f"Saved: {EVAL_DIR / 'eval_summary.tsv'}")