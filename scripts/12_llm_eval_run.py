"""Part 26b, step 2: explain every evaluation variant twice, and make the marking sheet.

Input:  results/llm_eval/eval_set.tsv (from script 11)
Output: results/llm_eval/run1.jsonl and run2.jsonl (every prompt, answer and automatic check, as with --explain)
        results/llm_eval/marking_sheet.csv (the run 1 answers, to be marked by hand; opens in Excel)
The marking sheet does NOT show the automatic check results, so they cannot influence the hand marks
(blind marking); the two are compared in step 4. Run 2 is used only to measure how often the model
writes exactly the same text again (stability).
Needs Ollama running with llama3.1:8b. Takes about 25 minutes.
Run from the code folder:  python scripts/12_llm_eval_run.py
"""
import sys
from pathlib import Path

import pandas as pd

from herediscan.explain import MODEL, call_model, explain_table, model_available

PROJECT = Path("/mnt/c/HerediScan")
EVAL_DIR = PROJECT / "results" / "llm_eval"
SHEET_COLUMNS = ["eval_id", "gene", "hgvsc", "hgvsp", "consequence", "evidence", "points", "label"]
MARK_COLUMNS = ["label_ok (Y/N)", "evidence_ok (Y/N)", "added_facts (none/harmless/misleading)",
                "overall (good/minor/misleading)", "notes"]

if not model_available(MODEL):
    sys.exit(f"Error: Ollama is not running or {MODEL} is not downloaded. Start Ollama and try again.")

table = pd.read_csv(EVAL_DIR / "eval_set.tsv", sep="\t")
progress = {"done": 0}


def ask(prompt, **options):
    """call_model, plus a progress line."""
    progress["done"] += 1
    print(f"  {progress['done']}/{len(table)}", flush=True)
    return call_model(prompt, **options)


results = {}
for run in (1, 2):
    print(f"Run {run} of 2: explaining {len(table)} variants...", flush=True)
    progress["done"] = 0
    results[run] = explain_table(table, EVAL_DIR / f"run{run}.jsonl", ask=ask)

# the marking sheet: variant details, the run 1 answer and empty columns for the hand marks
sheet = table[SHEET_COLUMNS].copy()
sheet["answer"] = [result["text"] for result in results[1]]
for column in MARK_COLUMNS:
    sheet[column] = ""
sheet.to_csv(EVAL_DIR / "marking_sheet.csv", index=False, encoding="utf-8-sig")   # utf-8-sig: Excel reads it correctly

identical = sum(first["text"] == second["text"] for first, second in zip(results[1], results[2]))
print(f"\nIdentical text in run 1 and run 2: {identical} of {len(table)}")
print(f"Saved: {EVAL_DIR / 'run1.jsonl'}, {EVAL_DIR / 'run2.jsonl'}")
print(f"Saved: {EVAL_DIR / 'marking_sheet.csv'}")