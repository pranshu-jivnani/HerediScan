"""Week 7: how long each pipeline step takes and how much memory it needs, from the Nextflow trace files.

Inputs:  results/hg002_300x/pipeline_info/trace.txt (HG002 at full depth, about 290x, one sample)
         results/depth_test/pipeline_info/trace.txt (HG002 downsampled to 10x-100x, 3 seeds each)
Outputs: results/runtime/runtime_steps.tsv (one row per step, full-depth HG002)
         results/runtime/runtime_by_depth.tsv (total step time per depth)
Nextflow records every step's run time ('realtime') and peak memory ('peak_rss'); steps that were reused with
-resume ('CACHED') keep the values of the run that made them. Steps run partly at the same time, so the sum
of step times is an upper limit for the time one sample takes.
Run from the code folder:  python scripts/14_runtime_table.py
"""
import re
from pathlib import Path

import pandas as pd

PROJECT = Path("/mnt/c/HerediScan")
RESULTS = PROJECT / "results"
OUT_DIR = RESULTS / "runtime"
OPTIONAL = {"HAPPY"}           # benchmarking: only for validation samples with a truth set
SHARED = {"MULTIQC"}           # one report for all samples of a run, not per sample
TIME_UNITS = {"ms": 0.001, "s": 1, "m": 60, "h": 3600, "d": 86400}
SIZE_UNITS = {"B": 1e-9, "KB": 1e-6, "MB": 1e-3, "GB": 1, "TB": 1e3}


def seconds(text):
    """Nextflow time text ('1m 2s', '494ms', '8m 36s') -> seconds."""
    return sum(float(number) * TIME_UNITS[unit] for number, unit in re.findall(r"([\d.]+)\s*(ms|s|m|h|d)", str(text)))


def gigabytes(text):
    """Nextflow size text ('336.7 MB', '6 GB') -> gigabytes; '-' or 0 -> 0."""
    match = re.match(r"([\d.]+)\s*([KMGT]?B)", str(text))
    return float(match.group(1)) * SIZE_UNITS[match.group(2)] if match else 0.0


def read_trace(path):
    """One row per task: step, sample, run time (s), peak memory (GB), CPU use (%)."""
    trace = pd.read_csv(path, sep="\t")
    trace = trace[trace["status"].isin(["COMPLETED", "CACHED"])]
    return pd.DataFrame({
        "step": trace["name"].str.split(" ").str[0],
        "sample": trace["name"].str.extract(r"\(([^\s)]+)", expand=False),     # 'BWA_MEM (HG002_d30x_s1)' -> sample
        "seconds": trace["realtime"].map(seconds),
        "memory_gb": trace["peak_rss"].map(gigabytes),
        "cpu_pct": trace["%cpu"].str.rstrip("%").astype(float),
    })


OUT_DIR.mkdir(parents=True, exist_ok=True)

# Table 1: each step for one sample at full depth (steps that run once per caller are added up)
full = read_trace(RESULTS / "hg002_300x" / "pipeline_info" / "trace.txt")
steps = (full.groupby("step", sort=False)
             .agg(tasks=("step", "size"), minutes=("seconds", "sum"), peak_memory_gb=("memory_gb", "max"),
                  mean_cpu_pct=("cpu_pct", "mean"))
             .reset_index())
steps["minutes"] = (steps["minutes"] / 60).round(2)
steps["peak_memory_gb"] = steps["peak_memory_gb"].round(2)
steps["mean_cpu_pct"] = steps["mean_cpu_pct"].round(0)
steps["optional"] = steps["step"].isin(OPTIONAL)
steps.to_csv(OUT_DIR / "runtime_steps.tsv", sep="\t", index=False)

needed = steps[~steps["optional"]]
print("HG002 at full depth (about 290x), one sample:")
print(steps.to_string(index=False))
print(f"\nSum of step times without hap.py: {needed['minutes'].sum():.1f} min "
      f"(with hap.py: {steps['minutes'].sum():.1f} min)")
print(f"Highest peak memory of any step without hap.py: {needed['peak_memory_gb'].max():.1f} GB "
      f"({needed.loc[needed['peak_memory_gb'].idxmax(), 'step']})")

# Table 2: total step time per sample against depth (hap.py and the shared MultiQC report left out)
depth = read_trace(RESULTS / "depth_test" / "pipeline_info" / "trace.txt")
depth = depth[~depth["step"].isin(OPTIONAL | SHARED)]
per_sample = depth.groupby("sample")["seconds"].sum().div(60).rename("minutes").reset_index()
per_sample["depth"] = per_sample["sample"].str.extract(r"_d(\d+)x_", expand=False).astype(int)
by_depth = (per_sample.groupby("depth")["minutes"]
                      .agg(samples="size", mean_minutes="mean", min_minutes="min", max_minutes="max")
                      .round(2).reset_index())
full_total = round(needed["minutes"].sum(), 2)                                      # the full-depth run (about 290x)
by_depth = pd.concat([by_depth, pd.DataFrame([{"depth": 290, "samples": 1, "mean_minutes": full_total,
                                               "min_minutes": full_total, "max_minutes": full_total}])],
                     ignore_index=True)
by_depth.to_csv(OUT_DIR / "runtime_by_depth.tsv", sep="\t", index=False)
print("\nSum of step times per sample (without hap.py and MultiQC), by depth:")
print(by_depth.to_string(index=False))
print(f"\nSaved: {OUT_DIR / 'runtime_steps.tsv'}")
print(f"Saved: {OUT_DIR / 'runtime_by_depth.tsv'}")
