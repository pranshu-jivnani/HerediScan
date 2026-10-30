"""Part 21: collect the depth-test results and draw accuracy against depth.

For each downsampled sample (15) and the full-depth HG002 run (~291x) this reads:
  - hap.py summary (benchmark/<sample>.<caller>.summary.csv): recall, precision and F1, PASS calls
  - mosdepth regions (coverage/<sample>.genes|exons.regions.bed.gz): achieved depth and the lowest exon
Outputs: results/depth_test/depth_results.tsv (one row per sample, caller and variant type),
         results/depth_test/depth_summary.tsv (mean and range over the 3 seeds),
         figures/depth_accuracy.png and .svg
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")                      # draw straight to a file (no window needed)
import matplotlib.pyplot as plt
import pandas as pd

PROJECT = Path("/mnt/c/HerediScan")
DEPTH_DIR = PROJECT / "results" / "depth_test"
FULL_DIR = PROJECT / "results" / "hg002_300x"        # the full-depth run: the top point of the graph
SAMPLES = PROJECT / "data" / "depth_test" / "samples.tsv"
FIG_DIR = PROJECT / "figures"
CALLERS = {"dv": "DeepVariant", "hc": "GATK HaplotypeCaller"}
REGION_COLUMNS = ["chrom", "start", "end", "name", "depth"]
HAPPY_COLUMNS = {"Type": "type", "TRUTH.TOTAL": "truth_variants", "TRUTH.FN": "missed",
                 "QUERY.FP": "false_calls", "METRIC.Recall": "recall",
                 "METRIC.Precision": "precision", "METRIC.F1_Score": "f1"}


def weighted_mean_depth(regions_file):
    """Mean depth over all regions, each weighted by its length (so short regions do not dominate)."""
    regions = pd.read_csv(regions_file, sep="\t", header=None, names=REGION_COLUMNS)
    length = regions["end"] - regions["start"]
    return (regions["depth"] * length).sum() / length.sum()


def lowest_exon(regions_file):
    """The exon with the lowest mean depth, as (name, depth)."""
    exons = pd.read_csv(regions_file, sep="\t", header=None, names=REGION_COLUMNS)
    row = exons.loc[exons["depth"].idxmin()]
    return row["name"], row["depth"]


def happy_metrics(summary_file):
    """SNV and indel accuracy (PASS calls only) from a hap.py summary.csv, with simple column names."""
    table = pd.read_csv(summary_file)
    table = table[table["Filter"] == "PASS"]
    return table[list(HAPPY_COLUMNS)].rename(columns=HAPPY_COLUMNS)


# ---- 1. Which runs: the 15 downsampled samples plus the full-depth run ----
samples = pd.read_csv(SAMPLES, sep="\t")
runs = [(row.sample, row.target_depth, row.seed, DEPTH_DIR) for row in samples.itertuples()]
runs.append(("HG002_panel", "full", "-", FULL_DIR))

# ---- 2. One row per run, caller and variant type ----
rows = []
for sample, target, seed, folder in runs:
    depth = weighted_mean_depth(folder / "coverage" / f"{sample}.genes.regions.bed.gz")
    exon, exon_depth = lowest_exon(folder / "coverage" / f"{sample}.exons.regions.bed.gz")
    for caller, caller_name in CALLERS.items():
        for metrics in happy_metrics(folder / "benchmark" / f"{sample}.{caller}.summary.csv").to_dict("records"):
            rows.append({"sample": sample, "target_depth": target, "seed": seed,
                         "mean_depth": round(depth, 1), "lowest_exon": exon,
                         "lowest_exon_depth": round(exon_depth, 1), "caller": caller_name, **metrics})

results = pd.DataFrame(rows)
results.to_csv(DEPTH_DIR / "depth_results.tsv", sep="\t", index=False)
print(f"{len(results)} rows saved to {DEPTH_DIR / 'depth_results.tsv'}\n")
deepvariant = results[results["caller"] == "DeepVariant"]
print(deepvariant[["sample", "mean_depth", "type", "missed", "false_calls", "recall", "precision",
                   "lowest_exon", "lowest_exon_depth"]].to_string(index=False))



# ---- 3. Mean and range over the 3 seeds at each depth ----
summary = (results.groupby(["target_depth", "caller", "type"], sort=False)
           .agg(mean_depth=("mean_depth", "mean"),
                recall=("recall", "mean"), recall_min=("recall", "min"), recall_max=("recall", "max"),
                precision=("precision", "mean"), precision_min=("precision", "min"),
                precision_max=("precision", "max"),
                missed=("missed", "mean"), false_calls=("false_calls", "mean"),
                lowest_exon_depth=("lowest_exon_depth", "mean"))
           .reset_index()
           .sort_values(["caller", "type", "mean_depth"]))
summary.to_csv(DEPTH_DIR / "depth_summary.tsv", sep="\t", index=False, float_format="%.4f")
print(f"\nSummary over the 3 seeds saved to {DEPTH_DIR / 'depth_summary.tsv'}")

# ---- 4. Graph: recall and precision against depth, SNVs and indels, both callers ----
STYLE = {"DeepVariant": ("#2a78d6", "o"), "GATK HaplotypeCaller": ("#eb6834", "s")}
PANELS = [("SNP", "recall", "SNVs: recall"), ("SNP", "precision", "SNVs: precision"),
          ("INDEL", "recall", "Indels: recall"), ("INDEL", "precision", "Indels: precision")]
TICKS = [10, 20, 30, 50, 100, 291]

fig, axes = plt.subplots(2, 2, figsize=(10, 7.5), sharex=True, sharey=True)
for ax, (variant_type, metric, title) in zip(axes.flat, PANELS):
    for caller, (colour, marker) in STYLE.items():
        part = summary[(summary["caller"] == caller) & (summary["type"] == variant_type)]
        below = (part[metric] - part[f"{metric}_min"]) * 100     # error bar = lowest seed ...
        above = (part[f"{metric}_max"] - part[metric]) * 100     # ... to highest seed
        ax.errorbar(part["mean_depth"], part[metric] * 100, yerr=[below, above], color=colour,
                    marker=marker, markersize=6, linewidth=2, capsize=3, label=caller)
    ax.set_title(title, loc="left", fontsize=11, color="#333333")
    ax.set_xscale("log")
    ax.set_xticks(TICKS)
    ax.set_xticklabels([str(t) for t in TICKS])
    ax.minorticks_off()
    ax.set_ylim(80, 101)
    ax.grid(color="#e5e5e5", linewidth=0.8)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#999999")
    ax.tick_params(colors="#555555")
for ax in axes[1]:
    ax.set_xlabel("Mean depth over the six gene spans (x, log scale)", color="#333333")
for ax in axes[:, 0]:
    ax.set_ylabel("Percent", color="#333333")
axes[0, 0].legend(loc="lower right", frameon=False)
fig.suptitle("Variant-calling accuracy against sequencing depth\n"
             "HG002 vs GIAB v4.2.1, six genes; points = mean of 3 random subsamples, bars = lowest to highest",
             fontsize=11, color="#222222")
fig.tight_layout()

FIG_DIR.mkdir(parents=True, exist_ok=True)
for ext in ("png", "svg"):
    fig.savefig(FIG_DIR / f"depth_accuracy.{ext}", dpi=300)
print(f"Figure saved to {FIG_DIR / 'depth_accuracy.png'} (and .svg)\n")

# ---- 5. The numbers behind the graph (DeepVariant, the default caller) ----
columns = ["type", "target_depth", "mean_depth", "recall", "precision", "missed", "false_calls", "lowest_exon_depth"]
print(summary[summary["caller"] == "DeepVariant"][columns].round(4).to_string(index=False))

