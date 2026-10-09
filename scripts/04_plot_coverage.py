"""Draw the coverage chart: mean depth per gene over the coding exons (HG002, 300x run).

Reads mosdepth's per-exon results and saves a bar chart as PNG and SVG for the poster.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")            # draw straight to a file (no window needed)
import matplotlib.pyplot as plt
import pandas as pd

# ---- Settings ----
REGIONS = Path("/mnt/c/HerediScan/results/hg002_300x/coverage/HG002_panel.exons.regions.bed.gz")
OUT_DIR = Path("/mnt/c/HerediScan/figures")
MIN_DEPTH = 30                   # usual clinical minimum depth

# ---- 1. Read mosdepth's per-exon file and work out the mean depth per gene ----
exons = pd.read_csv(REGIONS, sep="\t", header=None,
                    names=["chrom", "start", "end", "exon", "depth"])
exons["gene"] = exons["exon"].str.split("_").str[0]            # BRCA1_ex10 -> BRCA1
exons["length"] = exons["end"] - exons["start"]
exons["bases_x_depth"] = exons["length"] * exons["depth"]
genes = exons.groupby("gene")[["length", "bases_x_depth"]].sum()
genes["mean_depth"] = genes["bases_x_depth"] / genes["length"]  # longer exons count more
genes = genes.sort_values("mean_depth", ascending=False)
print(genes["mean_depth"].round(1))

# ---- 2. Draw the bar chart ----
fig, ax = plt.subplots(figsize=(6, 4))
bars = ax.bar(genes.index, genes["mean_depth"], width=0.55, color="#2a78d6")
ax.bar_label(bars, fmt="%.0fx", padding=3, fontsize=9, color="#0b0b0b")
ax.axhline(MIN_DEPTH, color="#52514e", linestyle="--", linewidth=1,
           label=f"{MIN_DEPTH}x clinical minimum")
ax.legend(frameon=False, loc="upper right", fontsize=8)
ax.set_ylabel("Mean depth over coding exons (x)", color="#52514e")
ax.set_title("HG002: all six genes are covered far above 30x", loc="left", fontsize=11)
ax.set_ylim(0, genes["mean_depth"].max() * 1.2)
ax.spines[["top", "right"]].set_visible(False)
ax.grid(axis="y", color="#e1e0d9", linewidth=0.8)
ax.set_axisbelow(True)
fig.tight_layout()

# ---- 3. Save as PNG (to look at) and SVG (sharp at any size, for the poster) ----
OUT_DIR.mkdir(parents=True, exist_ok=True)
for ext in ["png", "svg"]:
    fig.savefig(OUT_DIR / f"coverage_per_gene_hg002.{ext}", dpi=300)
print(f"Saved chart to {OUT_DIR}")


