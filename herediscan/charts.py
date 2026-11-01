"""Coverage chart for the HTML report: mean depth of every exon, with the 20x minimum marked."""
import io

import matplotlib
matplotlib.use("Agg")                      # draw to a file or text, no window
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.patches import Patch

OK_COLOUR = "#2a78d6"                      # blue: every base of the exon at >= 20x
LOW_COLOUR = "#eb6834"                     # orange: some bases below 20x (the exons in the low-coverage table)


def coverage_chart_svg(qc):
    """Bar chart of mean depth per exon, grouped by gene, returned as SVG text to place inside the HTML."""
    exons = pd.DataFrame(qc["exon_depth"])
    exons["gene"] = exons["exon"].str.split("_").str[0]
    genes = list(dict.fromkeys(exons["gene"]))                    # genes in panel order, each once
    gaps = {gene: 3 * number for number, gene in enumerate(genes)}   # a gap of 3 bars between genes
    exons["x"] = range(len(exons))
    exons["x"] = exons["x"] + exons["gene"].map(gaps)
    flagged = {exon["exon"] for exon in qc["flagged_exons"]}
    colours = [LOW_COLOUR if exon in flagged else OK_COLOUR for exon in exons["exon"]]

    fig, ax = plt.subplots(figsize=(10, 3.4))
    ax.bar(exons["x"], exons["mean_depth"], width=0.8, color=colours)
    ax.axhline(qc["min_depth"], color="#333333", linestyle="--", linewidth=1)
    ax.text(1.005, qc["min_depth"], f"{qc['min_depth']}x", transform=ax.get_yaxis_transform(),
            va="center", fontsize=8, color="#333333")              # label just outside the right edge

    centres = exons.groupby("gene", sort=False)["x"].mean()
    ax.set_xticks(centres.values)
    ax.set_xticklabels(centres.index)
    ax.tick_params(axis="x", length=0)
    ax.set_xlabel("Exons in genomic order, grouped by gene", color="#333333")
    ax.set_ylabel("Mean depth (x)", color="#333333")
    ax.set_ylim(0, exons["mean_depth"].max() * 1.1)
    ax.grid(axis="y", color="#e5e5e5", linewidth=0.8)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.legend(handles=[Patch(color=OK_COLOUR, label=f"every base at {qc['min_depth']}x or more"),
                       Patch(color=LOW_COLOUR, label=f"some bases below {qc['min_depth']}x (see table)")],
              loc="lower right", bbox_to_anchor=(1, 1), ncol=2, frameon=False, fontsize=8)
    fig.tight_layout()

    text = io.StringIO()
    fig.savefig(text, format="svg")
    plt.close(fig)
    svg = text.getvalue()
    return svg[svg.index("<svg"):]                                # drop the XML header so it fits inside HTML
