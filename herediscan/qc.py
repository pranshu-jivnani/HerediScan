"""Read the pipeline's quality-control and coverage files for one sample (used by the report).

All files are made by main.nf inside one results folder:
  qc/fastp/<sample>.fastp.json               reads before/after trimming, base quality (fastp)
  alignment/<sample>.flagstat                mapped and properly paired reads (samtools flagstat)
  alignment/<sample>.md.metrics.txt          duplicate rate (GATK MarkDuplicates)
  coverage/<sample>.genes.regions.bed.gz     mean depth per gene (mosdepth)
  coverage/<sample>.exons.thresholds.bed.gz  bases covered at >= 20x, 30x, 100x per exon (mosdepth)
"""
import json
import re
from pathlib import Path

import pandas as pd

# every base of the reporting region should be covered at >= 20x
# (Rehm et al. 2013: 10-20x minimum for all bases of a targeted panel; depth test, Part 21)
MIN_DEPTH = 20


def read_fastp(path):
    """Read counts, base quality after trimming and adapter-trimmed reads from fastp's JSON report."""
    data = json.loads(Path(path).read_text())
    before = data["summary"]["before_filtering"]
    after = data["summary"]["after_filtering"]
    return {"reads_before": before["total_reads"],
            "reads_after": after["total_reads"],
            "q30_after": after["q30_rate"] * 100,
            "adapter_trimmed_reads": data.get("adapter_cutting", {}).get("adapter_trimmed_reads", 0)}


def read_flagstat(path):
    """Percent of primary reads mapped, and percent of paired reads properly paired (samtools flagstat)."""
    counts = {}
    for line in Path(path).read_text().splitlines():
        match = re.match(r"^(\d+) \+ \d+ ([a-z ]+?)(?: \(|$)", line)    # e.g. '1080770 + 0 properly paired (99.69% ...'
        if match:
            counts[match.group(2)] = int(match.group(1))
    return {"mapped_pct": 100 * counts["primary mapped"] / counts["primary"],
            "properly_paired_pct": 100 * counts["properly paired"] / counts["paired in sequencing"]}


def read_duplication(path):
    """Duplicate rate (percent) from the MarkDuplicates metrics file."""
    lines = Path(path).read_text().splitlines()
    start = next(i for i, line in enumerate(lines) if line.startswith("## METRICS CLASS"))
    names, values = lines[start + 1].split("\t"), lines[start + 2].split("\t")
    return 100 * float(values[names.index("PERCENT_DUPLICATION")])


def read_gene_depth(path):
    """Mean depth per gene span (mosdepth regions file)."""
    genes = pd.read_csv(path, sep="\t", header=None, names=["chrom", "start", "end", "gene", "mean_depth"])
    return genes[["gene", "mean_depth"]].to_dict("records")


def read_exon_depth(path):
    """Mean depth per exon, in panel order (mosdepth regions file for the exon panel; used for the chart)."""
    exons = pd.read_csv(path, sep="\t", header=None, names=["chrom", "start", "end", "exon", "mean_depth"])
    return exons[["exon", "mean_depth"]].to_dict("records")

def read_exon_coverage(path, min_depth=MIN_DEPTH):
    """Per exon: length, bases covered at >= min_depth, percent, and a flag if any base is below it."""
    exons = pd.read_csv(path, sep="\t")                  # columns: #chrom start end region 20X 30X 100X
    column = f"{min_depth}X"
    if column not in exons.columns:
        raise ValueError(f"mosdepth was not run with a {min_depth}x threshold (columns: {list(exons.columns)})")
    exons["length"] = exons["end"] - exons["start"]
    exons["bases_ok"] = exons[column]
    exons["pct_ok"] = 100 * exons["bases_ok"] / exons["length"]
    exons["flagged"] = exons["bases_ok"] < exons["length"]
    return exons.rename(columns={"region": "exon"})[["exon", "length", "bases_ok", "pct_ok", "flagged"]]


def sample_qc(results_dir, sample, min_depth=MIN_DEPTH):
    """All quality and coverage numbers for one sample, from a HerediScan results folder."""
    results = Path(results_dir)
    exons = read_exon_coverage(results / "coverage" / f"{sample}.exons.thresholds.bed.gz", min_depth)
    return {"reads": read_fastp(results / "qc" / "fastp" / f"{sample}.fastp.json"),
            "alignment": read_flagstat(results / "alignment" / f"{sample}.flagstat"),
            "duplication_pct": read_duplication(results / "alignment" / f"{sample}.md.metrics.txt"),
            "genes": read_gene_depth(results / "coverage" / f"{sample}.genes.regions.bed.gz"),
            "exon_depth": read_exon_depth(results / "coverage" / f"{sample}.exons.regions.bed.gz"),
            "min_depth": min_depth,
            "exon_count": len(exons),
            "reporting_bases": int(exons["length"].sum()),
            "reporting_pct_ok": float(100 * exons["bases_ok"].sum() / exons["length"].sum()),
            "flagged_exons": exons[exons["flagged"]].to_dict("records")}
