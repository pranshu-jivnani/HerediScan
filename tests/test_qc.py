"""Tests for herediscan/qc.py (reading the pipeline's quality and coverage files) and report --results."""
import gzip
import json
from pathlib import Path

import pytest
from typer.testing import CliRunner

from herediscan.cli import app
from herediscan.qc import read_exon_coverage, sample_qc

HG002_VCF = Path(__file__).parent / "data" / "HG002_panel.dv.vep.vcf.gz"


def write_results(folder, sample="S1", tp53_ex11_ok=119):
    """Make a tiny fake results folder with the five files the report reads.

    tp53_ex11_ok = how many of TP53 exon 11's 119 bases are covered at >= 20x.
    """
    (folder / "qc" / "fastp").mkdir(parents=True)
    (folder / "alignment").mkdir()
    (folder / "coverage").mkdir()
    fastp = {"summary": {"before_filtering": {"total_reads": 1000, "q30_rate": 0.88},
                         "after_filtering": {"total_reads": 950, "q30_rate": 0.91}},
             "adapter_cutting": {"adapter_trimmed_reads": 12}}
    (folder / "qc" / "fastp" / f"{sample}.fastp.json").write_text(json.dumps(fastp))
    (folder / "alignment" / f"{sample}.flagstat").write_text(
        "950 + 0 in total (QC-passed reads + QC-failed reads)\n"
        "950 + 0 primary\n"
        "940 + 0 primary mapped (98.95% : N/A)\n"
        "950 + 0 paired in sequencing\n"
        "931 + 0 properly paired (98.00% : N/A)\n")
    (folder / "alignment" / f"{sample}.md.metrics.txt").write_text(
        "## htsjdk.samtools.metrics.StringHeader\n# MarkDuplicates\n\n"
        "## METRICS CLASS\tpicard.sam.DuplicationMetrics\n"
        "LIBRARY\tREAD_PAIRS_EXAMINED\tPERCENT_DUPLICATION\n"
        f"{sample}\t475\t0.025\n")
    with gzip.open(folder / "coverage" / f"{sample}.genes.regions.bed.gz", "wt") as f:
        f.write("chr17\t7661778\t7687546\tTP53\t45.5\n")
    with gzip.open(folder / "coverage" / f"{sample}.exons.regions.bed.gz", "wt") as f:
        f.write("chr17\t7669591\t7669710\tTP53_ex11\t25.0\n"
                "chr17\t7673514\t7673628\tTP53_ex9\t45.0\n")
    with gzip.open(folder / "coverage" / f"{sample}.exons.thresholds.bed.gz", "wt") as f:
        f.write("#chrom\tstart\tend\tregion\t20X\t30X\t100X\n"
                f"chr17\t7669591\t7669710\tTP53_ex11\t{tp53_ex11_ok}\t50\t0\n"
                "chr17\t7673514\t7673628\tTP53_ex9\t114\t114\t0\n")


def test_sample_qc_reads_all_five_files(tmp_path):
    write_results(tmp_path)
    qc = sample_qc(tmp_path, "S1")
    assert qc["reads"]["reads_before"] == 1000 and qc["reads"]["reads_after"] == 950
    assert qc["reads"]["q30_after"] == pytest.approx(91.0)
    assert qc["reads"]["adapter_trimmed_reads"] == 12
    assert qc["alignment"]["properly_paired_pct"] == pytest.approx(98.0)
    assert qc["duplication_pct"] == pytest.approx(2.5)
    assert qc["genes"] == [{"gene": "TP53", "mean_depth": 45.5}]
    assert qc["exon_depth"] == [{"exon": "TP53_ex11", "mean_depth": 25.0},
                                {"exon": "TP53_ex9", "mean_depth": 45.0}]
    assert qc["exon_count"] == 2
    assert qc["flagged_exons"] == []
    assert qc["reporting_pct_ok"] == pytest.approx(100.0)


def test_exon_with_low_coverage_is_flagged(tmp_path):
    write_results(tmp_path, tp53_ex11_ok=3)                 # only 3 of 119 bases at >= 20x
    qc = sample_qc(tmp_path, "S1")
    assert [exon["exon"] for exon in qc["flagged_exons"]] == ["TP53_ex11"]
    assert qc["flagged_exons"][0]["pct_ok"] == pytest.approx(100 * 3 / 119)


def test_one_base_below_20x_is_enough_to_flag(tmp_path):
    write_results(tmp_path, tp53_ex11_ok=118)               # 118 of 119: still fails the standard
    assert [exon["exon"] for exon in sample_qc(tmp_path, "S1")["flagged_exons"]] == ["TP53_ex11"]


def test_missing_20x_column_stops_clearly(tmp_path):
    path = tmp_path / "S1.exons.thresholds.bed.gz"
    with gzip.open(path, "wt") as f:
        f.write("#chrom\tstart\tend\tregion\t30X\t100X\nchr17\t100\t200\tTEST_ex1\t100\t50\n")
    with pytest.raises(ValueError, match="20x threshold"):
        read_exon_coverage(path)


def test_report_with_results_folder_adds_quality_and_coverage(tmp_path):
    results = tmp_path / "results"
    write_results(results, sample="HG002_panel", tp53_ex11_ok=3)    # QC files named as the pipeline names them
    out = tmp_path / "out"
    result = CliRunner().invoke(app, ["report", "--vcf", str(HG002_VCF), "--out", str(out),
                                      "--results", str(results)])
    assert result.exit_code == 0, result.output
    assert "Depth standard NOT met: 1 of 2 exons" in result.output
    html = (out / "HG002_panel.dv.vep.report.html").read_text(encoding="utf-8")
    assert "Quality and coverage" in html and "TP53_ex11" in html
    assert "Mean depth per exon" in html
    assert "<svg" in html and "<?xml" not in html          # chart inside the page, without the file header
