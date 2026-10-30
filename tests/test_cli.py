"""Whole-tool tests: run the herediscan commands on a real VEP-annotated VCF.

tests/data/HG002_panel.dv.vep.vcf.gz is the HerediScan pipeline output for GIAB HG002 at full depth
(DeepVariant calls, VEP 116). Its known answer: 536 variants read, 15 inside the reporting region:
10 Benign, 4 Likely benign, 1 VUS (ATM p.Ser99Gly).
"""
from pathlib import Path

import pandas as pd
from typer.testing import CliRunner

from herediscan import __version__
from herediscan.cli import app

HG002_VCF = Path(__file__).parent / "data" / "HG002_panel.dv.vep.vcf.gz"
runner = CliRunner()


def test_version_option():
    result = runner.invoke(app, ["--version"])
    assert result.exit_code == 0
    assert __version__ in result.output


def test_report_on_hg002_gives_the_known_answer(tmp_path):
    result = runner.invoke(app, ["report", "--vcf", str(HG002_VCF), "--out", str(tmp_path)])
    assert result.exit_code == 0, result.output
    assert "Variants read: 536;  inside the reporting region: 15" in result.output

    table = pd.read_csv(tmp_path / "HG002_panel.dv.vep.classified.tsv", sep="\t")
    assert table["label"].value_counts().to_dict() == {"Benign": 10, "Likely benign": 4, "VUS": 1}
    vus = table[table["label"] == "VUS"].iloc[0]
    assert (vus["gene"], vus["hgvsp"]) == ("ATM", "p.Ser99Gly")

    html = (tmp_path / "HG002_panel.dv.vep.report.html").read_text(encoding="utf-8")
    assert "Research and education use only" in html


def test_missing_vcf_is_a_usage_error(tmp_path):
    result = runner.invoke(app, ["classify", "--vcf", str(tmp_path / "nothing.vcf.gz"), "--out", str(tmp_path)])
    assert result.exit_code == 2            # 2 = the command was used wrongly (here: file does not exist)
