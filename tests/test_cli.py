"""Whole-tool tests: run the herediscan commands on a real VEP-annotated VCF.

tests/data/HG002_panel.dv.vep.vcf.gz is the HerediScan pipeline output for GIAB HG002 at full depth
(DeepVariant calls, VEP 116). Its known answer: 536 variants read, 15 inside the reporting region:
10 Benign, 4 Likely benign, 1 VUS (ATM p.Ser99Gly).
"""
from pathlib import Path

import pandas as pd
from typer.testing import CliRunner

from herediscan import __version__, cli
from herediscan.cli import app
from herediscan.explain import explain_table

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


def test_explain_stops_clearly_when_the_model_is_not_available(tmp_path, monkeypatch):
    monkeypatch.setattr(cli, "model_available", lambda model: False)       # as if Ollama were not running
    result = runner.invoke(app, ["report", "--vcf", str(HG002_VCF), "--out", str(tmp_path), "--explain"])
    assert result.exit_code == 1
    assert "--explain needs Ollama" in result.output
    assert not (tmp_path / "HG002_panel.dv.vep.report.html").exists()       # stopped before doing any work


def test_report_with_explain_adds_explanations_and_saves_the_log(tmp_path, monkeypatch):
    def fake_explain_table(table, log_path, model):
        # the real explain_table, but with a fake model, so Ollama is not needed
        return explain_table(table, log_path, model=model, ask=lambda prompt, model, url: "Fake answer. Second one.")

    monkeypatch.setattr(cli, "model_available", lambda model: True)
    monkeypatch.setattr(cli, "explain_table", fake_explain_table)
    result = runner.invoke(app, ["report", "--vcf", str(HG002_VCF), "--out", str(tmp_path), "--explain"])
    assert result.exit_code == 0, result.output
    assert "0 passed the automatic checks, 15 flagged" in result.output     # the fake answer names no label

    log = (tmp_path / "HG002_panel.dv.vep.explain.jsonl").read_text(encoding="utf-8").splitlines()
    assert len(log) == 15
    html = (tmp_path / "HG002_panel.dv.vep.report.html").read_text(encoding="utf-8")
    assert html.count("Fake answer. Second one.") == 15
    assert "AI-generated" in html
    table = pd.read_csv(tmp_path / "HG002_panel.dv.vep.classified.tsv", sep="\t")
    assert "explanation" not in table.columns                               # the table holds the rules' result only
    


class Stopped:
    """What subprocess.run returns in the run tests: a failed pipeline, so run() stops right after Nextflow."""
    returncode = 1


def fake_pipeline(monkeypatch):
    """Replace the tool check and Nextflow itself; return the list that receives the Nextflow command."""
    commands = []
    monkeypatch.setattr(cli, "_check_tools", lambda: None)
    monkeypatch.setattr(cli.subprocess, "run", lambda command, **options: commands.append(command) or Stopped())
    return commands


def test_run_without_truth_set_skips_benchmarking(tmp_path, monkeypatch):
    commands = fake_pipeline(monkeypatch)
    runner.invoke(app, ["run", "--reads", "x_R{1,2}.fastq.gz", "--out", str(tmp_path)])
    assert len(commands) == 1 and "--truth_vcf" not in commands[0]


def test_run_with_truth_set_passes_it_to_nextflow(tmp_path, monkeypatch):
    commands = fake_pipeline(monkeypatch)
    truth_vcf, truth_bed = tmp_path / "truth.vcf.gz", tmp_path / "regions.bed"
    truth_vcf.touch()
    truth_bed.touch()
    runner.invoke(app, ["run", "--reads", "x_R{1,2}.fastq.gz", "--out", str(tmp_path),
                        "--truth-vcf", str(truth_vcf), "--truth-bed", str(truth_bed)])
    command = commands[0]
    assert command[command.index("--truth_vcf") + 1] == str(truth_vcf.resolve())
    assert command[command.index("--truth_bed") + 1] == str(truth_bed.resolve())


def test_run_with_only_one_truth_file_is_a_usage_error(tmp_path, monkeypatch):
    commands = fake_pipeline(monkeypatch)
    truth_vcf = tmp_path / "truth.vcf.gz"
    truth_vcf.touch()
    result = runner.invoke(app, ["run", "--reads", "x_R{1,2}.fastq.gz", "--out", str(tmp_path),
                                 "--truth-vcf", str(truth_vcf)])
    assert result.exit_code == 2 and commands == []
