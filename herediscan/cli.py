"""HerediScan command-line interface, built with Typer.

Research and education use only: not a clinical diagnostic tool.
"""
import shutil
import subprocess
from pathlib import Path

import typer

from herediscan import __version__
from herediscan.classifier import classify_table, load_regions
from herediscan.explain import MODEL, explain_table, model_available
from herediscan.qc import sample_qc
from herediscan.report import render_report
from herediscan.transcripts import load_exons
from herediscan.vcf_reader import VcfFormatError, read_vep_vcf

# the code folder: main.nf lives here, and Nextflow's -resume history (.nextflow/) is kept here
PIPELINE_DIR = Path(__file__).resolve().parents[1]
# default reporting region: the 147 MANE coding exons +/- 20 bp, stored with the code
DEFAULT_PANEL = PIPELINE_DIR / "assets" / "panels" / "hbo6_mane_cds20_grch38.bed"
# Nextflow work folder (intermediate files), kept inside Ubuntu for speed
DEFAULT_WORK = Path.home() / "herediscan_work"

REPORT_COLUMNS = ["chrom", "pos", "ref", "alt", "genotype", "gene", "transcript", "hgvsc", "hgvsp",
                  "consequence", "gnomad_af", "max_af", "max_af_pop", "revel", "evidence", "points", "label"]

app = typer.Typer(
    help="HerediScan: detect and classify germline variants in BRCA1, BRCA2, PALB2, TP53, ATM and CHEK2. "
         "Research and education use only - not a clinical diagnostic tool.",
    no_args_is_help=True,
)


def show_version(value: bool):
    """Print the version and stop (used by --version)."""
    if value:
        typer.echo(f"HerediScan {__version__}")
        raise typer.Exit()


@app.callback()
def main(
    version: bool = typer.Option(False, "--version", callback=show_version, is_eager=True,
                                 help="Show the HerediScan version and exit."),
):
    # options here apply to the whole tool, before any command (e.g. herediscan --version)
    pass


# ---- Helpers shared by the commands ----

def _sample_name(vcf):
    """'HG002_panel.dv.vep.vcf.gz' -> 'HG002_panel.dv.vep' (used to name the output files)."""
    return vcf.name.replace(".vcf.gz", "")


def _pipeline_sample(vcf):
    """'HG002_panel.dv.vep.vcf.gz' -> 'HG002_panel' (the name the pipeline uses for QC and coverage files)."""
    return vcf.name.split(".")[0]


def _panel_description(panel):
    """Text for the report: say clearly whether the default exon panel or a custom BED was used."""
    if panel.resolve() == DEFAULT_PANEL:
        return f"MANE Select coding exons +/- 20 bp, 147 exons (default: {panel.name})"
    return f"Custom BED file: {panel.name}"


def _classify_vcf(vcf, panel):
    """Read and classify a VCF; return (all variants, variants inside the reporting region).

    Stops with a clear message (exit code 1) if the file is not a usable VEP VCF.
    """
    try:
        variants = read_vep_vcf(vcf)
    except VcfFormatError as error:
        typer.echo(f"Error: {error}", err=True)
        raise typer.Exit(code=1)
    if variants.empty:
        typer.echo("No variants in the six genes were found in this VCF.", err=True)
        raise typer.Exit(code=1)

    result = classify_table(variants, load_regions(panel), load_exons(panel))
    reported = result[result["in_panel"]].copy()
    reported["evidence"] = reported["evidence"].apply(", ".join)
    return result, reported[REPORT_COLUMNS]


def _save_table(reported, vcf, out):
    """Write the classified variants as <sample>.classified.tsv in the output folder; return its path."""
    out.mkdir(parents=True, exist_ok=True)
    out_file = out / (_sample_name(vcf) + ".classified.tsv")
    reported.to_csv(out_file, sep="\t", index=False)
    return out_file


def _print_summary(result, reported):
    """Show how many variants were read and how many got each label."""
    typer.echo(f"Variants read: {len(result)};  inside the reporting region: {len(reported)}")
    for label, count in reported["label"].value_counts().items():
        typer.echo(f"  {label}: {count}")


def _load_qc(results, vcf):
    """Read the quality and coverage files for this sample; stop clearly if one is missing."""
    try:
        qc = sample_qc(results, _pipeline_sample(vcf))
    except FileNotFoundError as error:
        typer.echo(f"Error: quality/coverage file not found: {error.filename}", err=True)
        raise typer.Exit(code=1)
    if qc["flagged_exons"]:
        typer.echo(f"Depth standard NOT met: {len(qc['flagged_exons'])} of {qc['exon_count']} exons "
                   f"have bases below {qc['min_depth']}x ({qc['reporting_pct_ok']:.2f}% of bases covered)")
    else:
        typer.echo(f"Depth standard met: every reporting base at {qc['min_depth']}x or more")
    return qc


def _check_tools():
    """Stop with a clear message if Nextflow is missing or Docker is not running."""
    if shutil.which("nextflow") is None:
        typer.echo("Error: Nextflow was not found. Activate the environment first: conda activate herediscan",
                   err=True)
        raise typer.Exit(code=1)
    docker_running = (shutil.which("docker") is not None
                      and subprocess.run(["docker", "info"], capture_output=True).returncode == 0)
    if not docker_running:
        typer.echo("Error: Docker is not running. Start Docker Desktop, wait until it says it is running, "
                   "then try again.", err=True)
        raise typer.Exit(code=1)


def _check_model(model):
    """Stop with a clear message if --explain was asked for but Ollama or the model is not available."""
    if not model_available(model):
        typer.echo(f"Error: --explain needs Ollama running with the model {model}. Start Ollama "
                   f"(sudo systemctl start ollama), download the model if needed (ollama pull {model}), "
                   "or run again without --explain.", err=True)
        raise typer.Exit(code=1)


def _add_explanations(reported, vcf, out, model):
    """Ask the local language model to explain each variant and save the log; return the table with the
    explanations added as two columns (used for the HTML report only, not for the .classified.tsv)."""
    log_file = out / (_sample_name(vcf) + ".explain.jsonl")
    typer.echo(f"Writing explanations with {model} for {len(reported)} variants (about 15 seconds each)...")
    explanations = explain_table(reported, log_file, model=model)
    flagged = sum(not e["passed"] for e in explanations)
    typer.echo(f"Explanations: {len(explanations) - flagged} passed the automatic checks, {flagged} flagged")
    typer.echo(f"Saved: {log_file}")
    return reported.assign(explanation=[e["text"] for e in explanations],
                           explanation_ok=[e["passed"] for e in explanations])


# ---- Commands ----

@app.command()
def classify(
    vcf: Path = typer.Option(..., "--vcf", exists=True, dir_okay=False, readable=True,
                             help="VEP-annotated VCF (.vcf.gz) produced by the HerediScan pipeline."),
    out: Path = typer.Option(..., "--out", file_okay=False,
                             help="Folder for the results (created if needed)."),
    panel: Path = typer.Option(DEFAULT_PANEL, "--panel", exists=True, dir_okay=False, readable=True,
                               help="BED file of the reporting region. Default: 147 MANE coding exons +/- 20 bp."),
):
    """Classify the variants in a VEP-annotated VCF with the ACMG/AMP rules (five labels)."""
    result, reported = _classify_vcf(vcf, panel)
    _print_summary(result, reported)
    typer.echo(f"Saved: {_save_table(reported, vcf, out)}")


@app.command()
def report(
    vcf: Path = typer.Option(..., "--vcf", exists=True, dir_okay=False, readable=True,
                             help="VEP-annotated VCF (.vcf.gz) produced by the HerediScan pipeline."),
    out: Path = typer.Option(..., "--out", file_okay=False,
                             help="Folder for the results (created if needed)."),
    panel: Path = typer.Option(DEFAULT_PANEL, "--panel", exists=True, dir_okay=False, readable=True,
                               help="BED file of the reporting region. Default: 147 MANE coding exons +/- 20 bp."),
    results: Path = typer.Option(None, "--results", exists=True, file_okay=False,
                                 help="HerediScan results folder of this sample (adds read quality and "
                                      "coverage, and flags exons with any base below 20x)."),
    explain: bool = typer.Option(False, "--explain",
                                 help="Add a plain-language explanation of each classification, written by a local "
                                      "language model (Ollama). The model only rewords HerediScan's evidence and "
                                      "never changes a label. About 15 seconds per variant."),
    model: str = typer.Option(MODEL, "--model", help="Ollama model used by --explain."),
):
    """Classify a VEP-annotated VCF and write an HTML report (plus the .classified.tsv table)."""
    if explain:
        _check_model(model)        # checked first, so a missing model is reported before any work is done
    result, reported = _classify_vcf(vcf, panel)
    _print_summary(result, reported)
    qc = _load_qc(results, vcf) if results is not None else None
    tsv_file = _save_table(reported, vcf, out)
    if explain:
        reported = _add_explanations(reported, vcf, out, model)

    html = render_report(reported, sample=_sample_name(vcf), vcf_name=vcf.name,
                         panel_name=_panel_description(panel), qc=qc, explain_model=model if explain else None)
    html_file = out / (_sample_name(vcf) + ".report.html")
    html_file.write_text(html, encoding="utf-8")

    typer.echo(f"Saved: {tsv_file}")
    typer.echo(f"Saved: {html_file}")


@app.command()
def run(
    reads: str = typer.Option(..., "--reads",
                              help="Read pairs to analyse, IN QUOTES, e.g. '/data/*_R{1,2}.fastq.gz'."),
    out: Path = typer.Option(..., "--out", file_okay=False,
                             help="Folder for all results (created if needed)."),
    work_dir: Path = typer.Option(DEFAULT_WORK, "--work-dir", file_okay=False,
                                  help="Nextflow work folder for intermediate files (reused by -resume)."),
    explain: bool = typer.Option(False, "--explain",
                                 help="Add plain-language explanations to each report (local language model, "
                                      "see 'herediscan report --help')."),
    truth_vcf: Path = typer.Option(None, "--truth-vcf", exists=True, dir_okay=False,
                                   help="Optional truth set (.vcf.gz with .tbi index) to benchmark the calls with "
                                        "hap.py, e.g. GIAB HG002. Give together with --truth-bed."),
    truth_bed: Path = typer.Option(None, "--truth-bed", exists=True, dir_okay=False,
                                   help="Confident regions of the truth set (BED). Give together with --truth-vcf."),
):
    """Run the whole pipeline (QC, alignment, calling, annotation), then classify and report every sample."""
    if (truth_vcf is None) != (truth_bed is None):
        typer.echo("Error: give both --truth-vcf and --truth-bed, or neither.", err=True)
        raise typer.Exit(code=2)
    _check_tools()
    if explain:
        _check_model(MODEL)        # checked before the pipeline starts, not after hours of work

    # Nextflow is started from the code folder (so -resume finds its history), so relative paths
    # given by the user are first turned into full paths from the folder the user is in
    if not Path(reads).is_absolute():
        reads = str(Path.cwd() / reads)
    out = out.resolve()
    command = ["nextflow", "run", str(PIPELINE_DIR / "main.nf"), "-w", str(work_dir.resolve()), "-resume",
               "--reads", reads, "--outdir", str(out)]
    if truth_vcf is not None:                                   # optional benchmarking with hap.py
        command += ["--truth_vcf", str(truth_vcf.resolve()), "--truth_bed", str(truth_bed.resolve())]
    typer.echo("Running: " + " ".join(command) + "\n")
    finished = subprocess.run(command, cwd=PIPELINE_DIR)
    if finished.returncode != 0:
        typer.echo(f"Error: the pipeline stopped (exit code {finished.returncode}). Fix the problem shown above "
                   "and run the same command again: finished steps are reused (-resume).", err=True)
        raise typer.Exit(code=finished.returncode)

    # classify and report every sample, using the DeepVariant calls (the default caller)
    vcfs = sorted((out / "annotation").glob("*.dv.vep.vcf.gz"))
    if not vcfs:
        typer.echo(f"Error: the pipeline finished but no DeepVariant VEP files were found in {out / 'annotation'}",
                   err=True)
        raise typer.Exit(code=1)
    for vcf in vcfs:
        typer.echo(f"\n== {_sample_name(vcf)}")
        report(vcf=vcf, out=out / "classification", panel=DEFAULT_PANEL, results=out, explain=explain, model=MODEL)
    typer.echo(f"\nDone: {len(vcfs)} sample(s). Reports in {out / 'classification'}")