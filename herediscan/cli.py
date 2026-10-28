"""HerediScan command-line interface, built with Typer.

Research and education use only: not a clinical diagnostic tool.
"""
from pathlib import Path

import typer

from herediscan import __version__
from herediscan.classifier import classify_table, load_regions
from herediscan.transcripts import load_exons
from herediscan.vcf_reader import VcfFormatError, read_vep_vcf

# default reporting region: the 147 MANE coding exons +/- 20 bp, stored with the code
DEFAULT_PANEL = Path(__file__).resolve().parents[1] / "assets" / "panels" / "hbo6_mane_cds20_grch38.bed"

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


REPORT_COLUMNS = ["chrom", "pos", "ref", "alt", "genotype", "gene", "transcript", "hgvsc", "hgvsp",
                  "consequence", "max_af", "revel", "evidence", "points", "label"]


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

    out.mkdir(parents=True, exist_ok=True)
    out_file = out / (vcf.name.replace(".vcf.gz", "") + ".classified.tsv")
    reported[REPORT_COLUMNS].to_csv(out_file, sep="\t", index=False)

    typer.echo(f"Variants read: {len(result)};  inside the reporting region: {len(reported)}")
    for label, count in reported["label"].value_counts().items():
        typer.echo(f"  {label}: {count}")
    typer.echo(f"Saved: {out_file}")

