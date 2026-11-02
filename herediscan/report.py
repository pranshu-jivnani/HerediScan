"""Build the HerediScan HTML report from a table of classified variants.

Research and education use only: not a clinical diagnostic tool.
"""
from datetime import date
from pathlib import Path

import pandas as pd
from jinja2 import Environment, FileSystemLoader, select_autoescape

from herediscan import __version__
from herediscan.charts import coverage_chart_svg

LABELS = ["Pathogenic", "Likely pathogenic", "VUS", "Likely benign", "Benign"]
GENES = ["BRCA1", "BRCA2", "PALB2", "TP53", "ATM", "CHEK2"]
TEMPLATE_DIR = Path(__file__).resolve().parent / "templates"


def gene_summary(table):
    """One row per gene: how many variants got each label, plus the total."""
    rows = []
    for gene in GENES:
        labels = table.loc[table["gene"] == gene, "label"]
        row = {"gene": gene, "total": len(labels)}
        for label in LABELS:
            row[label] = int((labels == label).sum())
        rows.append(row)
    return rows


def variant_rows(table):
    """The variants as a list of dictionaries, most important first.

    Sorted by label (Pathogenic first, Benign last), then gene, then position.
    Empty values (NaN) become None, so the template can test 'is not none'.
    """
    order = {label: number for number, label in enumerate(LABELS)}
    ordered = table.assign(_order=table["label"].map(order)).sort_values(["_order", "gene", "pos"])
    rows = ordered.drop(columns="_order").to_dict("records")
    return [{key: (None if pd.isna(value) else value) for key, value in row.items()} for row in rows]


def render_report(table, sample, vcf_name, panel_name, qc=None, explain_model=None):
    """Fill the HTML template with one sample's classified variants; return the page as text.

    table must hold only variants inside the reporting region, with evidence already joined into text.
    explain_model: name of the language model, when the table has 'explanation' and 'explanation_ok'
    columns (from --explain); None leaves the explanations out.
    """
    env = Environment(loader=FileSystemLoader(TEMPLATE_DIR), autoescape=select_autoescape())
    template = env.get_template("report.html")
    return template.render(
        sample=sample,
        date=date.today().isoformat(),
        version=__version__,
        vcf_name=vcf_name,
        panel_name=panel_name,
        labels=LABELS,
        gene_summary=gene_summary(table),
        variants=variant_rows(table),
        qc=qc,
        coverage_svg=coverage_chart_svg(qc) if qc else None,
        explain_model=explain_model,
    )
