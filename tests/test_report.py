"""Tests for the HTML report (herediscan/report.py and templates/report.html)."""
import pandas as pd

from herediscan.report import gene_summary, render_report, variant_rows


def variant(gene, pos, label, points=None, gnomad_af=None, max_af=None):
    """One made-up classified variant, with the same columns as the classify output."""
    return {"chrom": "chr13", "pos": pos, "ref": "A", "alt": "G", "genotype": "0/1", "gene": gene,
            "transcript": "NM_TEST", "hgvsc": f"c.{pos}A>G", "hgvsp": "", "consequence": "missense_variant",
            "gnomad_af": gnomad_af, "max_af": max_af, "max_af_pop": None, "revel": None, "evidence": "",
            "points": points, "label": label}


def make_table():
    """Three variants in two genes, deliberately NOT in order of importance."""
    return pd.DataFrame([
        variant("BRCA2", 300, "Benign", gnomad_af=0.4, max_af=0.45),
        variant("ATM", 200, "Likely benign", points=-2, gnomad_af=0.02, max_af=0.03),
        variant("BRCA2", 100, "VUS", points=1),             # gnomad_af missing = absent from gnomAD
    ])


def test_gene_summary_counts_labels_for_all_six_genes():
    rows = {row["gene"]: row for row in gene_summary(make_table())}
    assert list(rows) == ["BRCA1", "BRCA2", "PALB2", "TP53", "ATM", "CHEK2"]
    assert rows["BRCA2"]["total"] == 2
    assert rows["BRCA2"]["VUS"] == 1 and rows["BRCA2"]["Benign"] == 1
    assert rows["ATM"]["Likely benign"] == 1
    assert rows["CHEK2"]["total"] == 0                  # genes with no variants are still listed


def test_variants_sorted_most_important_first_and_empty_values_become_none():
    rows = variant_rows(make_table())
    assert [row["label"] for row in rows] == ["VUS", "Likely benign", "Benign"]
    assert rows[0]["gnomad_af"] is None                 # NaN turned into None for the template


def test_report_page_has_warning_variants_and_absent_frequency():
    html = render_report(make_table(), sample="TEST", vcf_name="test.vcf.gz", panel_name="test panel")
    assert "Research and education use only" in html
    assert "c.100A&gt;G" in html                        # autoescape: '>' written safely as &gt;
    assert "absent" in html                             # missing gnomAD AF shown as 'absent'


def test_report_shows_the_frequency_the_rules_used_not_the_highest_population():
    """BRCA2 c.10234A>G in HG005: rules used 3.6% (BS1); one population has 11.9%, which must not be shown."""
    table = pd.DataFrame([variant("BRCA2", 400, "Likely benign", points=-6, gnomad_af=0.03635, max_af=0.1188)])
    html = render_report(table, sample="TEST", vcf_name="t.vcf.gz", panel_name="p")
    assert "0.0364" in html
    assert "0.119" not in html


def test_report_with_no_variants_says_so():
    html = render_report(make_table().iloc[0:0], sample="EMPTY", vcf_name="x.vcf.gz", panel_name="p")
    assert "No variants were found inside the reporting region." in html


def test_report_with_explanations_marks_them_as_ai_and_flags_failed_ones():
    table = make_table().assign(explanation=["First text.", "Second text.", "Third text."],
                                explanation_ok=[True, True, False])
    html = render_report(table, sample="TEST", vcf_name="t.vcf.gz", panel_name="p", explain_model="fake-model")
    assert "AI-generated" in html
    assert "fake-model" in html
    assert "Third text." in html
    assert html.count("failed an automatic check") == 1      # only the one explanation that failed


def test_report_without_explain_has_no_explanations():
    html = render_report(make_table(), sample="TEST", vcf_name="t.vcf.gz", panel_name="p")
    assert "AI-generated" not in html