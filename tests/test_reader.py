"""Tests for the VEP reader, including proof that ClinVar labels cannot reach the classifier."""
import gzip

import pytest

from herediscan.vcf_reader import VcfFormatError, read_vep_vcf
from herediscan.classifier import classify_table

CSQ_FIELDS = ["Allele", "Consequence", "IMPACT", "SYMBOL", "Gene", "Feature", "BIOTYPE", "EXON",
              "INTRON", "HGVSc", "HGVSp", "Amino_acids", "Existing_variation", "CANONICAL",
              "MANE_SELECT", "gnomADe_AF", "gnomADg_AF", "MAX_AF", "MAX_AF_POPS", "REVEL", "CLIN_SIG"]
REGIONS = {"chr17": [(43124000, 43124100)]}      # a made-up reporting region around the test variant


def write_test_vcf(path, clin_sig, with_sample, exomes_af="", genomes_af="", max_af="", max_af_pop=""):
    """Write a tiny VEP-style VCF with one BRCA1 frameshift variant and any CLIN_SIG value we choose.

    The gnomAD frequencies are empty (absent from gnomAD) unless given.
    """
    values = ["A", "frameshift_variant", "HIGH", "BRCA1", "ENSG00000012048", "ENST00000357654",
              "protein_coding", "10/23", "", "c.68_69del", "p.Glu23fs", "", "", "YES",
              "NM_007294.4", exomes_af, genomes_af, max_af, max_af_pop, "", clin_sig]
    lines = ["##fileformat=VCFv4.2",
             '##INFO=<ID=CSQ,Number=.,Type=String,Description="VEP. Format: ' + "|".join(CSQ_FIELDS) + '">']
    record = "chr17\t43124050\t.\tACT\tA\t.\t.\tCSQ=" + "|".join(values)
    if with_sample:
        lines.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE")
        lines.append(record + "\tGT\t0/1")
    else:
        lines.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")
        lines.append(record)
    with gzip.open(path, "wt") as f:
        f.write("\n".join(lines) + "\n")


def test_reader_works_without_sample_column(tmp_path):
    path = tmp_path / "no_sample.vcf.gz"
    write_test_vcf(path, clin_sig="pathogenic", with_sample=False)
    table = read_vep_vcf(path)
    assert len(table) == 1
    assert table.loc[0, "gene"] == "BRCA1"
    assert table.loc[0, "genotype"] is None


def test_reader_reads_genotype_when_present(tmp_path):
    path = tmp_path / "with_sample.vcf.gz"
    write_test_vcf(path, clin_sig="pathogenic", with_sample=True)
    assert read_vep_vcf(path).loc[0, "genotype"] == "0/1"


def test_clinvar_label_cannot_change_the_classification(tmp_path):
    """Same variant, opposite ClinVar labels: the classifier must give the same answer."""
    benign_path = tmp_path / "says_benign.vcf.gz"
    pathogenic_path = tmp_path / "says_pathogenic.vcf.gz"
    write_test_vcf(benign_path, clin_sig="benign", with_sample=False)
    write_test_vcf(pathogenic_path, clin_sig="pathogenic", with_sample=False)

    result_1 = classify_table(read_vep_vcf(benign_path), REGIONS)
    result_2 = classify_table(read_vep_vcf(pathogenic_path), REGIONS)

    assert result_1.loc[0, "label"] == result_2.loc[0, "label"] == "Likely pathogenic"
    assert not any("clin" in column.lower() for column in result_1.columns)


def test_gnomad_af_column_is_the_frequency_the_rules_use(tmp_path):
    """Real case (BRCA2 c.10234A>G in HG005): exomes 0.75%, genomes 3.6%, one population 11.9%.

    The rules use the higher of exomes and genomes (3.6%), so BS1, not BA1; the gnomad_af column
    (shown in the report) must hold that same 3.6%, not the single-population 11.9%.
    """
    path = tmp_path / "frequencies.vcf.gz"
    write_test_vcf(path, clin_sig="", with_sample=False,
                   exomes_af="0.007515", genomes_af="0.03635", max_af="0.1188", max_af_pop="AFR")
    result = classify_table(read_vep_vcf(path), REGIONS)
    assert result.loc[0, "gnomad_af"] == pytest.approx(0.03635)
    assert result.loc[0, "max_af"] == pytest.approx(0.1188)        # kept, for information only
    assert "BS1" in result.loc[0, "evidence"] and "BA1" not in result.loc[0, "evidence"]


def test_gnomad_af_is_empty_when_absent_from_gnomad(tmp_path):
    path = tmp_path / "absent.vcf.gz"
    write_test_vcf(path, clin_sig="", with_sample=False)
    result = classify_table(read_vep_vcf(path), REGIONS)
    assert result.loc[0, "gnomad_af"] is None
    assert "PM2_Supporting" in result.loc[0, "evidence"]



# ---- Input checks: a wrong file must stop with a clear VcfFormatError, not crash ----

def test_uncompressed_file_is_rejected(tmp_path):
    path = tmp_path / "plain.vcf.gz"
    path.write_text("##fileformat=VCFv4.2\n")              # plain text, despite the .gz name
    with pytest.raises(VcfFormatError, match="not gzip-compressed"):
        read_vep_vcf(path)


def test_vcf_without_vep_annotation_is_rejected(tmp_path):
    path = tmp_path / "no_vep.vcf.gz"
    with gzip.open(path, "wt") as f:
        f.write("##fileformat=VCFv4.2\n"
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                "chr17\t43124050\t.\tACT\tA\t.\t.\t.\n")
    with pytest.raises(VcfFormatError, match="no VEP annotation"):
        read_vep_vcf(path)


def test_vep_vcf_missing_a_required_field_is_rejected(tmp_path):
    path = tmp_path / "no_revel.vcf.gz"
    write_test_vcf(path, clin_sig="", with_sample=False)
    with gzip.open(path, "rt") as f:
        text = f.read()
    with gzip.open(path, "wt") as f:
        f.write(text.replace("|REVEL|", "|NOT_REVEL|"))     # as if VEP ran without the REVEL plugin
    with pytest.raises(VcfFormatError, match="REVEL"):
        read_vep_vcf(path)