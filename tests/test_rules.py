"""Unit tests: every ACMG rule and every label band, checked on small made-up variants."""
from herediscan.rules import ba1, bs1, pm2, pvs1, pp3, bp4, bp7
from herediscan.classifier import classify, code_points, in_regions


def make_variant(**changes):
    """A neutral made-up variant; each test changes only the fields it is about."""
    variant = {"consequence": "intron_variant", "exon": "", "revel": None,
               "gnomad_exomes_af": 0.001, "gnomad_genomes_af": None}
    variant.update(changes)
    return variant


# ---- Population frequency rules ----

def test_ba1_common_variant():
    assert ba1(make_variant(gnomad_exomes_af=0.20)) == "BA1"


def test_ba1_not_for_rare_variant():
    assert ba1(make_variant(gnomad_exomes_af=0.001)) is None


def test_bs1_between_1_and_5_percent():
    assert bs1(make_variant(gnomad_exomes_af=0.02)) == "BS1"


def test_bs1_not_when_ba1_applies():
    assert bs1(make_variant(gnomad_exomes_af=0.20)) is None


def test_frequency_uses_higher_of_exomes_and_genomes():
    assert bs1(make_variant(gnomad_exomes_af=0.001, gnomad_genomes_af=0.03)) == "BS1"


def test_pm2_absent_from_gnomad():
    assert pm2(make_variant(gnomad_exomes_af=None)) == "PM2_Supporting"


def test_pm2_not_when_seen_in_gnomad():
    assert pm2(make_variant(gnomad_exomes_af=0.00001)) is None


# ---- Loss of function (PVS1) ----

def test_pvs1_frameshift():
    assert pvs1(make_variant(consequence="frameshift_variant", exon="10/23")) == "PVS1"


def test_pvs1_last_exon_is_moderate():
    assert pvs1(make_variant(consequence="stop_gained", exon="27/27")) == "PVS1_Moderate"


def test_pvs1_not_for_missense():
    assert pvs1(make_variant(consequence="missense_variant", exon="10/23")) is None


# ---- Computational evidence (PP3, BP4) ----

def test_pp3_strong():
    assert pp3(make_variant(consequence="missense_variant", revel=0.95)) == "PP3_Strong"


def test_pp3_supporting():
    assert pp3(make_variant(consequence="missense_variant", revel=0.70)) == "PP3"


def test_pp3_only_for_missense():
    assert pp3(make_variant(consequence="synonymous_variant", revel=0.95)) is None


def test_bp4_moderate():
    assert bp4(make_variant(consequence="missense_variant", revel=0.10)) == "BP4_Moderate"


def test_bp4_boundary_is_included():
    assert bp4(make_variant(consequence="missense_variant", revel=0.290)) == "BP4"


def test_no_computational_evidence_in_the_middle():
    variant = make_variant(consequence="missense_variant", revel=0.50)
    assert pp3(variant) is None and bp4(variant) is None


# ---- Points and labels (Tavtigian et al. 2020) ----

def test_code_points():
    assert code_points("PVS1") == 8
    assert code_points("PP3_Moderate") == 2
    assert code_points("PM2_Supporting") == 1
    assert code_points("BS1") == -4
    assert code_points("BP4") == -1


def test_truncating_variant_absent_from_gnomad_is_likely_pathogenic():
    assert classify(["PVS1", "PM2_Supporting"]) == ("Likely pathogenic", 9)


def test_pathogenic_band_starts_at_10():
    assert classify(["PVS1", "PP3_Moderate"]) == ("Pathogenic", 10)


def test_no_evidence_is_vus():
    assert classify([]) == ("VUS", 0)


def test_likely_benign():
    assert classify(["BS1", "BP4"]) == ("Likely benign", -5)


def test_benign_by_points():
    assert classify(["BS1", "BP4_Strong"]) == ("Benign", -8)


def test_ba1_alone_decides_benign():
    assert classify(["BA1", "PP3_Strong"])[0] == "Benign"


# ---- Reporting region (BED counts from 0, VCF from 1) ----

def test_in_regions_edges():
    regions = {"chr17": [(100, 200)]}
    assert in_regions("chr17", 101, regions)
    assert in_regions("chr17", 200, regions)
    assert not in_regions("chr17", 100, regions)
    assert not in_regions("chr13", 150, regions)



# ---- Synonymous variants (BP7) ----

def test_bp7_synonymous_away_from_splice_site():
    assert bp7(make_variant(consequence="synonymous_variant")) == "BP7"


def test_bp7_not_for_synonymous_in_splice_region():
    assert bp7(make_variant(consequence="splice_region_variant&synonymous_variant")) is None


def test_bp7_not_for_missense():
    assert bp7(make_variant(consequence="missense_variant")) is None


def test_bp7_is_worth_minus_one_point():
    assert code_points("BP7") == -1
    assert classify(["BP7"]) == ("Likely benign", -1)




