"""Tests for herediscan/explain.py. A fake model is used, so Ollama is not needed."""
import json

import pandas as pd
import pytest

from herediscan.explain import build_prompt, check_answer, evidence_codes, explain_table, model_available

LP_VARIANT = {"gene": "TP53", "hgvsc": "c.892G>T", "hgvsp": "p.Glu298Ter", "consequence": "stop_gained",
              "evidence": "PM2_Supporting, PVS1", "points": 9, "label": "Likely pathogenic"}
BA1_VARIANT = {"gene": "TP53", "hgvsc": "c.215C>G", "hgvsp": "p.Pro72Arg", "consequence": "missense_variant",
               "evidence": "BA1", "points": float("nan"), "label": "Benign"}
NO_EVIDENCE_VARIANT = {"gene": "ATM", "hgvsc": "c.295A>G", "hgvsp": "p.Ser99Gly", "consequence": "missense_variant",
                       "evidence": float("nan"), "points": 0, "label": "VUS"}

GOOD_LP_ANSWER = ("The variant is TP53 c.892G>T (p.Glu298Ter), classified as Likely pathogenic with 9 points. "
                  "It is absent from gnomAD [PM2_Supporting] and predicted to cause loss of function [PVS1].")


def test_evidence_codes():
    assert evidence_codes("BS1, BP4_Moderate") == ["BS1", "BP4_Moderate"]
    assert evidence_codes(float("nan")) == []
    assert evidence_codes("") == []


def test_prompt_contains_the_facts():
    prompt = build_prompt(LP_VARIANT)
    assert "TP53 c.892G>T (p.Glu298Ter), consequence: stop_gained" in prompt
    assert "Classification: Likely pathogenic (9 points" in prompt
    assert "- PVS1 (very strong pathogenic" in prompt
    assert "- PM2_Supporting (supporting pathogenic" in prompt


def test_prompt_for_ba1_and_for_no_evidence():
    assert "stand-alone rule, so no points are added up" in build_prompt(BA1_VARIANT)
    assert "Evidence found by HerediScan:\n- none" in build_prompt(NO_EVIDENCE_VARIANT)


def test_good_answer_passes():
    assert check_answer(GOOD_LP_ANSWER, LP_VARIANT)["passed"]


@pytest.mark.parametrize("label, answer_label", [("Pathogenic", "Likely pathogenic"),
                                                 ("Benign", "Likely benign"),
                                                 ("VUS", "Likely pathogenic")])
def test_wrong_label_is_caught(label, answer_label):
    variant = {**LP_VARIANT, "label": label}
    answer = GOOD_LP_ANSWER.replace("Likely pathogenic", answer_label)
    assert not check_answer(answer, variant)["same_label"]


def test_extra_or_missing_code_is_caught():
    extra = GOOD_LP_ANSWER.replace("[PVS1]", "[PVS1] and it was seen in patients [PS4]")
    missing = GOOD_LP_ANSWER.replace(" [PM2_Supporting]", "")
    assert not check_answer(extra, LP_VARIANT)["only_given_codes"]
    assert not check_answer(missing, LP_VARIANT)["names_all_codes"]


def test_pathogenicity_is_not_a_label():
    # the false alarm from the first spike-in run (ATM c.295A>G)
    answer = ("The variant ATM c.295A>G (p.Ser99Gly) is classified as VUS (0 points) with no points assigned for "
              "pathogenicity.\n\nHerediScan found no evidence for or against the variant causing disease.")
    assert check_answer(answer, NO_EVIDENCE_VARIANT)["passed"]


def test_three_sentences_are_caught():
    answer = GOOD_LP_ANSWER + " This means it is important."
    assert not check_answer(answer, LP_VARIANT)["two_sentences"]


def test_explain_table_saves_every_prompt_and_answer(tmp_path):
    asked = []

    def fake_model(prompt, model, url):
        asked.append(model)
        return GOOD_LP_ANSWER

    table = pd.DataFrame([LP_VARIANT, NO_EVIDENCE_VARIANT])
    log_path = tmp_path / "explain.jsonl"
    results = explain_table(table, log_path, model="fake-model", ask=fake_model)

    assert asked == ["fake-model", "fake-model"]
    assert [r["passed"] for r in results] == [True, False]      # the LP answer does not fit the VUS variant
    lines = [json.loads(line) for line in log_path.read_text().splitlines()]
    assert len(lines) == 2
    assert lines[0]["variant"] == "TP53 c.892G>T"
    assert lines[0]["evidence"] == ["PM2_Supporting", "PVS1"]
    assert lines[1]["evidence"] == []
    assert lines[0]["answer"] == GOOD_LP_ANSWER
    assert "Classification: Likely pathogenic" in lines[0]["prompt"]


def test_model_available_is_false_without_ollama():
    assert model_available(url="http://127.0.0.1:9") is False