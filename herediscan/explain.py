"""Plain-language explanations of HerediScan's classifications, written by a local language model.

The model only REWORDS evidence that HerediScan's rules have already found: it never classifies,
never changes a label, and is told to add no other facts. Every prompt and answer is saved, and
each answer gets automatic checks (same label, only the given evidence codes, two sentences).
Research and education use only.
"""
import json
import re
import time
import urllib.request

import pandas as pd

MODEL = "llama3.1:8b"
OLLAMA_URL = "http://127.0.0.1:11434"
OPTIONS = {"temperature": 0, "seed": 42}

# what each evidence code means in HerediScan (our own wording, matching rules.py and classifier.py)
CODE_MEANINGS = {
    "PVS1": "very strong pathogenic, 8 points: the change is predicted to cause loss of function of the gene "
            "(a premature stop codon, a frameshift, a change at a canonical splice site or loss of the start codon)",
    "PVS1_Strong": "strong pathogenic, 4 points: predicted loss of function, counted at reduced strength",
    "PVS1_Moderate": "moderate pathogenic, 2 points: predicted loss of function, counted at reduced strength because "
                     "part of the protein may still be made (for example, the change is in the last exon)",
    "PM2_Supporting": "supporting pathogenic, 1 point: the variant is absent from the gnomAD population database",
    "PP3": "supporting pathogenic, 1 point: the REVEL computer prediction score suggests this missense change is damaging",
    "PP3_Moderate": "moderate pathogenic, 2 points: the REVEL computer prediction score strongly suggests this missense "
                    "change is damaging",
    "PP3_Strong": "strong pathogenic, 4 points: the REVEL computer prediction score very strongly suggests this "
                  "missense change is damaging",
    "BA1": "stand-alone benign: the variant is common in the gnomAD population database (allele frequency above 5%), "
           "which alone classifies it as Benign",
    "BS1": "strong benign, minus 4 points: the variant is more common in the gnomAD population database than expected "
           "for a cause of hereditary cancer (allele frequency above 1%)",
    "BP4": "supporting benign, minus 1 point: the REVEL computer prediction score suggests this missense change is "
           "not damaging",
    "BP4_Moderate": "moderate benign, minus 2 points: the REVEL computer prediction score strongly suggests this "
                    "missense change is not damaging",
    "BP4_Strong": "strong benign, minus 4 points: the REVEL computer prediction score very strongly suggests this "
                  "missense change is not damaging",
    "BP7": "supporting benign, minus 1 point: a synonymous (silent) change that does not alter the protein and is "
           "not near a splice site",
}

BANDS = "10 or more = Pathogenic; 6 to 9 = Likely pathogenic; 0 to 5 = VUS; -1 to -6 = Likely benign; -7 or less = Benign"

RULES_TEXT = """You explain the result of an automated research tool (HerediScan) to a scientist.
Rules:
- Use ONLY the facts below. Do not add facts, numbers, studies, population names, predictions or medical advice.
- Do not change, soften or question the classification.
- Write exactly 2 sentences and nothing else.
- Sentence 1: state the variant and its classification with its points, exactly as given.
- Sentence 2: explain every piece of evidence listed below in plain words, with its code in brackets, and no other evidence.
  If no evidence is listed, say that HerediScan found no evidence for or against the variant causing disease.
- Only say that a variant causes or may cause disease if its classification is Pathogenic or Likely pathogenic.
- Do not add a concluding or summary sentence.
"""

# the words that state each label in sentence 1 (used by check_answer)
LABEL_WORDS = {"Pathogenic": ["pathogenic"], "Likely pathogenic": ["likely pathogenic"],
               "VUS": ["vus", "uncertain significance"], "Likely benign": ["likely benign"], "Benign": ["benign"]}

CODE_PATTERN = re.compile(r"\b(?:PVS|PS|PM|PP|BA|BS|BP)\d(?:_[A-Za-z]+)?\b")


def evidence_codes(evidence):
    """'BS1, BP4_Moderate' -> ['BS1', 'BP4_Moderate']; empty or missing -> []."""
    if evidence is None or pd.isna(evidence) or not str(evidence).strip():
        return []
    return [code.strip() for code in str(evidence).split(",")]


def build_prompt(variant):
    """The full prompt for one classified variant (a row of the .classified.tsv table, as a dictionary)."""
    protein = f" ({variant['hgvsp']})" if variant.get("hgvsp") and not pd.isna(variant["hgvsp"]) else ""
    codes = evidence_codes(variant.get("evidence"))
    if "BA1" in codes:
        points = "BA1 is a stand-alone rule, so no points are added up"
    else:
        points = f"{int(variant['points'])} points; {BANDS}"
    lines = [RULES_TEXT,
             f"Variant: {variant['gene']} {variant['hgvsc']}{protein}, consequence: {variant['consequence']}",
             f"Classification: {variant['label']} ({points})",
             "Evidence found by HerediScan:"]
    lines += [f"- {code} ({CODE_MEANINGS.get(code, 'see the HerediScan documentation')})" for code in codes] or ["- none"]
    return "\n".join(lines) + "\n"


def call_model(prompt, model=MODEL, url=OLLAMA_URL, timeout=600):
    """Send one prompt to the local Ollama service and return the answer text."""
    request = {"model": model, "prompt": prompt, "stream": False, "options": OPTIONS}
    reply = urllib.request.urlopen(urllib.request.Request(
        f"{url}/api/generate", data=json.dumps(request).encode(),
        headers={"Content-Type": "application/json"}), timeout=timeout)
    return json.loads(reply.read())["response"].strip()


def says(words, text):
    """True if any of the words appears in the text as a whole word ('pathogenicity' is not 'pathogenic')."""
    return any(re.search(rf"\b{re.escape(word)}\b", text) for word in words)


def check_answer(answer, variant):
    """Automatic checks of one answer; a failed check flags the explanation, it never changes the label."""
    codes = set(evidence_codes(variant.get("evidence")))
    mentioned = set(CODE_PATTERN.findall(answer))
    sentences = [s for s in re.split(r"(?<=[.!?])\s+(?=[A-Z])", answer.strip()) if s]
    first = sentences[0].lower() if sentences else ""
    own = LABEL_WORDS[variant["label"]]
    others = [word for label, words in LABEL_WORDS.items() if label != variant["label"] for word in words
              if not any(word in own_word for own_word in own)]       # 'pathogenic' is part of 'likely pathogenic'
    checks = {"same_label": says(own, first) and not says(others, first),
              "only_given_codes": mentioned <= codes,
              "names_all_codes": codes <= mentioned,
              "two_sentences": len(sentences) == 2}
    checks["passed"] = all(checks.values())
    return checks


def explain_table(table, log_path, model=MODEL, url=OLLAMA_URL, ask=call_model):
    """Explain every variant in a classified table; save each prompt and answer as one JSON line.

    Returns one {"text", "passed"} dictionary per variant, in table order. 'ask' is the function that queries the model
    (the tests replace it with a fake one, so they do not need Ollama).
    """
    explanations = []
    with open(log_path, "w", encoding="utf-8") as log:
        for variant in table.to_dict("records"):
            prompt = build_prompt(variant)
            start = time.time()
            answer = ask(prompt, model=model, url=url)
            checks = check_answer(answer, variant)
            log.write(json.dumps({"variant": f"{variant['gene']} {variant['hgvsc']}", "label": variant["label"],
                                  "evidence": evidence_codes(variant.get("evidence")), "model": model, "options": OPTIONS,
                                  "prompt": prompt, "answer": answer, "checks": checks,
                                  "seconds": round(time.time() - start, 1)}) + "\n")
            explanations.append({"text": answer, "passed": checks["passed"]})
    return explanations


def model_available(model=MODEL, url=OLLAMA_URL):
    """True if the Ollama service is running and has the model downloaded."""
    try:
        reply = urllib.request.urlopen(f"{url}/api/tags", timeout=5)
    except OSError:
        return False
    names = [m["name"] for m in json.loads(reply.read()).get("models", [])]
    return model in names or f"{model}:latest" in names