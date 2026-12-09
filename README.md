# HerediScan

A command-line tool that finds germline variants in six hereditary breast and ovarian cancer genes
(**BRCA1, BRCA2, PALB2, TP53, ATM, CHEK2**) from sequencing reads, classifies them with the ACMG/AMP rules,
and writes an HTML report with read quality, coverage and the evidence behind every classification.

> **Research and education use only. HerediScan is not a clinical diagnostic tool**, and its results must not be
> used to make medical decisions.

MSc Bioinformatics project, Teesside University (2026). Licence: MIT.

---

## What it does

```
paired FASTQ reads
   │  FastQC + fastp          read quality, adapter and quality trimming
   │  BWA-MEM                 alignment to GRCh38
   │  GATK MarkDuplicates     duplicate reads flagged
   │  mosdepth                coverage per gene and per exon
   │  DeepVariant (default)   SNVs and small indels; GATK HaplotypeCaller also run for comparison
   │  bcftools                PASS calls only, normalised
   │  Ensembl VEP 116         consequence, MANE transcript, gnomAD v4.1 frequency, REVEL score
   ▼
herediscan (Python)        ACMG/AMP classification with the points system → .classified.tsv + HTML report
```

**Classification.** Evidence codes PVS1 (simple rule: full strength, moderate in the last exon; the ClinGen decision tree was tested but not kept), PM2_Supporting, PP3 / BP4 (REVEL thresholds
of Pejaver et al. 2022), BA1, BS1 and BP7 are combined with the Bayesian points system (Tavtigian et al. 2020):
10 or more = Pathogenic, 6 to 9 = Likely pathogenic, 0 to 5 = VUS, -1 to -6 = Likely benign, -7 or less = Benign.

**Report.** Run details, read quality, depth per gene and per exon (with a chart), a warning for any exon with
bases below 20x, a summary by gene, and every variant with its evidence, points and classification.
Optionally (`--explain`), a local language model adds a plain-language explanation under each variant
(clearly marked as AI-generated; it never changes a classification).

---

## Requirements

| | |
|---|---|
| System | Linux, or Windows with WSL2 (tested on Ubuntu 24.04 under WSL2) |
| Memory / CPU | 11 GB RAM and 6 cores were enough for the six-gene panel |
| Software | [conda](https://github.com/conda-forge/miniforge) (Miniforge), Docker, git |
| Disk | several tens of GB for the reference data (the VEP cache alone is 25-30 GB) |
| Time | about 4-8 minutes of processing per sample for the six-gene panel (10x-290x); benchmarking with hap.py adds about 4-9 minutes per caller |

All pipeline tools run in Docker containers with fixed versions, so they do not need to be installed.

---

## Installation

HerediScan must be installed **from a clone of this repository**, because the pipeline files (`main.nf`,
`modules/`) and the panel files (`assets/`) live next to the Python package.

```bash
git clone https://github.com/pranshu-jivnani/herediscan.git
cd herediscan
conda env create -f environment.yml
conda activate herediscan
pip install -e .
herediscan --version
pytest -q                      # all tests should pass
```

---

## Quick start (no large downloads)

The repository includes a small annotated test file (GIAB HG002, the six genes). This classifies it and
writes a report in a few seconds:

```bash
herediscan report --vcf tests/data/HG002_panel.dv.vep.vcf.gz --out demo_report
```

Expected: 536 variants read, 15 inside the reporting region (10 Benign, 4 Likely benign, 1 VUS:
ATM p.Ser99Gly). Open `demo_report/HG002_panel.dv.vep.report.html` in a browser.

---

## Full run from reads

1. **Download the reference data** (runs for several hours and can be restarted; it skips finished steps):
   ```bash
   bash scripts/02_download_data.sh
   ```
   This fetches the GRCh38 reference and BWA index, the Ensembl VEP 116 cache, REVEL v1.3 scores,
   and, for validation only, the GIAB HG002 v4.2.1 truth set and the HG002 test reads.

2. **Check the data paths** in `nextflow.config` (the `params` block). They point to `/mnt/c/HerediScan/data/...`;
   change them if your data is somewhere else.

3. **Run the pipeline, classification and report** for every read pair in one command
   (Docker must be running; put the reads pattern in quotes):
   ```bash
   herediscan run --reads '/path/to/reads/*_R{1,2}.fastq.gz' --out results/my_run
   ```
   Re-running the same command resumes from the last finished step.

4. **Optional: benchmark the calls against a truth set** (only for reference samples such as GIAB HG002,
   where the correct answers are known). Add both files; without them the hap.py step is skipped:
   ```bash
   herediscan run --reads '/path/to/HG002_R{1,2}.fastq.gz' --out results/hg002 \
       --truth-vcf /path/to/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz \
       --truth-bed /path/to/panel_confident_regions.bed
   ```

### Output folders

| Folder | Contents |
|---|---|
| `qc/` | FastQC, fastp and MultiQC reports, alignment statistics |
| `alignment/` | duplicate-marked BAM files |
| `coverage/` | mosdepth depth per gene and per exon, bases at 20x |
| `variants/` | DeepVariant and HaplotypeCaller calls (PASS, normalised) |
| `annotation/` | VEP-annotated VCFs |
| `benchmark/` | hap.py comparison with the truth set (only when `--truth-vcf` and `--truth-bed` are given) |
| `classification/` | `<sample>.classified.tsv` and `<sample>.report.html` |
| `pipeline_info/` | Nextflow trace (time and memory of every step) and run report |

---

## Commands

```bash
herediscan run      --reads '<R1/R2 pattern>' --out <folder> [--work-dir <folder>] [--explain] [--truth-vcf <vcf.gz> --truth-bed <bed>]
herediscan report   --vcf <sample.dv.vep.vcf.gz> --out <folder> [--results <run folder>] [--panel <bed>] [--explain] [--model <name>]
herediscan classify --vcf <sample.dv.vep.vcf.gz> --out <folder> [--panel <bed>]
herediscan --help   # or: herediscan <command> --help
```

| Option | Meaning |
|---|---|
| `--results` | the run folder of this sample: adds read quality and coverage to the report and flags exons with bases below 20x |
| `--panel` | BED file of the reporting region (default: the 147 MANE coding exons of the six genes, ±20 bp) |
| `--explain` | adds AI-written plain-language explanations (see below); off by default |

### Optional: `--explain`

Needs [Ollama](https://ollama.com) running on the same computer, with the model downloaded once:

```bash
ollama pull llama3.1:8b
herediscan report --vcf <sample.dv.vep.vcf.gz> --out <folder> --explain
```

The model only rewords the evidence HerediScan found; every prompt and answer is saved in
`<sample>.explain.jsonl`. It adds about 13 seconds per variant on a laptop CPU. In an evaluation on 51
unseen ClinVar variants, every explanation stated the correct classification, 1 of 51 was judged misleading
and about half had minor wording issues, so the feature is **off by default** and its text should be read
as a convenience, not as part of the result.

---

## Validation

| Test | Result |
|---|---|
| Variant calling, GIAB HG002 (v4.2.1 truth set, six genes) | DeepVariant: all 436 truth variants found, 100% recall and precision |
| Classification, 6,609 ClinVar expert-panel BRCA1/BRCA2 variants | 95.2% of Pathogenic/Likely pathogenic variants classified P/LP; none classified Benign/Likely benign |
| Sequencing depth (HG002 downsampled to 10x, 20x, 30x, 50x and 100x, 3 seeds each, and the full ~290x) | every reporting base at 20x or more from about 100x mean depth |
| Spike-in: 13 ClinVar pathogenic variants inserted into HG002 reads | all 13 detected and classified as expected (11 LP, 2 missense VUS) |
| `--explain` on 51 unseen ClinVar variants | correct classification stated 51/51; misleading 1/51 |

Details of each test are in the dissertation.

---

## Limitations

- Research and education use only; classifications have not been reviewed by a clinical scientist.
- Six genes, SNVs and small indels only: copy-number variants and large rearrangements are **not** detected.
- Only population, computational and loss-of-function evidence is used. Functional, segregation and case
  data, and the gene-specific ClinGen expert-panel rules, are not available to the tool, so few variants can
  reach "Pathogenic" and some expert-classified variants are reported more cautiously.
- Data paths are set in `nextflow.config`.

---

## Licences and data terms

- **HerediScan's code** is released under the MIT licence (see `LICENSE`).
- **Reference data are not included** (they are downloaded by `scripts/02_download_data.sh`), and each source
  has its own terms:
  - **REVEL** scores (Ioannidis et al. 2016) are free for **non-commercial use**; for other uses, contact the
    REVEL authors. HerediScan uses REVEL for PP3/BP4, so it should only be used non-commercially unless that
    permission is obtained.
  - **gnomAD** v4.1 frequencies (in the VEP cache) are released without restriction on use.
  - **Ensembl VEP** is open-source software (Apache 2.0); **ClinVar**, **GIAB** and **MANE** are public resources.
- `tests/data/HG002_panel.dv.vep.vcf.gz` is VEP output for GIAB HG002. It contains gnomAD frequencies for its
  variants and REVEL scores for 7 of them, and is included only to test the tool.

## Tool versions

FastQC 0.12.1 · fastp 1.3.6 · BWA 0.7.19 · SAMtools 1.22.1 / 1.24 · GATK 4.6.1.0 · DeepVariant 1.10.0 ·
bcftools 1.24 · hap.py 0.3.12 · Ensembl VEP 116.2 (gnomAD v4.1) · REVEL v1.3 · MultiQC 1.35 · mosdepth ·
Nextflow 26.04 · Python 3.11

## Citation

Jivnani P. (2026) *HerediScan: a validated command-line tool to detect and classify germline variants in
hereditary breast and ovarian cancer genes.* MSc dissertation, Teesside University.
