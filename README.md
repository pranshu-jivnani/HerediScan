# HerediScan

A command-line tool that detects and classifies germline variants in hereditary breast and ovarian cancer genes (BRCA1, BRCA2, PALB2, TP53, ATM, CHEK2) and writes an evidence-based HTML report.

**Status:** in development (MSc Bioinformatics dissertation, Teesside University, 2026).
**Research and education use only. Not a clinical diagnostic tool.**

## Planned commands

```bash
herediscan run      --fastq R1.fastq.gz R2.fastq.gz --out results/
herediscan classify --vcf sample.vcf.gz --out results/
herediscan report   --input results/ --out report.html
# options: --panel my_genes.bed   --explain
```

## Project layout

All project files live in one folder, `C:\HerediScan` (seen from Ubuntu as `/mnt/c/HerediScan`). This repository is its `code` folder.

| Folder | Contents |
|---|---|
| `code/` | This git repository: scripts, pipeline, Python tool, tests |
| `data/` | Downloaded inputs (reference, HG002, truth set, ClinVar, REVEL, VEP cache); not in git |
| `results/` | Pipeline outputs, one subfolder per run; not in git |
| `figures/` | Final graphs and tables for the poster and dissertation |
| `logs/` | Tool versions, data inventory, run logs |
| `writing/` | Poster and dissertation drafts |

Inside `code/`:

| Folder | Contents |
|---|---|
| `herediscan/` | Python package: CLI, classifier, report generator |
| `workflows/`, `modules/` | Nextflow workflow and processes |
| `assets/panels/` | Gene panel BED files (GRCh38) |
| `scripts/` | Setup and data-download scripts |
| `tests/` | pytest tests |
| `docs/` | Validation document and user guide |

## Default panel coordinates

`assets/panels/hbo6_gene_spans_grch38.bed`: whole-gene spans from Ensembl (GRCh38, 0-based BED), used to slice HG002 reads. The exon-level analysis panel will be added in a later step.
