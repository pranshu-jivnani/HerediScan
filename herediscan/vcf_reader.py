"""Read a VEP-annotated VCF into a table: one row per variant, using its MANE Select annotation."""
import gzip

import pandas as pd

GENES = {"BRCA1", "BRCA2", "PALB2", "TP53", "ATM", "CHEK2"}

# VEP fields the classifier needs; the pipeline's VEP step (modules/vep.nf) writes all of them
REQUIRED_FIELDS = ["Consequence", "SYMBOL", "EXON", "HGVSc", "HGVSp", "MANE_SELECT",
                   "gnomADe_AF", "gnomADg_AF", "MAX_AF", "MAX_AF_POPS", "REVEL"]


class VcfFormatError(ValueError):
    """The input file is not a VEP-annotated VCF that HerediScan can read."""


def _to_float(value):
    """Turn a VEP number such as '0.0002' into a float.

    Empty values become None. When VEP gives several values joined by '&'
    (for example two database entries at the same position), the highest is kept.
    """
    numbers = [float(x) for x in value.split("&") if x not in ("", ".")]
    return max(numbers) if numbers else None


def _protein_position(value):
    """Split VEP's '1756/1863' (or '1756-1757/1863') into (1756, 1863); missing parts become None."""
    if "/" not in value:
        return None, None
    position, length = value.split("/")
    start = position.split("-")[0]
    return (int(start) if start.isdigit() else None), (int(length) if length.isdigit() else None)


def _open_vcf(path):
    """Open a .vcf.gz for reading; stop with a clear message if the file is not gzip-compressed."""
    with open(path, "rb") as f:
        if f.read(2) != b"\x1f\x8b":           # every gzip (and bgzip) file starts with these two bytes
            raise VcfFormatError(f"{path} is not gzip-compressed. HerediScan expects a .vcf.gz file "
                                 "(compress it with: bgzip file.vcf).")
    return gzip.open(path, "rt")


def _check_csq_fields(csq_fields, path):
    """Stop with a clear message if VEP was not run, or was run without the fields we need."""
    if csq_fields is None:
        raise VcfFormatError(f"{path} has no VEP annotation (no CSQ line in the header). "
                             "Annotate it with the HerediScan pipeline (VEP step) first.")
    missing = [field for field in REQUIRED_FIELDS if field not in csq_fields]
    if missing:
        raise VcfFormatError(f"{path} was annotated by VEP but is missing these fields: "
                             f"{', '.join(missing)}. Use the VEP settings in modules/vep.nf.")


def read_vep_vcf(path):
    """Return a pandas table with one row per variant in the six genes.

    Each variant is described by its MANE Select transcript. Records whose ALT is '*'
    (a placeholder for an overlapping deletion) and variants outside the six genes are skipped.
    ClinVar labels are not read: VEP was run without them.
    Raises VcfFormatError if the file is not a gzip-compressed, VEP-annotated VCF.
    """
    rows = []
    csq_fields = None
    header_checked = False
    with _open_vcf(path) as f:
        for line in f:
            if line.startswith("##INFO=<ID=CSQ"):
                csq_fields = line.split("Format: ")[1].split('"')[0].split("|")
                continue
            if line.startswith("#CHROM"):
                _check_csq_fields(csq_fields, path)   # header finished: is this a VEP VCF?
                header_checked = True
                continue
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            chrom, pos, ref, alt, info = cols[0], cols[1], cols[3], cols[4], cols[7]
            if alt == "*":
                continue                       # placeholder for an overlapping deletion, not a variant
            csq = [x for x in info.split(";") if x.startswith("CSQ=")]
            if not csq:
                continue                       # VEP found nothing to annotate
            annotations = [dict(zip(csq_fields, a.split("|"))) for a in csq[0][4:].split(",")]
            mane = [a for a in annotations if a["MANE_SELECT"] and a["SYMBOL"] in GENES]
            if not mane:
                continue                       # not on a MANE Select transcript of our six genes
            a = mane[0]
            genotype = dict(zip(cols[8].split(":"), cols[9].split(":")))["GT"] if len(cols) >= 10 else None
            protein_pos, protein_len = _protein_position(a.get("Protein_position", ""))
            rows.append({
                "chrom": chrom,
                "pos": int(pos),
                "ref": ref,
                "alt": alt,
                "genotype": genotype,
                "gene": a["SYMBOL"],
                "transcript": a["MANE_SELECT"],
                "consequence": a["Consequence"],
                "hgvsc": a["HGVSc"].split(":")[-1],
                "hgvsp": a["HGVSp"].split(":")[-1].replace("%3D", "="),
                "exon": a["EXON"],
                "protein_position": protein_pos,
                "protein_length": protein_len,
                "gnomad_exomes_af": _to_float(a["gnomADe_AF"]),
                "gnomad_genomes_af": _to_float(a["gnomADg_AF"]),
                "max_af": _to_float(a["MAX_AF"]),
                "max_af_pop": a["MAX_AF_POPS"],
                "revel": _to_float(a["REVEL"]),
            })
    if not header_checked:
        raise VcfFormatError(f"{path} has no '#CHROM' header line, so it is not a VCF file.")
    return pd.DataFrame(rows)

