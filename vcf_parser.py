"""
Pharmacogenomics VCF parser for extracting diplotypes from specified genes.
"""
import re
from typing import Optional

TARGET_GENES = frozenset({
    "CYP2D6", "CYP2C19", "CYP2C9", "SLCO1B1", "TPMT", "DPYD"
})


def parse_vcf(file_path: str) -> dict[str, str]:
    """
    Parse a VCF file and extract diplotypes for pharmacogenomics genes.

    Scans for: CYP2D6, CYP2C19, CYP2C9, SLCO1B1, TPMT, DPYD

    Args:
        file_path: Path to the VCF file.

    Returns:
        Dictionary of gene -> diplotype (e.g., {'CYP2D6': '*4/*4'})
        Empty dict if no diplotypes found.
    """
    try:
        import vcf
        return _parse_with_pyvcf(file_path)
    except ImportError:
        return _parse_with_pandas(file_path)


def _parse_with_pyvcf(file_path: str) -> dict[str, str]:
    """Parse VCF using PyVCF library."""
    results: dict[str, str] = {}

    with open(file_path, "r", encoding="utf-8", errors="replace") as f:
        reader = vcf.Reader(f)

        for record in reader:
            gene, diplotype = _extract_from_record(record)
            if gene and diplotype:
                results[gene] = diplotype

    return results


def _extract_from_record(record) -> tuple[Optional[str], Optional[str]]:
    """
    Extract gene and diplotype from a VCF record.
    Handles common INFO field naming conventions.
    """
    info = record.INFO

    # Common INFO field names for gene and diplotype
    gene_keys = ("GENE", "Gene", "gene", "PGx_Gene", "PGX_GENE")
    diplotype_keys = ("DIPLOTYPE", "Diplotype", "diplotype", "PGx_Diplotype",
                      "PGX_DIPLOTYPE", "PHENOTYPE", "Phenotype", "phenotype",
                      "Star_Allele", "STAR_ALLELE", "star_allele")

    gene = None
    for key in gene_keys:
        if key in info:
            val = info[key]
            gene = val if isinstance(val, str) else str(val)
            break

    if not gene:
        # Fallback: check gene symbol in ANN/CSQ-like annotations
        gene = _extract_gene_from_annotation(info)
        if not gene:
            return None, None

    if gene.upper() not in TARGET_GENES:
        return None, None

    diplotype = None
    for key in diplotype_keys:
        if key in info:
            val = info[key]
            diplotype = val if isinstance(val, str) else str(val)
            break

    if not diplotype:
        diplotype = _infer_diplotype_from_gt(record)

    return gene.upper(), diplotype


def _extract_gene_from_annotation(info: dict) -> Optional[str]:
    """Try to extract gene from ANN, CSQ, or similar annotation fields."""
    ann_keys = ("ANN", "CSQ", "EFF", "ANN_GENE", "Gene_Name")
    for key in ann_keys:
        if key not in info:
            continue
        val = info[key]
        if isinstance(val, (list, tuple)):
            val = val[0] if val else ""
        val = str(val)
        # Look for target gene names in the annotation string
        for gene in TARGET_GENES:
            if gene in val or gene.upper() in val.upper():
                return gene
        # Try to extract first gene-like token
        match = re.search(r"\b([A-Z0-9]+\*?\d*)\s*[/|]\s*([A-Z0-9]+\*?\d*)", val, re.I)
        if match:
            for part in (match.group(1), match.group(2)):
                for g in TARGET_GENES:
                    if g in part or part.startswith(g):
                        return g
    return None


def _infer_diplotype_from_gt(record) -> Optional[str]:
    """Infer diplotype from genotype if samples present (basic heuristic)."""
    if not record.samples:
        return None
    sample = record.samples[0]
    gt = getattr(sample.data, "GT", None) or getattr(sample.data, "gt", None)
    if gt is None or gt in (".", ".|.", "./."):
        return None
    return str(gt).replace("|", "/").replace(" ", "/")


def _parse_with_pandas(file_path: str) -> dict[str, str]:
    """
    Fallback: parse VCF using pandas when PyVCF is not available.
    Handles header lines and INFO field parsing.
    """
    import pandas as pd

    header_line = 0

    with open(file_path, "r", encoding="utf-8", errors="replace") as f:
        for i, line in enumerate(f):
            if line.startswith("#CHROM") or line.startswith("CHROM"):
                header_line = i
                break

    try:
        df = pd.read_csv(
            file_path, sep="\t", skiprows=range(header_line), dtype=str,
            low_memory=False
        )
    except Exception:
        df = pd.read_csv(
            file_path, sep="\t", skiprows=range(header_line), dtype=str,
            on_bad_lines="skip"
        )

    if df.empty:
        return {}

    info_col = None
    for col in ("INFO", "Info", "info"):
        if col in df.columns:
            info_col = col
            break

    if info_col is None:
        return {}

    results: dict[str, str] = {}
    for _, row in df.iterrows():
        info_str = str(row.get(info_col, ""))
        if pd.isna(info_str) or info_str == "nan":
            continue
        gene, diplotype = _parse_info_string(info_str)
        if gene and diplotype:
            results[gene] = diplotype

    return results


def _parse_info_string(info_str: str) -> tuple[Optional[str], Optional[str]]:
    """Parse INFO string (key=value;key=value) for gene and diplotype."""
    gene = None
    diplotype = None

    for pair in info_str.split(";"):
        if "=" not in pair:
            continue
        key, _, val = pair.partition("=")
        key = key.strip()
        val = val.strip()

        if key.upper() in ("GENE", "PGX_GENE"):
            gene = val.upper()
        elif key.upper() in ("DIPLOTYPE", "PGX_DIPLOTYPE", "STAR_ALLELE"):
            diplotype = val

        # Check if value contains our target gene
        for target in TARGET_GENES:
            if target in val.upper():
                if not gene:
                    gene = target
                break

    if gene and gene not in TARGET_GENES:
        return None, None
    if gene and not diplotype:
        # Look for star allele pattern in entire INFO (e.g. *4/*4, *1|*2)
        match = re.search(r"(\*[\w]+[/|]?\*?[\w]*)", info_str)
        if match:
            diplotype = match.group(1).replace("|", "/")

    return (gene, diplotype) if (gene and diplotype) else (None, None)
