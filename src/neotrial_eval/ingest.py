"""Read a team neoantigen XLSX into canonical CandidateRows (no LLM, no network).

Only the columns listed in COLUMNS are read, by header name. Everything else (chromosome, positions, alleles of
the variant, validator output, any identifiers) is never loaded into a CandidateRow, so it cannot reach a model.
Row IDs are sequential (ROW-001, ...), never derived from the file.

The "Gene Type" column decides the driver class:
    Others -> none, ONCOGENE -> oncogene, TSG -> tumour_suppressor, ONCOGENE_AND_TSG -> oncogene_and_tsg
A missing column, a blank cell or an unknown value is an error, never silently treated as "none".
"""
from __future__ import annotations

from pathlib import Path

import openpyxl

from .schema import CandidateRow

GENE_TYPE_MAP = {"OTHERS": "none", "ONCOGENE": "oncogene", "TSG": "tumour_suppressor",
                 "ONCOGENE_AND_TSG": "oncogene_and_tsg"}
COLUMNS = {
    "gene": "Hugo_Symbol", "gene_type": "Gene Type",
    "ic50_1": "Best IC50 MHC1", "el_1": "Best EL rank",
    "allele_ic50_1": "Best IC50 alleles MHC1", "pep_ic50_1": "Corresponding MT peptide Best IC50 MHC1",
    "pep_el_1": "Corresponding MT peptide EL Rank MHC1",
    "ic50_2": "Best IC50 MHC2", "el_2": "Best EL rank MHC2", "allele_ic50_2": "Best IC50 alleles MHC2",
    "alt": "TotalNonRef / RNA reads", "ref": "TotalRef (RNA reference reads)",
}


class IngestError(ValueError):
    pass


def _num(v, cast=float):
    if v is None or (isinstance(v, str) and v.strip().upper() in ("", "NA", "N/A", "NAN", "-")):
        return None
    return cast(v)


def _text(v):
    return None if v is None or str(v).strip() in ("", "NA") else str(v).strip()


def driver_from_gene_type(value, where: str) -> str:
    key = _text(value)
    if key is None or key.upper() not in GENE_TYPE_MAP:
        raise IngestError(f"{where}: Gene Type {value!r} is not one of {sorted(GENE_TYPE_MAP)}")
    return GENE_TYPE_MAP[key.upper()]


def read_candidates(path: Path, cancer_type: str | None = None, sheet: str | None = None) -> list[CandidateRow]:
    """Mutation (TSA) rows: RNA evidence is alt/ref read counts. Silent mutations come out with no binding values."""
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    ws = wb[sheet] if sheet else wb.worksheets[0]
    rows = ws.iter_rows(values_only=True)
    header = None
    for r in rows:                                  # the first line is a merged band; the real header has Hugo_Symbol
        if r and COLUMNS["gene"] in r:
            header = list(r)
            break
    if header is None:
        raise IngestError(f"no header row containing {COLUMNS['gene']!r}")
    missing = [c for c in COLUMNS.values() if c not in header]
    if missing:
        raise IngestError(f"missing columns: {missing}")
    idx = {k: header.index(v) for k, v in COLUMNS.items()}

    out = []
    for r in rows:
        if r is None or all(v is None for v in r) or _text(r[idx["gene"]]) is None:
            continue
        n = len(out) + 1
        get = lambda k: r[idx[k]]  # noqa: E731
        peptide = _text(get("pep_ic50_1")) or _text(get("pep_el_1"))
        out.append(CandidateRow(
            row_id=f"ROW-{n:03d}", gene_symbol=_text(get("gene")),
            driver_class=driver_from_gene_type(get("gene_type"), f"data row {n}"),
            antigen_class="TSA", cancer_type=cancer_type,
            hla_allele_i=_text(get("allele_ic50_1")), hla_allele_ii=_text(get("allele_ic50_2")), peptide=peptide,
            netmhcpan_ic50_nm=_num(get("ic50_1")), netmhcpan_el_rank=_num(get("el_1")),
            netmhciipan_ic50_nm=_num(get("ic50_2")), netmhciipan_el_rank=_num(get("el_2")),
            rna_alt_reads=_num(get("alt"), int), rna_ref_reads=_num(get("ref"), int)))
    return out
