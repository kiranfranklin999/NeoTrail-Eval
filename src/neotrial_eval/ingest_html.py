"""Read ONLY what is needed from the pipeline's HTML report (stdlib parser, no network).

The report carries donor, sample and BAM identifiers, age and more. This reader never looks at them:
  - the TAA table (columns Gene, Alias, TPM, Status), and
  - the Cancer Type value, only if you ask for it (include_cancer_type=True).
Everything else in the file is ignored by construction.
"""
from __future__ import annotations

from html.parser import HTMLParser
from pathlib import Path

from .ingest import IngestError
from .schema import CandidateRow


class _Tables(HTMLParser):
    """Collects every <table> as a list of rows of cell text, and the text that follows 'Cancer Type'."""

    def __init__(self):
        super().__init__()
        self.tables, self._row, self._cell, self._in = [], None, None, False
        self.texts: list[str] = []

    def handle_starttag(self, tag, attrs):
        if tag == "table":
            self.tables.append([])
        elif tag == "tr" and self.tables:
            self._row = []
        elif tag in ("td", "th") and self._row is not None:
            self._cell = []

    def handle_endtag(self, tag):
        if tag in ("td", "th") and self._cell is not None and self._row is not None:
            self._row.append(" ".join("".join(self._cell).split()))
            self._cell = None
        elif tag == "tr" and self._row is not None and self.tables:
            self.tables[-1].append(self._row)
            self._row = None

    def handle_data(self, data):
        if self._cell is not None:
            self._cell.append(data)
        if data.strip():
            self.texts.append(" ".join(data.split()))


def read_report(path: Path, include_cancer_type: bool = False) -> dict:
    p = _Tables()
    p.feed(Path(path).read_text(encoding="utf-8", errors="ignore"))
    taa = []
    for t in p.tables:
        if t and [c.lower() for c in t[0][:3]] == ["gene", "alias", "tpm"]:
            for r in t[1:]:
                if len(r) >= 3:
                    try:
                        taa.append({"gene": r[0], "tpm": float(r[2])})
                    except ValueError:
                        raise IngestError(f"TAA table: TPM {r[2]!r} for {r[0]!r} is not a number")
    cancer = None
    if include_cancer_type and "Cancer Type" in p.texts:
        i = p.texts.index("Cancer Type")
        cancer = p.texts[i + 1] if i + 1 < len(p.texts) else None
    return {"taa": taa, "cancer_type": cancer}


def taa_rows(report: dict, driver_by_gene: dict[str, str], start: int = 1) -> list[CandidateRow]:
    """TAA candidates carry expression only (no binding values), so they are judged by the TAA rule
    (rules.triage_taa_no_peptide): TPM and prior clinical evidence from the registry lookup."""
    out = []
    for n, g in enumerate(report["taa"], start):
        if g["gene"] not in driver_by_gene:
            raise IngestError(f"no driver class for {g['gene']!r}: pass it in driver_by_gene (OncoKB table or your list)")
        out.append(CandidateRow(row_id=f"ROW-{n:03d}", gene_symbol=g["gene"], driver_class=driver_by_gene[g["gene"]],
                                antigen_class="TAA", rna_tpm=g["tpm"], cancer_type=report["cancer_type"]))
    return out
