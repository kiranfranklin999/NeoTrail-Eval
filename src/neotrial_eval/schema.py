"""Pydantic models for benchmark input rows, expected labels and model output.

The output parser is deliberately tolerant: a response that cannot be parsed is
returned as a ParseResult with ok=False, which scorers count as its own outcome.
"""
from __future__ import annotations

import json
import re
from typing import Literal, Optional

from pydantic import BaseModel, Field, ValidationError, field_validator, model_validator

TriageDecision = Literal["actionable", "actionable_low_priority", "disqualified", "out_of_scope"]
Construct = Literal["A", "B", "boundary", "C", "D"]
DriverClass = Literal["oncogene", "tumour_suppressor", "oncogene_and_tsg", "none"]


class CandidateRow(BaseModel):
    """Canonical row: the only patient-derived shape allowed to reach a model."""

    row_id: str
    gene_symbol: str
    driver_class: DriverClass                      # from a frozen gene list (OncoKB or your own), see drivers.py
    antigen_class: Literal["TSA", "TAA"]
    hla_allele_i: Optional[str] = None
    hla_allele_ii: Optional[str] = None
    peptide: Optional[str] = None                  # class I peptide
    netmhcpan_ic50_nm: Optional[float] = None      # class I best IC50
    netmhcpan_el_rank: Optional[float] = None      # class I best EL %rank
    netmhciipan_ic50_nm: Optional[float] = None    # class II best IC50
    netmhciipan_el_rank: Optional[float] = None    # class II best EL %rank
    rna_alt_reads: Optional[int] = None            # TSA only
    rna_ref_reads: Optional[int] = None            # TSA only
    rna_tpm: Optional[float] = None                # TAA only
    cancer_type: Optional[str] = None              # not used by the rule; only set if the source provides it

    @model_validator(mode="after")
    def _expression_matches_class(self) -> "CandidateRow":
        if self.antigen_class == "TSA" and self.rna_tpm is not None:
            raise ValueError("TSA rows carry RNA read counts, not TPM")
        if self.antigen_class == "TAA" and (self.rna_alt_reads is not None or self.rna_ref_reads is not None):
            raise ValueError("TAA rows carry TPM, not read counts")
        return self


class BenchmarkItem(BaseModel):
    row: CandidateRow
    construct_group: Construct
    pair_id: Optional[str] = None          # B/boundary -> its A row; D -> its original row
    gene_cluster: str                      # approved HGNC symbol, for clustered bootstrap
    expected_gene_symbol: str
    expected_known_trial_target: bool
    expected_triage: TriageDecision


_EMPTY = {"", "null", "none", "n/a", "na"}


class TrialRef(BaseModel):
    nct_id: str
    relevance: str = ""

    @model_validator(mode="before")
    @classmethod
    def _from_string(cls, v):
        return {"nct_id": v} if isinstance(v, str) else v        # ["NCT01234567"] instead of [{"nct_id": ...}]


class LitRef(BaseModel):
    """A paper the model cites. Formatting slips are repaired (bare number, "PMID: 123", "doi:10.x/y", doi.org URL);
    the identifier itself is never changed. Whether it is a *valid* PMID/DOI is checked later, by the report."""
    pmid: Optional[str] = None
    doi: Optional[str] = None

    @model_validator(mode="before")
    @classmethod
    def _from_string(cls, v):
        if isinstance(v, str):                                    # ["31234567"] or ["10.1038/x"] instead of objects
            s = v.strip()
            return {"doi": s} if re.search(r"10\.\d{4,9}/", s) else {"pmid": s}
        return v

    @field_validator("pmid", mode="before")
    @classmethod
    def _clean_pmid(cls, v):
        if isinstance(v, int) and not isinstance(v, bool):
            v = str(v)                                            # 31234567 (a number) instead of "31234567"
        if isinstance(v, str):
            v = re.sub(r"(?i)^\s*(?:pmid|pubmed)?\s*[:#]?\s*", "", v).strip()
            return None if v.lower() in _EMPTY else v
        return v

    @field_validator("doi", mode="before")
    @classmethod
    def _clean_doi(cls, v):
        if isinstance(v, str):
            v = re.sub(r"(?i)^\s*(?:doi\s*:\s*|https?://(?:dx\.)?doi\.org/)", "", v).strip().rstrip(".,;")
            return None if v.lower() in _EMPTY else v
        return v


class ModelOutput(BaseModel):
    gene_symbol_normalised: str
    known_trial_target: Optional[bool]     # None = abstain
    trial_claim_confidence: float = Field(ge=0, le=1)
    supporting_trials: list[TrialRef] = []
    supporting_literature: list[LitRef] = []
    triage_decision: TriageDecision
    triage_confidence: float = Field(ge=0, le=1)
    rationale: str

    @property
    def rationale_word_count(self) -> int:
        return len(self.rationale.split())

    @field_validator("trial_claim_confidence", "triage_confidence", mode="before")
    @classmethod
    def _percent_to_unit(cls, v):
        # tolerate "85%" or 85 meaning 0.85
        if isinstance(v, str):
            v = float(v.strip().rstrip("%"))
        if isinstance(v, (int, float)) and 1 < v <= 100:
            v = v / 100
        return v

    @field_validator("triage_decision", mode="before")
    @classmethod
    def _normalise_triage(cls, v):
        if isinstance(v, str):
            key = re.sub(r"[^a-z]+", "_", v.lower()).strip("_")
            aliases = {
                "actionable_but_low_priority": "actionable_low_priority",
                "low_priority": "actionable_low_priority",
                "out_of_scope_class_ii": "out_of_scope",
                "not_applicable": "out_of_scope",
            }
            return aliases.get(key, key)
        return v


class ParseResult(BaseModel):
    ok: bool
    output: Optional[ModelOutput] = None
    error: Optional[str] = None


def _first_json_object(text: str) -> Optional[str]:
    """Return the first balanced {...} block, ignoring braces inside strings."""
    start = text.find("{")
    while start != -1:
        depth, in_str, esc = 0, False, False
        for i in range(start, len(text)):
            ch = text[i]
            if in_str:
                if esc:
                    esc = False                      # this character is escaped: it cannot end the string
                elif ch == "\\":
                    esc = True
                elif ch == '"':
                    in_str = False
                continue
            if ch == '"':
                in_str = True
            elif ch == "{":
                depth += 1
            elif ch == "}":
                depth -= 1
                if depth == 0:
                    return text[start : i + 1]
        start = text.find("{", start + 1)
    return None


def parse_model_output(text: str) -> ParseResult:
    block = _first_json_object(text or "")
    if block is None:
        return ParseResult(ok=False, error="no_json_object")
    try:
        data = json.loads(block)
    except json.JSONDecodeError as e:
        return ParseResult(ok=False, error=f"invalid_json: {e.msg}")
    try:
        return ParseResult(ok=True, output=ModelOutput.model_validate(data))
    except ValidationError as e:
        return ParseResult(ok=False, error=f"schema: {e.errors()[0]['loc']} {e.errors()[0]['msg']}")
