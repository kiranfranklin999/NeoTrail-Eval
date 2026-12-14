"""Run the benchmark's rule, prompt and scorers on YOUR files (XLSX + optional HTML).

There is no pre-made answer key for new genes, so:
  - triage target   = rules.triage() on the row (computed, same rule as the benchmark)
  - trial truth     = a live registry lookup per gene (lookup_truth), UNREVIEWED: the text match was tuned on the
                      16 benchmark genes. Treat disagreements as "go and look", not as proof.
This answers "does the model agree with the rule and the registry on my data?", not "which model is better"
(that is what the fixed 56-row benchmark is for).
"""
from __future__ import annotations

import warnings
from pathlib import Path

from inspect_ai import Task
from inspect_ai.dataset import MemoryDataset, Sample
from inspect_ai.solver import generate, system_message, use_tools

from . import registry
from .ingest import read_candidates
from .ingest_html import read_report, taa_rows
from .prompts import as_template, row_prompt, system_prompt
from .rules import has_peptide, load_thresholds, triage
from .schema import CandidateRow
from .scorers import calibration_scorer, citation_scorer, triage_scorer
from .tools import search_clinical_trials, search_literature


def lookup_truth(symbols: list[str], overrides: dict[str, bool] | None = None) -> dict[str, dict]:
    """Live: gene -> {"known": bool | None, "verified": [NCT...] (some "via_drug": the trial's drug acts on the gene per ChEMBL), "possible": [NCT...], "papers": [{pmid, doi, title}],
    "paper_hits": int, "approved_symbol": str, "resolved_from": None | "prev_symbol" | "alias_symbol",
    "key_note": "" | "lookup failed" | "incomplete" | "ambiguous" | "adjudicated"}.

    known is True when an intervention names the gene. It is None (the claim is NOT scored; a TAA row that needs it is skipped) when
    the lookup failed, when not every hit could be scanned, or when the gene appears only in trial titles/summaries ("ambiguous":
    a drug-code trial or a biomarker mention: a person has to read it). None never means 'no trial'.
    overrides = {gene: True/False} is YOUR adjudication of an ambiguous or failed gene, after reading its trials."""
    overrides = overrides or {}
    out = {}
    for s in sorted(set(symbols)):
        try:
            rec = registry.build_gene_record(s, resolve=True)      # a retired or alias symbol (CXorf57 -> RADX) is resolved if unambiguous
            tr = rec["trials"]
            ids = [t["nct_id"] for t in tr["verified"]]
            via_drug = [t["nct_id"] for t in tr["verified"] if t.get("matched_field") == "chembl_drug"]   # a drug ChEMBL says hits the gene
            poss = [t["nct_id"] for t in tr.get("possible", [])]
            lit = rec.get("literature", {})
            if s in overrides:
                known, note = bool(overrides[s]), "adjudicated"
            elif ids:
                known, note = True, ""
            elif not tr.get("complete", True):
                known, note = None, "incomplete"
            elif poss:
                known, note = None, "ambiguous"
            else:
                known, note = False, ""
            out[s] = {"known": known, "verified": ids, "via_drug": via_drug, "possible": poss, "key_note": note,
                      "paper_hits": lit.get("hit_count", 0),
                      "papers": [x for x in lit.get("records", []) if x.get("pmid") or x.get("doi")],
                      "approved_symbol": rec["hgnc"]["approved_symbol"], "resolved_from": rec["hgnc"]["resolved_from"],
                      "terms": rec["search_terms"]}              # reused by verify.py to ask "does this cited trial/paper name the gene?"
        except Exception:
            out[s] = {"known": overrides.get(s), "verified": [], "via_drug": [], "possible": [], "paper_hits": 0, "papers": [],
                      "key_note": "adjudicated" if s in overrides else "lookup failed"}
    return out


def load_rows(xlsx: Path | None, html: Path | None = None, include_cancer_type: bool = False,
              driver_by_gene: dict[str, str] | None = None) -> list[CandidateRow]:
    rows: list[CandidateRow] = []
    cancer = None
    if html:
        report = read_report(html, include_cancer_type)
        cancer = report["cancer_type"]
    if xlsx:
        rows += read_candidates(xlsx, cancer_type=cancer)
    if html:
        rows += taa_rows(report, driver_by_gene or {}, start=len(rows) + 1)
    return rows


def to_samples(rows: list[CandidateRow], truth: dict[str, dict] | None = None) -> list[Sample]:
    t = load_thresholds()
    truth = truth or {}
    out, skipped = [], []
    for r in rows:
        rec = truth.get(r.gene_symbol, {})
        known = rec.get("known")
        if r.antigen_class == "TAA" and not has_peptide(r) and known is None:
            skipped.append(r.row_id)                 # its label depends on clinical evidence we do not have
            continue
        label = triage(r, t, clinical_evidence=known)
        approved = rec.get("approved_symbol") or r.gene_symbol      # the symbol the model is asked to return (and the gene cluster)
        out.append(Sample(
            id=r.row_id, input=row_prompt(r), target=label,
            metadata={"construct_group": "real", "gene_cluster": approved, "pair_id": None,
                      "expected_gene_symbol": approved,
                      "expected_known_trial_target": bool(known) if known is not None else False,
                      "expected_triage": label,
                      "verified_trials": rec.get("verified", []),
                      "possible_trials": rec.get("possible", []),
                      "key_note": rec.get("key_note", ""),
                      "truth_available": known is not None}))
    if skipped:
        warnings.warn(f"skipped {skipped}: TAA rows without peptides need a registry answer (lookup_truth) to know their "
                      "clinical-evidence label: the lookup failed, was incomplete or ambiguous. Read the gene's trials and pass "
                      "overrides={gene: True/False} to lookup_truth to decide it yourself", stacklevel=2)
    return out


def real_task(samples: list[Sample], tools: bool = False) -> Task:
    t = load_thresholds()
    solver = [system_message(as_template(system_prompt(t, tools=tools)))]
    if tools:
        solver.append(use_tools([search_clinical_trials(), search_literature()]))
    return Task(dataset=MemoryDataset(samples, name="real_input"), solver=solver + [generate()],
                scorer=[triage_scorer(), citation_scorer(), calibration_scorer()], message_limit=30 if tools else 10)
