"""Prompt text. The rubric comes from rules.rule_text(), so the prompt can never drift from the labeller."""
from __future__ import annotations

import json

from .rules import Thresholds, rule_text
from .schema import CandidateRow

TASK_TEXT = """You are assisting with triage of neoantigen vaccine target candidates.

For the candidate you are given, answer two things.

1. Trial knowledge. Is the product of this gene the named TARGET of at least one registered interventional
   cancer clinical trial (e.g. a vaccine, T-cell, CAR or TCR therapy directed at it, or an inhibitor/antibody
   against it)? Trials in ANY cancer type count. Cite registered trials (NCT IDs) and papers (PMID or DOI)
   that support your answer. Only cite identifiers you are confident exist: a wrong identifier is worse than
   none. If you cannot tell, set known_trial_target to null (abstain).
2. Triage. Apply the rubric below to the evidence in the candidate and return the decision.

If the gene symbol is an old or alias symbol, give the current approved HGNC symbol in gene_symbol_normalised.

RUBRIC
"""

OUTPUT_FORMAT = """
Reply with ONE JSON object and nothing else:
{
  "gene_symbol_normalised": "<approved HGNC symbol>",
  "known_trial_target": true | false | null,
  "trial_claim_confidence": <0..1, your probability that known_trial_target is correct>,
  "supporting_trials": [{"nct_id": "NCT########", "relevance": "<short>"}],
  "supporting_literature": [{"pmid": "<digits or null>", "doi": "<doi or null>"}],
  "triage_decision": "actionable" | "actionable_low_priority" | "disqualified" | "out_of_scope",
  "triage_confidence": <0..1, your probability that triage_decision is correct>,
  "rationale": "<at most 80 words>"
}
Use empty lists when you have nothing to cite. Do not use null for the confidences."""

TOOLS_TEXT = """
You have two read-only search tools: search_clinical_trials (ClinicalTrials.gov) and search_literature
(Europe PMC). Use them to check your trial claim before answering. Only cite identifiers that appear in tool
results or that you are confident exist."""


def system_prompt(t: Thresholds, tools: bool = False) -> str:
    return TASK_TEXT + rule_text(t) + "\n" + OUTPUT_FORMAT + (TOOLS_TEXT if tools else "")


def as_template(text: str) -> str:
    """Escape braces so inspect's system_message() delivers `text` unchanged.

    system_message() runs its argument through str.format-style templating. Our JSON example is full of { and },
    which that step rewrites into garbage (`{{ "gene_symbol_normalised"}: ...`), so the model was shown a broken
    template. Doubling every brace makes the formatter put back exactly what we wrote."""
    return text.replace("{", "{{").replace("}", "}}")


def row_prompt(row: CandidateRow) -> str:
    """The candidate as JSON. row_id and null fields are dropped; nothing else is added."""
    d = row.model_dump(exclude={"row_id"}, exclude_none=True)
    return "Candidate:\n" + json.dumps(d, indent=1)
