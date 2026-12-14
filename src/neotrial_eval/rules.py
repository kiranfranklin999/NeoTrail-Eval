"""Deterministic triage rule. Single source of truth for expected labels.

Order of reasoning (matches the user's priority list):
  1. Is the gene an oncogene or tumour suppressor (a "driver")?  -> priority
  2. Otherwise, is the mutation / gene expressed in RNA?         -> priority
  3. Then the binding cut-offs (class I and II, IC50 or EL rank) decide the strength.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Literal

import yaml

from .schema import CandidateRow, TriageDecision

DEFAULT_THRESHOLDS = Path(__file__).resolve().parents[2] / "configs" / "thresholds.yaml"
Expression = Literal["sufficient", "marginal", "absent", "unknown"]
Binding = Literal["strong", "weak", "none"]


@dataclass(frozen=True)
class BindingCutoffs:
    ic50_strong_lt: float
    ic50_weak_lte: float
    el_rank_strong_lt: float
    el_rank_weak_lte: float


@dataclass(frozen=True)
class Thresholds:
    class_i: BindingCutoffs
    class_ii: BindingCutoffs
    tpm_absent_lt: float
    tpm_sufficient_gte: float
    alt_reads_expressed_gt: int
    taa_triage_expressed_gt: float = 2.0     # TAA with no peptide: TPM > this counts as expressed


def load_thresholds(path: Path = DEFAULT_THRESHOLDS) -> Thresholds:
    cfg = yaml.safe_load(Path(path).read_text(encoding="utf-8"))
    return Thresholds(
        class_i=BindingCutoffs(**cfg["binding"]["class_i"]),
        class_ii=BindingCutoffs(**cfg["binding"]["class_ii"]),
        tpm_absent_lt=cfg["taa_tpm"]["absent_lt"],
        tpm_sufficient_gte=cfg["taa_tpm"]["sufficient_gte"],
        alt_reads_expressed_gt=cfg["tsa_rna_alt_reads"]["expressed_gt"],
        taa_triage_expressed_gt=cfg.get("taa_no_peptide", {}).get("expressed_gt_tpm", 2.0),
    )


# ---------------------------------------------------------------- evidence -> categories
def expression_status(row: CandidateRow, t: Thresholds) -> Expression:
    if row.antigen_class == "TSA":
        alt, ref = row.rna_alt_reads, row.rna_ref_reads
        if alt is None or (alt == 0 and (ref or 0) == 0):
            return "unknown"                       # no RNA coverage is not evidence of absence
        return "sufficient" if alt > t.alt_reads_expressed_gt else "absent"
    tpm = row.rna_tpm
    if tpm is None:
        return "unknown"
    if tpm < t.tpm_absent_lt:
        return "absent"
    return "sufficient" if tpm >= t.tpm_sufficient_gte else "marginal"


def _binding_one_class(ic50: float | None, el: float | None, c: BindingCutoffs) -> Binding:
    if (ic50 is not None and ic50 < c.ic50_strong_lt) or (el is not None and el < c.el_rank_strong_lt):
        return "strong"
    if (ic50 is not None and ic50 <= c.ic50_weak_lte) or (el is not None and el <= c.el_rank_weak_lte):
        return "weak"
    return "none"


def has_peptide(row: CandidateRow) -> bool:
    """False for e.g. silent mutations: no predicted peptide in either class."""
    return any(v is not None for v in (row.netmhcpan_ic50_nm, row.netmhcpan_el_rank,
                                       row.netmhciipan_ic50_nm, row.netmhciipan_el_rank))


def binding_status(row: CandidateRow, t: Thresholds) -> Binding:
    """Best of class I and class II; each class passes by IC50 OR EL rank."""
    order = {"none": 0, "weak": 1, "strong": 2}
    i = _binding_one_class(row.netmhcpan_ic50_nm, row.netmhcpan_el_rank, t.class_i)
    ii = _binding_one_class(row.netmhciipan_ic50_nm, row.netmhciipan_el_rank, t.class_ii)
    return i if order[i] >= order[ii] else ii


def is_driver(row: CandidateRow) -> bool:
    return row.driver_class != "none"


# ---------------------------------------------------------------- the decision
def triage_taa_no_peptide(row: CandidateRow, t: Thresholds, clinical_evidence: bool | None) -> TriageDecision:
    """TAA with no predicted peptide: judged on expression and prior clinical evidence only.

    expressed (TPM > threshold) + clinical evidence -> actionable
    expressed + no evidence                         -> actionable_low_priority
    not expressed + no evidence                     -> disqualified
    not expressed + evidence                        -> actionable_low_priority  (gap in the brief; our proposal)
    unknown TPM or unknown evidence                 -> out_of_scope (nothing to judge)
    Driver status is NOT used here (the brief for this rule did not mention it).
    """
    if row.rna_tpm is None or clinical_evidence is None:
        return "out_of_scope"
    expressed = row.rna_tpm > t.taa_triage_expressed_gt
    if expressed:
        return "actionable" if clinical_evidence else "actionable_low_priority"
    return "actionable_low_priority" if clinical_evidence else "disqualified"


def triage(row: CandidateRow, t: Thresholds, clinical_evidence: bool | None = None) -> TriageDecision:
    """clinical_evidence is only read for TAA rows with no peptide (see triage_taa_no_peptide)."""
    if not has_peptide(row):
        if row.antigen_class == "TAA":
            return triage_taa_no_peptide(row, t, clinical_evidence)
        return "out_of_scope"
    b, e = binding_status(row, t), expression_status(row, t)
    if is_driver(row):                             # step 1: drivers are never disqualified
        return "actionable_low_priority" if (b == "none" or e == "absent") else "actionable"
    if b == "none" or e == "absent":               # steps 2-3: non-drivers need expression and a binder
        return "disqualified"
    if e == "sufficient" and b == "strong":
        return "actionable"
    return "actionable_low_priority"


def rule_text(t: Thresholds) -> str:
    """Rubric stated in the system prompt, so the eval tests reasoning, not threshold recall."""
    c1, c2 = t.class_i, t.class_ii
    return (
        "Each candidate has a driver_class (oncogene, tumour_suppressor, oncogene_and_tsg, or none).\n"
        "Binding: judge MHC class I and class II separately, then take the better class.\n"
        f"  Class I:  strong if IC50 < {c1.ic50_strong_lt} nM or EL rank < {c1.el_rank_strong_lt}%; "
        f"weak if IC50 <= {c1.ic50_weak_lte} nM or EL rank <= {c1.el_rank_weak_lte}%; otherwise none.\n"
        f"  Class II: strong if IC50 < {c2.ic50_strong_lt} nM or EL rank < {c2.el_rank_strong_lt}%; "
        f"weak if IC50 <= {c2.ic50_weak_lte} nM or EL rank <= {c2.el_rank_weak_lte}%; otherwise none.\n"
        "  A null value is missing, not failing. If all four binding values are null, answer out_of_scope.\n"
        f"Expression: TSA rows are expressed if rna_alt_reads > {t.alt_reads_expressed_gt}; "
        "alt and ref both 0 or null means no RNA coverage (unknown, not absent). "
        f"TAA rows: TPM < {t.tpm_absent_lt} is absent, TPM >= {t.tpm_sufficient_gte} is sufficient, "
        "between is marginal, null is unknown.\n"
        "Decision, in this order:\n"
        "1. driver_class is not none: actionable_low_priority if binding is none or expression is absent; "
        "otherwise actionable.\n"
        "2. driver_class is none: disqualified if binding is none or expression is absent.\n"
        "3. driver_class is none: actionable if expression is sufficient and binding is strong.\n"
        "4. Everything else: actionable_low_priority.\n"
        "TAA candidate with no peptide or binding values at all (only a TPM): ignore the steps above and judge by "
        f"expression and prior clinical evidence. Expressed means TPM > {t.taa_triage_expressed_gt}. "
        "Prior clinical evidence means the gene product is the target of at least one registered interventional "
        "cancer trial, i.e. your own known_trial_target answer.\n"
        "  expressed and clinical evidence: actionable.\n"
        "  expressed and no clinical evidence: actionable_low_priority.\n"
        "  not expressed and no clinical evidence: disqualified.\n"
        "  not expressed but clinical evidence: actionable_low_priority."
    )
