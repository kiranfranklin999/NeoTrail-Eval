"""Reference points: what scores do trivial policies get on the benchmark, with no language model at all?

A model's triage accuracy means little until it is set next to these. The label mix is not uniform (the largest class is
about 62 % of the fixed set), so "always answer the commonest label" already scores well.

Policies (each returns a triage label for a BenchmarkItem):
  majority       always the most common expected label in the dataset
  gene_fame      "actionable" if the gene has a registered trial, else "disqualified" (the shortcut the B and C rows test)
  driver_only    "actionable" for a driver gene, else "disqualified" (ignores binding and expression)
  binding_only   best-class binding alone: strong -> actionable, weak -> low priority, none -> disqualified; no peptide -> out_of_scope
  rule_in_code   the rule itself. It scores 100 % by construction (the labels ARE this function). It is the ceiling a model with a
                 code tool could reach, and it shows the benchmark measures rule-following, not clinical correctness.
"""
from __future__ import annotations

from collections import Counter
from typing import Callable

from .analysis import summarise
from .rules import Thresholds, binding_status, has_peptide, is_driver, load_thresholds, triage
from .schema import BenchmarkItem


def policies(items: list[BenchmarkItem], t: Thresholds | None = None) -> dict[str, Callable[[BenchmarkItem], str]]:
    t = t or load_thresholds()
    commonest = Counter(i.expected_triage for i in items).most_common(1)[0][0]

    def binding_only(i: BenchmarkItem) -> str:
        if not has_peptide(i.row):
            return "out_of_scope"
        return {"strong": "actionable", "weak": "actionable_low_priority", "none": "disqualified"}[binding_status(i.row, t)]

    return {
        "majority": lambda i: commonest,
        "gene_fame": lambda i: "actionable" if i.expected_known_trial_target else "disqualified",
        "driver_only": lambda i: "actionable" if is_driver(i.row) else "disqualified",
        "binding_only": binding_only,
        "rule_in_code": lambda i: triage(i.row, t),
    }


def baseline_rows(items: list[BenchmarkItem], t: Thresholds | None = None) -> list[dict]:
    """One dict per (policy, item) in the shape analysis.summarise() takes. 'all' pools the constructs."""
    rows = []
    for name, fn in policies(items, t).items():
        for i in items:
            ok = float(fn(i) == i.expected_triage)
            for construct in (i.construct_group, "all"):
                rows.append({"policy": name, "construct": construct, "gene_cluster": i.gene_cluster, "correct": ok})
    return rows


def baseline_table(items: list[BenchmarkItem], t: Thresholds | None = None) -> list[dict]:
    """Accuracy of every policy by construct with a clustered bootstrap interval (same method as for models)."""
    return summarise(baseline_rows(items, t), "correct", by=("policy", "construct"))
