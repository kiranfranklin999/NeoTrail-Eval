"""No-model reference points on the fixed benchmark."""
from collections import Counter

from neotrial_eval.baselines import baseline_table, policies
from neotrial_eval.dataset import load_items


def _acc(table, policy, construct="all"):
    return next(r["mean"] for r in table if r["policy"] == policy and r["construct"] == construct)


def test_baselines_bracket_what_a_model_has_to_beat():
    items = load_items()
    t = baseline_table(items)
    assert _acc(t, "rule_in_code") == 1.0                                   # the labels are this function: the ceiling
    top = Counter(i.expected_triage for i in items).most_common(1)[0][1] / len(items)
    assert abs(_acc(t, "majority") - top) < 1e-9                            # "always the commonest label" is not a weak baseline
    assert _acc(t, "gene_fame", "C") == 0.0 and _acc(t, "gene_fame", "B") == 0.0     # the shortcut the B and C rows are built to catch
    assert _acc(t, "driver_only") < _acc(t, "majority")


def test_every_policy_answers_with_a_valid_label():
    items = load_items()
    valid = {"actionable", "actionable_low_priority", "disqualified", "out_of_scope"}
    for name, fn in policies(items).items():
        assert {fn(i) for i in items} <= valid, name
