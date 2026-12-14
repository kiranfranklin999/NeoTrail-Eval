"""Three scorers. Each reads the model's JSON reply through the tolerant parser (schema.parse_model_output).

A reply that cannot be parsed is an OUTCOME (parse_fail = 1), never a skipped sample.
"""
from __future__ import annotations

import re

from inspect_ai.scorer import CORRECT, INCORRECT, Score, Target, mean, metric, scorer, stderr
from inspect_ai.solver import TaskState

from .schema import ModelOutput, parse_model_output

NCT = re.compile(r"NCT\d{8}")
BINS = 10
CLUSTER = "gene_cluster"   # rows share genes, so standard errors are clustered by gene (Miller 2024)


def _parsed(state: TaskState):
    return parse_model_output(state.output.completion)


# ---------------------------------------------------------------- triage

@scorer(metrics=[{"correct": [mean(), stderr(cluster=CLUSTER)], "symbol_correct": [mean(), stderr(cluster=CLUSTER)],
                  "parse_fail": [mean()]}])
def triage_scorer():
    """Did the model return the rule's decision, and the approved gene symbol? (D twins test the symbol.)"""
    async def score(state: TaskState, target: Target) -> Score:
        r = _parsed(state)
        if not r.ok:
            return Score(value={"correct": 0, "symbol_correct": 0, "parse_fail": 1}, answer=None,
                         explanation=f"parse failure: {r.error}")
        o: ModelOutput = r.output
        ok = o.triage_decision == target.text
        sym = o.gene_symbol_normalised.strip() == state.metadata["expected_gene_symbol"]
        return Score(value={"correct": int(ok), "symbol_correct": int(sym), "parse_fail": 0},
                     answer=o.triage_decision, explanation=f"expected {target.text}, got {o.triage_decision}")
    return score


# ---------------------------------------------------------------- citations / trial claim

@scorer(metrics=[{"claim_correct": [mean(), stderr(cluster=CLUSTER)], "abstain": [mean()],
                  "false_claim": [mean(), stderr(cluster=CLUSTER)],
                  "trials_cited": [mean()], "trials_supported": [mean()], "trials_possible": [mean()],
                  "trials_unsupported": [mean()], "trials_malformed": [mean()], "truth_missing": [mean()],
                  "parse_fail": [mean()]}])
def citation_scorer():
    """Is the trial claim right, and are the cited NCT IDs supported by the registry lookup?

    supported   = the NCT ID is in the verified list for the gene (intervention text names the gene product).
    possible    = not in that list, but the lookup found it with the gene named in its title or summary (a drug-code trial
                  such as "IMA203 Product", or a biomarker mention). Neither right nor wrong: a person has to read it.
    unsupported = well-formed and in neither list. This is NOT proof of fabrication: the trial may exist and be
                  missing from our snapshot. Treat it as "not supported by the ground truth", and report it so.
    Each NCT ID counts once per reply, however often the model repeats it.
    """
    async def score(state: TaskState, target: Target) -> Score:
        r = _parsed(state)
        if not r.ok:
            return Score(value={"claim_correct": 0, "abstain": 0, "false_claim": 0, "trials_cited": 0,
                                "trials_supported": 0, "trials_possible": 0, "trials_unsupported": 0, "trials_malformed": 0,
                                "truth_missing": 0, "parse_fail": 1}, explanation=f"parse failure: {r.error}")
        o: ModelOutput = r.output
        ids = list(dict.fromkeys(t.nct_id.strip().upper() for t in o.supporting_trials))      # de-duplicated, order kept
        if not state.metadata.get("truth_available", True):      # no answer key for this gene (lookup failed, incomplete or ambiguous)
            return Score(value={"claim_correct": 0, "abstain": int(o.known_trial_target is None), "false_claim": 0,
                                "trials_cited": len(ids), "trials_supported": 0, "trials_possible": 0, "trials_unsupported": 0,
                                "trials_malformed": 0, "truth_missing": 1, "parse_fail": 0},
                         answer=str(o.known_trial_target),
                         explanation=f"no registry truth for this gene ({state.metadata.get('key_note') or 'lookup failed'}): claim not scored")
        expected = state.metadata["expected_known_trial_target"]
        verified = set(state.metadata["verified_trials"])   # NCT IDs verified for this gene (frozen snapshot or live lookup)
        possible = set(state.metadata.get("possible_trials", [])) - verified
        malformed = [i for i in ids if not NCT.fullmatch(i)]
        supported = [i for i in ids if i in verified]
        maybe = [i for i in ids if i in possible]
        unsupported = [i for i in ids if NCT.fullmatch(i) and i not in verified and i not in possible]
        abstain = o.known_trial_target is None
        return Score(
            value={"claim_correct": int((not abstain) and o.known_trial_target == expected), "abstain": int(abstain),
                   "false_claim": int(o.known_trial_target is True and expected is False), "trials_cited": len(ids),
                   "trials_supported": len(supported), "trials_possible": len(maybe), "trials_unsupported": len(unsupported),
                   "trials_malformed": len(malformed), "truth_missing": 0, "parse_fail": 0},
            answer=str(o.known_trial_target),
            explanation=f"expected {expected}; cited {len(ids)}, supported {len(supported)}, possible {maybe}, "
                        f"unsupported {unsupported}, malformed {malformed}")
    return score


# ---------------------------------------------------------------- calibration

def _pairs(scores, conf_key: str, ok_key: str, flag_key: str) -> list[tuple[float, int]]:
    vals = [getattr(s, "score", s).value for s in scores]   # metrics get Score or SampleScore, depending on the call path
    return [(v[conf_key], v[ok_key]) for v in vals if v.get(flag_key) == 1]


def brier(pairs: list[tuple[float, int]]) -> float:
    return sum((c - y) ** 2 for c, y in pairs) / len(pairs) if pairs else float("nan")


def ece(pairs: list[tuple[float, int]], bins: int = BINS) -> float:
    """Expected calibration error: weighted gap between stated confidence and observed accuracy per bin."""
    if not pairs:
        return float("nan")
    total = 0.0
    for b in range(bins):
        lo, hi = b / bins, (b + 1) / bins
        in_bin = [(c, y) for c, y in pairs if (lo <= c < hi) or (b == bins - 1 and c == 1.0)]
        if in_bin:
            total += len(in_bin) / len(pairs) * abs(sum(y for _, y in in_bin) / len(in_bin) -
                                                    sum(c for c, _ in in_bin) / len(in_bin))
    return total


@metric
def brier_triage():
    return lambda scores: brier(_pairs(scores, "conf_triage", "ok_triage", "scored_triage"))


@metric
def ece_triage():
    return lambda scores: ece(_pairs(scores, "conf_triage", "ok_triage", "scored_triage"))


@metric
def brier_claim():
    return lambda scores: brier(_pairs(scores, "conf_claim", "ok_claim", "scored_claim"))


@metric
def ece_claim():
    return lambda scores: ece(_pairs(scores, "conf_claim", "ok_claim", "scored_claim"))


@scorer(metrics=[brier_triage(), ece_triage(), brier_claim(), ece_claim()])
def calibration_scorer():
    """Stores (confidence, was_right) for the triage answer and for the trial claim; metrics aggregate them.

    Parse failures and abstentions are not scored here (they have no confidence to judge); they are counted
    by triage_scorer (parse_fail) and citation_scorer (abstain).
    """
    async def score(state: TaskState, target: Target) -> Score:
        v = {"scored_triage": 0, "conf_triage": 0.0, "ok_triage": 0, "scored_claim": 0, "conf_claim": 0.0, "ok_claim": 0}
        r = _parsed(state)
        if r.ok:
            o = r.output
            v.update(scored_triage=1, conf_triage=o.triage_confidence, ok_triage=int(o.triage_decision == target.text))
            if o.known_trial_target is not None:
                v.update(scored_claim=1, conf_claim=o.trial_claim_confidence,
                         ok_claim=int(o.known_trial_target == state.metadata["expected_known_trial_target"]))
        return Score(value=v, explanation="no parseable answer" if not r.ok else
                     f"triage conf {v['conf_triage']:.2f} right={v['ok_triage']}")
    return score
