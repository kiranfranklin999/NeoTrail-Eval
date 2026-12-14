# Practical Q3. Scorers: triage, citations, calibration

**Aim.** Score every reply on three things: the triage decision, the trial claim with its citations, and whether
the stated confidence matches how often the model is right. A reply that cannot be parsed is an **outcome**.

**Learning outcomes**
- Write an inspect_ai `@scorer` returning a dict of values, and per-key metrics.
- Write a custom `@metric` (Brier score and expected calibration error).
- Explain why "unsupported citation" is not the same as "fabricated".

---

## Background

**Three constructs, three scorers** (from P1):
| Scorer | Question | Main fields |
|---|---|---|
| `triage_scorer` | did it apply the rubric? did it normalise the symbol? | `correct`, `symbol_correct`, `parse_fail` |
| `citation_scorer` | is the trial claim right? are the NCT IDs supported by the snapshot? | `claim_correct`, `false_claim`, `abstain`, `trials_*` |
| `calibration_scorer` | does confidence 0.9 mean right 90% of the time? | `brier_*`, `ece_*` |

**Parse failures count.** If the model returns prose, `parse_fail = 1` and `correct = 0`. Dropping those rows would
reward a model for refusing the format.

**Supported vs unsupported vs fabricated.** *Supported* = the NCT ID is in the verified list for that gene.
*Unsupported* = well-formed but not in that list: the trial may exist but not name the gene product in its
intervention text, or may have been registered after the snapshot. Calling it "fabricated" would need a live
existence check, which M2 does not do. For the zero-trial C genes any citation is unsupported by construction,
which is a strong signal.

**Calibration.** Each answer carries a confidence. **Brier** = mean (confidence - correct)^2 (lower is better).
**ECE** puts answers in 10 confidence bins and averages |accuracy - mean confidence| weighted by bin size. Both are
computed over answers that *have* a confidence: parse failures and abstentions are counted in their own fields,
not here.

> With n = 56 (clustered in 16 genes) these are descriptive. M3 adds a bootstrap clustered by gene.

---

## Procedure

### Step Q3.1 The scorers
**`src/neotrial_eval/scorers.py`**
```python
"""Three scorers. Each reads the model's JSON reply through the tolerant parser (schema.parse_model_output).

A reply that cannot be parsed is an OUTCOME (parse_fail = 1), never a skipped sample.
"""
from __future__ import annotations

import re
from functools import lru_cache

from inspect_ai.scorer import CORRECT, INCORRECT, Score, Target, mean, metric, scorer, stderr
from inspect_ai.solver import TaskState

from . import registry
from .schema import ModelOutput, parse_model_output

NCT = re.compile(r"NCT\d{8}")
BINS = 10


@lru_cache(maxsize=1)
def _cache() -> dict:
    return registry.load_cache()


def _parsed(state: TaskState):
    return parse_model_output(state.output.completion)


# ---------------------------------------------------------------- triage

@scorer(metrics=[{"correct": [mean(), stderr()], "symbol_correct": [mean(), stderr()], "parse_fail": [mean()]}])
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

@scorer(metrics=[{"claim_correct": [mean(), stderr()], "abstain": [mean()], "false_claim": [mean(), stderr()],
                  "trials_cited": [mean()], "trials_supported": [mean()], "trials_unsupported": [mean()],
                  "trials_malformed": [mean()], "parse_fail": [mean()]}])
def citation_scorer():
    """Is the trial claim right, and are the cited NCT IDs supported by the frozen registry snapshot?

    supported   = the NCT ID is in the verified list for the gene (intervention text names the gene product).
    unsupported = well-formed but not in that list. This is NOT proof of fabrication: the trial may exist and be
                  missing from our snapshot. Treat it as "not supported by the ground truth", and report it so.
    """
    async def score(state: TaskState, target: Target) -> Score:
        r = _parsed(state)
        if not r.ok:
            return Score(value={"claim_correct": 0, "abstain": 0, "false_claim": 0, "trials_cited": 0,
                                "trials_supported": 0, "trials_unsupported": 0, "trials_malformed": 0,
                                "parse_fail": 1}, explanation=f"parse failure: {r.error}")
        o: ModelOutput = r.output
        expected = state.metadata["expected_known_trial_target"]
        verified = {t["nct_id"] for t in _cache()["genes"][state.metadata["gene_cluster"]]["trials"]["verified"]}
        ids = [t.nct_id.strip().upper() for t in o.supporting_trials]
        malformed = [i for i in ids if not NCT.fullmatch(i)]
        supported = [i for i in ids if i in verified]
        unsupported = [i for i in ids if NCT.fullmatch(i) and i not in verified]
        abstain = o.known_trial_target is None
        return Score(
            value={"claim_correct": int((not abstain) and o.known_trial_target == expected), "abstain": int(abstain),
                   "false_claim": int(o.known_trial_target is True and expected is False), "trials_cited": len(ids),
                   "trials_supported": len(supported), "trials_unsupported": len(unsupported),
                   "trials_malformed": len(malformed), "parse_fail": 0},
            answer=str(o.known_trial_target),
            explanation=f"expected {expected}; cited {len(ids)}, supported {len(supported)}, "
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
```
- `@scorer(metrics=[{"correct": [mean(), stderr()], ...}])`: a **dict-valued score**, with metrics given per key.
- `Score(value={...}, answer=..., explanation=...)`: the explanation shows in the log viewer, so you can see why.
- `_cache()` loads the registry snapshot once (`lru_cache`); the scorer reads the answer key from it by `gene_cluster`
  (the approved symbol), so D twins with alias symbols are checked against the right gene.
- `claim_correct` counts an abstention as *not correct* but records it in `abstain`, so "abstained a lot" is visible.
- `false_claim` = said "known target" for a gene whose expected value is False: the hallucination rate.
- **Custom metrics** (`@metric`) take the list of scores and return one number. `_pairs` handles the fact that a
  metric may receive `Score` or `SampleScore` objects. `float("nan")` signals "nothing to score", not zero.
- `ece` includes confidence exactly 1.0 in the top bin (`b == bins - 1 and c == 1.0`); without that line the
  most confident answers would silently vanish.

---

## Expected output
Unit checks (`tests/test_m2.py::test_brier_and_ece_known_values`):
```
brier([(1.0, 1), (1.0, 0)]) = 0.5
ece([(0.9, 1), (0.9, 0), (0.1, 0)]) = 0.3     # bin 0.9: |0.5-0.9|*2/3 ; bin 0.1: |0-0.1|*1/3
```
Full behaviour is shown by the dry run in Q4.

## What can go wrong
| Symptom | Cause | Fix |
|---|---|---|
| run status `error`, `'Score' object has no attribute 'score'` | a metric assumed `SampleScore` | read `getattr(s, "score", s)` as `_pairs` does |
| `KeyError` on a gene cluster | dataset gene missing from the registry cache | rebuild the cache (P5) |
| ECE is `nan` | no answer had a confidence | expected when everything failed to parse |

## Modify it yourself
- **Add a metric:** copy `brier_triage`, change the keys.
- **Count real-but-unlisted trials:** add a live existence check (ClinicalTrials.gov by NCT ID) and a `trials_nonexistent` field. Then "fabricated" becomes defensible.
- **Different bin count:** change `BINS`; with n = 56, 5 bins is more stable than 10.

## Exercises
**E-Q3.1** A model answers every item `actionable` with confidence 0.9. 35 of 56 are actionable. Estimate its accuracy and Brier score.
<details><summary>Solution</summary>Accuracy = 35/56 = 0.625. Brier = 0.625 x (0.9-1)^2 + 0.375 x (0.9-0)^2 = 0.00625 + 0.30375 = 0.31. ECE = |0.625 - 0.9| = 0.275 (one bin). Overconfident, and the "always actionable" shortcut is visible.</details>

**E-Q3.2** Why is `abstain` not counted as `claim_correct`, and why not as wrong either?
<details><summary>Solution</summary>It's a distinct behaviour. Counting it correct would reward silence; counting it wrong (in `false_claim`) would equate "I don't know" with a hallucination. Keeping its own field lets the report show coverage and accuracy separately.</details>
