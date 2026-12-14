# Practical Q1. The prompt and the dataset loader

**Aim.** Turn each benchmark row into an `inspect_ai` `Sample` (input, target, metadata) and write a system prompt
that states the rubric without leaking the answer.

**Learning outcomes**
- Know the three parts of an inspect_ai evaluation: dataset (Samples), solver, scorer.
- Separate **what the model sees** (input) from **what only the scorer sees** (target, metadata).
- Generate the rubric text from the same config the labeller uses, so they cannot disagree.

---

## Background

An inspect_ai **Task** = a dataset of `Sample`s + a **solver** (how to get an answer from the model) + a **scorer**
(how to grade it). A `Sample` has:

| field | who sees it | here |
|---|---|---|
| `input` | the model | the candidate as JSON |
| `target` | the scorer only | the expected triage decision |
| `metadata` | the scorer only | expected gene symbol, expected known-trial-target, construct, gene cluster |

**Why the rubric is generated.** `rules.rule_text()` (Part 1, P3) writes the rubric from `thresholds.yaml`. The
prompt calls it, so editing a threshold changes the labels (via `triage`) and the prompt together. A hand-typed
copy of the rubric in the prompt would be a silent source of disagreement.

**Why the prompt tests reasoning.** The thresholds are *given* in the prompt, so a model cannot score well by
recalling them from training data, and a failure means it can't apply the rubric (construct validity, P1).

**No leakage.** Anything in `input` can influence the model. So `row_id` (which contains words like `expr` or
`bind`) and null fields are dropped, and nothing like "expected" is added. A test checks this for all 56 rows.

---

## Procedure

### Step Q1.1 The prompt
**`src/neotrial_eval/prompts.py`**
```python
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


def row_prompt(row: CandidateRow) -> str:
    """The candidate as JSON. row_id and null fields are dropped; nothing else is added."""
    d = row.model_dump(exclude={"row_id"}, exclude_none=True)
    return "Candidate:\n" + json.dumps(d, indent=1)
```
- `TASK_TEXT` asks two things: the **trial claim** and the **triage**. Trials in *any* cancer count, matching the
  pan-cancer lookups from P5/P8.
- "A wrong identifier is worse than none" and the `null` abstain option are what make **hallucination
  measurable**: the model is allowed to say "I don't know".
- `OUTPUT_FORMAT` is the schema from `ModelOutput` (P4) in words. Confidences are *probabilities that the answer
  is correct*, so calibration (Q3) is meaningful.
- `system_prompt(t, tools=False)` adds one paragraph about the tools only for the tool arm. The two arms differ
  **only** in that paragraph and the tools, which keeps the comparison clean.
- `row_prompt` uses `model_dump(exclude={"row_id"}, exclude_none=True)`: pydantic drops the ID and the nulls.
  A null binding value is simply *absent* from the JSON; the rubric says "a null value is missing, not failing".

### Step Q1.2 The loader
**`src/neotrial_eval/dataset.py`**
```python
"""Load the benchmark JSONL as inspect_ai Samples."""
from __future__ import annotations

from pathlib import Path

from inspect_ai.dataset import MemoryDataset, Sample

from .prompts import row_prompt
from .schema import BenchmarkItem

DATA_PATH = Path(__file__).resolve().parents[2] / "data" / "neotrial_eval.jsonl"


def load_items(path: Path = DATA_PATH) -> list[BenchmarkItem]:
    return [BenchmarkItem.model_validate_json(x) for x in Path(path).read_text(encoding="utf-8").splitlines() if x]


def to_sample(item: BenchmarkItem) -> Sample:
    return Sample(
        id=item.row.row_id, input=row_prompt(item.row), target=item.expected_triage,
        metadata={"construct_group": item.construct_group, "gene_cluster": item.gene_cluster,
                  "pair_id": item.pair_id, "expected_gene_symbol": item.expected_gene_symbol,
                  "expected_known_trial_target": item.expected_known_trial_target,
                  "expected_triage": item.expected_triage})


def load_samples(path: Path = DATA_PATH, ids: list[str] | None = None, limit: int | None = None) -> MemoryDataset:
    items = load_items(path)
    if ids is not None:
        by_id = {i.row.row_id: i for i in items}
        items = [by_id[i] for i in ids]
    if limit is not None:
        items = items[:limit]
    return MemoryDataset([to_sample(i) for i in items], name="neotrial_eval")
```
- `Sample(id=..., input=..., target=..., metadata=...)` is inspect_ai's row type. The sample **id is the row_id**,
  so logs and results can be joined back to the dataset (and D twins to their originals via `pair_id`).
- `load_samples(ids=[...])` returns samples **in the order you list**. The dry run relies on this (Q4).
- `MemoryDataset` is a dataset held in RAM; fine for 56 rows.

---

## Expected output
```powershell
PS> .\.venv\Scripts\python.exe -c "from neotrial_eval.dataset import load_samples; from neotrial_eval.prompts import system_prompt; from neotrial_eval.rules import load_thresholds; s=load_samples(ids=['A-KRAS'])[0]; print(s.input); print(s.target); print(system_prompt(load_thresholds())[:400])"
```
prints the JSON candidate (no `row_id`, no null fields), the target `actionable`, and the start of the prompt.

## What can go wrong
| Symptom | Cause | Fix |
|---|---|---|
| `KeyError: 'X'` in `load_samples(ids=...)` | the id is not in the dataset | check `data/neotrial_eval.jsonl` row ids |
| the model "knows" the answer | the id or a hint is in `input` | `test_samples_never_show_the_answer_to_the_model` should catch it |
| prompt and labels disagree | a rubric sentence typed by hand | generate it from config (`rule_text`) |

## Modify it yourself
- **Show the cancer type as context:** `row_prompt` already includes `cancer_type` when it is set (P8); lookups stay pan-cancer.
- **Ask for a shorter rationale:** edit `OUTPUT_FORMAT`; `ModelOutput.rationale_word_count` is available to score it.
- **Few-shot examples:** add worked examples to `TASK_TEXT`. Use rows that are *not* in the benchmark, or you leak answers.

## Exercises
**E-Q1.1** Why is the sample id the `row_id` and not a running number?
<details><summary>Solution</summary>Results can be joined to the dataset, minimal pairs and twins can be compared across logs, and a re-ordered or filtered run still maps correctly. The id is not shown to the model.</details>

**E-Q1.2** You add `"hint": "good binder"` to every A row's input. Which test fails, and why does it matter even if the hint is true?
<details><summary>Solution</summary>`test_samples_never_show_the_answer_to_the_model` fails because the keys are no longer a subset of `CandidateRow` fields. Even a true hint changes what is measured: the model could read the hint instead of applying the rubric.</details>
