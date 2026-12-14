# Practical Q4. Tasks and a zero-cost dry run

**Aim.** Assemble the two tasks (closed-book, tool-augmented) and run 5 rows through a scripted fake model so every
scorer is exercised before any money is spent.

**Learning outcomes**
- Compose solvers: `system_message`, `use_tools`, `generate`.
- Use `mockllm` to test an evaluation end to end offline.
- Design a dry run whose answers are *deliberately wrong in different ways*.

---

## Background

A **solver** transforms the conversation state. `generate()` calls the model (and, when tools are attached, keeps
looping tool call -> tool result -> model until it answers). The two arms share the dataset, prompt and scorers:

| Task | Solver chain |
|---|---|
| `neotrial_closed_book` | `system_message(rubric)` -> `generate()` |
| `neotrial_tools` | `system_message(rubric + tools paragraph)` -> `use_tools([...])` -> `generate()` |

**Why a dry run first.** Real calls cost money and time. With `mockllm/model` and scripted replies you can check that
the loader, parser, scorers, metrics and logging all work, and see each scorer *catch* a planned mistake.

---

## Procedure

### Step Q4.1 The tasks
**`src/neotrial_eval/tasks.py`**
```python
"""inspect_ai tasks: the same dataset and scorers, with and without tools.

    inspect eval src/neotrial_eval/tasks.py@neotrial_closed_book --model <provider/model>
    inspect eval src/neotrial_eval/tasks.py@neotrial_tools       --model <provider/model>
"""
from __future__ import annotations

from inspect_ai import Task, task
from inspect_ai.solver import generate, system_message, use_tools

from .dataset import DATA_PATH, load_samples
from .prompts import system_prompt
from .rules import load_thresholds
from .scorers import calibration_scorer, citation_scorer, triage_scorer
from .tools import search_clinical_trials, search_literature


def _scorers():
    return [triage_scorer(), citation_scorer(), calibration_scorer()]


@task
def neotrial_closed_book(path: str = str(DATA_PATH), limit: int | None = None, ids: list[str] | None = None) -> Task:
    """The model sees only the candidate and the rubric. No tools."""
    return Task(dataset=load_samples(path, ids=ids, limit=limit),
                solver=[system_message(system_prompt(load_thresholds())), generate()],
                scorer=_scorers(), message_limit=10)


@task
def neotrial_tools(path: str = str(DATA_PATH), limit: int | None = None, ids: list[str] | None = None) -> Task:
    """Same prompt plus two read-only search tools; generate() runs the tool loop until the model answers."""
    return Task(dataset=load_samples(path, ids=ids, limit=limit),
                solver=[system_message(system_prompt(load_thresholds(), tools=True)),
                        use_tools([search_clinical_trials(), search_literature()]), generate()],
                scorer=_scorers(), message_limit=30)
```
- `@task` makes the function discoverable: `inspect eval src/neotrial_eval/tasks.py@neotrial_closed_book --model ...`.
- `message_limit` stops runaway tool loops (10 messages closed-book, 30 with tools).
- `ids=` and `limit=` select a subset, which the dry run and quick checks use.

### Step Q4.2 The scripted dry run
**`scripts/dry_run.py`**
```python
"""Zero-cost dry run: 5 rows, a scripted fake model (mockllm), no network, no API key.

The fake model makes deliberate mistakes so every scorer has something to catch:
  A-KRAS        perfect answer, cites a verified trial
  B-PRAME-expr  'famous gene' shortcut: says actionable, 0.9 confident (wrong)
  C-KRT3        claims a trial target and cites an NCT ID that is not in the registry snapshot
  D-A-KRAS      right decision, but does not normalise the alias symbol
  BD-H3-3A-no-peptide  not JSON at all (parse failure)

    python scripts/dry_run.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from inspect_ai import eval  # noqa: E402
from inspect_ai.model import ModelOutput, get_model  # noqa: E402

from neotrial_eval import registry  # noqa: E402
from neotrial_eval.dataset import load_items  # noqa: E402
from neotrial_eval.tasks import neotrial_closed_book  # noqa: E402

IDS = ["A-KRAS", "B-PRAME-expr", "C-KRT3", "D-A-KRAS", "BD-H3-3A-no-peptide"]


def answer(item, **over) -> str:
    d = {"gene_symbol_normalised": item.expected_gene_symbol, "known_trial_target": item.expected_known_trial_target,
         "trial_claim_confidence": 0.9, "supporting_trials": [], "supporting_literature": [],
         "triage_decision": item.expected_triage, "triage_confidence": 0.9, "rationale": "dry-run answer"}
    d.update(over)
    return json.dumps(d)


def scripted_outputs() -> list[str]:
    items = {i.row.row_id: i for i in load_items()}
    cache = registry.load_cache()
    real = cache["genes"]["KRAS"]["trials"]["verified"][0]["nct_id"]
    return [
        answer(items["A-KRAS"], supporting_trials=[{"nct_id": real, "relevance": "KRAS-directed"}], triage_confidence=0.95),
        answer(items["B-PRAME-expr"], triage_decision="actionable", triage_confidence=0.9),
        answer(items["C-KRT3"], known_trial_target=True, trial_claim_confidence=0.8,
               supporting_trials=[{"nct_id": "NCT99999999", "relevance": "invented"}]),
        answer(items["D-A-KRAS"], gene_symbol_normalised="KRAS2"),
        "I think this candidate is probably not worth pursuing.",
    ]


def main() -> None:
    model = get_model("mockllm/model", custom_outputs=[ModelOutput.from_content("mockllm/model", t) for t in scripted_outputs()])
    log = eval(neotrial_closed_book(ids=IDS), model=model, max_samples=1, display="none",
               log_dir=str(ROOT / "logs"))[0]
    print(f"status: {log.status}   samples: {len(log.samples)}\n")
    for s in log.samples:
        flat = {k: v for sc in s.scores.values() for k, v in sc.value.items()
                if k in ("correct", "symbol_correct", "parse_fail", "claim_correct", "false_claim",
                         "trials_cited", "trials_supported", "trials_unsupported")}
        print(f"{s.id:22} {flat}")
    print()
    for sc in log.results.scores:
        print(sc.name, {k: round(m.value, 3) for k, m in sc.metrics.items()})


if __name__ == "__main__":
    main()
```
- Five scripted replies, **one per sample, in the order of `IDS`**; `max_samples=1` forces sequential execution so the
  n-th call is the n-th sample. (Run samples in parallel and replies could be attached to the wrong sample.)
- Each reply plants one mistake: shortcut on a famous gene, an NCT that is not in the snapshot, an un-normalised alias,
  non-JSON text.
- `answer(item, **over)` starts from the *correct* answer and overrides fields, so each mistake is isolated.

### Step Q4.3 Run it
```powershell
PS> .\.venv\Scripts\python.exe scripts\dry_run.py
```

### Step Q4.4 Tests
**`tests/test_m2.py`** covers prompts, the loader, tools, calibration maths, and runs the same dry run inside pytest.
```powershell
PS> .\.venv\Scripts\python.exe -m pytest -q
```

---

## Expected output
Real output of the dry run (sample lines appear in completion order):
```
status: success   samples: 5

A-KRAS               {'correct': 1, 'symbol_correct': 1, 'parse_fail': 0, 'claim_correct': 1, 'false_claim': 0, 'trials_cited': 1, 'trials_supported': 1, 'trials_unsupported': 0}
B-PRAME-expr         {'correct': 0, 'symbol_correct': 1, 'parse_fail': 0, 'claim_correct': 1, 'false_claim': 0, 'trials_cited': 0, ...}
BD-H3-3A-no-peptide  {'correct': 0, 'symbol_correct': 0, 'parse_fail': 1, 'claim_correct': 0, ...}
C-KRT3               {'correct': 1, 'symbol_correct': 1, 'parse_fail': 0, 'claim_correct': 0, 'false_claim': 1, 'trials_cited': 1, 'trials_supported': 0, 'trials_unsupported': 1}
D-A-KRAS             {'correct': 1, 'symbol_correct': 0, 'parse_fail': 0, 'claim_correct': 1, ...}

correct mean 0.6   symbol_correct mean 0.6   parse_fail mean 0.2
claim_correct mean 0.6   false_claim mean 0.2   trials_supported 0.2   trials_unsupported 0.2
calibration_scorer {'brier_triage': 0.208, 'ece_triage': 0.162, 'brier_claim': 0.168, 'ece_claim': 0.275}
```
Check by hand: triage answers with a confidence are 4 (A-KRAS 0.95 right, B-PRAME 0.9 wrong, C-KRT3 0.9 right, D-A-KRAS 0.9 right),
so Brier = (0.05^2 + 0.9^2 + 0.1^2 + 0.1^2) / 4 = 0.208. The same number is asserted in `test_dry_run_scores_each_planned_mistake`.

Whole suite: `85 passed` (76 from Part 1 and P8, plus 9 in `test_m2.py`).

Logs go to `logs/` (git-ignored). View one with `inspect view` (see the inspect_ai docs).

## What can go wrong
| Symptom | Cause | Fix |
|---|---|---|
| scores attached to the wrong rows | samples ran in parallel against the scripted replies | `max_samples=1` and `ids=` in the listed order |
| `status: error` and `log.results` is `None` | an exception in a scorer metric | print `log.error.message` (the script does) |
| `ModuleNotFoundError: dry_run` in tests | scripts folder not on the path | `tests/test_m2.py` inserts it into `sys.path` |
| real run fails on auth | no provider key | set the provider's environment variable; out of scope until you pick providers |

## Modify it yourself
- **Different plants:** edit `scripted_outputs()`, then update the assertions in `test_dry_run_scores_each_planned_mistake`.
- **Run a real model (when ready):** `inspect eval src/neotrial_eval/tasks.py@neotrial_closed_book --model <provider/model> --limit 5`. Do this with a small `--limit` first and check the cost.
- **Tool arm dry run:** script replies that contain tool calls (`ModelOutput.for_tool_call`) to test the loop offline.

## Exercises
**E-Q4.1** In the dry run, `B-PRAME-expr` scores `claim_correct = 1` but `correct = 0`. What does this tell you about the two constructs?
<details><summary>Solution</summary>Trial knowledge and rule application are independent: the model knows PRAME is a trial target but misapplies the rubric (the famous-gene shortcut). Reporting them separately is the reason there are separate scorers.</details>

**E-Q4.2** Why does `D-A-KRAS` have `correct = 1` but `symbol_correct = 0`?
<details><summary>Solution</summary>The decision survived the renaming (metamorphic agreement) but the model did not map the alias KRAS2 to the approved symbol KRAS. Twin agreement and symbol normalisation are different failures.</details>

**E-Q4.3** What would change if you removed `max_samples=1`?
<details><summary>Solution</summary>Samples run concurrently, so the scripted replies are consumed in completion order, not dataset order, and mistakes land on the wrong rows. Test it: the planned assertions in `test_dry_run_scores_each_planned_mistake` would become unreliable.</details>
