# NeoTrial-Eval Practical Manual, Part 2 (Milestone 2)
> Big picture, objectives, decisions and open questions: see [DESIGN.md](../../../DESIGN.md).

### Solvers, tools and scorers in `inspect_ai`, with a zero-cost dry run

Part 1 produced a tested dataset (56 rows) and a decision rule. Part 2 turns it into an **evaluation**: a prompt,
an optional tool-using arm, and three scorers, run on a 5-row dry run with a scripted fake model (no API key, no cost).

Same layout as Part 1: Aim, Learning outcomes, Background, Procedure, Expected output, What can go wrong, Modify
it yourself, Exercises. `PS>` means PowerShell at `C:\local\side_AI_project`.

| # | Practical | You build |
|---|---|---|
| Q1 | [Prompt and dataset loader](Q1_prompt_and_dataset.md) | `prompts.py`, `dataset.py` |
| Q2 | [Read-only tools](Q2_tools.md) | `tools.py` |
| Q3 | [Scorers](Q3_scorers.md) | `scorers.py` (triage, citation, calibration) |
| Q4 | [Tasks and the dry run](Q4_tasks_and_dry_run.md) | `tasks.py`, `scripts/dry_run.py`, `tests/test_m2.py` |

New files after Part 2:
```
src/neotrial_eval/  prompts.py  dataset.py  tools.py  scorers.py  tasks.py
scripts/dry_run.py
tests/test_m2.py                 (9 tests; whole suite: 85)
logs/                            (inspect_ai run logs; git-ignored)
```

The experiment these pieces will run in M3: 3 models x {closed-book, tool-augmented}. **Not run in M2**: no
real model has been called. The model providers, keys and budget are still to be decided.
