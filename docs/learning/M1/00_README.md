# NeoTrial-Eval Practical Manual, Part 1 (Milestone 1)
> Big picture, objectives, decisions and open questions: see [DESIGN.md](../../../DESIGN.md).

### Building a reproducible evaluation dataset from scratch

This manual is written like a lab practical book. Work through it in order and you will rebuild
Milestone 1 of NeoTrial-Eval yourself: an empty folder becomes a tested, reproducible benchmark
dataset with ground truth taken from public registries.

You don't need prior knowledge of `inspect_ai` (it only appears in Part 2). You need basic Python
(functions, dicts, lists), the ability to run commands in PowerShell, and the domain knowledge you
already have (neoantigens, HLA class I/II binding, TPM, RNA read support, driver genes).

---

## How each practical is laid out

| Section | What it contains |
|---|---|
| **Aim** | One sentence: what you will have at the end |
| **Learning outcomes** | The general skills, reusable in any project |
| **Background** | The concept and *why* it matters for AI evaluation |
| **Procedure** | Numbered steps: exact files, exact code, exact commands, with each code block explained |
| **Expected output** | Real output captured when this manual was written; yours should match |
| **What can go wrong** | Errors actually hit while building this, and their fixes |
| **Modify it yourself** | How to change the behaviour safely |
| **Exercises** | Questions with collapsible solutions. Try them before opening the solution |

Conventions:
- `PS>` means: type this in PowerShell, at the project root `C:\local\side_AI_project`.
- **Bold file names** are files you create or edit in that step.
- Code is shown complete. Copying it block by block gives you the same files as the repo.

---

## Contents

| # | Practical | You build | Time |
|---|---|---|---|
| P1 | [Frame the evaluation](P1_frame_the_eval.md) | A one-page design: construct, ground truth, shortcuts | 30 min |
| P2 | [Project setup](P2_project_setup.md) | Folders, `pyproject.toml`, `.gitignore`, virtual environment | 30 min |
| P3 | [The decision rule](P3_decision_rule.md) | `thresholds.yaml`, `rules.py`, boundary tests | 60 min |
| P4 | [Schemas and a tolerant parser](P4_schemas_and_parser.md) | `schema.py`, parser tests | 60 min |
| P5 | [Ground truth from public registries](P5_registry_ground_truth.md) | `registry.py`, `genes.yaml`, frozen cache | 90 min |
| P5b | [Driver genes from a dated source](P5b_driver_genes.md) | `drivers.py`, OncoKB or your own list, `driver_genes.json` | 45 min |
| P6 | [Generating the dataset](P6_dataset_generation.md) | `build_dataset.py`, 56 rows | 60 min |
| P7 | [Testing the dataset itself](P7_dataset_tests.md) | `test_dataset.py`, privacy and provenance checks | 45 min |
| P8 | [Reading your team's XLSX](P8_ingest_adapter.md) | `ingest.py` (Gene Type → driver class), privacy, pan-cancer lookups | 45 min |
| A1 | [Modification recipes](A1_modification_recipes.md) | How to add a gene, threshold, construct or API | reference |
| A2 | [Troubleshooting](A2_troubleshooting.md) | Every error met so far, with fixes | reference |

## Final file tree after Part 1

```
side_AI_project/
├─ .gitignore                  P2
├─ pyproject.toml              P2
├─ configs/
│  ├─ thresholds.yaml          P3
│  └─ genes.yaml               P5
├─ src/neotrial_eval/
│  ├─ __init__.py              P2
│  ├─ rules.py                 P3
│  ├─ schema.py                P4
│  ├─ registry.py              P5
│  ├─ drivers.py               P5b
│  └─ ingest.py                P8
├─ scripts/build_dataset.py    P6
├─ data/                       P5–P6 (generated)
│  ├─ registry_cache.json
│  ├─ driver_genes.json        (OncoKB or custom, dated)
│  ├─ neotrial_eval.jsonl
│  └─ dataset_summary.md
└─ tests/
   ├─ conftest.py              P3
   ├─ test_rules.py            P3
   ├─ test_schema.py           P4
   ├─ test_drivers.py          P5b
   ├─ test_ingest.py           P8
   ├─ test_registry_scope.py   P8
   └─ test_dataset.py          P7

   Tests after Part 1: 76 (rules 42, dataset 11, drivers 4, ingest 13, schema 4, registry scope 2).
```

## The dependency chain (why the practicals come in this order)

```
P1 design ─► P3 rules.py ─► P4 schema.py ─► P6 build_dataset.py ─► P7 tests on data
                 ▲               ▲                 ▲
           thresholds.yaml   (row shape)     P5 registry.py + genes.yaml
                                             P5b drivers.py (driver_class per gene)
real XLSX ─► P8 ingest.py ─► CandidateRow (same shape as P6 rows)
```
Each file only imports from files built before it. That's deliberate: you can test every layer
before the next one exists.
