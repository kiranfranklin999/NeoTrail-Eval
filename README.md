# NeoTrial-Eval

A small, reproducible [`inspect_ai`](https://inspect.aisi.org.uk) benchmark that measures how well an LLM performs a
**neoantigen target-triage step**. For each candidate gene the model must (1) say whether the gene is a known target in
registered cancer trials, citing NCT and PMID/DOI identifiers or abstaining, (2) apply an explicit rubric to return a
triage decision, and (3) state calibrated confidence.

It is an evaluation, not a triage tool. Design, decisions and open questions: [DESIGN.md](DESIGN.md).

## Status

Dataset, rule, tools, scorers, analysis and notebooks are built and tested offline (a scripted fake model stands in for
a real one). **No real model has been run yet, so there are no results to report.** After the runs, this section will hold
the results table and the two plots from `scripts/analyze.py` (accuracy by construct; calibration).

## Quick start

```powershell
uv venv --python 3.12 .venv
uv pip install --python .venv\Scripts\python.exe -e ".[dev,notebooks]"
.\.venv\Scripts\python.exe -m pytest -q                       # all tests, offline
.\.venv\Scripts\python.exe scripts\dry_run.py                 # 5 rows, scripted fake model, no key, no cost
```

Run a real model (pilot first, check the cost):

```powershell
.\.venv\Scripts\python.exe scripts\run_experiment.py --models anthropic/<model> --limit 5
.\.venv\Scripts\python.exe scripts\run_experiment.py --models anthropic/<m>,openai/<m>,ollama/<m> --epochs 3
.\.venv\Scripts\python.exe scripts\analyze.py logs\run-<date>  # tables + results\*.png
```

Models are chosen with `--model` (Anthropic, OpenAI, Google, Ollama, vLLM, any OpenAI-compatible server, ...).

## Tutorials

| Notebook | For |
|---|---|
| [01_build_synthetic_benchmark](notebooks/01_build_synthetic_benchmark.ipynb) | build and change the synthetic dataset |
| [02_evaluate_your_xlsx_html](notebooks/02_evaluate_your_xlsx_html.ipynb) | run the triage step on your own XLSX (with a Gene Type column) and HTML report |
| [03_build_neotrial_eval_from_scratch](notebooks/03_build_neotrial_eval_from_scratch.ipynb) | the whole project rebuilt step by step in one self-contained notebook (no package import, offline by default) |

Step-by-step practical manuals: `docs/learning/M1`, `M2`, `M3`.

## The dataset

16 genes, 56 rows, built by `scripts/build_dataset.py` from a fixed seed. Constructs: **A** known targets with strong values;
**B** minimal pairs (one factor changed); **C** no-trial genes with excellent values (hallucination bait); **D** alias-symbol
twins; **boundary** rows exactly on a cut-off. Labels are computed by `rules.triage()`, never typed. Trial truth is a frozen
ClinicalTrials.gov snapshot (2026-12-02); driver classes come from a frozen OncoKB download (v7.8, 2026-12-03) or your own list.

## Limitations

- **Synthetic values.** IC50, EL rank, RNA reads and TPM are generated. This is not a NetMHCpan / NetMHCIIpan benchmark.
- **Clustered, small n.** 56 rows reuse 16 genes, so the effective sample size is 16 and results are descriptive, not
  inferential. Standard errors and intervals are clustered by gene.
- **Registry absence is not proof of no trial.** A gene with no verified trial may have trials outside the snapshot or
  that our text match missed.
- **Registry snapshot date:** 2026-12-02. The tool arm queries live registries, so a real trial can appear in a model's answer
  and not in the snapshot; such citations are reported as *unsupported*, not *fabricated*. In a report you can run
  `write_report(..., verify=True)` to check each cited NCT ID, PMID and DOI live (exists? names the gene?). Those checks
  are for reading a report and do not feed the scorers.
- **Unverified:** class II IC50 cut-offs (assumed equal to class I) and the OncoKB redistribution licence.
- The 50 / 500 nM IC50 cut-offs are a team convention. The trial text match was tuned by hand on the 16 genes.
- No real patient values or identifiers are in this repository.
