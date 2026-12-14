# Practical R2. Running models and making the two plots

**Aim.** Run every model on both arms, then turn the logs into tables and two figures.

**Learning outcomes**
- Drive `inspect_ai` from a script (several models, repeats, a log folder).
- Pilot before spending: `--limit`, `--epochs`, and a free plumbing check.
- Draw an accuracy-by-construct chart and a calibration diagram with honest intervals.

---

## Background

**The experiment.** Models x {closed-book, tools}. Models are selected with `--model`, so Claude, OpenAI, Gemini, a local
Ollama or any OpenAI-compatible server all use the same code. LangChain is not involved.

**The two plots**
1. *Accuracy by construct*: bars per model and arm for A, B, C, D and boundary, with 95% cluster-bootstrap intervals. It shows
   where each model fails (shortcut on B, hallucination on C, aliases on D) and whether tools help.
2. *Calibration*: stated confidence against observed accuracy, with the diagonal for perfect calibration. Bin counts are printed
   next to the points because with 56 rows a bin can hold two answers.

**Cost control.** Always: (1) `mockllm/model` plumbing run, free; (2) `--limit 5` on one real model; (3) read the log and the cost;
(4) the full run.

---

## Procedure

### Step R2.1 The run script
**`scripts/run_experiment.py`**
```python
"""Run the benchmark: every model x {closed-book, tools}, with repeats. This is the (paid) M3 run.

    python scripts/run_experiment.py --models anthropic/<m>,openai/<m>,ollama/<m> --limit 5      # pilot first
    python scripts/run_experiment.py --models ... --epochs 3                                      # full run
    python scripts/run_experiment.py --models mockllm/model --limit 3                             # plumbing check, free

Keys come from the environment (ANTHROPIC_API_KEY, OPENAI_API_KEY, ...). Local servers: use ollama/<m> or
openai-api/<name>/<m> with --base-url. Logs go to --log-dir (default logs/run-<date>); then run analyze.py.
"""
from __future__ import annotations

import argparse
import sys
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from inspect_ai import eval  # noqa: E402

from neotrial_eval.tasks import neotrial_closed_book, neotrial_tools  # noqa: E402

ARMS = {"closed_book": neotrial_closed_book, "tools": neotrial_tools}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--models", required=True, help="comma-separated inspect model names")
    ap.add_argument("--arms", default="closed_book,tools")
    ap.add_argument("--limit", type=int, help="first N samples only (use for a cost pilot)")
    ap.add_argument("--epochs", type=int, default=1, help="repeats per sample (shows run-to-run noise)")
    ap.add_argument("--base-url", help="for local OpenAI-compatible servers")
    ap.add_argument("--log-dir", default=str(ROOT / "logs" / f"run-{date.today()}"))
    a = ap.parse_args()
    tasks = [ARMS[x](limit=a.limit) for x in a.arms.split(",")]
    for m in a.models.split(","):
        eval(tasks, model=m, epochs=a.epochs, log_dir=a.log_dir, model_base_url=a.base_url, display="plain")
    print(f"logs in {a.log_dir}  ->  python scripts/analyze.py {a.log_dir}")


if __name__ == "__main__":
    main()
```

### Step R2.2 The analysis script
**`scripts/analyze.py`**
```python
"""Logs -> results tables + the two README plots (results/).

    python scripts/analyze.py logs/run-2026-12-10
"""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from inspect_ai.log import list_eval_logs, read_eval_log  # noqa: E402

from neotrial_eval import analysis as A  # noqa: E402
from neotrial_eval.plots import plot_accuracy_by_construct, plot_calibration  # noqa: E402


def md_table(rows: list[dict], cols: list[str]) -> str:
    f = lambda v: f"{v:.2f}" if isinstance(v, float) else str(v)  # noqa: E731
    return "\n".join(["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)] +
                     ["| " + " | ".join(f(r[c]) for c in cols) + " |" for r in rows])


def analyse(log_dir: Path, out: Path) -> str:
    logs = [read_eval_log(i.name) for i in list_eval_logs(str(log_dir))]
    rows = A.average_epochs(A.collect(l for l in logs if l.status == "success"))
    out.mkdir(exist_ok=True)
    parts = []
    for key, title in [("correct", "Triage accuracy"), ("false_claim", "False trial claims (share of rows)"),
                       ("parse_fail", "Parse failures")]:
        t = A.summarise(rows, key, by=("model", "arm", "construct"))
        parts.append(f"### {title}, by construct (95% CI: bootstrap over gene clusters)\n\n" +
                     md_table(t, ["model", "arm", "construct", "n", "mean", "lo", "hi"]))
    pairs = sorted({(r["model"], r["arm"]) for r in rows})
    diffs = []
    for m in sorted({p[0] for p in pairs}):
        if (m, "neotrial_tools") in pairs and (m, "neotrial_closed_book") in pairs:
            for key in ("correct", "false_claim"):
                d = A.paired_difference(rows, key, (m, "neotrial_tools"), (m, "neotrial_closed_book"))
                diffs.append({"model": m, "metric": key, **d})
    if diffs:
        parts.append("### Tools minus closed-book (paired per row, clustered bootstrap)\n\n" +
                     md_table(diffs, ["model", "metric", "n", "mean_diff", "lo", "hi"]))
    plot_accuracy_by_construct(rows, out / "accuracy_by_construct.png")
    plot_calibration(rows, out / "calibration.png")
    text = "\n\n".join(parts) + "\n"
    (out / "results.md").write_text(text, encoding="utf-8")
    return text


if __name__ == "__main__":
    print(analyse(Path(sys.argv[1]), ROOT / "results"))
```

### Step R2.3 The plots
**`src/neotrial_eval/plots.py`**
```python
"""The two README plots. Both draw from analysis.py tables; neither recomputes statistics."""
from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from .analysis import reliability, summarise  # noqa: E402

ORDER = ["A", "B", "C", "D", "boundary"]


def plot_accuracy_by_construct(rows: list[dict], path=None, key: str = "correct"):
    """Plot 1: triage accuracy per construct for each model and arm, with clustered-bootstrap 95% CIs."""
    table = summarise(rows, key)
    series = sorted({(t["model"], t["arm"]) for t in table})
    fig, ax = plt.subplots(figsize=(9, 4.5))
    w = 0.8 / max(len(series), 1)
    for i, (m, a) in enumerate(series):
        pts = {t["construct"]: t for t in table if (t["model"], t["arm"]) == (m, a)}
        xs = [ORDER.index(c) + i * w for c in ORDER if c in pts]
        ys = [pts[c]["mean"] for c in ORDER if c in pts]
        err = [[pts[c]["mean"] - pts[c]["lo"] for c in ORDER if c in pts], [pts[c]["hi"] - pts[c]["mean"] for c in ORDER if c in pts]]
        ax.bar(xs, ys, w, yerr=err, capsize=3, label=f"{m.split('/')[-1]} / {a.replace('neotrial_', '')}")
    ax.set_xticks([k + 0.4 - w / 2 for k in range(len(ORDER))], ORDER)
    ax.set_ylim(0, 1.05)
    ax.set_ylabel("share correct")
    ax.set_title("Triage accuracy by construct (95% CI, bootstrap over gene clusters)")
    ax.legend(fontsize=8)
    fig.tight_layout()
    if path:
        fig.savefig(path, dpi=150)
    return fig


def plot_calibration(rows: list[dict], path=None, which: str = "triage"):
    """Plot 2: reliability diagram. Points on the diagonal mean stated confidence matches accuracy."""
    fig, ax = plt.subplots(figsize=(5, 5))
    ax.plot([0, 1], [0, 1], "k--", lw=1, label="perfect")
    for m, a in sorted({(r["model"], r["arm"]) for r in rows}):
        t = reliability([r for r in rows if (r["model"], r["arm"]) == (m, a)], which)
        if t:
            ax.plot([x["confidence"] for x in t], [x["accuracy"] for x in t], "o-", label=f"{m.split('/')[-1]} / {a.replace('neotrial_', '')}")
            for x in t:
                ax.annotate(str(x["n"]), (x["confidence"], x["accuracy"]), fontsize=7, xytext=(3, 3), textcoords="offset points")
    ax.set_xlabel("stated confidence")
    ax.set_ylabel("observed accuracy")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1.05)
    ax.set_title(f"Calibration of the {which} answer (labels = n per bin)")
    ax.legend(fontsize=8)
    fig.tight_layout()
    if path:
        fig.savefig(path, dpi=150)
    return fig
```
`matplotlib.use("Agg")` draws to files, so it works on a server without a screen. The plot functions take the same row dicts as
`analysis.py` and recompute no statistics.

### Step R2.4 A free plumbing check
```powershell
PS> .\.venv\Scripts\python.exe scripts\run_experiment.py --models mockllm/model --limit 3 --epochs 2 --log-dir logs\plumbing
PS> .\.venv\Scripts\python.exe scripts\analyze.py logs\plumbing
```
The mock model's default reply is not JSON, so every row is a parse failure: accuracy 0, parse_fail 1. That is the correct result
for that fake, and it proves the logs, tables and plots work end to end.

### Step R2.5 A real pilot
```powershell
PS> .\.venv\Scripts\python.exe scripts\run_experiment.py --models anthropic/<model> --limit 5
PS> .\.venv\Scripts\python.exe scripts\analyze.py logs\run-<date>
```

---

## Expected output
`results/results.md` with tables (accuracy, false trial claims, parse failures by construct; tools minus closed-book paired
differences), `results/accuracy_by_construct.png`, `results/calibration.png`.

## What can go wrong
| Symptom | Cause | Fix |
|---|---|---|
| authentication error | provider key not set | set the provider's environment variable |
| everything is a parse failure | model ignores the JSON instruction | expected for small local models; they are scored, not dropped |
| tool arm hangs or loops | tool-call loop | `message_limit` (30) stops it; check the log |
| tool arm differs between runs | live registries change | note the run date; use `--epochs` |
| "unsupported" citations rise with tools | the tool finds real trials not in the snapshot | read them before calling them hallucinations |

## Exercises
**E-R2.1** Why must the paired difference align on `sample_id` and not on row order?
<details><summary>Solution</summary>Arms can finish in different orders, and a failed sample can be missing from one arm. Joining on the id compares the same row across arms.</details>

**E-R2.2** What would you add to show hallucination directly?
<details><summary>Solution</summary>A third plot of `false_claim` on the C construct, with and without tools. The table already contains it.</details>
