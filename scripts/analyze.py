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
    from neotrial_eval.baselines import baseline_table      # no-model reference points: read model accuracy against these
    from neotrial_eval.dataset import load_items
    parts.append("### Baselines with no language model (triage accuracy; same clustered bootstrap)\n\n"
                 "`rule_in_code` is 1.00 by construction (the labels are that function). A model is only interesting where it beats "
                 "`majority`, `gene_fame`, `driver_only` and `binding_only`.\n\n" +
                 md_table(baseline_table(load_items()), ["policy", "construct", "n", "mean", "lo", "hi"]))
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
