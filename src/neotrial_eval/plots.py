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
