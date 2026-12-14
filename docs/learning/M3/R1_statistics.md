# Practical R1. Error bars that respect clusters

**Aim.** Report each number with an uncertainty that is honest about 56 rows sharing 16 genes, and compare the two arms
(closed-book vs tools) in a way that removes row-to-row variation.

**Learning outcomes**
- Explain why the textbook standard error is too small when rows share a gene.
- Compute a clustered standard error and a cluster bootstrap interval.
- Use a paired difference for A/B comparisons on the same rows.
- Average repeated runs before analysing.

---

## Background

This follows Evan Miller (2024), *Adding Error Bars to Evals* (the paper the inspect_ai statistics tutorial is based on).

| Idea | Why it matters here |
|---|---|
| **Standard error of the mean** | the default: `sqrt(p(1-p)/n)`; assumes rows are independent |
| **Clustered standard error** | our rows are not independent: KRAS appears in A, in its B pairs, in a boundary row, and in a D twin. Treating 56 rows as 56 independent facts makes the error bar too small |
| **Paired comparison** | closed-book and tools run on the *same* rows. The per-row difference removes "this row is just hard", giving a much tighter interval than comparing two totals |
| **Repeats (epochs)** | a model can answer differently on repeat runs; averaging first stops a sample counting twice, and the spread shows run-to-run noise |
| **Power** | with ~16 clusters only large differences are detectable. We say "descriptive", not "significant" |

**What changed in the scorers.** The metrics now use `stderr(cluster="gene_cluster")`. Every sample stores `gene_cluster`
in its metadata, so inspect_ai can group rows by gene. In the 5-row dry run this moved the standard error of triage accuracy
from 0.245 (naive) to 0.285.

---

## Procedure

### Step R1.1 The module
**`src/neotrial_eval/analysis.py`**
```python
"""Turn inspect_ai logs into tables and honest uncertainty.

Rows share genes, so they are not independent. Everything here resamples or sums over GENE CLUSTERS, following
Miller (2024), "Adding Error Bars to Evals". With ~16 clusters the intervals are wide: report them, do not hide them.
"""
from __future__ import annotations

from collections import defaultdict
from typing import Iterable

import numpy as np

KEYS = ["correct", "symbol_correct", "parse_fail", "claim_correct", "false_claim", "abstain",
        "trials_cited", "trials_supported", "trials_unsupported", "trials_malformed", "truth_missing",
        "scored_triage", "conf_triage", "ok_triage", "scored_claim", "conf_claim", "ok_claim"]


def collect(logs: Iterable) -> list[dict]:
    """One dict per (model, task, epoch, sample) with every scorer value flattened in."""
    out = []
    for log in logs:
        for s in log.samples or []:
            row = {"model": str(log.eval.model), "arm": log.eval.task, "epoch": s.epoch, "sample_id": str(s.id),
                   "construct": s.metadata["construct_group"], "gene_cluster": s.metadata["gene_cluster"]}
            for sc in (s.scores or {}).values():
                if isinstance(sc.value, dict):
                    row.update({k: v for k, v in sc.value.items() if k in KEYS})
            out.append(row)
    return out


def average_epochs(rows: list[dict]) -> list[dict]:
    """Repeats of the same sample are averaged first, so a sample counts once, whatever the number of epochs."""
    groups: dict[tuple, list[dict]] = defaultdict(list)
    for r in rows:
        groups[(r["model"], r["arm"], r["sample_id"])].append(r)
    out = []
    for rs in groups.values():
        base = {k: rs[0][k] for k in ("model", "arm", "sample_id", "construct", "gene_cluster")}
        for k in KEYS:
            vals = [r[k] for r in rs if k in r]
            if vals:
                base[k] = float(np.mean(vals))
        out.append(base)
    return out


def cluster_se(values: list[float], clusters: list[str]) -> float:
    """Analytic clustered standard error of the mean (cluster totals around the grand mean)."""
    v, c = np.asarray(values, float), np.asarray(clusters)
    n, mu = len(v), v.mean()
    ks = np.unique(c)
    if len(ks) < 2:
        return float("nan")
    tot = sum((v[c == k] - mu).sum() ** 2 for k in ks)
    return float(np.sqrt(tot) / n)


def cluster_bootstrap_ci(values, clusters, n_boot: int = 4000, seed: int = 20261211, alpha: float = 0.05):
    """Mean and percentile CI, resampling whole gene clusters with replacement."""
    v, c = np.asarray(values, float), np.asarray(clusters)
    ks = np.unique(c)
    groups = [v[c == k] for k in ks]
    rng = np.random.default_rng(seed)
    means = np.empty(n_boot)
    for b in range(n_boot):
        pick = rng.integers(0, len(groups), len(groups))
        means[b] = np.concatenate([groups[i] for i in pick]).mean()
    return float(v.mean()), float(np.quantile(means, alpha / 2)), float(np.quantile(means, 1 - alpha / 2))


def summarise(rows: list[dict], key: str, by: tuple[str, ...] = ("model", "arm", "construct")) -> list[dict]:
    """Mean of `key` with a clustered bootstrap CI for each group."""
    groups: dict[tuple, list[dict]] = defaultdict(list)
    for r in rows:
        if key in r:
            groups[tuple(r[b] for b in by)].append(r)
    out = []
    for g, rs in sorted(groups.items()):
        m, lo, hi = cluster_bootstrap_ci([r[key] for r in rs], [r["gene_cluster"] for r in rs])
        out.append({**dict(zip(by, g)), "n": len(rs), "mean": m, "lo": lo, "hi": hi})
    return out


def paired_difference(rows: list[dict], key: str, a: tuple[str, str], b: tuple[str, str]):
    """Mean of (a - b) per sample, with a clustered bootstrap CI. a, b = (model, arm).

    Pairing removes the variation between easy and hard rows, so it is far tighter than comparing two means.
    """
    ra = {r["sample_id"]: r for r in rows if (r["model"], r["arm"]) == a and key in r}
    rb = {r["sample_id"]: r for r in rows if (r["model"], r["arm"]) == b and key in r}
    ids = sorted(set(ra) & set(rb))
    diffs = [ra[i][key] - rb[i][key] for i in ids]
    return {"n": len(ids), **dict(zip(("mean_diff", "lo", "hi"),
                                      cluster_bootstrap_ci(diffs, [ra[i]["gene_cluster"] for i in ids])))}


def reliability(rows: list[dict], which: str = "triage", bins: int = 5) -> list[dict]:
    """Calibration table: mean confidence vs observed accuracy per confidence bin."""
    pairs = [(r[f"conf_{which}"], r[f"ok_{which}"]) for r in rows if r.get(f"scored_{which}", 0) >= 0.5]
    out = []
    for b in range(bins):
        lo, hi = b / bins, (b + 1) / bins
        sel = [(c, y) for c, y in pairs if lo <= c < hi or (b == bins - 1 and c == 1.0)]
        if sel:
            out.append({"bin": f"{lo:.1f}-{hi:.1f}", "n": len(sel), "confidence": float(np.mean([c for c, _ in sel])),
                        "accuracy": float(np.mean([y for _, y in sel]))})
    return out
```
- `collect(logs)` flattens inspect_ai logs into plain dicts: one per (model, task, epoch, sample).
- `average_epochs` first, so a sample counts once however many repeats were run.
- `cluster_se`: sums within-cluster deviations, squares each cluster's total, then divides. If every cluster has one row it
  equals the ordinary SE; if rows are copies inside clusters it grows by the cluster size.
- `cluster_bootstrap_ci`: resample **clusters** (genes) with replacement, recompute the mean, take the 2.5% and 97.5% quantiles.
  Seeded, so reruns agree.
- `paired_difference`: align the two arms by `sample_id`, take per-row differences, bootstrap them by cluster.
- `reliability`: the table behind the calibration plot.

### Step R1.2 Check your understanding on toy numbers
```python
import numpy as np
from neotrial_eval import analysis as A
v = np.repeat([1.0, 0.0, 1.0, 1.0, 0.0], 4)             # 5 genes, 4 identical rows each
c = [str(i // 4) for i in range(20)]
print(A.cluster_se(v, c), v.std(ddof=1) / np.sqrt(20))   # clustered is about twice the naive SE
```

### Step R1.3 Tests
**`tests/test_analysis.py`** checks: clustered SE equals naive SE for one-row clusters; it doubles for 4-row copies; the
bootstrap interval contains the mean and is deterministic; paired differences use the same rows; epochs are averaged; the
reliability table and plots run.
```powershell
PS> .\.venv\Scripts\python.exe -m pytest tests\test_analysis.py -q
```

---

## Expected output
```
6 passed
```
Real numbers from the sanity check: for 40 rows in 40 one-row clusters, clustered SE and naive SE are both 0.0782;
for 40 rows made of 10 genes x 4 copies, clustered 0.1549 vs naive 0.0784.

## What can go wrong
| Symptom | Cause | Fix |
|---|---|---|
| intervals look absurdly narrow | clustering skipped | use `stderr(cluster=...)` and the cluster bootstrap |
| `nan` SE | fewer than 2 clusters | cluster over something that has at least 2 groups |
| paired `n` is smaller than expected | a sample missing in one arm (error/parse) | check the logs; parse failures count as wrong, they should not be missing |

## Exercises
**E-R1.1** Why average epochs before clustering instead of treating each epoch as a row?
<details><summary>Solution</summary>Repeats of one sample are not independent evidence about the model's ability; counting them as extra rows would shrink the error bar for no reason. Averaging first keeps one observation per sample.</details>

**E-R1.2** With 16 clusters, what is the smallest bootstrap resolution you can expect for the cluster means, and what does that say about claims?
<details><summary>Solution</summary>Each resample draws 16 genes, so intervals stay wide and small differences vanish in the noise. Only large effects (for example a model that falls for the famous-gene shortcut on most B rows) will be visible; say so in the README.</details>
