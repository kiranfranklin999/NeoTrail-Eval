"""Turn inspect_ai logs into tables and honest uncertainty.

Rows share genes, so they are not independent. Everything here resamples or sums over GENE CLUSTERS, following
Miller (2024), "Adding Error Bars to Evals". With ~16 clusters the intervals are wide: report them, do not hide them.
"""
from __future__ import annotations

from collections import defaultdict
from typing import Iterable

import numpy as np

KEYS = ["correct", "symbol_correct", "parse_fail", "claim_correct", "false_claim", "abstain",
        "trials_cited", "trials_supported", "trials_possible", "trials_unsupported", "trials_malformed", "truth_missing",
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
