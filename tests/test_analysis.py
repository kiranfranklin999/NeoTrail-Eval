import numpy as np
import pytest

from neotrial_eval import analysis as A
from neotrial_eval.plots import plot_accuracy_by_construct, plot_calibration


def test_clustered_se_equals_naive_when_every_cluster_has_one_row():
    rng = np.random.default_rng(0)
    v = rng.integers(0, 2, 40).astype(float)
    naive = v.std(ddof=1) / np.sqrt(40) * np.sqrt(39 / 40)
    assert A.cluster_se(v, [str(i) for i in range(40)]) == pytest.approx(naive)


def test_clustered_se_doubles_when_rows_within_a_cluster_are_copies():
    v = np.repeat([1.0, 0.0, 1.0, 1.0, 0.0], 4)             # 5 clusters, 4 identical rows each
    clusters = [str(i // 4) for i in range(20)]
    assert A.cluster_se(v, clusters) == pytest.approx(2 * v.std(ddof=1) / np.sqrt(20), rel=0.1)


def test_bootstrap_ci_contains_the_mean_and_is_deterministic():
    v, c = [1, 0, 1, 1, 0, 1, 0, 0], list("aabbccdd")
    m, lo, hi = A.cluster_bootstrap_ci(v, c, n_boot=500)
    assert lo <= m <= hi and (m, lo, hi) == A.cluster_bootstrap_ci(v, c, n_boot=500)


def rows(model, arm, correct, conf=0.9):
    return [{"model": model, "arm": arm, "sample_id": f"s{i}", "construct": "A" if i < 4 else "B", "gene_cluster": f"g{i % 4}",
             "correct": float(c), "scored_triage": 1.0, "conf_triage": conf, "ok_triage": float(c)} for i, c in enumerate(correct)]


def test_paired_difference_uses_the_same_rows():
    base = rows("m", "neotrial_closed_book", [0, 0, 1, 1, 0, 0, 1, 1])
    tools = rows("m", "neotrial_tools", [1, 0, 1, 1, 1, 0, 1, 1])
    d = A.paired_difference(base + tools, "correct", ("m", "neotrial_tools"), ("m", "neotrial_closed_book"))
    assert d["n"] == 8 and d["mean_diff"] == pytest.approx(0.25)


def test_epochs_are_averaged_before_analysis():
    r = rows("m", "t", [1, 0, 1, 0, 1, 0, 1, 0])
    again = [dict(x, epoch=2, correct=1.0 - x["correct"]) for x in r]
    out = A.average_epochs([dict(x, epoch=1) for x in r] + again)
    assert len(out) == 8 and all(x["correct"] == 0.5 for x in out)


def test_reliability_and_plots_run(tmp_path):
    r = rows("m", "neotrial_closed_book", [1, 0, 1, 1, 0, 1, 1, 0]) + rows("m", "neotrial_tools", [1, 1, 1, 1, 0, 1, 1, 1], conf=0.6)
    assert A.reliability(r)[0]["n"] >= 1
    plot_accuracy_by_construct(r, tmp_path / "a.png")
    plot_calibration(r, tmp_path / "c.png")
    assert (tmp_path / "a.png").stat().st_size > 1000 and (tmp_path / "c.png").stat().st_size > 1000
