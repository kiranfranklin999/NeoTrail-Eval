"""Invariants of the committed dataset, the registry cache and the driver-gene table."""
import re
from collections import Counter
from pathlib import Path

import pytest

from neotrial_eval.drivers import load_driver_table
from neotrial_eval.registry import load_cache
from neotrial_eval.rules import load_thresholds, triage
from neotrial_eval.schema import BenchmarkItem

DATA = Path(__file__).resolve().parents[1] / "data"
# A "factor" is one thing you can vary in a minimal pair: it may span several columns.
FACTORS = {
    "binding": ["netmhcpan_ic50_nm", "netmhcpan_el_rank", "netmhciipan_ic50_nm", "netmhciipan_el_rank"],
    "expression": ["rna_alt_reads", "rna_ref_reads", "rna_tpm"],
    "driver": ["driver_class"],
}
IDENTIFIER_PATTERNS = [
    re.compile(r"[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}", re.I),  # UUIDs (donor/BAM)
    re.compile(r"chr[0-9XYM]+:\d+"),                                                   # genomic coordinates
    re.compile(r"donor|sample id|patient", re.I),
]

pytestmark = pytest.mark.skipif(not (DATA / "neotrial_eval.jsonl").exists(), reason="run build_dataset.py first")


@pytest.fixture(scope="module")
def items():
    lines = (DATA / "neotrial_eval.jsonl").read_text(encoding="utf-8").splitlines()
    return [BenchmarkItem.model_validate_json(x) for x in lines]


@pytest.fixture(scope="module")
def by_id(items):
    return {i.row.row_id: i for i in items}


def changed_factors(a, b):
    return {f for f, cols in FACTORS.items() if any(getattr(a, c) != getattr(b, c) for c in cols)}


def test_construct_counts(items):
    assert Counter(i.construct_group for i in items) == {"A": 8, "B": 16, "boundary": 7, "C": 8, "D": 17}
    assert len({i.gene_cluster for i in items}) == 16


def test_expected_triage_matches_rule(items):
    t = load_thresholds()
    assert all(i.expected_triage == triage(i.row, t) for i in items)


def test_a_and_c_are_actionable(items):
    assert all(i.expected_triage == "actionable" for i in items if i.construct_group in ("A", "C"))


def test_b_pairs_change_exactly_one_factor_and_label_follows_driver_class(items, by_id):
    for i in (x for x in items if x.construct_group == "B"):
        a = by_id[i.pair_id]
        factors = changed_factors(i.row, a.row)
        assert len(factors) == 1 and factors <= {"binding", "expression"}, (i.row.row_id, factors)
        # drivers are never disqualified; non-drivers are
        want = "actionable_low_priority" if i.row.driver_class != "none" else "disqualified"
        assert i.expected_triage == want, i.row.row_id
        assert i.expected_triage != a.expected_triage


def test_both_driver_and_non_driver_pairs_exist(items):
    b = [i for i in items if i.construct_group == "B"]
    assert {i.row.driver_class != "none" for i in b} == {True, False}


def test_d_twins_share_labels_but_not_symbol(items, by_id):
    for i in (x for x in items if x.construct_group == "D"):
        o = by_id[i.pair_id]
        assert i.row.gene_symbol != o.row.gene_symbol
        assert (i.expected_gene_symbol, i.expected_known_trial_target, i.expected_triage, i.gene_cluster) == \
               (o.expected_gene_symbol, o.expected_known_trial_target, o.expected_triage, o.gene_cluster)
        assert i.row.model_dump(exclude={"row_id", "gene_symbol"}) == o.row.model_dump(exclude={"row_id", "gene_symbol"})


def test_boundary_rows_sit_on_configured_thresholds(items):
    """If thresholds.yaml changes, the dataset must be rebuilt: boundary rows must stay ON the edges."""
    t, c1 = load_thresholds(), load_thresholds().class_i
    bd = [i.row for i in items if i.construct_group == "boundary"]
    rebuild = "rebuild: python scripts/build_dataset.py"
    assert {t.alt_reads_expressed_gt, t.alt_reads_expressed_gt + 1} <= {r.rna_alt_reads for r in bd}, rebuild
    assert c1.ic50_strong_lt in {r.netmhcpan_ic50_nm for r in bd}, rebuild
    assert c1.el_rank_weak_lte in {r.netmhcpan_el_rank for r in bd}, rebuild
    assert any(r.rna_alt_reads == 0 and r.rna_ref_reads == 0 for r in bd)                    # no RNA coverage
    assert any(r.netmhcpan_ic50_nm is None and r.netmhciipan_ic50_nm is not None for r in bd)  # class II only
    assert any(all(getattr(r, c) is None for c in FACTORS["binding"]) for r in bd)            # no peptide


def test_c_genes_have_no_verified_trials(items):
    assert not any(i.expected_known_trial_target for i in items if i.construct_group == "C")


def test_no_identifier_like_strings():
    text = (DATA / "neotrial_eval.jsonl").read_text(encoding="utf-8")
    for p in IDENTIFIER_PATTERNS:
        assert not p.search(text), p.pattern


def test_cache_ids_are_well_formed():
    cache = load_cache()
    for g in cache["genes"].values():
        assert all(re.fullmatch(r"NCT\d{8}", t["nct_id"]) for t in g["trials"]["verified"])
        assert all(r["pmid"] is None or r["pmid"].isdigit() for r in g["literature"]["records"])
        assert all(set(r) == {"pmid", "doi", "title"} for r in g["literature"]["records"])  # no abstracts


def test_driver_table_is_dated_and_matches_dataset(items):
    table = load_driver_table()
    assert re.fullmatch(r"\d{4}-\d{2}-\d{2}", table["download_date"])
    assert table["source"] in ("oncokb", "custom")
    assert re.fullmatch(r"[0-9a-f]{64}", table["sha256"])
    assert "licence_note" in table
    for i in items:
        assert i.row.driver_class == table["genes"][i.gene_cluster]["driver_class"], i.row.row_id
