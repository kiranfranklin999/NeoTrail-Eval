# Practical 7. Testing the dataset itself

**Aim.** Turn every design claim from P1 into an automatic check on the generated files, including privacy and
the driver-gene table.

**Learning outcomes**
- Test **artefacts** (data files), not only code.
- Use pytest **fixtures** with module scope, and conditional skips.
- Write **invariant** tests: properties that must hold for every row.
- Automate a privacy scan with regular expressions.
- Describe "what changed between two rows" in terms of *factors*, not columns.

---

## Background

Unit tests (P3, P4, P5b) check that functions behave. They don't check that the *file you will publish* still
has the shape you claimed. Configs change, someone re-runs the build with a new seed, a gene is added, a driver
list is refreshed, and the dataset quietly drifts. **Invariant tests** run over every row and assert the
properties your README will claim: 8/16/7/8/17 rows, B pairs differ in one factor, D twins share labels, driver
classes match the frozen table, no identifiers.

The privacy test is the last line of defence. P2's `.gitignore` keeps real files out of git, P4's schema
limits fields, and P7 scans the output for anything that looks like an identifier anyway.

---

## Procedure

### Step 7.1 Setup: factors, patterns, fixtures
**`tests/test_dataset.py`** (part 1)
```python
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
```
- **`FACTORS` replaces the old flat list of value fields.** Under the driver-first rule a "binding change" is a
  *block* of four numbers moving together, so counting changed *columns* would call a valid B-bind pair "four
  changes". `changed_factors(a, b)` answers the right question: which *ideas* differ between these two rows?
  It's a set comprehension; `any(...)` is true if at least one column of that factor differs.
- `IDENTIFIER_PATTERNS` come from what was **actually found** in the real HTML report: `Donor UUID:`,
  `Sample ID:`, and tumour and normal BAM UUIDs (format `8-4-4-4-12` hex). Genomic coordinates
  (`chr1:179088034`) are in the XLSX. Build privacy patterns from real examples, not guesses.
- `pytestmark = pytest.mark.skipif(...)` applies to the whole file: on a fresh clone with no data the tests
  say "skipped: run build_dataset.py first" instead of crashing.
- **Fixtures:** `items` is computed once per module (`scope="module"`) and passed to any test that names it as
  a parameter. `by_id` depends on `items`, and pytest works out the order.
- `BenchmarkItem.model_validate_json(x)` **re-validates** every row from disk. This also catches anything
  `model_copy` (P6) let through without validation.

### Step 7.2 Shape and label integrity
**`test_dataset.py`** (part 2)
```python
def test_construct_counts(items):
    assert Counter(i.construct_group for i in items) == {"A": 8, "B": 16, "boundary": 7, "C": 8, "D": 17}
    assert len({i.gene_cluster for i in items}) == 16


def test_expected_triage_matches_rule(items):
    t = load_thresholds()
    assert all(i.expected_triage == triage(i.row, t) for i in items)


def test_a_and_c_are_actionable(items):
    assert all(i.expected_triage == "actionable" for i in items if i.construct_group in ("A", "C"))
```
- `Counter(...) == {...}`: a `Counter` compares equal to a plain dict with the same counts.
- `test_expected_triage_matches_rule` is the **anti-hand-editing guard**. If anyone edits a label in the
  JSONL by hand, or changes the rule without rebuilding, this fails.
- `test_a_and_c_are_actionable` checks the *margins* claim from P6: easy rows really are easy, whatever the
  driver class.

### Step 7.3 Minimal pairs and metamorphic twins
**`test_dataset.py`** (part 3)
```python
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
```
- **Three claims in one B test:** exactly one factor changed; that factor is binding or expression (never the
  driver class); and the label is the one the rule gives *for that driver class*.
- `factors <= {"binding", "expression"}` is a subset test.
- `test_both_driver_and_non_driver_pairs_exist` guards against a quiet failure: if every gene in the dataset
  were a driver (say a bad driver list), the B test would still pass but you'd no longer be testing the
  disqualified branch. The set `{True, False}` must contain both values.
- `assert cond, message` prints the message on failure. Here it says which row changed.
- In the D test, `model_dump(exclude={...})` turns a row into a dict without the fields that are *allowed* to
  differ. Comparing the dicts proves that everything else is identical, driver class included.

### Step 7.4 Boundaries follow the config
**`test_dataset.py`** (part 4)
```python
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
```
- `{a, b} <= s` is set inclusion: both edge values must appear among the boundary rows.
- The last three lines assert that the *special situations* exist (no coverage, class II only, no peptide), so
  deleting one from the builder can't go unnoticed.
- This test was added *after* exercise E3.1 showed the gap. When an exercise or a bug reveals a gap, add a
  test so it can't come back.

### Step 7.5 Ground-truth, privacy and cache hygiene
**`test_dataset.py`** (part 5)
```python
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
```
- The privacy scan reads the **raw file text**, not parsed objects. It catches identifiers in *any* field,
  including ones added later.
- `re.fullmatch` must match the whole string: `NCT0123` or `NCT012345678` fail.
- `set(r) == {...}` (the set of a dict's keys) enforces the no-abstracts promise from P5 exactly.

### Step 7.6 The driver table matches the dataset
**`test_dataset.py`** (part 6)
```python
def test_driver_table_is_dated_and_matches_dataset(items):
    table = load_driver_table()
    assert re.fullmatch(r"\d{4}-\d{2}-\d{2}", table["download_date"])
    assert table["source"] in ("oncokb", "custom")
    assert re.fullmatch(r"[0-9a-f]{64}", table["sha256"])
    assert "licence_note" in table
    for i in items:
        assert i.row.driver_class == table["genes"][i.gene_cluster]["driver_class"], i.row.row_id
```
- **Provenance is tested, not just stored.** The date must look like a date, the checksum like a SHA-256, and
  the licence note must exist. If someone replaces the table with a hand-made file, the test says what's missing.
- **Row vs table agreement:** every row's `driver_class` must equal the table's entry for its gene
  (`gene_cluster` is the approved symbol, so D twins with aliases look up correctly). If you refresh the table
  without rebuilding the dataset, this fails and tells you which row.

### Step 7.7 Run everything
```powershell
PS> .\.venv\Scripts\python.exe -m pytest -v
```

---

## Expected output
```
tests/test_dataset.py::test_construct_counts PASSED
tests/test_dataset.py::test_expected_triage_matches_rule PASSED
tests/test_dataset.py::test_a_and_c_are_actionable PASSED
tests/test_dataset.py::test_b_pairs_change_exactly_one_factor_and_label_follows_driver_class PASSED
tests/test_dataset.py::test_both_driver_and_non_driver_pairs_exist PASSED
tests/test_dataset.py::test_d_twins_share_labels_but_not_symbol PASSED
tests/test_dataset.py::test_boundary_rows_sit_on_configured_thresholds PASSED
tests/test_dataset.py::test_c_genes_have_no_verified_trials PASSED
tests/test_dataset.py::test_no_identifier_like_strings PASSED
tests/test_dataset.py::test_cache_ids_are_well_formed PASSED
tests/test_dataset.py::test_driver_table_is_dated_and_matches_dataset PASSED
tests/test_drivers.py::... (4 PASSED)
tests/test_rules.py::... (42 PASSED)
tests/test_schema.py::... (4 PASSED)
61 passed (76 once the P8 ingest and registry-scope tests exist)
```
The count: 11 + 4 + 42 + 4 = 61.

## What can go wrong
| Symptom | Cause | Fix |
|---|---|---|
| All dataset tests "skipped" | no `data/neotrial_eval.jsonl` | run `build_dataset.py` |
| `test_expected_triage_matches_rule` fails after editing `rules.py` or `thresholds.yaml` | the data was built with the old rule | rebuild; if the *rule* change was unintended, revert it |
| `test_driver_table_is_dated_and_matches_dataset` fails on a row | driver table refreshed (or swapped for a custom list) without rebuilding | `python scripts/build_dataset.py` |
| `test_b_pairs_...` says `factors = {'binding', 'expression'}` | a B row changes two factors | fix the builder: one factor per pair |
| `test_no_identifier_like_strings` fails | an identifier-like string got into the data (or a cancer type contains "patient") | find it with `Select-String -Path data\neotrial_eval.jsonl -Pattern donor`; remove the source or narrow the pattern deliberately |

## Modify it yourself
- **New construct:** add its count to `test_construct_counts` and write one invariant that states its design
  claim (e.g. "E rows differ from their A row only in `cancer_type`").
- **New factor** (say a `cancer_type` factor): add it to `FACTORS`; `changed_factors` picks it up with no other
  change.
- **New identifier format** (e.g. your lab's sample-ID style `NPF-\d{4}`): add a regex to
  `IDENTIFIER_PATTERNS`. Take the pattern from a real example, as above.

## Exercises
**E7.1** Edit one label in `data/neotrial_eval.jsonl` by hand (change one `"actionable"` to
`"disqualified"` for an A row). Which tests fail? Then rebuild.
<details><summary>Solution (real result, editing A-KRAS)</summary>

```
FAILED tests/test_dataset.py::test_expected_triage_matches_rule
FAILED tests/test_dataset.py::test_a_and_c_are_actionable
FAILED tests/test_dataset.py::test_d_twins_share_labels_but_not_symbol
3 failed, 8 passed          (in test_dataset.py)
```
The third failure surprises most people: the D twin <code>D-A-KRAS</code> still says "actionable", so the pair
no longer agrees. Three independent checks catch one hand edit. Rebuilding with
<code>python scripts/build_dataset.py</code> restores the computed label (61 passed overall).
</details>

**E7.2** Write the D-twin agreement metric (the Part 2 scorer in miniature) and test it on two fake "models".
<details><summary>Solution (real output)</summary>

```python
def twin_agreement(items, preds):
    """preds: row_id -> predicted triage. Share of D twins whose prediction equals their original's."""
    pairs = [(i.row.row_id, i.pair_id) for i in items if i.construct_group == "D"]
    return sum(preds[d] == preds[o] for d, o in pairs) / len(pairs)

perfect = {i.row.row_id: i.expected_triage for i in items}
alias_blind = dict(perfect, **{i.row.row_id: "disqualified" for i in items if i.construct_group == "D"})
```
```
perfect model: 1.0
model that rejects every alias: 0.059
```
Why 0.059 (= 1/17) and not 0? The one D twin of a B row (<code>D-B-PRAME-expr</code>) has an original whose
correct answer <em>is</em> "disqualified", so the alias-blind model agrees there by accident. Always check odd
numbers like this against the data; they usually teach you something about your design.
</details>

**E7.3** Make the B test fail on purpose by changing a B row's `driver_class` in the builder (for example in
`B-KRAS-expr`, add `driver_class="none"` to the `variant(...)` call). Predict the failure, then run it.
<details><summary>Solution</summary>
Two things change at once: the expression factor <em>and</em> the driver factor, so
<code>test_b_pairs_change_exactly_one_factor_and_label_follows_driver_class</code> fails with
<code>factors = {'expression', 'driver'}</code> (the subset check also fails because <code>driver</code> is not
allowed). The test enforces the design rule "a minimal pair changes one idea", whatever the columns. Revert the
change and rebuild afterwards.
</details>
