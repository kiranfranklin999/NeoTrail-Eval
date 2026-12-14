# Practical 3. The decision rule

**Aim.** Implement the triage rule as a tested pure function: drivers first, then RNA expression, then
binding (class I and II, IC50 or EL rank), with every number in a config file.

**Learning outcomes**
- Separate *configuration* (numbers) from *logic* (code).
- Turn evidence into a few **categories** (strong/weak/none, sufficient/absent/unknown), then decide on the
  categories. This is what keeps the final rule short.
- Write a **pure function** and say why it makes ground truth trustworthy.
- Test boundaries systematically with `pytest.mark.parametrize`.
- Generate the prompt text from the same source as the scorer, so they can't disagree.

---

## Background

### Why this rule changed (and what the first version got wrong)
The first version of this rule used **HLA class I IC50 only**. That came from the original brief, and nobody
questioned it, although the XLSX carries class II IC50 and EL rank for every variant. On the real test file it
would have disqualified 5 of the 6 candidate variants on class I IC50 alone, even though their class II
IC50 was ≤ 500 nM, and IC50 and EL rank disagreed in places (one variant had IC50 779 nM but EL rank
0.37%). Lesson: **check a rule against your own data before you freeze it.**

### The priority order (your team's reasoning)
1. **Is the gene an oncogene or a tumour suppressor ("driver")?** → priority.
2. **If not, is the mutation / gene expressed in RNA?** → priority.
3. **Then the binding cut-offs** decide how strong the candidate is.

Three decisions you made that shape the code:

| Question | Your decision | Consequence |
|---|---|---|
| Which binding evidence? | Class I **and** II, IC50 **or** EL rank | a candidate binds if *any* of the four values passes its cut-off |
| A driver with no binding peptide? | low priority | drivers are never disqualified |
| A driver with no RNA support? | low priority | same |

### Evidence → categories → decision
The rule never compares raw numbers in its final step. It first reduces the evidence to categories:

```
binding:     strong | weak | none          (best of class I and class II)
expression:  sufficient | marginal | absent | unknown
driver:      yes (oncogene / tumour_suppressor / oncogene_and_tsg) | no
```
and then decides on those. If you ever need to change *how* binding is judged, only `binding_status()`
changes; the decision logic stays as it is.

### Single source of truth
`triage()` is used in three places:
1. P6 calls it to *compute* each row's expected label.
2. P7 tests check that every stored label equals what it returns now.
3. Part 2 puts `rule_text()` in the system prompt, so the model is told the same rule the scorer uses.

### Pure function
A function whose output depends only on its arguments (no files, network or randomness). The same input
always gives the same output, which is what you want from a ground-truth generator.

---

## Procedure

### Step 3.1 Put the numbers in config
**`configs/thresholds.yaml`**
```yaml
# Decision rule thresholds. Stated verbatim in the system prompt.
#
# Binding is judged per MHC class, by IC50 OR eluted-ligand (EL) %rank; the better class wins.
#   strong: IC50 < ic50_strong_lt            OR  EL rank < el_rank_strong_lt
#   weak:   IC50 <= ic50_weak_lte            OR  EL rank <= el_rank_weak_lte
#   none:   neither
binding:
  class_i:
    ic50_strong_lt: 50        # team convention (original brief)
    ic50_weak_lte: 500        # team convention (original brief)
    el_rank_strong_lt: 0.5    # NetMHCpan-4.1 default, verified 2026-12-03 on the DTU service page
    el_rank_weak_lte: 2.0     # NetMHCpan-4.1 default, verified 2026-12-03
  class_ii:
    ic50_strong_lt: 50        # UNVERIFIED: assumed equal to class I; confirm your team's class II IC50 cut-offs
    ic50_weak_lte: 500        # UNVERIFIED: same
    el_rank_strong_lt: 1.0    # NetMHCIIpan-4.3 default, verified 2026-12-03
    el_rank_weak_lte: 5.0     # NetMHCIIpan-4.3 default, verified 2026-12-03

# Expression evidence
taa_tpm:                      # tumour-associated antigens (gene expression)
  absent_lt: 1                # TPM < 1 -> not expressed
  sufficient_gte: 10          # TPM >= 10 -> sufficient
tsa_rna_alt_reads:            # tumour-specific antigens (mutation seen in RNA)
  expressed_gt: 2             # alt reads > 2 -> expressed (team convention)
```
- Key suffixes state the comparison: `_lt` is <, `_lte` is ≤, `_gt` is >, `_gte` is ≥. Reading
  `ic50_strong_lt: 50` you know IC50 **<** 50, not ≤ 50.
- **Provenance in comments.** The EL-rank cut-offs were checked on the DTU service pages (NetMHCpan-4.1:
  0.5% strong, 2% weak; NetMHCIIpan-4.3: 1% and 5%). The IC50 cut-offs are *your team's conventions*, and
  the class II IC50 cut-offs are an assumption marked UNVERIFIED. Write the status of every number next
  to it. It costs nothing, and a reviewer will ask.

### Step 3.2 Load the config into typed objects
**`src/neotrial_eval/rules.py`** (part 1 of 4)
```python
"""Deterministic triage rule. Single source of truth for expected labels.

Order of reasoning (matches the user's priority list):
  1. Is the gene an oncogene or tumour suppressor (a "driver")?  -> priority
  2. Otherwise, is the mutation / gene expressed in RNA?         -> priority
  3. Then the binding cut-offs (class I and II, IC50 or EL rank) decide the strength.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Literal

import yaml

from .schema import CandidateRow, TriageDecision

DEFAULT_THRESHOLDS = Path(__file__).resolve().parents[2] / "configs" / "thresholds.yaml"
Expression = Literal["sufficient", "marginal", "absent", "unknown"]
Binding = Literal["strong", "weak", "none"]


@dataclass(frozen=True)
class BindingCutoffs:
    ic50_strong_lt: float
    ic50_weak_lte: float
    el_rank_strong_lt: float
    el_rank_weak_lte: float


@dataclass(frozen=True)
class Thresholds:
    class_i: BindingCutoffs
    class_ii: BindingCutoffs
    tpm_absent_lt: float
    tpm_sufficient_gte: float
    alt_reads_expressed_gt: int


def load_thresholds(path: Path = DEFAULT_THRESHOLDS) -> Thresholds:
    cfg = yaml.safe_load(Path(path).read_text(encoding="utf-8"))
    return Thresholds(
        class_i=BindingCutoffs(**cfg["binding"]["class_i"]),
        class_ii=BindingCutoffs(**cfg["binding"]["class_ii"]),
        tpm_absent_lt=cfg["taa_tpm"]["absent_lt"],
        tpm_sufficient_gte=cfg["taa_tpm"]["sufficient_gte"],
        alt_reads_expressed_gt=cfg["tsa_rna_alt_reads"]["expressed_gt"],
    )
```
- `Path(__file__).resolve().parents[2]`: `__file__` is `.../src/neotrial_eval/rules.py`; `parents[0]` is
  `neotrial_eval/`, `[1]` is `src/`, `[2]` is the project root. The config is found from any working folder.
- `@dataclass(frozen=True)` makes an immutable record: no code can change a threshold mid-run.
- `BindingCutoffs(**cfg["binding"]["class_i"])` unpacks the YAML dict into keyword arguments. If you
  misspell a YAML key, Python raises `TypeError: unexpected keyword argument`. That's a free typo check.
- Class I and class II get **separate** `BindingCutoffs` objects, because NetMHCIIpan's EL-rank defaults
  (1%, 5%) differ from NetMHCpan's (0.5%, 2%).
- `yaml.safe_load` never runs arbitrary code; `encoding="utf-8"` is explicit because Windows defaults to cp1252.

### Step 3.3 Turn evidence into categories
**`rules.py`** (part 2 of 4)
```python
def expression_status(row: CandidateRow, t: Thresholds) -> Expression:
    if row.antigen_class == "TSA":
        alt, ref = row.rna_alt_reads, row.rna_ref_reads
        if alt is None or (alt == 0 and (ref or 0) == 0):
            return "unknown"                       # no RNA coverage is not evidence of absence
        return "sufficient" if alt > t.alt_reads_expressed_gt else "absent"
    tpm = row.rna_tpm
    if tpm is None:
        return "unknown"
    if tpm < t.tpm_absent_lt:
        return "absent"
    return "sufficient" if tpm >= t.tpm_sufficient_gte else "marginal"


def _binding_one_class(ic50: float | None, el: float | None, c: BindingCutoffs) -> Binding:
    if (ic50 is not None and ic50 < c.ic50_strong_lt) or (el is not None and el < c.el_rank_strong_lt):
        return "strong"
    if (ic50 is not None and ic50 <= c.ic50_weak_lte) or (el is not None and el <= c.el_rank_weak_lte):
        return "weak"
    return "none"


def has_peptide(row: CandidateRow) -> bool:
    """False for e.g. silent mutations: no predicted peptide in either class."""
    return any(v is not None for v in (row.netmhcpan_ic50_nm, row.netmhcpan_el_rank,
                                       row.netmhciipan_ic50_nm, row.netmhciipan_el_rank))


def binding_status(row: CandidateRow, t: Thresholds) -> Binding:
    """Best of class I and class II; each class passes by IC50 OR EL rank."""
    order = {"none": 0, "weak": 1, "strong": 2}
    i = _binding_one_class(row.netmhcpan_ic50_nm, row.netmhcpan_el_rank, t.class_i)
    ii = _binding_one_class(row.netmhciipan_ic50_nm, row.netmhciipan_el_rank, t.class_ii)
    return i if order[i] >= order[ii] else ii


def is_driver(row: CandidateRow) -> bool:
    return row.driver_class != "none"
```
Design decisions to note:
- **Two kinds of expression evidence, one vocabulary.** TSAs (mutations) use RNA alt-read support, as your team
  does (> 2 reads = expressed). TAAs (over-expressed genes) use TPM. Both map onto the same four states.
- **"unknown" is not "absent".** Alt = 0 and ref = 0 means the locus had *no RNA coverage at all*: no evidence
  either way. Alt = 0 and ref = 80 means the locus was covered and the mutation wasn't seen: evidence of
  absence. Mixing these up is a common real-world error, and this rule makes the difference testable.
- **A missing value is not a failing value.** In `_binding_one_class`, `ic50 is not None and ic50 < …`
  skips a missing number instead of treating it as 0 (which would pass) or as huge (which would fail).
  *Missing* never counts as *failed*, so a class-II-only candidate is judged on class II alone.
- **IC50 OR EL rank.** Either metric passing is enough. A real example is a peptide with IC50 779 nM but EL
  rank 0.37%: IC50 says non-binder, EL rank says strong. The two metrics measure different things, and you
  asked that neither veto the other.
- **Strong uses `<`, weak uses `<=`.** So IC50 exactly 50 is *weak*, IC50 exactly 500 is still *weak*, and
  500.1 is *none*. The same applies to EL rank (0.5 is weak, 2.0 is weak, 2.01 is none).
- `has_peptide` separates "no candidate peptide at all" (a silent mutation: out of scope) from "peptides
  exist but none binds" (binding = none).
- `binding_status` takes the **better** class. The `order` dict gives the categories a ranking, so you can
  compare them with `>=`.

### Step 3.4 The decision itself, and the text for the prompt
**`rules.py`** (parts 3 and 4 of 4)
```python
def triage(row: CandidateRow, t: Thresholds) -> TriageDecision:
    if not has_peptide(row):
        return "out_of_scope"
    b, e = binding_status(row, t), expression_status(row, t)
    if is_driver(row):                             # step 1: drivers are never disqualified
        return "actionable_low_priority" if (b == "none" or e == "absent") else "actionable"
    if b == "none" or e == "absent":               # steps 2-3: non-drivers need expression and a binder
        return "disqualified"
    if e == "sufficient" and b == "strong":
        return "actionable"
    return "actionable_low_priority"


def rule_text(t: Thresholds) -> str:
    """Rubric stated in the system prompt, so the eval tests reasoning, not threshold recall."""
    c1, c2 = t.class_i, t.class_ii
    return (
        "Each candidate has a driver_class (oncogene, tumour_suppressor, oncogene_and_tsg, or none).\n"
        "Binding: judge MHC class I and class II separately, then take the better class.\n"
        f"  Class I:  strong if IC50 < {c1.ic50_strong_lt} nM or EL rank < {c1.el_rank_strong_lt}%; "
        f"weak if IC50 <= {c1.ic50_weak_lte} nM or EL rank <= {c1.el_rank_weak_lte}%; otherwise none.\n"
        f"  Class II: strong if IC50 < {c2.ic50_strong_lt} nM or EL rank < {c2.el_rank_strong_lt}%; "
        f"weak if IC50 <= {c2.ic50_weak_lte} nM or EL rank <= {c2.el_rank_weak_lte}%; otherwise none.\n"
        "  A null value is missing, not failing. If all four binding values are null, answer out_of_scope.\n"
        f"Expression: TSA rows are expressed if rna_alt_reads > {t.alt_reads_expressed_gt}; "
        "alt and ref both 0 or null means no RNA coverage (unknown, not absent). "
        f"TAA rows: TPM < {t.tpm_absent_lt} is absent, TPM >= {t.tpm_sufficient_gte} is sufficient, "
        "between is marginal, null is unknown.\n"
        "Decision, in this order:\n"
        "1. driver_class is not none: actionable_low_priority if binding is none or expression is absent; "
        "otherwise actionable.\n"
        "2. driver_class is none: disqualified if binding is none or expression is absent.\n"
        "3. driver_class is none: actionable if expression is sufficient and binding is strong.\n"
        "4. Everything else: actionable_low_priority."
    )
```
How the code realises your three-step order:

| Your step | Code | Result |
|---|---|---|
| 1. driver → priority | `if is_driver(row)` comes **first** | actionable, unless binding is none or RNA is absent (then low priority) |
| 2. not a driver: expression | `e == "absent"` is a veto; `e == "sufficient"` is required for "actionable" | |
| 3. binding cut-off | `b == "none"` is a veto; `b == "strong"` is required for "actionable" | weak binder → low priority |

Consequences worth knowing (they follow from your decisions):
- **A driver is never disqualified**, even with no binder *and* no RNA (both failures → low priority).
- **A driver with unknown RNA** (no coverage) and a binder is *actionable*, because unknown isn't absent.
- **A non-driver with marginal or unknown RNA** is at best low priority, because "actionable" needs
  *sufficient* expression.
- `rule_text()` builds the prompt from the **same** `Thresholds`. Change the YAML, and the rubric the model
  sees changes with it.

### Step 3.5 Write the tests (table-driven)
**`tests/test_rules.py`**
```python
import pytest

from neotrial_eval.rules import binding_status, expression_status, load_thresholds, rule_text, triage
from neotrial_eval.schema import CandidateRow

T = load_thresholds()


def row(driver="none", antigen="TSA", ic50_i=None, el_i=None, ic50_ii=None, el_ii=None,
        alt=20, ref=100, tpm=None):
    expr = {"rna_alt_reads": alt, "rna_ref_reads": ref} if antigen == "TSA" else {"rna_tpm": tpm}
    return CandidateRow(row_id="t", gene_symbol="X", driver_class=driver, antigen_class=antigen,
                        netmhcpan_ic50_nm=ic50_i, netmhcpan_el_rank=el_i,
                        netmhciipan_ic50_nm=ic50_ii, netmhciipan_el_rank=el_ii,
                        cancer_type="x", **expr)


A, L, D, O = "actionable", "actionable_low_priority", "disqualified", "out_of_scope"


@pytest.mark.parametrize("r,expected", [
    # --- class I IC50 edges (non-driver, expressed): strong < 50, weak <= 500
    (row(ic50_i=10), A),
    (row(ic50_i=49.9), A),
    (row(ic50_i=50), L),            # 50 is not < 50: weak
    (row(ic50_i=500), L),           # 500 is still weak
    (row(ic50_i=500.1), D),
    # --- class I EL-rank edges: strong < 0.5, weak <= 2
    (row(el_i=0.49), A),
    (row(el_i=0.5), L),             # 0.5 is not < 0.5
    (row(el_i=2.0), L),
    (row(el_i=2.01), D),
    # --- IC50 OR EL rank: one passing metric is enough (IC50 poor, EL strong)
    (row(ic50_i=800, el_i=0.3), A),
    (row(ic50_i=20, el_i=9.0), A),
    # --- class II edges: strong < 1, weak <= 5 (EL); IC50 uses the same cut-offs as class I
    (row(ic50_ii=30), A),           # class II only: still evaluated
    (row(el_ii=1.0), L),
    (row(el_ii=5.0), L),
    (row(el_ii=5.01), D),
    # --- better class wins
    (row(ic50_i=800, el_i=5.0, ic50_ii=200), L),               # I none, II weak
    (row(ic50_i=300, ic50_ii=20), A),                          # I weak, II strong
    # --- no peptide at all
    (row(), O),
    (row(driver="oncogene"), O),
    # --- TSA expression: expressed if alt > 2; alt+ref = 0 means unknown
    (row(ic50_i=10, alt=2), D),
    (row(ic50_i=10, alt=3), A),
    (row(ic50_i=10, alt=0, ref=0), L),
    (row(ic50_i=10, alt=None, ref=None), L),
    (row(ic50_i=10, alt=0, ref=80), D),                       # covered, not seen: absent
    # --- TAA expression: absent < 1, sufficient >= 10
    (row(antigen="TAA", ic50_i=10, tpm=10), A),
    (row(antigen="TAA", ic50_i=10, tpm=9.99), L),
    (row(antigen="TAA", ic50_i=10, tpm=1), L),
    (row(antigen="TAA", ic50_i=10, tpm=0.99), D),
    (row(antigen="TAA", ic50_i=10, tpm=None), L),
    # --- drivers (oncogene / TSG): never disqualified
    (row(driver="oncogene", ic50_i=10), A),
    (row(driver="tumour_suppressor", ic50_i=300), A),          # weak binder is enough
    (row(driver="oncogene_and_tsg", ic50_i=10), A),
    (row(driver="tumour_suppressor", ic50_i=4000, el_i=3.0, ic50_ii=5000, el_ii=14), L),   # driver, no binder
    (row(driver="oncogene", ic50_i=10, alt=2), L),             # driver, RNA absent
    (row(driver="oncogene", ic50_i=4000, el_i=3.0, alt=2), L), # driver, no binder AND no RNA
    (row(driver="oncogene", ic50_i=10, alt=0, ref=0), A),      # unknown RNA is not absent
    (row(driver="tumour_suppressor", antigen="TAA", ic50_i=300, tpm=5), A),   # marginal TPM
])
def test_triage(r, expected):
    assert triage(r, T) == expected


def test_same_numbers_different_driver_class_flips_label():
    """The minimal pair behind construct B: only driver_class changes."""
    base = dict(ic50_i=10, alt=2)                              # RNA absent
    assert triage(row(driver="none", **base), T) == D
    assert triage(row(driver="oncogene", **base), T) == L


def test_binding_status_reports_best_class():
    assert binding_status(row(ic50_i=800, el_i=5.0, ic50_ii=20), T) == "strong"


def test_expression_status_tsa_zero_alt_with_coverage_is_absent():
    assert expression_status(row(alt=0, ref=80), T) == "absent"


def test_class_mismatch_rejected():
    with pytest.raises(ValueError):
        CandidateRow(row_id="t", gene_symbol="KRAS", driver_class="oncogene", antigen_class="TSA",
                     rna_tpm=5.0, cancer_type="x")


def test_rule_text_mentions_every_threshold():
    text = rule_text(T)
    for needle in ("50 nM", "500 nM", "0.5%", "2.0%", "1.0%", "5.0%", "rna_alt_reads > 2", "TPM >= 10"):
        assert needle in text, needle
```
How to read it:
- **`row(...)` is a factory with defaults.** Each test line shows only what matters (for example
  `row(el_i=0.5)`), and the defaults give a *non-driver, expressed* candidate. That default is the baseline
  that makes the label depend only on the value being tested.
- `A, L, D, O` are short names for the four labels, so the table reads like a truth table.
- Each group of rows covers one edge: a value *on* the edge and the value just either side of it.
- **The expected values are written out on purpose, not read from the YAML.** These tests pin the
  *specification*. If someone edits a threshold, the tests fail and force a conscious decision (E3.1).
- `test_rule_text_mentions_every_threshold` checks that the prompt text really contains the config values.
  If you add a threshold to the YAML and forget it in `rule_text()`, this catches it.

Run:
```powershell
PS> .\.venv\Scripts\python.exe -m pytest tests\test_rules.py -q
```

---

## Expected output
```
..........................................                               [100%]
42 passed
```
That is 37 rows from the `test_triage` table plus 5 single tests. Run with `-v` to list them by name.

Interactive check (real output; "non-driver" means `driver_class = none`):
```
non-driver, IC50 10, alt 20                    bind=strong expr=sufficient -> actionable
non-driver, IC50 50 exactly                    bind=weak   expr=sufficient -> actionable_low_priority
non-driver, IC50 800 but EL 0.3                bind=strong expr=sufficient -> actionable
non-driver, class II only, IC50 30             bind=strong expr=sufficient -> actionable
non-driver, strong binder, alt 2               bind=strong expr=absent     -> disqualified
oncogene,   strong binder, alt 2               bind=strong expr=absent     -> actionable_low_priority
tumour_supp, no binder (4000/3.0/5000/14)      bind=none   expr=sufficient -> actionable_low_priority
non-driver, no binder (same numbers)           bind=none   expr=sufficient -> disqualified
oncogene,   weak binder, alt 0/ref 0           bind=weak   expr=unknown    -> actionable
no peptide at all                              bind=none   expr=sufficient -> out_of_scope
```
Rows 5–6 and 7–8 are minimal pairs: the *only* difference is `driver_class`, and the label changes.

And `print(rule_text(load_thresholds()))`:
```
Each candidate has a driver_class (oncogene, tumour_suppressor, oncogene_and_tsg, or none).
Binding: judge MHC class I and class II separately, then take the better class.
  Class I:  strong if IC50 < 50 nM or EL rank < 0.5%; weak if IC50 <= 500 nM or EL rank <= 2.0%; otherwise none.
  Class II: strong if IC50 < 50 nM or EL rank < 1.0%; weak if IC50 <= 500 nM or EL rank <= 5.0%; otherwise none.
  A null value is missing, not failing. If all four binding values are null, answer out_of_scope.
Expression: TSA rows are expressed if rna_alt_reads > 2; alt and ref both 0 or null means no RNA coverage (unknown, not absent). TAA rows: TPM < 1 is absent, TPM >= 10 is sufficient, between is marginal, null is unknown.
Decision, in this order:
1. driver_class is not none: actionable_low_priority if binding is none or expression is absent; otherwise actionable.
2. driver_class is none: disqualified if binding is none or expression is absent.
3. driver_class is none: actionable if expression is sufficient and binding is strong.
4. Everything else: actionable_low_priority.
```

## What can go wrong
| Symptom | Cause | Fix |
|---|---|---|
| `TypeError: BindingCutoffs.__init__() got an unexpected keyword argument` | a YAML key is misspelled or renamed | match the key names in `BindingCutoffs` exactly |
| `UnicodeDecodeError` reading the YAML | Windows default encoding | `read_text(encoding="utf-8")` |
| `KeyError: 'binding'` | YAML indentation wrong (tabs, or misaligned keys) | YAML needs spaces only; check with `yaml.safe_load` in a REPL |
| A boundary test fails after "harmless" refactoring | `<` became `<=` | the test is doing its job; compare with the table in Step 3.3 |
| `rule_text()` test fails after you added a threshold | the new number isn't in the prompt text | add it to `rule_text()` |

## Modify it yourself
- **Change a cut-off:** edit `thresholds.yaml`, update the matching test rows, rebuild the dataset (P6). A1,
  recipe 2.
- **Change the priority order** (e.g. expression before driver status): only `triage()` changes. Move or
  rewrite the `if is_driver` block, update `rule_text()` so the prompt describes the new order, and update the
  test rows in the "drivers" group. The categories and `binding_status()` stay as they are.
- **Add class II-specific IC50 cut-offs:** edit `class_ii` in the YAML only. The code already keeps the two
  classes separate.
- **Make a driver with no binder disqualified again:** in `triage()`, change that `return` to `"disqualified"`
  (and update the tests and `rule_text()`).
- **Add an evidence source** (e.g. RNA VAF = alt / (alt + ref) ≥ 0.05): add a threshold to the YAML and to
  `Thresholds`, change the TSA branch of `expression_status()` only, and add a sentence to `rule_text()`.
  `triage()` doesn't change, because the decision is made on categories.

## Exercises
**E3.1** Change `class_i: ic50_strong_lt` to `40` and run the full test suite *without* rebuilding the data.
Which tests fail, and is that good?
<details><summary>Solution</summary>

Expect failures in `test_triage` (the row pinned at 49.9 nM now gives *weak*, not *strong*), and in
`test_boundary_rows_sit_on_configured_thresholds` (the boundary row at 50 nM is no longer on the edge).
Both are wanted. The first pins the specification, so a changed rule must be acknowledged by editing the
test. The second says to rebuild; after `python scripts/build_dataset.py` only the specification test still
fails, and you fix that on purpose. Running your own exercises is a form of testing: the first
version of this manual found a real design flaw this way (boundary rows were hard-coded at 50 and 500).
</details>

**E3.2** Predict `triage()` for a **tumour suppressor** with a TAA TPM of 5 (marginal) and class II IC50 of
200 nM only, then check it.
<details><summary>Solution</summary>
<code>actionable</code>. Driver, so step 1 applies: binding is <em>weak</em> (class II IC50 200 ≤ 500, so
not none) and expression is <em>marginal</em> (not absent), so the driver is actionable. The test table
has the near-identical row <code>row(driver="tumour_suppressor", antigen="TAA", ic50_i=300, tpm=5)</code>.
</details>

**E3.3** Why does `triage()` check `has_peptide` before looking at the driver class?
<details><summary>Solution</summary>
A driver with *no peptide at all* (e.g. a silent mutation in an oncogene) has nothing to present, so
"driver means priority" would be meaningless. `out_of_scope` says "this row isn't a candidate". Without that
first check, such a row would reach the driver branch and be labelled low priority, hiding the difference
between "no candidate" and "candidate that doesn't bind". The test table has
<code>row(driver="oncogene")</code> → out_of_scope.
</details>

**E3.4** Your team prefers that a driver with no binder *and* no RNA should be disqualified, while a driver
with only one problem stays low priority. Where do you change the code, and what else must you touch?
<details><summary>Solution</summary>
In the driver branch: <code>if b == "none" and e == "absent": return "disqualified"</code> goes before the
existing driver <code>return</code>. Then: (1) add a sentence to <code>rule_text()</code>, (2) change the test
row <code>row(driver="oncogene", ic50_i=4000, el_i=3.0, alt=2)</code> from L to D, (3) rebuild the dataset,
because B rows for drivers don't hit this case but any row that does will change label, and
(4) update the P6/P7 counts if the label mix shifts. Rule changes ripple through four places, which is
exactly why they live in one function.
</details>
