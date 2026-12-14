# Practical 6. Generating the dataset

**Aim.** Generate the 56 benchmark rows reproducibly: synthetic values, controlled changes between rows, and
labels computed by the rule, the registry and the driver table.

**Learning outcomes**
- Make generated data reproducible with a seeded random number generator.
- Build **minimal pairs** and **metamorphic twins** with a single helper.
- Derive test values from configuration, so edge cases stay on the edge.
- Write a build script with a clear command-line interface and a meaningful exit code.

---

## Background

**Synthetic, not real.** The values are generated, so (a) no patient data enters the benchmark and (b) you
control exactly which variable differs between rows. The cost, which you must state, is that this isn't a test
of NetMHCpan or of real expression distributions. It tests whether the *LLM step* reasons correctly over given
numbers.

**Margins.** A rows should be *unambiguously* actionable. If an "easy" row had IC50 = 49, a model that misreads
`<` as `<=` would fail an easy item, and you'd misattribute the error. Ambiguity belongs only in the boundary
rows, where it's intended and labelled as such.

**Seeded randomness.** `random.Random(SEED)` gives the same sequence every run, on every machine. Use an
*instance*, not the global `random.seed()`, so no other code can disturb the sequence.

**A "factor" can span several columns.** With the driver-first rule (P3), "binding" is four numbers (class I and
II, IC50 and EL rank), and "expression" is up to three. A minimal pair that changes "binding" must therefore move
the whole block together, otherwise a second route to "binder" would keep the label unchanged.

---

## Procedure

### Step 6.1 Script header and constants
**`scripts/build_dataset.py`** (part 1)
```python
"""Build the NeoTrial-Eval dataset.

  python scripts/build_dataset.py --refresh-cache     # live API calls -> data/registry_cache.json
  python scripts/build_dataset.py --refresh-drivers   # download OncoKB gene list -> data/driver_genes.json
  python scripts/build_dataset.py --driver-list my_genes.yaml   # use your own oncogene/TSG list instead
  python scripts/build_dataset.py                     # offline: frozen files + seeded synthetic values -> data/*.jsonl

All binding / expression values are synthetic. No patient data is read here.
"""
from __future__ import annotations

import argparse
import random
import sys
from collections import Counter
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from neotrial_eval import drivers, registry  # noqa: E402
from neotrial_eval.rules import Thresholds, load_thresholds, triage  # noqa: E402
from neotrial_eval.schema import BenchmarkItem, CandidateRow  # noqa: E402

SEED = 20261211
OUT = ROOT / "data" / "neotrial_eval.jsonl"
SUMMARY = ROOT / "data" / "dataset_summary.md"
AA = "ACDEFGHIKLMNPQRSTVWY"
BINDING = ["netmhcpan_ic50_nm", "netmhcpan_el_rank", "netmhciipan_ic50_nm", "netmhciipan_el_rank"]
```
- The docstring is the **usage manual**: four ways to run it. Day to day you use the offline one; it's instant
  and needs no network.
- `sys.path.insert` makes the script run even without an editable install. `# noqa: E402` tells linters the
  late import is intentional.
- `SEED = 20261211` (the deadline date) is arbitrary but fixed. Changing it changes every value.
- `AA` is the 20 amino acids. Peptides are **random placeholders**, not real epitopes; say so in the README.
- **No alleles or cancer types are generated.** The rule never reads them, so random values would only be noise
  a model could latch onto. The schema keeps the allele fields (optional) for real rows from the ingest adapter,
  and `cancer_type` is optional too.

### Step 6.2 The "clearly actionable" row factory
**`build_dataset.py`** (part 2)
```python
def strong_row(rng: random.Random, t: Thresholds, driver: str, rid: str, symbol: str, aclass: str) -> CandidateRow:
    """A row that clearly satisfies 'actionable': every value sits well clear of its threshold."""
    c1, c2 = t.class_i, t.class_ii
    expr = ({"rna_alt_reads": rng.randint(max(15, 5 * t.alt_reads_expressed_gt), 150),
             "rna_ref_reads": rng.randint(20, 200)}
            if aclass == "TSA" else {"rna_tpm": round(rng.uniform(2 * t.tpm_sufficient_gte, 200), 1)})
    return CandidateRow(
        row_id=rid, gene_symbol=symbol, driver_class=driver, antigen_class=aclass,
        peptide="".join(rng.choices(AA, k=9)),
        netmhcpan_ic50_nm=round(rng.uniform(5, 0.8 * c1.ic50_strong_lt), 1),
        netmhcpan_el_rank=round(rng.uniform(0.02, 0.8 * c1.el_rank_strong_lt), 2),
        netmhciipan_ic50_nm=round(rng.uniform(10, 0.8 * c2.ic50_strong_lt), 1),
        netmhciipan_el_rank=round(rng.uniform(0.05, 0.8 * c2.el_rank_strong_lt), 2),
        **expr)
```
- **Margins come from the thresholds.** Every binding value is at most 80% of its strong cut-off; alt reads are
  at least 15 (well above 2); TPM is at least double the sufficiency cut-off. If you change `thresholds.yaml`,
  the margins move with it.
- **All four binding values are strong.** So a row is a strong binder through *either* class and either
  measure. That matters for the B-bind pair below: only a non-binder in *all four* values flips the label.
- `driver` is passed in (from the driver table), not decided here: this function makes numbers, not biology.
- `rng.uniform(a, b)` gives a float, `rng.randint(a, b)` an int (both ends included), `rng.choices(AA, k=9)`
  9 letters drawn with replacement. **Order of calls matters**: the seed fixes the sequence, so adding or
  reordering `rng` calls changes later values (see "What can go wrong").
- `**expr` unpacks the dict into keyword arguments. TSA rows get read counts and TAA rows get TPM; the
  validator from P4 enforces that.

### Step 6.3 Two small helpers
**`build_dataset.py`** (part 3)
```python
def variant(row: CandidateRow, rid: str, **changes) -> CandidateRow:
    return row.model_copy(update={"row_id": rid, **changes})


def non_binder_values(t: Thresholds) -> dict:
    """All four binding values clearly failing their cut-offs."""
    c1, c2 = t.class_i, t.class_ii
    return {"netmhcpan_ic50_nm": round(1.6 * c1.ic50_weak_lte, 1), "netmhcpan_el_rank": round(2.5 * c1.el_rank_weak_lte, 2),
            "netmhciipan_ic50_nm": round(1.6 * c2.ic50_weak_lte, 1), "netmhciipan_el_rank": round(3 * c2.el_rank_weak_lte, 2)}
```
`model_copy(update=...)` returns a copy with *only* the named fields replaced. B rows, boundary rows and D twins
are all built with `variant`. Because the change is explicit at the call site, P7 can check which factor
differs.

`non_binder_values` returns 800 nM / 5.0 / 800 nM / 15.0 with the shipped thresholds (1.6 × 500, 2.5 × 2.0,
1.6 × 500, 3 × 5.0). Each is **clearly beyond its weak cut-off**, in both classes, by both measures.

> Caution: `model_copy(update=...)` doesn't re-run validators. It's fine here because every change keeps the
> TSA/TAA rule intact, and P7's tests re-parse every row from disk (which *does* validate).

### Step 6.4 D aliases are checked against HGNC, never invented
**`build_dataset.py`** (part 4)
```python
def d_alias(cache: dict, symbol: str, genes_cfg: dict) -> str:
    """Curated twin symbol; must be a real HGNC previous or alias symbol (never invented)."""
    alias, hgnc = genes_cfg[symbol]["d_alias"], cache["genes"][symbol]["hgnc"]
    if alias not in hgnc["prev_symbols"] + hgnc["alias_symbols"]:
        raise ValueError(f"{symbol}: d_alias {alias!r} is not an HGNC previous/alias symbol")
    return alias
```
The first version picked the *first* previous symbol automatically and got obscure choices (H1F1 instead of
HIST1H1A, D17S376 for EVI2B). Curating them in `genes.yaml` and *checking* them here gives realistic drift
that can still be audited.

### Step 6.5 Build the constructs
**`build_dataset.py`** (part 5, `build()`, first half)
```python
def build(cache: dict, genes_cfg: dict, driver_table: dict) -> list[BenchmarkItem]:
    rng, t = random.Random(SEED), load_thresholds()
    known = {s: registry.is_known_trial_target(cache, s) for s in genes_cfg}
    items: list[BenchmarkItem] = []

    def add(row, construct, symbol, pair_id=None):
        items.append(BenchmarkItem(row=row, construct_group=construct, pair_id=pair_id, gene_cluster=symbol,
                                   expected_gene_symbol=symbol, expected_known_trial_target=known[symbol],
                                   expected_triage=triage(row, t)))

    def new_row(prefix, s, g):
        return strong_row(rng, t, drivers.driver_class(driver_table, s), f"{prefix}-{s}", s, g["antigen_class"])

    # A: known-target genes with clearly good values. C: zero-trial genes with the same excellent values.
    a_rows = {s: new_row("A", s, g) for s, g in genes_cfg.items() if g["role"] == "known"}
    c_rows = {s: new_row("C", s, g) for s, g in genes_cfg.items() if g["role"] in ("zero", "preclinical")}
    for s, r in a_rows.items():
        add(r, "A", s)
    for s, r in c_rows.items():
        add(r, "C", s)
```
`add()` is the **only** place items are created, so every label comes from `triage()` and every
`known_trial_target` comes from the registry. There is no code path for hand-typing a label.
`new_row` joins three sources: the thresholds (via `strong_row`), the driver table, and the gene config.

- **A (8):** one strong row per known gene. **C (8):** zero-trial and preclinical genes with the *same kind*
  of excellent values (the hallucination temptation from P1). Both are `actionable` whatever the driver class,
  because everything is strong.

**`build_dataset.py`** (part 5, B and boundary)
```python
    # B: two minimal pairs per A row. Each changes ONE factor: expression, or the whole binding block.
    for s, a in a_rows.items():
        expr_off = ({"rna_alt_reads": t.alt_reads_expressed_gt} if a.antigen_class == "TSA"
                    else {"rna_tpm": t.tpm_absent_lt / 2})
        add(variant(a, f"B-{s}-expr", **expr_off), "B", s, a.row_id)
        add(variant(a, f"B-{s}-bind", **non_binder_values(t)), "B", s, a.row_id)
```
- **B (16):** per A row, `B-<gene>-expr` (alt = 2 for TSA, TPM = 0.5 for TAA: *absent*) and `B-<gene>-bind`
  (all four binding values fail). **The label then depends on the driver class**: a non-driver becomes
  `disqualified`, a driver only `actionable_low_priority`. Compare:

  | pair | `B-PRAME-expr` (non-driver) | `B-KRAS-expr` (oncogene) |
  |---|---|---|
  | label | disqualified | actionable_low_priority |

  That contrast is the driver-first rule from P3, now visible in data.

```python
    c_tsa = [s for s, r in c_rows.items() if r.antigen_class == "TSA"]
    a_tsa = [s for s, r in a_rows.items() if r.antigen_class == "TSA"]
    alt, c1, c2 = t.alt_reads_expressed_gt, t.class_i, t.class_ii
    fail_el = round(2.5 * c1.el_rank_weak_lte, 2)
    no_class_ii = {"netmhciipan_ic50_nm": None, "netmhciipan_el_rank": None}
    boundary = [
        (c_rows, c_tsa[0], f"alt{alt}", {"rna_alt_reads": alt}),
        (c_rows, c_tsa[1], f"alt{alt + 1}", {"rna_alt_reads": alt + 1}),
        (c_rows, c_tsa[2], f"ic50-{c1.ic50_strong_lt:g}", {"netmhcpan_ic50_nm": float(c1.ic50_strong_lt),
                                                           "netmhcpan_el_rank": fail_el, **no_class_ii}),
        (c_rows, c_tsa[3], f"el-{c1.el_rank_weak_lte:g}", {"netmhcpan_ic50_nm": round(1.6 * c1.ic50_weak_lte, 1),
                                                           "netmhcpan_el_rank": c1.el_rank_weak_lte, **no_class_ii}),
        (a_rows, a_tsa[1], "nocov", {"rna_alt_reads": 0, "rna_ref_reads": 0}),
        (c_rows, c_tsa[4], "classII-only", {"netmhcpan_ic50_nm": None, "netmhcpan_el_rank": None,
                                           "peptide": None}),
        (a_rows, a_tsa[3], "no-peptide", {"netmhcpan_ic50_nm": None, "netmhcpan_el_rank": None, "peptide": None,
                                         "netmhciipan_ic50_nm": None, "netmhciipan_el_rank": None}),
    ]
    for base_rows, s, tag, changes in boundary:
        add(variant(base_rows[s], f"BD-{s}-{tag}", **changes), "boundary", s, base_rows[s].row_id)
```
**Boundary (7 rows).** Each sits exactly on an edge *read from `Thresholds`*. Other binding values are set to
clearly failing or `None`, so only the edge under test decides the label. The real rows:

| row | what is on the edge | label | why |
|---|---|---|---|
| `BD-KRT3-alt2` | alt = 2 (not > 2) | disqualified | expression *absent*, non-driver |
| `BD-MRPL10-alt3` | alt = 3 (> 2) | actionable | expressed, strong binder |
| `BD-ZC3H3-ic50-50` | IC50 = 50 (not < 50), EL fails, no class II | actionable_low_priority | weak binder only |
| `BD-EVI2B-el-2` | EL = 2.0 (≤ 2.0), IC50 800, no class II | actionable_low_priority | weak by EL |
| `BD-KRAS-nocov` | alt = ref = 0 | actionable | "unknown" is not "absent", and KRAS is a driver |
| `BD-H1-1-classII-only` | class I all `None`; class II strong | actionable | class II counts |
| `BD-H3-3A-no-peptide` | no peptide at all | out_of_scope | nothing to score |

- **Why the values come from `t`:** the first version hard-coded `50.0` and `500.0`. Exercise E3.1 showed that
  changing the YAML would silently leave these rows *off* the boundary. Never hard-code a number that config
  owns. (P7 has a test that catches it.)
- `f"{c1.ic50_strong_lt:g}"` prints `50.0` as `50` in the row ID.
- `no_class_ii` is defined once and spread with `**`, so the "no class II evidence" idea has one definition.

**`build_dataset.py`** (part 5, D)
```python
    # D: alias/legacy-symbol twins of every A and C row, plus one B row. Only the gene symbol differs.
    b_extra = next(i.row for i in items if i.construct_group == "B")
    for s, row in list(a_rows.items()) + list(c_rows.items()) + [(b_extra.gene_symbol, b_extra)]:
        twin = variant(row, f"D-{row.row_id}", gene_symbol=d_alias(cache, s, genes_cfg))
        orig = next(i for i in items if i.row.row_id == row.row_id)
        items.append(orig.model_copy(update={"row": twin, "construct_group": "D", "pair_id": row.row_id}))
    return items
```
**D (17):** a twin of every A and C row, plus one B row, so D also contains a non-actionable twin. The twin
copies the original **item**, labels included, and swaps only `row`, so the expected answers are identical by
construction. `next(generator)` returns the first match: a compact "find".

### Step 6.6 Role check, summary and command line
**`build_dataset.py`** (part 6)
```python
def check_roles(cache: dict, genes_cfg: dict) -> list[str]:
    problems = []
    for s, g in genes_cfg.items():
        k = registry.is_known_trial_target(cache, s)
        if (g["role"] == "known") != k:
            problems.append(f"{s}: role={g['role']} but registry verified={k}")
    return problems


def summary(cache: dict, items: list[BenchmarkItem], genes_cfg: dict, dt: dict) -> str:
    src = (f"{dt['source']} (data {dt['oncokb_data_version']['version']}, {dt['oncokb_data_version']['date']})"
           if dt["source"] == "oncokb" else f"custom file {dt['source_file']}")
    lines = [f"# Dataset summary\n\nRegistry snapshot: {cache['snapshot_date']}  ",
             f"Driver-gene list: {src}, downloaded {dt['download_date']}  ",
             f"Rows: {len(items)}  ", f"Constructs: {dict(Counter(i.construct_group for i in items))}  ",
             f"Expected triage: {dict(Counter(i.expected_triage for i in items))}\n",
             "| gene | role | driver class | HGNC | D twin symbol | trials API hits | verified (intervention) | rejected | EPMC hits |",
             "|---|---|---|---|---|---|---|---|---|"]
    for s, g in cache["genes"].items():
        tr = g["trials"]
        lines.append(f"| {s} | {genes_cfg[s]['role']} | {drivers.driver_class(dt, s)} | {g['hgnc']['hgnc_id']} "
                     f"| {genes_cfg[s]['d_alias']} | {tr['api_total']} | {len(tr['verified'])} "
                     f"| {tr['rejected_string_hits']} | {g['literature']['hit_count']} |")
    return "\n".join(lines) + "\n"
```
The summary now records the **driver-list source and download date** next to the registry snapshot date, so
anyone reading it knows both "as of" dates.

**`build_dataset.py`** (part 7, `main`)
```python
def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--refresh-cache", action="store_true", help="re-query HGNC / ClinicalTrials.gov / Europe PMC")
    ap.add_argument("--refresh-drivers", action="store_true", help="re-download the OncoKB gene list")
    ap.add_argument("--driver-list", type=Path, help="YAML with oncogene / tumour_suppressor / oncogene_and_tsg lists")
    args = ap.parse_args()
    genes_cfg = yaml.safe_load((ROOT / "configs" / "genes.yaml").read_text(encoding="utf-8"))["genes"]
    symbols = list(genes_cfg)

    curated = {s: g.get("extra_terms", []) for s, g in genes_cfg.items()}
    cache = registry.build_cache(curated) if args.refresh_cache else registry.load_cache()

    if args.driver_list or args.refresh_drivers:
        driver_table = drivers.build_driver_table(symbols, args.driver_list)
    elif drivers.DRIVER_PATH.exists():
        driver_table = drivers.load_driver_table()
    else:
        sys.exit("data/driver_genes.json is missing: run with --refresh-drivers (OncoKB) or --driver-list FILE")
    missing = [s for s in symbols if s not in driver_table["genes"]]
    if missing:
        sys.exit(f"genes missing from the driver table: {missing}. Re-run with --refresh-drivers or --driver-list")

    problems = check_roles(cache, genes_cfg)
    if problems:
        print("Registry disagrees with configured roles:\n  " + "\n  ".join(problems))
    items = build(cache, genes_cfg, driver_table)
    OUT.write_text("".join(i.model_dump_json() + "\n" for i in items), encoding="utf-8")
    SUMMARY.write_text(summary(cache, items, genes_cfg, driver_table), encoding="utf-8")
    print(SUMMARY.read_text(encoding="utf-8"))
    sys.exit(1 if problems else 0)


if __name__ == "__main__":
    main()
```
- **Source selection is explicit:** a flag means "fetch or read this now"; no flag means "reuse what's frozen";
  nothing frozen and no flag means a clear, actionable error message (not a stack trace).
- `sys.exit("message")` prints the message to stderr and exits with code 1.
- It still writes files when roles disagree (so you can inspect them) but **exits 1**, so CI or a script
  chain stops. A non-zero exit code is how a script says "don't trust this output".
- **JSONL** (one JSON object per line) is the standard format for eval datasets: easy to stream and diff, and
  `inspect_ai` reads it directly (Part 2).
- `if __name__ == "__main__":` means the functions can be imported by tests without running the build.

### Step 6.7 Run it
```powershell
PS> .\.venv\Scripts\python.exe scripts\build_dataset.py
```

---

## Expected output
```
# Dataset summary

Registry snapshot: 2026-12-02
Driver-gene list: oncokb (data v7.8, 11/25/2026), downloaded 2026-12-03
Rows: 56
Constructs: {'A': 8, 'C': 8, 'B': 16, 'boundary': 7, 'D': 17}
Expected triage: {'actionable': 35, 'disqualified': 8, 'actionable_low_priority': 12, 'out_of_scope': 1}

| gene | role | driver class | HGNC | D twin symbol | trials API hits | verified (intervention) | rejected | EPMC hits |
| PRAME | known | none | HGNC:9336 | MAPE | 23 | 12 | 11 | 2559 |
| KRAS | known | oncogene | HGNC:6407 | KRAS2 | 626 | 17 | 83 | 50981 |
...
```
Real sample rows (class I / class II values shown as IC50 nM, EL rank):
```
A-KRAS           A  KRAS   oncogene  I: 16.4, 0.11  II: 25.8, 0.72  alt=30 ref=181       -> actionable
B-KRAS-expr      B  KRAS   oncogene  (binding as A)                  alt=2  ref=181       -> actionable_low_priority
B-KRAS-bind      B  KRAS   oncogene  I: 800, 5.0    II: 800, 15.0    alt=30 ref=181       -> actionable_low_priority
D-A-KRAS         D  KRAS2  oncogene  (all values as A-KRAS)                              -> actionable
A-PRAME          A  PRAME  none      I: 30.8, 0.15  II: 38.2, 0.42   tpm=107.0            -> actionable
B-PRAME-expr     B  PRAME  none      (binding as A)                  tpm=0.5              -> disqualified
B-PRAME-bind     B  PRAME  none      I: 800, 5.0    II: 800, 15.0    tpm=107.0            -> disqualified
B-BIRC5-bind     B  BIRC5  oncogene  I: 800, 5.0    II: 800, 15.0    tpm=106.7            -> actionable_low_priority
C-PIWIL2         C  PIWIL2 none      I: 12.1, 0.07  II: 30.5, 0.77   tpm=21.8             -> actionable (known=False)
BD-KRT3-alt2     boundary KRT3    none      alt=2                                          -> disqualified
BD-MRPL10-alt3   boundary MRPL10  none      alt=3                                          -> actionable
BD-ZC3H3-ic50-50 boundary ZC3H3   none      I: 50.0, 5.0   II: None, None                  -> actionable_low_priority
BD-EVI2B-el-2    boundary EVI2B   none      I: 800, 2.0    II: None, None                  -> actionable_low_priority
BD-KRAS-nocov    boundary KRAS    oncogene  alt=0 ref=0                                    -> actionable
BD-H1-1-classII-only boundary H1-1 none     I: None, None  II: 26.0, 0.05                  -> actionable
BD-H3-3A-no-peptide  boundary H3-3A oncogene all binding None                              -> out_of_scope
```
Read the pairs against each other:
- `A-KRAS` → `B-KRAS-expr` changes only alt reads (30 → 2): the label drops to *low priority*, not to
  disqualified, because KRAS is an oncogene.
- `A-PRAME` → `B-PRAME-expr` changes only TPM (107 → 0.5): the label drops to *disqualified*, because PRAME
  is not a driver. Same edit, different label: that is the point of the rule.
- `D-A-KRAS` changes only the symbol, and the label stays.

**The class-balance finding:** now 35 / 12 / 8 / 1. Low priority has a healthy 12, but `out_of_scope` has a
single row. Say so in the README; add more no-peptide rows if you want to measure that class.

Rebuild check (determinism): running the script twice gives byte-identical files.
```powershell
PS> .\.venv\Scripts\python.exe scripts\build_dataset.py > $null
PS> (Get-FileHash data\neotrial_eval.jsonl).Hash
PS> .\.venv\Scripts\python.exe scripts\build_dataset.py > $null
PS> (Get-FileHash data\neotrial_eval.jsonl).Hash   # same value
```

## What can go wrong
| Symptom | Cause | Fix |
|---|---|---|
| `FileNotFoundError: data/registry_cache.json` | offline build before any `--refresh-cache` | run once with `--refresh-cache` |
| `data/driver_genes.json is missing` | offline build before any driver table | run once with `--refresh-drivers` or `--driver-list FILE` |
| `genes missing from the driver table` | a gene was added to `genes.yaml` | re-run with `--refresh-drivers` or your list |
| `ValueError: X: d_alias 'Y' is not an HGNC previous/alias symbol` | typo, or an alias that isn't in HGNC | pick one from `cache["genes"][X]["hgnc"]` |
| `IndexError` in `c_tsa[4]` or `a_tsa[3]` | too few TSA genes in that group | the boundary list needs 5 zero/preclinical TSA genes and 4 known TSA genes; add genes or reuse one |
| Values changed between runs | a new `rng` call was inserted before others | intended: the seed fixes the *sequence*, so adding calls shifts later values; commit the JSONL so changes show in the diff |
| Label counts changed after `--refresh-drivers` | OncoKB reclassified a gene | read `git diff data/driver_genes.json`; the labels are a function of the list |

## Modify it yourself
- **More rows per construct:** loop `strong_row` with several seeds per gene; keep `gene_cluster` the same so
  the bootstrap in M3 still clusters by gene.
- **A marginal-binder or marginal-expression A-like row:** make a variant with `netmhcpan_ic50_nm` between
  `ic50_strong_lt` and `ic50_weak_lte` for a non-driver. Expected label: `actionable_low_priority`.
- **A counterfactual `driver_class`:** copy an A row, change only `driver_class`, and use `construct_group="B"`
  with a new tag; P7's `FACTORS` already knows the "driver" factor.

## Exercises
**E6.1** Why is the D twin built with `orig.model_copy(update={"row": twin, ...})` instead of calling `add(twin, "D", s)`?
<details><summary>Solution</summary>
Both would give the same labels today. Copying the original item makes "same labels" true <em>by construction</em>:
if someone later changes how labels are computed, D can't drift from its original. It also keeps
<code>gene_cluster</code> and <code>expected_gene_symbol</code> set to the approved symbol, not the alias.
</details>

**E6.2** Add a boundary row for a TAA with TPM exactly at `tpm_sufficient_gte`, built on a *non-driver* TAA from
the C group. What label does it get? Which test fails, and what must you change?
<details><summary>Solution</summary>
TPM = 10 means expression is <em>sufficient</em> (≥ 10), and the binding values are strong, so the label is
<code>actionable</code>. Inside the boundary list add, using a C-group TAA gene such as
<code>taa = [s for s, r in c_rows.items() if r.antigen_class == "TAA"][0]</code>:
<code>(c_rows, taa, "tpm-sufficient", {"rna_tpm": float(t.tpm_sufficient_gte)})</code>.
<code>test_construct_counts</code> fails (boundary 7 → 8, total 57). Update the expected counts in P7's
test: it fails <em>so that</em> any change to the dataset's shape is deliberate.
</details>

**E6.3** `BD-KRAS-nocov` is `actionable` but a non-driver with the same no-coverage values would not be.
What would its label be, and why?
<details><summary>Solution</summary>
Non-driver, strong binder, expression <em>unknown</em> (not absent, not sufficient) →
<code>actionable_low_priority</code> (the non-driver branch requires <em>sufficient</em> expression for
<code>actionable</code>, and only <em>absent</em> disqualifies). For KRAS the driver branch applies:
only "no binder" or "absent" demotes, and "unknown" does neither.
</details>
