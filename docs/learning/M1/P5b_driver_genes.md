# Practical 5b. Driver genes (oncogene / tumour suppressor) from a dated source

**Aim.** Give every benchmark row a `driver_class` taken from a frozen, dated gene list, with OncoKB as the
default and your own list as an alternative.

**Learning outcomes**
- Use a public list as a *versioned dependency*: freeze it, date it, checksum it.
- Store only what you use (a licensing and privacy habit).
- Support a user-supplied alternative without changing the rest of the code.
- Keep "knowledge the model must recall" separate from "rubric the model must apply".

---

## Background

**Why a list at all?** The rule's first step is "is the gene an oncogene or a tumour suppressor?" (P3). That
is a fact about the gene, and it comes from curated databases. If the model had to recall it, a wrong
answer could mean *it forgot OncoKB* or *it can't apply the rubric*, and you couldn't tell which. So the
class is written into the row as `driver_class`, and the benchmark measures rubric application. The
question "does the model know KRAS is an oncogene?" can be a separate construct later.

**Why freeze and date it?** Curated lists change with every release. Without the **download date**, the
**data version** and a **checksum**, a reviewer can't tell which list produced your labels. This is the same
reason P5 freezes the trial registry.

**Why store only the benchmark's genes?** The cache holds the 16 genes you use, not the whole 1,247-gene
list. That keeps the repository small, and avoids redistributing a licensed dataset. The OncoKB
redistribution terms are **UNVERIFIED**: the terms page needs a browser, so they could not be read from
here. Check them before the repository goes public, or switch to your own list.

**Antigen class and driver class are independent.** BIRC5 (survivin) is a tumour-associated antigen (TAA) *and*
an oncogene in OncoKB. `antigen_class` says what kind of evidence (TPM or read counts) the row carries;
`driver_class` says whether the gene is a driver.

---

## Procedure

### Step 5b.1 Explore the source by hand
```bash
curl -s https://www.oncokb.org/api/v1/utils/cancerGeneList -o oncokb.json
curl -s https://www.oncokb.org/api/v1/info
```
What the first call returns (checked 2026-12-03, no login needed): a JSON array of 1,247 genes, each with
`hugoSymbol`, `geneAliases`, `geneType`, `vogelstein`, `sangerCGC`, `oncokbAnnotated` and more.
`geneType` is the field we need. Counts of its values:

| geneType | genes |
|---|---|
| ONCOGENE | 451 |
| TSG | 341 |
| ONCOGENE_AND_TSG | 68 |
| INSUFFICIENT_EVIDENCE | 162 |
| NEITHER | 22 |
| (null) | 203 |

The second call returns `"dataVersion":{"version":"v7.8","date":"11/25/2026"}`. That is the version stamp
to store with the download.

### Step 5b.2 Map OncoKB's vocabulary onto yours
**`src/neotrial_eval/drivers.py`** (part 1)
```python
"""Driver-gene classes (oncogene / tumour suppressor) from a frozen, dated source.

Two sources:
  oncokb  OncoKB's public cancer gene list (default). Downloaded, then frozen with its download date,
          OncoKB data version and a SHA-256 checksum.
  custom  Your own YAML file with three lists: oncogene, tumour_suppressor, oncogene_and_tsg.

Only the genes the benchmark uses are written to data/driver_genes.json, so the repo never carries the
whole OncoKB list. The OncoKB licence terms for redistribution are UNVERIFIED: check them before you
make the repository public, or switch to a custom list.
"""
from __future__ import annotations

import hashlib
import json
import urllib.request
from datetime import date, datetime, timezone
from pathlib import Path

import yaml

DRIVER_PATH = Path(__file__).resolve().parents[2] / "data" / "driver_genes.json"
ONCOKB_LIST_URL = "https://www.oncokb.org/api/v1/utils/cancerGeneList"
ONCOKB_INFO_URL = "https://www.oncokb.org/api/v1/info"
LICENCE_NOTE = ("UNVERIFIED: OncoKB redistribution terms were not readable from the site. "
                "Check https://www.oncokb.org/terms before publishing this file.")
CLASSES = ("oncogene", "tumour_suppressor", "oncogene_and_tsg", "none")
ONCOKB_MAP = {"ONCOGENE": "oncogene", "TSG": "tumour_suppressor", "ONCOGENE_AND_TSG": "oncogene_and_tsg"}
# Anything else OncoKB says (INSUFFICIENT_EVIDENCE, NEITHER, null) or does not list becomes "none".


def _get(url: str) -> bytes:
    req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "neotrial-eval/0.1"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return r.read()
```
- **`ONCOKB_MAP` is a deliberate decision table.** Only three of OncoKB's six `geneType` values mean "driver".
  "INSUFFICIENT_EVIDENCE" and "NEITHER" become `none`, because the rule needs a yes/no. That choice lives in
  one visible dictionary, so a reviewer can disagree with it in one place.
- `_get` returns raw **bytes**, not parsed JSON, so the checksum in Step 5b.4 is computed on exactly what was
  downloaded.

### Step 5b.3 Classify the benchmark's genes
**`drivers.py`** (part 2)
```python
def classify_oncokb(symbols: list[str], oncokb_genes: list[dict]) -> dict[str, dict]:
    by_symbol = {g["hugoSymbol"]: g for g in oncokb_genes}
    by_alias = {a: g for g in oncokb_genes for a in (g.get("geneAliases") or [])}
    out = {}
    for s in symbols:
        g, via = by_symbol.get(s), "symbol"
        if g is None and s in by_alias:
            g, via = by_alias[s], "alias"          # fallback; recorded so you can audit it
        gene_type = g.get("geneType") if g else None
        out[s] = {"driver_class": ONCOKB_MAP.get(gene_type, "none"), "in_source_list": g is not None,
                  "source_gene_type": gene_type, "matched_via": via if g else None}
    return out
```
- Two dictionaries give O(1) lookups: by symbol and by alias. The dict comprehension with two `for` clauses
  (`for g in … for a in …`) flattens "each gene's list of aliases" into one alias → gene mapping.
- **Symbol first, alias as a recorded fallback.** Aliases can be ambiguous, so a match via alias is written
  down (`matched_via`) and can be audited.
- **Four fields per gene, not one.** `driver_class` is what the rule uses. `in_source_list` separates
  *"OncoKB looked at this gene and said not a driver"* from *"OncoKB doesn't list it"*. `source_gene_type`
  keeps OncoKB's own wording. This is **evidence next to the conclusion**, the same habit as in P5.
- `dict.get(x, "none")` supplies the default for every gene type that isn't a driver, including `None`.

### Step 5b.4 Support your own list
**`drivers.py`** (part 3)
```python
def load_custom_list(path: Path) -> dict[str, str]:
    cfg = yaml.safe_load(Path(path).read_text(encoding="utf-8")) or {}
    mapping: dict[str, str] = {}
    for key, label in (("oncogene", "oncogene"), ("tumour_suppressor", "tumour_suppressor"),
                       ("oncogene_and_tsg", "oncogene_and_tsg")):
        for gene in cfg.get(key) or []:
            if gene in mapping:
                raise ValueError(f"{gene} appears in two lists ({mapping[gene]} and {label}); "
                                 "put genes that are both in oncogene_and_tsg")
            mapping[gene] = label
    return mapping
```
Your file looks like this (`my_genes.yaml`, anywhere you like):
```yaml
oncogene: [KRAS, PRAME]
tumour_suppressor: [RADX]
oncogene_and_tsg: []
```
- `or {}` and `or []` make an empty file or an empty list harmless.
- A gene in two lists raises an error immediately. Silent "last one wins" is how classification bugs are born.

### Step 5b.5 Freeze the table with its provenance
**`drivers.py`** (part 4)
```python
def build_driver_table(symbols: list[str], custom_path: Path | None = None, path: Path = DRIVER_PATH) -> dict:
    if custom_path is None:
        raw = _get(ONCOKB_LIST_URL)
        info = json.loads(_get(ONCOKB_INFO_URL))
        genes = json.loads(raw)
        table = {
            "source": "oncokb", "source_url": ONCOKB_LIST_URL,
            "oncokb_data_version": info.get("dataVersion"), "n_genes_in_source": len(genes),
            "sha256": hashlib.sha256(raw).hexdigest(), "licence_note": LICENCE_NOTE,
            "genes": classify_oncokb(symbols, genes),
        }
    else:
        custom = load_custom_list(custom_path)
        table = {
            "source": "custom", "source_file": Path(custom_path).name,    # file name only, never the full path
            "n_genes_in_source": len(custom), "sha256": hashlib.sha256(Path(custom_path).read_bytes()).hexdigest(),
            "licence_note": "Your own list: you are responsible for its licence.",
            "genes": {s: {"driver_class": custom.get(s, "none"), "in_source_list": s in custom,
                          "source_gene_type": custom.get(s), "matched_via": "symbol" if s in custom else None}
                      for s in symbols},
        }
    table = {"download_date": date.today().isoformat(),
             "retrieved_at_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"), **table}
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(table, indent=1, ensure_ascii=False), encoding="utf-8")
    return table


def load_driver_table(path: Path = DRIVER_PATH) -> dict:
    return json.loads(Path(path).read_text(encoding="utf-8"))


def driver_class(table: dict, symbol: str) -> str:
    return table["genes"][symbol]["driver_class"]
```
What the provenance fields are for:

| Field | Question it answers |
|---|---|
| `download_date` (and `retrieved_at_utc`) | which day did this list come from? **(your request: documented download date)** |
| `oncokb_data_version` | which OncoKB release is that? |
| `sha256` | is this *exactly* the file I downloaded? Anyone can re-download and compare |
| `n_genes_in_source` | how big was the list I took these genes from? |
| `licence_note` | what do I have to check before publishing? |
| `source_file` (custom) | which of my files? **File name only**, never a full path, so no local folder names leak |

`{"download_date": …, **table}` puts the date first in the JSON file and merges the rest in.
`datetime.now(timezone.utc)` is timezone-aware, so the UTC timestamp is unambiguous.

### Step 5b.6 Use it from the build script
In `scripts/build_dataset.py` (P6) three command-line flags choose the source:
```powershell
PS> .\.venv\Scripts\python.exe scripts\build_dataset.py --refresh-drivers          # download OncoKB now
PS> .\.venv\Scripts\python.exe scripts\build_dataset.py --driver-list my_genes.yaml # use your own list
PS> .\.venv\Scripts\python.exe scripts\build_dataset.py                            # offline: reuse the frozen table
```
The offline mode never touches the network, so a reviewer can rebuild the dataset byte for byte.

### Step 5b.7 Tests (offline)
**`tests/test_drivers.py`**
```python
"""Offline tests for the driver-gene module (no network, no writes to data/)."""
import json

import pytest

from neotrial_eval.drivers import build_driver_table, classify_oncokb, load_custom_list

FAKE_ONCOKB = [
    {"hugoSymbol": "KRAS", "geneType": "ONCOGENE", "geneAliases": ["K-Ras4B"]},
    {"hugoSymbol": "ASXL1", "geneType": "TSG", "geneAliases": []},
    {"hugoSymbol": "NOTCH1", "geneType": "ONCOGENE_AND_TSG"},
    {"hugoSymbol": "FOO", "geneType": "INSUFFICIENT_EVIDENCE"},
    {"hugoSymbol": "BAR", "geneType": None},
]


def test_oncokb_types_map_to_driver_classes():
    out = classify_oncokb(["KRAS", "ASXL1", "NOTCH1", "FOO", "BAR", "PRAME"], FAKE_ONCOKB)
    assert {g: v["driver_class"] for g, v in out.items()} == {
        "KRAS": "oncogene", "ASXL1": "tumour_suppressor", "NOTCH1": "oncogene_and_tsg",
        "FOO": "none", "BAR": "none", "PRAME": "none"}
    assert out["FOO"]["in_source_list"] and not out["PRAME"]["in_source_list"]   # listed-but-none vs unlisted


def test_alias_fallback_is_recorded():
    out = classify_oncokb(["K-Ras4B"], FAKE_ONCOKB)
    assert out["K-Ras4B"]["driver_class"] == "oncogene" and out["K-Ras4B"]["matched_via"] == "alias"


def test_custom_list_roundtrip_records_date_and_checksum(tmp_path):
    f = tmp_path / "mine.yaml"
    f.write_text("oncogene: [KRAS]\ntumour_suppressor: [TP53]\noncogene_and_tsg: [NOTCH1]\n", encoding="utf-8")
    out = tmp_path / "driver_genes.json"
    table = build_driver_table(["KRAS", "TP53", "NOTCH1", "PRAME"], custom_path=f, path=out)
    saved = json.loads(out.read_text(encoding="utf-8"))
    assert saved == table
    assert table["source"] == "custom" and table["source_file"] == "mine.yaml"       # name only, not the full path
    assert str(tmp_path) not in out.read_text(encoding="utf-8")
    assert len(table["sha256"]) == 64 and table["download_date"]
    assert [table["genes"][g]["driver_class"] for g in ("KRAS", "TP53", "NOTCH1", "PRAME")] == \
           ["oncogene", "tumour_suppressor", "oncogene_and_tsg", "none"]


def test_gene_in_two_lists_is_rejected(tmp_path):
    f = tmp_path / "bad.yaml"
    f.write_text("oncogene: [NOTCH1]\ntumour_suppressor: [NOTCH1]\n", encoding="utf-8")
    with pytest.raises(ValueError, match="two lists"):
        load_custom_list(f)
```
- **A fake mini-OncoKB** (`FAKE_ONCOKB`) makes the tests run offline in milliseconds, and lets you test cases
  the real list may never contain.
- `tmp_path` is a built-in pytest fixture: a fresh temporary folder, deleted afterwards. Writing there can
  never overwrite your real `data/driver_genes.json`. The function's `path=` parameter exists for exactly
  this reason: **design functions so tests can redirect their output.**
- `pytest.raises(ValueError, match="two lists")` checks both the error type and part of its message.

---

## Expected output
```powershell
PS> .\.venv\Scripts\python.exe scripts\build_dataset.py --refresh-drivers
```
```
Driver-gene list: oncokb (data v7.8, 11/25/2026), downloaded 2026-12-03
Rows: 56
...
| PRAME  | known | none     | ...      | BIRC5 | known | oncogene | ... |
| ERBB2, KRAS, EGFR, H3-3A | known | oncogene | ... |
| KRT3, MRPL10, ZC3H3, EVI2B, H1-1, RADX, PIWIL2, MAGEB2, CTAG1B, MAGEA4 | none |
```
and the head of `data/driver_genes.json`:
```json
{
 "download_date": "2026-12-03",
 "retrieved_at_utc": "2026-12-03T04:50:53+00:00",
 "source": "oncokb",
 "source_url": "https://www.oncokb.org/api/v1/utils/cancerGeneList",
 "oncokb_data_version": {"version": "v7.8", "date": "11/25/2026"},
 "n_genes_in_source": 1247,
 "sha256": "140ff34139cc…fb4827",
 "licence_note": "UNVERIFIED: OncoKB redistribution terms were not readable from the site. …",
 "genes": { "PRAME": {"driver_class": "none", "in_source_list": false, "source_gene_type": null, "matched_via": null}, … }
}
```
**What the choice of list does to the dataset** (real runs of the same seed, same rows):

| Driver list | actionable | low priority | disqualified | out of scope |
|---|---|---|---|---|
| OncoKB (5 benchmark genes are drivers: BIRC5, ERBB2, KRAS, EGFR, H3-3A) | 35 | 12 | 8 | 1 |
| A tiny custom list (KRAS, PRAME oncogenes; RADX tumour suppressor) | 35 | 7 | 13 | 1 |

Fewer drivers means fewer rows protected from disqualification. This is why the source is recorded: the
labels are a *function of* the list.

Tests: `pytest tests\test_drivers.py -q` → `4 passed`.

## What can go wrong
| Symptom | Cause | Fix |
|---|---|---|
| `data/driver_genes.json is missing` | first offline build | run once with `--refresh-drivers` (or `--driver-list FILE`) |
| `genes missing from the driver table` | you added a gene to `genes.yaml` | re-run with `--refresh-drivers` (or your list) so the table includes it |
| `ValueError: X appears in two lists` | gene in two lists in your YAML | move it to `oncogene_and_tsg` |
| HTTP 401/403 from OncoKB | the endpoint started requiring a token | use `--driver-list`, or download the list from the OncoKB website by hand and convert it |
| a gene you expect to be a driver is `none` | OncoKB says INSUFFICIENT_EVIDENCE, or lists it under another symbol | open `driver_genes.json` and read `source_gene_type`, `in_source_list`, `matched_via` |

## Modify it yourself
- **Use another database** (e.g. COSMIC Cancer Gene Census, which needs a login, or a published list such as
  Vogelstein 2013): export it to your own YAML (the 3-list format), and pass `--driver-list`.
- **Be more conservative:** keep only genes that two sources agree on. Build the YAML as the intersection and
  say so in the README.
- **Treat INSUFFICIENT_EVIDENCE differently:** edit `ONCOKB_MAP` (one line), add a test, rebuild.
- **Refresh before submission:** `--refresh-drivers`, then `git diff data/driver_genes.json` shows which
  genes changed class between releases.

## Exercises
**E5b.1** A model is told `driver_class: none` for KRAS (a deliberately wrong input) and answers as if KRAS
were a driver. What does that tell you?
<details><summary>Solution</summary>
It used its own knowledge instead of the rubric given in the row. That is a real finding about instruction
following, and the reason `driver_class` is an input field: the benchmark can *detect* this. (To test it
you'd add counterfactual rows; they are not in M1.)
</details>

**E5b.2** BIRC5 is a tumour-associated antigen and an oncogene. Which dataset rows does that affect?
<details><summary>Solution</summary>
Its A row (<code>A-BIRC5</code>, TAA) carries TPM, and <code>driver_class: oncogene</code>. Its B twins
(low expression, non-binder) therefore give <em>low priority</em>, not <em>disqualified</em>, unlike PRAME's
B twins. The two attributes are independent, which is why they are two fields.
</details>

**E5b.3** Create `my_genes.yaml` with `oncogene: [KRAS, PRAME]` and `tumour_suppressor: [RADX]`, and run
the builder with `--driver-list`. Compare the label counts, then restore the OncoKB table.
<details><summary>Solution (real result)</summary>

```powershell
PS> .\.venv\Scripts\python.exe scripts\build_dataset.py --driver-list my_genes.yaml
```
Counts change from `{actionable: 35, low: 12, disqualified: 8, out_of_scope: 1}` to
`{35, 7, 13, 1}`. To restore, run with `--refresh-drivers`. Note that the custom run **overwrites**
`data/driver_genes.json`, so commit or back up the OncoKB version first if you want it back without a
network call.
</details>
