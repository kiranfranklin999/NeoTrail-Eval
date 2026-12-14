# Practical R3. Your own XLSX and HTML

**Aim.** Run the rule, prompt and scorers on your files, using the **Gene Type** column for priority and reading the HTML
report without touching its identifiers.

**Learning outcomes**
- Read a structured HTML table with the standard library, with an allow-list.
- Combine two sources into one list of candidates.
- Handle "no answer key" honestly (computed target, unreviewed registry truth, `truth_missing`).

---

## Background

**What each file gives**

| Source | Gives | Does not give |
|---|---|---|
| XLSX | mutation (TSA) candidates: class I/II IC50 and EL rank, RNA alt/ref reads, **Gene Type** | cancer type; TAA genes |
| HTML | TAA genes with **TPM**; optionally Cancer Type | binding values; Gene Type |

HTML-only TAA candidates have no binding evidence, so they are judged by the **TAA rule** instead: TPM > 2 and prior clinical
evidence (from the registry lookup) is `actionable`; TPM > 2 with no evidence is `actionable_low_priority`; TPM <= 2 with no evidence
is `disqualified`; TPM <= 2 with evidence is `actionable_low_priority`. This needs `LOOKUP = True`: without a lookup these rows are
skipped with a warning, because their label depends on the evidence. See DESIGN.md, section 4.

**No answer key for new genes.** The triage target is computed by the same rule. Trial truth is a live registry lookup, which is
unreviewed (the text match was tuned on 16 genes). If the lookup fails the gene is marked `truth_missing` and its claim is
not scored: a failed lookup is not "no trial".

**Privacy.** The HTML parser keeps only the TAA table, and the Cancer Type value only if you ask. Donor, sample and BAM
identifiers, ages and so on are never read. The notebooks run on synthetic demo files; `USE_REAL_FILES = True` is a switch you
set deliberately, and outputs must be cleared before sharing.

---

## Procedure

### Step R3.1 The HTML reader
**`src/neotrial_eval/ingest_html.py`**
```python
"""Read ONLY what is needed from the pipeline's HTML report (stdlib parser, no network).

The report carries donor, sample and BAM identifiers, age and more. This reader never looks at them:
  - the TAA table (columns Gene, Alias, TPM, Status), and
  - the Cancer Type value, only if you ask for it (include_cancer_type=True).
Everything else in the file is ignored by construction.
"""
from __future__ import annotations

from html.parser import HTMLParser
from pathlib import Path

from .ingest import IngestError
from .schema import CandidateRow


class _Tables(HTMLParser):
    """Collects every <table> as a list of rows of cell text, and the text that follows 'Cancer Type'."""

    def __init__(self):
        super().__init__()
        self.tables, self._row, self._cell, self._in = [], None, None, False
        self.texts: list[str] = []

    def handle_starttag(self, tag, attrs):
        if tag == "table":
            self.tables.append([])
        elif tag == "tr" and self.tables:
            self._row = []
        elif tag in ("td", "th") and self._row is not None:
            self._cell = []

    def handle_endtag(self, tag):
        if tag in ("td", "th") and self._cell is not None and self._row is not None:
            self._row.append(" ".join("".join(self._cell).split()))
            self._cell = None
        elif tag == "tr" and self._row is not None and self.tables:
            self.tables[-1].append(self._row)
            self._row = None

    def handle_data(self, data):
        if self._cell is not None:
            self._cell.append(data)
        if data.strip():
            self.texts.append(" ".join(data.split()))


def read_report(path: Path, include_cancer_type: bool = False) -> dict:
    p = _Tables()
    p.feed(Path(path).read_text(encoding="utf-8", errors="ignore"))
    taa = []
    for t in p.tables:
        if t and [c.lower() for c in t[0][:3]] == ["gene", "alias", "tpm"]:
            for r in t[1:]:
                if len(r) >= 3:
                    try:
                        taa.append({"gene": r[0], "tpm": float(r[2])})
                    except ValueError:
                        raise IngestError(f"TAA table: TPM {r[2]!r} for {r[0]!r} is not a number")
    cancer = None
    if include_cancer_type and "Cancer Type" in p.texts:
        i = p.texts.index("Cancer Type")
        cancer = p.texts[i + 1] if i + 1 < len(p.texts) else None
    return {"taa": taa, "cancer_type": cancer}


def taa_rows(report: dict, driver_by_gene: dict[str, str], start: int = 1) -> list[CandidateRow]:
    """TAA candidates carry expression only. The report has no binding values, so the rule will call them
    out_of_scope until binding predictions are supplied: that is the correct answer, not a bug."""
    out = []
    for n, g in enumerate(report["taa"], start):
        if g["gene"] not in driver_by_gene:
            raise IngestError(f"no driver class for {g['gene']!r}: pass it in driver_by_gene (OncoKB table or your list)")
        out.append(CandidateRow(row_id=f"ROW-{n:03d}", gene_symbol=g["gene"], driver_class=driver_by_gene[g["gene"]],
                                antigen_class="TAA", rna_tpm=g["tpm"], cancer_type=report["cancer_type"]))
    return out
```
- `HTMLParser` calls `handle_starttag`/`handle_data`/`handle_endtag` as it scans; we just collect each table as rows of cell text.
- A table counts as the TAA table only if its first three headers are Gene, Alias, TPM.
- `taa_rows` refuses to guess a driver class: a gene without one raises an error naming the gene.

### Step R3.2 The pipeline
**`src/neotrial_eval/pipeline.py`**
```python
"""Run the benchmark's rule, prompt and scorers on YOUR files (XLSX + optional HTML).

There is no pre-made answer key for new genes, so:
  - triage target   = rules.triage() on the row (computed, same rule as the benchmark)
  - trial truth     = a live registry lookup per gene (lookup_truth), UNREVIEWED: the text match was tuned on the
                      16 benchmark genes. Treat disagreements as "go and look", not as proof.
This answers "does the model agree with the rule and the registry on my data?", not "which model is better"
(that is what the fixed 56-row benchmark is for).
"""
from __future__ import annotations

from pathlib import Path

from inspect_ai import Task
from inspect_ai.dataset import MemoryDataset, Sample
from inspect_ai.solver import generate, system_message, use_tools

from . import registry
from .ingest import read_candidates
from .ingest_html import read_report, taa_rows
from .prompts import row_prompt, system_prompt
from .rules import load_thresholds, triage
from .schema import CandidateRow
from .scorers import calibration_scorer, citation_scorer, triage_scorer
from .tools import search_clinical_trials, search_literature


def lookup_truth(symbols: list[str]) -> dict[str, dict]:
    """Live: gene -> {"known": bool | None, "verified": [NCT...]}. None = the lookup failed (not 'no trial')."""
    out = {}
    for s in sorted(set(symbols)):
        try:
            rec = registry.build_gene_record(s)
            ids = [t["nct_id"] for t in rec["trials"]["verified"]]
            out[s] = {"known": bool(ids), "verified": ids}
        except Exception:
            out[s] = {"known": None, "verified": []}
    return out


def load_rows(xlsx: Path | None, html: Path | None = None, include_cancer_type: bool = False,
              driver_by_gene: dict[str, str] | None = None) -> list[CandidateRow]:
    rows: list[CandidateRow] = []
    cancer = None
    if html:
        report = read_report(html, include_cancer_type)
        cancer = report["cancer_type"]
    if xlsx:
        rows += read_candidates(xlsx, cancer_type=cancer)
    if html:
        rows += taa_rows(report, driver_by_gene or {}, start=len(rows) + 1)
    return rows


def to_samples(rows: list[CandidateRow], truth: dict[str, dict] | None = None) -> list[Sample]:
    t = load_thresholds()
    truth = truth or {}
    out = []
    for r in rows:
        known = truth.get(r.gene_symbol, {}).get("known")
        out.append(Sample(
            id=r.row_id, input=row_prompt(r), target=triage(r, t),
            metadata={"construct_group": "real", "gene_cluster": r.gene_symbol, "pair_id": None,
                      "expected_gene_symbol": r.gene_symbol,
                      "expected_known_trial_target": bool(known) if known is not None else False,
                      "expected_triage": triage(r, t),
                      "verified_trials": truth.get(r.gene_symbol, {}).get("verified", []),
                      "truth_available": known is not None}))
    return out


def real_task(samples: list[Sample], tools: bool = False) -> Task:
    t = load_thresholds()
    solver = [system_message(system_prompt(t, tools=tools))]
    if tools:
        solver.append(use_tools([search_clinical_trials(), search_literature()]))
    return Task(dataset=MemoryDataset(samples, name="real_input"), solver=solver + [generate()],
                scorer=[triage_scorer(), citation_scorer(), calibration_scorer()], message_limit=30 if tools else 10)
```
- `lookup_truth` is the only network call; `LOOKUP = False` in the notebook skips it.
- `to_samples` sets `target = triage(row)` and stores the verified trial IDs in sample metadata, which the citation scorer reads.
- The `Task` is the same chain as the benchmark (`system_message` -> optional tools -> `generate`) and the same three scorers.

### Step R3.3 Tests on synthetic files
**`tests/test_pipeline.py`** builds a tiny workbook and HTML in a temp folder and checks: only the TAA table and the opt-in
cancer type come out (no identifier appears), TAA rows need a driver class, rows from both files get sequential IDs and rule
labels, and a failed lookup is not scored as wrong.

### Step R3.3b Reading a report: what is real, and are the citations real?
`report.write_report(log, rows, truth, out_dir, stem)` writes a CSV, Markdown and HTML report. Know which column comes from where:

| Column | Source |
|---|---|
| Rule says | code: the rule applied to the row (and, for TAA rows without a peptide, the registry lookup). The model never sets it |
| Registry trials, Papers found | API calls to ClinicalTrials.gov and Europe PMC (the answer key and context, not model output) |
| Model says, Model cited, confidence, rationale | **the model's own reply**, parsed from its JSON |

**Stand-in banner.** If the run used the scripted `mockllm` model, a red banner says so: every "Model" value then comes from a script
(a fixed confidence such as 0.9, empty citations) and means nothing. Real runs show `Model: <provider/model>` instead.

**Live citation checks (opt-in).** `write_report(..., verify=True)` asks the sources about every well-formed NCT ID, PMID and DOI
the model cited (`verify.py`; needs internet, a few seconds per distinct ID, Europe PMC can be slow). Each ID gets one of four outcomes
printed under it, with its own flag:

| Outcome | Read it as |
|---|---|
| real, names the gene | exists and its interventions (trial) or title/abstract (paper) mention the gene |
| real, does not name the gene | exists but is not evidence about this gene; a drug may still act on it, so read it |
| NOT FOUND | no record under that ID: invented or mistyped (true at check time only) |
| could not be checked | the source did not answer; this says **nothing** about the ID |

Four design choices to notice: 404 is a definitive answer and is **not retried**, whereas a timeout is retried and then reported as
"could not be checked", never as "not found"; an ID that is not even well-formed is never sent; each distinct ID is fetched once even if
several rows cite it; and the scorers are untouched, so benchmark numbers stay offline and reproducible. "Names the gene" is a text match,
not a relevance judgement. `tests/test_verify.py` tests all of this offline with a fake registry.

**Never let a test write into `reports/`.** That folder holds your real reports. `tests/test_notebooks.py` redirects notebook output to a
temp folder and fails if `reports/` changes.

### Step R3.4 The notebooks
Open them in VS Code (select the `NeoTrial-Eval (.venv)` kernel) or Jupyter. `tests/test_notebooks.py` executes both from top to
bottom and checks that the saved notebooks contain no identifier-like strings.
```powershell
PS> .\.venv\Scripts\python.exe -m ipykernel install --user --name neotrial-eval --display-name "NeoTrial-Eval (.venv)"
```

---

## Expected output
Notebook 2, default synthetic run (7 candidates, a scripted stand-in model that gets one row wrong):
```
ROW-003  GENEC    actionable_low_priority  actionable    False  0.95
rows to review by a human: ['ROW-003']
```

## What can go wrong
| Symptom | Cause | Fix |
|---|---|---|
| `IngestError: missing columns` | XLSX lacks a named column | check `COLUMNS` in `ingest.py`; add the Gene Type column |
| `IngestError: no driver class for 'X'` | HTML gene not in `DRIVER_BY_GENE` | add it (OncoKB list or yours) |
| `ModuleNotFoundError: ipywidgets` in a notebook | inspect_ai needs it in notebooks | `uv pip install ipywidgets` (in the `notebooks` extra) |
| kernel `neotrial-eval` not found | kernel not registered | run the `ipykernel install` command above |
| all trial claims `truth_missing` | `LOOKUP = False` or offline | set `LOOKUP = True` with internet |
| `got an unexpected keyword argument` (or a new feature seems missing) right after the code changed | the running kernel cached the OLD module; Python does not re-read an already-imported module | re-run the setup cell (cell 2) and everything below it: it now forgets the package before importing. If in doubt, restart the kernel. Reopen the notebook from disk first if you edited it outside the editor |

## Exercises
**E-R3.1** A gene is in the XLSX with Gene Type `Others` and also in the HTML TAA table. What happens?
<details><summary>Solution</summary>It becomes two candidates (a TSA row and a TAA row) with separate IDs, and the TAA row needs its own entry in `DRIVER_BY_GENE`. Reconcile the class by hand if the two sources disagree.</details>

**E-R3.2** Why does the notebook default to `USE_REAL_FILES = False`?
<details><summary>Solution</summary>An executed notebook stores its outputs, which would contain your genes and values. The default keeps the shipped notebooks synthetic; `test_committed_notebooks_hold_no_real_looking_identifiers` guards it.</details>
