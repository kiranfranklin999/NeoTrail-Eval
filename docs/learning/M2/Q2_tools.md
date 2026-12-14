# Practical Q2. Read-only tools

**Aim.** Give the model two search tools (ClinicalTrials.gov and Europe PMC) that can only read and that return only
identifiers and titles.

**Learning outcomes**
- Define an inspect_ai `@tool` (docstring becomes the model-visible description).
- Make external calls injectable so tests run offline.
- Return failures as text so the model (and the log) can see them.

---

## Background

The experiment compares a **closed-book** model with a **tool-augmented** one. The tools must be *safe* and
*comparable*:
- **Read-only:** HTTP GET to two public, keyless APIs. No write path exists.
- **Minimal return:** IDs, titles, intervention names. Abstracts are not returned (copyright, and less to inject).
- **No ground-truth leakage:** the tools search the live registries; they do not read `registry_cache.json`
  (the answer key), so the tool arm is a fair test of "can the model find evidence".
- **The registry snapshot is dated** (2026-12-02) while the tools are live: a trial registered later can appear in a
  tool result and not in the answer key. The scorer calls such citations *unsupported*, not *fabricated* (Q3).

---

## Procedure

### Step Q2.1 The tools
**`src/neotrial_eval/tools.py`**
```python
"""Read-only search tools for the tool-augmented arm. Identifiers and titles only: no abstracts, no writes.

Both tools take a `fetch` function so tests (and the offline dry run) can swap the network for a fake.
"""
from __future__ import annotations

import asyncio
from typing import Callable

from inspect_ai.tool import Tool, tool

from . import registry

MAX_RESULTS = 8


def live_fetch(url: str, params: dict) -> dict:
    return registry._get_json(url, params)


def format_trials(data: dict) -> str:
    lines = []
    for s in data.get("studies", [])[:MAX_RESULTS]:
        p = s["protocolSection"]
        names = "; ".join(i.get("name", "") for i in p.get("armsInterventionsModule", {}).get("interventions", []))
        lines.append(f"{p['identificationModule']['nctId']} | {p['identificationModule'].get('briefTitle', '')} | "
                     f"interventions: {names[:200]}")
    return "\n".join(lines) or "No trials found."


def format_literature(data: dict) -> str:
    lines = [f"PMID {r.get('pmid') or '-'} | DOI {r.get('doi') or '-'} | {r.get('title', '')}"
             for r in data.get("resultList", {}).get("result", [])[:MAX_RESULTS]]
    return "\n".join(lines) or "No papers found."


@tool
def search_clinical_trials(fetch: Callable[[str, dict], dict] = live_fetch) -> Tool:
    async def execute(query: str) -> str:
        """Search ClinicalTrials.gov for interventional studies by intervention or target name.

        Args:
            query: Search words, for example a gene or protein name and a therapy type.
        """
        params = {"query.term": query, "filter.advanced": "AREA[StudyType]INTERVENTIONAL", "pageSize": MAX_RESULTS,
                  "fields": "NCTId,BriefTitle,InterventionName"}
        try:
            return format_trials(await asyncio.to_thread(fetch, registry.CTGOV, params))
        except Exception as e:  # a failed lookup is information for the model, not a crash
            return f"ERROR: lookup failed ({type(e).__name__})."
    return execute


@tool
def search_literature(fetch: Callable[[str, dict], dict] = live_fetch) -> Tool:
    async def execute(query: str) -> str:
        """Search Europe PMC (PubMed and preprints) and return PMIDs, DOIs and titles.

        Args:
            query: Search words, for example a gene symbol and a therapy type.
        """
        params = {"query": query, "format": "json", "pageSize": MAX_RESULTS, "resultType": "lite"}
        try:
            return format_literature(await asyncio.to_thread(fetch, registry.EPMC, params))
        except Exception as e:
            return f"ERROR: lookup failed ({type(e).__name__})."
    return execute
```
- `@tool` registers a factory; the **inner `execute`'s docstring** (with `Args:`) is what the model reads. Write it
  like instructions to a colleague.
- `fetch` is a parameter with a live default. Tests pass a fake, so no network is needed (`tests/test_m2.py`).
- `asyncio.to_thread(fetch, ...)` runs the blocking urllib call without freezing the event loop that runs many samples.
- `except Exception` returns `"ERROR: lookup failed (TimeoutError)."` The model can retry or abstain; the failure
  is in the log; the run does not crash.
- `MAX_RESULTS = 8` caps tokens and cost per call.

### Step Q2.2 Try them live (two real calls)
```powershell
PS> .\.venv\Scripts\python.exe -c "import asyncio; from neotrial_eval import tools; print(asyncio.run(tools.search_clinical_trials()('KRAS G12D vaccine')))"
```

---

## Expected output
Real output (checked 2026-12-03; lists shortened):
```
NCT05254184 | KRAS-Targeted Vaccine With Chemoimmunotherapy, Nivolumab and Ipilimumab for Patients With NSCLC | interventions: Pooled Mutant KRAS-Targeted Long Peptide Vaccine ...
NCT05726864 | A Study of ELI-002 7P in Subjects With KRAS/NRAS Mutated Solid Tumors | interventions: ELI-002 7P
PMID 43000508 | DOI 10.1038/s41392-026-03088-3 | Mutant KRAS vaccination for pancreatic cancer interception: the G12D immunogenicity paradox.
```

## What can go wrong
| Symptom | Cause | Fix |
|---|---|---|
| `ERROR: lookup failed (HTTPError)` | rate limit or API outage | the model sees it; re-run later; the run log keeps it |
| tool returns very different results on re-run | live registries change | expected; note the run date in the report |
| the model cites an NCT never returned by a tool | it recalled it | scored by the citation scorer; M3 can also compare against tool results |

## Modify it yourself
- **Restrict to cancer-type context:** do not. The lookups are pan-cancer by design (P8, `test_registry_scope.py`).
- **Use PubMed instead of Europe PMC:** change the URL and `format_literature`; keep the same return fields.
- **Offline tool arm:** pass a `fetch` that reads a frozen file. Useful for exact reproducibility, but it then leaks the snapshot.

## Exercises
**E-Q2.1** Why must the tool return failures as text instead of raising?
<details><summary>Solution</summary>A raised exception would end the sample as an error and hide how the model reacts. As text it becomes part of the transcript: the model can retry, abstain, or (a finding) answer confidently anyway.</details>

**E-Q2.2** Which test shows the tools only issue requests to the two intended APIs?
<details><summary>Solution</summary>`test_tools_use_only_get_requests_to_the_two_public_apis` records the URLs passed to the injected `fetch`.</details>
