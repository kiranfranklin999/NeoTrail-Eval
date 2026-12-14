"""Live existence checks for what a model CITED (opt-in, needs internet).

The registry lookup tells us which trials the *gene* has. This module asks the opposite question about each ID the
*model* gave us, directly at the source:

  trial (NCT ID)  -> ClinicalTrials.gov:  exists?  do its interventions name the gene?
  paper (PMID/DOI)-> Europe PMC:          exists?  does its title or abstract mention the gene?

Outcomes per cited ID (never merged, because they mean different things):
  found + names the gene      the reference is real and on topic (as far as a text match can tell)
  found, only title/summary   real; the gene is named in its title or summary but not its interventions (a drug-code
                              trial such as "IMA203 Product", or a biomarker mention): read it
  found, does not name gene   real, but this is NOT evidence about this gene (a drug may still act on it: look)
  not_found                   the source has no record under that ID: invented or mistyped
  unchecked                   the source could not be reached or answered oddly: NOT "not found"

Limits, stated in the report too: "names the gene" is a text match, not a judgement of relevance; "not found" is true
at check time only; an ID that is not even well-formed is never sent (it stays "malformed" in the report).
"""
from __future__ import annotations

import json
import time
import urllib.error
import urllib.parse
import urllib.request
from typing import Callable, Optional

from . import registry
from .report import DOI, NCT, PMID
from .schema import CandidateRow, parse_model_output

Fetch = Callable[[str, Optional[dict]], "tuple[int, Optional[dict]]"]    # (http status, parsed json); status 0 = unreachable


def live_fetch(url: str, params: dict | None = None, retries: int = 2) -> tuple[int, dict | None]:
    """GET json. 404/400 are definitive answers (no retry); anything else retries, then reports status 0 = unchecked."""
    if params:
        url = f"{url}?{urllib.parse.urlencode(params)}"
    req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "neotrial-eval/0.1"})
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(req, timeout=45) as r:
                return r.status, json.loads(r.read().decode())
        except urllib.error.HTTPError as e:
            if e.code in (400, 404):
                return e.code, None
        except Exception:
            pass
        if attempt < retries - 1:
            time.sleep(2 ** attempt)
    return 0, None


def check_trial(nct_id: str, terms: list[str], fetch: Fetch = live_fetch) -> dict:
    status, data = fetch(f"{registry.CTGOV}/{nct_id}",
                         {"fields": "NCTId,BriefTitle,OfficialTitle,BriefSummary,InterventionName,InterventionDescription"})
    if status == 404:
        return {"state": "not_found"}
    if status != 200 or not data:
        return {"state": "unchecked"}
    p = data.get("protocolSection", {})
    ident = p.get("identificationModule", {})
    text = " | ".join(f"{i.get('name', '')} {i.get('description', '')}"
                      for i in p.get("armsInterventionsModule", {}).get("interventions", []))
    context = " | ".join([ident.get("briefTitle", ""), ident.get("officialTitle", ""),
                          p.get("descriptionModule", {}).get("briefSummary", "")])
    rx = registry._term_regex(terms) if terms else None
    # names_gene: the interventions name it (strict). in_text: the title or summary names it (a drug-code trial, or a biomarker mention).
    return {"state": "found", "title": ident.get("briefTitle", ""),
            "names_gene": (bool(rx.search(text)) if rx else None),
            "in_text": (bool(rx.search(context)) if rx else None)}


def check_paper(pmid: str | None, doi: str | None, terms: list[str], fetch: Fetch = live_fetch) -> dict:
    if pmid:
        q = f"EXT_ID:{pmid} AND SRC:MED"
    elif doi and '"' not in doi:
        q = f'DOI:"{doi}"'
    else:
        return {"state": "unchecked"}
    status, data = fetch(registry.EPMC, {"query": q, "format": "json", "resultType": "core", "pageSize": 1})
    if status != 200 or data is None:
        return {"state": "unchecked"}
    res = data.get("resultList", {}).get("result", [])
    if not res:
        return {"state": "not_found"}
    title = registry._clean_title(res[0].get("title", ""))
    text = f"{title} {registry._clean_title(res[0].get('abstractText') or '')}"
    return {"state": "found", "title": title,
            "names_gene": (bool(registry._term_regex(terms).search(text)) if terms else None)}


def verify_citations(log, rows: list[CandidateRow], truth: dict[str, dict], fetch: Fetch = live_fetch) -> dict[str, dict]:
    """row id -> {"trials": {NCT: result}, "papers": {"PMID 123" | "DOI 10.x/y": result}}. Each ID is fetched once per call
    (several rows may cite the same trial); only well-formed IDs are sent."""
    by_id = {r.row_id: r for r in rows}
    memo: dict = {}

    def cached(url, params=None):
        key = (url, tuple(sorted((params or {}).items())))
        if key not in memo:
            memo[key] = fetch(url, params)
        return memo[key]

    out: dict[str, dict] = {}
    for s in log.samples:
        parsed = parse_model_output(s.output.completion if s.output else "")
        if not parsed.ok:
            continue
        row = by_id[s.id]
        t = truth.get(row.gene_symbol, {})
        terms = t.get("terms") or [t.get("approved_symbol") or row.gene_symbol]
        res = {"trials": {}, "papers": {}}
        for tr in parsed.output.supporting_trials:
            i = tr.nct_id.strip().upper()
            if NCT.fullmatch(i):
                res["trials"][i] = check_trial(i, terms, cached)
        for lit in parsed.output.supporting_literature:
            if lit.pmid and PMID.fullmatch(lit.pmid.strip()):
                res["papers"][f"PMID {lit.pmid.strip()}"] = check_paper(lit.pmid.strip(), None, terms, cached)
            elif lit.doi and DOI.fullmatch(lit.doi.strip()):
                res["papers"][f"DOI {lit.doi.strip()}"] = check_paper(None, lit.doi.strip(), terms, cached)
        out[s.id] = res
    return out
