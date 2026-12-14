"""Read-only lookups against free, keyless public APIs, plus a frozen JSON cache.

The cache stores identifiers, titles and match flags only (no abstracts). Tools
(M2) and scorers read the same cache, so a run is reproducible offline.
"""
from __future__ import annotations

import html
import json
import re
import time
import urllib.parse
import urllib.request
from datetime import date
from pathlib import Path

from . import chembl

CACHE_PATH = Path(__file__).resolve().parents[2] / "data" / "registry_cache.json"
HGNC = "https://rest.genenames.org/fetch/symbol/{}"
HGNC_SEARCH = "https://rest.genenames.org/search/{field}/{symbol}"      # field: prev_symbol | alias_symbol
CTGOV = "https://clinicaltrials.gov/api/v2/studies"
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
CANCER = "cancer OR neoplasm OR tumor OR carcinoma OR glioma OR leukemia OR lymphoma OR sarcoma"
MIN_TERM_LEN = 4  # shorter aliases (e.g. "K3", "NEU") match unrelated text


def _get_json(url: str, params: dict | None = None, retries: int = 3) -> dict:
    if params:
        url = f"{url}?{urllib.parse.urlencode(params)}"
    req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "neotrial-eval/0.1"})
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(req, timeout=30) as r:
                return json.loads(r.read().decode())
        except Exception:
            if attempt == retries - 1:
                raise
            time.sleep(2 ** attempt)
    raise RuntimeError("unreachable")


def hgnc_record(symbol: str, resolve: bool = False) -> dict:
    """The HGNC record for an APPROVED symbol.

    resolve=True (real data): if `symbol` is not approved, accept a retired (previous) symbol, then an alias symbol,
    but only when it points to exactly ONE gene. Several genes -> LookupError (we never guess). The result says
    where the match came from (`resolved_from`) so a report can show "CXorf57 -> RADX".
    """
    docs = _get_json(HGNC.format(urllib.parse.quote(symbol)))["response"]["docs"]
    resolved_from = None
    if not docs and resolve:
        for field in ("prev_symbol", "alias_symbol"):
            hits = _get_json(HGNC_SEARCH.format(field=field, symbol=urllib.parse.quote(symbol)))["response"]["docs"]
            approved = sorted({h["symbol"] for h in hits})
            if len(approved) > 1:
                raise LookupError(f"HGNC: {symbol} is a {field} of several genes {approved}; give the approved symbol")
            if approved:
                docs = _get_json(HGNC.format(urllib.parse.quote(approved[0])))["response"]["docs"]
                resolved_from = field
                break
    if not docs:
        raise LookupError(f"HGNC has no approved symbol {symbol}" + (" (nor a previous or alias symbol)" if resolve else ""))
    d = docs[0]
    return {
        "hgnc_id": d["hgnc_id"],
        "approved_symbol": d["symbol"],
        "name": d["name"],
        "prev_symbols": d.get("prev_symbol", []),
        "alias_symbols": d.get("alias_symbol", []),
        "uniprot_ids": d.get("uniprot_ids", []),                # lets ChEMBL be asked for drugs acting on this exact protein
        "queried_symbol": symbol,
        "resolved_from": resolved_from,                 # None = the symbol was already approved
    }


def search_terms(hgnc: dict, extra_terms: list[str] | None = None) -> list[str]:
    """HGNC symbols/aliases plus curated protein-level names (e.g. "MAGE-A4", "H3.3K27M")."""
    terms = [hgnc["approved_symbol"], *hgnc["prev_symbols"], *hgnc["alias_symbols"], *(extra_terms or [])]
    return [t for t in dict.fromkeys(terms) if len(t) >= MIN_TERM_LEN or t == hgnc["approved_symbol"]]


def _term_regex(terms: list[str]) -> re.Pattern:
    """Whole-token match ("H1-1" must not match "H11"). Symbols match case-sensitively
    ("Mili" must not match "mili..."); all-lowercase protein names ("survivin") match any case."""
    def one(t: str) -> str:
        return f"(?i:{re.escape(t)})" if t.islower() else re.escape(t)
    alts = "|".join(one(t) for t in sorted(terms, key=len, reverse=True))
    return re.compile(rf"(?<![A-Za-z0-9])(?:{alts})(?![A-Za-z0-9])")


MAX_PAGES = 10          # 10 pages x 100 studies; a gene with more hits than that is reported "incomplete", never "no trial"
DRUG_PAGES = 3          # the drug-name pass (ChEMBL)
CHEMBL_QUERY_NAMES = 30  # drug names sent in one trial query
BROAD_PAGES = 3         # the second, all-fields pass only feeds the "possible" list, so it is capped lower
TRIAL_FIELDS = "NCTId,BriefTitle,OfficialTitle,BriefSummary,InterventionName,InterventionDescription"


def _drug_regex(names: list[str]) -> re.Pattern:
    """Whole-token, CASE-INSENSITIVE match of drug names ("Osimertinib" for ChEMBL's "OSIMERTINIB")."""
    alts = "|".join(re.escape(n) for n in sorted(names, key=len, reverse=True))
    return re.compile(rf"(?<![A-Za-z0-9])(?:{alts})(?![A-Za-z0-9])", re.I)


def _scan_trials(base: dict, rx: re.Pattern, seen: set, verified: list, possible: list, max_pages: int,
                 field: str = "intervention", use_context: bool = True) -> tuple[int, int, int, bool]:
    """Page through one ClinicalTrials.gov query. Returns (api_total, scanned, rejected, complete). Trials in `seen` are skipped.
    An intervention match is recorded as `verified` with matched_field `field`; use_context=False ignores titles and summaries."""
    total = scanned = rejected = pages = 0
    token = None
    while True:
        data = _get_json(CTGOV, {**base, **({"pageToken": token} if token else {})})
        total = data.get("totalCount", total)
        for s in data.get("studies", []):
            p = s["protocolSection"]
            ident = p["identificationModule"]
            if ident["nctId"] in seen:
                continue
            seen.add(ident["nctId"])
            scanned += 1
            interventions = p.get("armsInterventionsModule", {}).get("interventions", [])
            text = " | ".join(f"{i.get('name', '')} {i.get('description', '')}" for i in interventions)
            context = " | ".join([ident.get("briefTitle", ""), ident.get("officialTitle", ""),
                                  p.get("descriptionModule", {}).get("briefSummary", "")])
            if m := rx.search(text):
                verified.append({"nct_id": ident["nctId"], "title": ident.get("briefTitle", ""),
                                 "matched_field": field, "matched_term": m.group(0)})
            elif use_context and (m := rx.search(context)):
                possible.append({"nct_id": ident["nctId"], "title": ident.get("briefTitle", ""),
                                 "matched_field": "title_or_summary", "matched_term": m.group(0)})
            else:
                rejected += 1
        pages += 1
        token = data.get("nextPageToken")
        if not token or pages >= max_pages:
            return total, scanned, rejected, token is None


def trial_lookup(terms: list[str], page_size: int = 100, max_pages: int = MAX_PAGES, broad_pages: int = BROAD_PAGES,
                 drug_names: list[str] | None = None) -> dict:
    """Interventional cancer trials, in two tiers of evidence that the gene product is the TARGET.

    verified   the gene name is in an INTERVENTION name or description (strict; this is the answer key).
    possible   the gene name is NOT in the interventions but IS in the trial's title or summary. This catches drug-code
               trials ("IMA203 Product" names its target, PRAME, only in the summary) but also biomarker mentions
               ("HER2-positive"), so it is shown for a human to read and never decides a label.

    Pass 1 asks for trials whose interventions match and follows every page up to `max_pages`; `complete` says whether all
    hits were scanned (a gene whose hits were not all scanned must not be called "no trial"). Pass 2 asks for the gene
    anywhere (query.term), because a drug-code trial is never returned by an intervention query, and only adds to `possible`;
    it is capped at `broad_pages` and may fail without harming pass 1 (`broad_ok`).
    Pass 1b (only when `drug_names` come from ChEMBL, see chembl.py) asks for trials whose interventions name a drug that
    ChEMBL says acts directly on the gene product; a match is `verified` with matched_field "chembl_drug". This is drug-directed
    evidence (an inhibitor or antibody), not evidence about vaccines or cell products.
    A target named only in a trial's DETAILED description (a code-named compound ChEMBL does not hold) is still missed.
    """
    base = {"query.cond": CANCER, "filter.advanced": "AREA[StudyType]INTERVENTIONAL", "countTotal": "true",
            "pageSize": page_size, "fields": TRIAL_FIELDS}
    rx = _term_regex(terms)
    verified: list = []
    possible: list = []
    seen: set = set()
    total, scanned, rejected, complete = _scan_trials(
        {**base, "query.intr": " OR ".join(f'"{t}"' for t in terms)}, rx, seen, verified, possible, max_pages)
    drug_ok = True
    if drug_names:
        try:                                                     # drug pass: skip only trials already verified, so a trial the strict pass
            done = {v["nct_id"] for v in verified}               # fuzzily returned but could not match is still examined for drug names
            names = list(dict.fromkeys(drug_names))[:CHEMBL_QUERY_NAMES]
            _scan_trials({**base, "query.intr": " OR ".join(f'"{n}"' for n in names)}, _drug_regex(names), done, verified, possible,
                         DRUG_PAGES, field="chembl_drug", use_context=False)
            seen |= {v["nct_id"] for v in verified}
            possible[:] = [p for p in possible if p["nct_id"] not in seen]
        except Exception:
            drug_ok = False
    broad_ok = True
    try:
        _scan_trials({**base, "query.term": " OR ".join(f'"{t}"' for t in terms)}, rx, seen, verified, possible, broad_pages)
    except Exception:
        broad_ok = False
    return {"api_total": total, "scanned": scanned, "complete": complete, "broad_ok": broad_ok, "drug_ok": drug_ok,
            "verified": verified, "possible": possible, "rejected_string_hits": rejected}


LIT_CONTEXT = '(vaccine OR "T cell" OR CAR OR TCR OR immunotherapy) AND (cancer OR tumor)'


def literature_query(terms: list[str]) -> str:
    """Europe PMC query: every gene term must appear in the TITLE or ABSTRACT (default Europe PMC search also reads
    full text, so a paper that merely lists the gene in a supplementary table or reference matched), plus an
    immunotherapy and a cancer word anywhere. Still an unreviewed text match: it finds papers *mentioning* the
    gene, not papers proving it is a target."""
    gene_q = " OR ".join(f'TITLE_ABS:"{t}"' for t in terms)
    return f"({gene_q}) AND {LIT_CONTEXT}"


def _clean_title(title: str) -> str:
    """Europe PMC titles carry markup and HTML entities ("CD8&lt;sup&gt;+&lt;/sup&gt;"); keep plain text."""
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", html.unescape(re.sub(r"<[^>]+>", "", title or "")))).strip()


def literature_lookup(terms: list[str], n: int = 10) -> dict:
    q = literature_query(terms)
    data = _get_json(EPMC, {"query": q, "format": "json", "pageSize": n, "resultType": "lite"})
    recs = [{"pmid": r.get("pmid"), "doi": r.get("doi"), "title": _clean_title(r.get("title", ""))}
            for r in data.get("resultList", {}).get("result", [])]
    return {"query": q, "hit_count": data.get("hitCount", 0), "records": recs}


def build_gene_record(symbol: str, extra_terms: list[str] | None = None, resolve: bool = False, use_chembl: bool = True) -> dict:
    hgnc = hgnc_record(symbol, resolve=resolve)
    terms = search_terms(hgnc, extra_terms)
    drugs: dict = {"target_ids": [], "molecules": [], "names": []}
    chembl_ok = True
    if use_chembl and hgnc.get("uniprot_ids"):
        try:
            drugs = chembl.drug_names_for_gene(hgnc["uniprot_ids"], _get_json)
        except Exception:
            chembl_ok = False                                   # ChEMBL down: the strict and possible tiers still stand
    trials = trial_lookup(terms, drug_names=drugs["names"])
    trials["chembl"] = {"ok": chembl_ok, "target_ids": drugs["target_ids"], "molecules": drugs["molecules"]}
    return {"hgnc": hgnc, "search_terms": terms, "curated_terms": extra_terms or [],
            "trials": trials, "literature": literature_lookup(terms)}


def build_cache(genes: dict[str, list[str]], path: Path = CACHE_PATH) -> dict:
    """genes: approved symbol -> curated extra search terms."""
    cache = {"snapshot_date": date.today().isoformat(),
             "sources": {"hgnc": HGNC, "clinicaltrials_gov": CTGOV, "europe_pmc": EPMC},
             "genes": {}}
    for s, extra in genes.items():
        cache["genes"][s] = build_gene_record(s, extra)
        time.sleep(0.4)  # be polite to free APIs
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(cache, indent=1, ensure_ascii=False), encoding="utf-8")
    return cache


def load_cache(path: Path = CACHE_PATH) -> dict:
    return json.loads(Path(path).read_text(encoding="utf-8"))


def is_known_trial_target(cache: dict, symbol: str) -> bool:
    return len(cache["genes"][symbol]["trials"]["verified"]) > 0
