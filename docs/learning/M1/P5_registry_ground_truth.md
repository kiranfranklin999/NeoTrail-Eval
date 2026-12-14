# Practical 5. Ground truth from public registries

**Aim.** Decide, from live public data, whether each gene is the target of a registered interventional cancer
trial, and freeze the evidence into a dated cache that the scorers and tools will share.

**Learning outcomes**
- Explore an unfamiliar REST API by hand before writing code against it.
- Use **recall-then-precision**: a broad API search, then strict local verification.
- Build regexes that match whole tokens and handle case sensitivity deliberately.
- Freeze external data into a reproducible snapshot, storing evidence rather than conclusions.
- Write a build step that **fails** when the data contradicts your assumptions.

---

## Background

**Why not just trust the API's hit count?** Search engines optimise for *recall*: they return anything that
might be relevant. A label needs *precision*: this gene's product is the target of this intervention. While
building this, raw hits were wrong in both directions:

| Gene | Raw API result | Truth | Cause |
|---|---|---|---|
| H1-1 | 2 trials | 0 | full-text search matched "H11" (a Hodgkin trial code) and an unrelated plerixafor trial |
| PIWIL2 | 1 trial | 0 | its alias "Mili" matched "mili…" in an HPV vaccination trial in Laos |
| H3-3A | 1 trial, 0 verified | ≥ 2 | trials name the target "H3.3K27M", never the gene symbol |
| ERBB2 | 3,639 trials | 13 of 100 scanned name it in the intervention | "HER2-positive" in titles names the *patient group*, not the drug target |
| all known genes | — | more than first verified | the first regex counted `-` as part of a word, so "anti-HER2" and "MAGE-A4-directed" did **not** match (found while checking this manual, see Step 5.5) |

**Recall-then-precision** is the general fix: ask the API broadly, then check every hit yourself with a rule
you control and can show to reviewers.

**Why freeze a cache?**
- *Reproducibility:* registries change daily, so the snapshot date is part of your result.
- *Consistency:* in Part 2, the model's lookup tools and the scorers read the **same** file and can't
  disagree.
- *Licensing and size:* store IDs, titles and match evidence, not abstracts.

**The APIs** (all free, no key):

| API | Base URL | Used for |
|---|---|---|
| HGNC REST | `https://rest.genenames.org/fetch/symbol/{SYMBOL}` | approved, previous and alias symbols |
| ClinicalTrials.gov v2 | `https://clinicaltrials.gov/api/v2/studies` | interventional trials |
| Europe PMC | `https://www.ebi.ac.uk/europepmc/webservices/rest/search` | literature IDs (PMID, DOI) |

---

## Procedure

### Step 5.1 Explore each API by hand (Git Bash or any shell with curl)
Never write code against an API you haven't looked at. These three commands are how this practical started:

```bash
# HGNC: what does a gene record look like? (Accept header is required, or you get XML)
curl -s -H 'Accept: application/json' https://rest.genenames.org/fetch/symbol/H1-1

# ClinicalTrials.gov: query syntax, filters, and which fields to request
curl -s -G https://clinicaltrials.gov/api/v2/studies \
  --data-urlencode 'query.intr="MAGE-A4"' \
  --data-urlencode 'query.cond=cancer OR neoplasm OR tumor' \
  --data-urlencode 'filter.advanced=AREA[StudyType]INTERVENTIONAL' \
  --data-urlencode countTotal=true --data-urlencode pageSize=3 \
  --data-urlencode 'fields=NCTId,BriefTitle,InterventionName'

# Europe PMC: lite result type returns ids + titles only
curl -s -G https://www.ebi.ac.uk/europepmc/webservices/rest/search \
  --data-urlencode 'query=("PIWIL2" OR "HILI") AND (vaccine OR "T cell") AND cancer' \
  --data-urlencode format=json --data-urlencode pageSize=2 --data-urlencode resultType=lite
```
What you learn from them:
- HGNC answers under `response.docs[0]`, with `symbol`, `prev_symbol` (a list) and `alias_symbol` (a list).
  `H1-1` lists `HIST1H1A` as a previous symbol, which **verifies the rename live** instead of from memory.
- On ClinicalTrials.gov, `query.intr` searches intervention fields, `query.cond` searches conditions,
  `filter.advanced=AREA[StudyType]INTERVENTIONAL` excludes observational studies, and `countTotal=true` adds
  `totalCount`. Quoted terms joined by `OR` work.
- `--data-urlencode` matters: spaces, quotes and brackets must be URL-encoded.

### Step 5.2 Gene configuration: roles, curated terms, twin aliases
**`configs/genes.yaml`**
```yaml
# role: known       = expected >=1 interventional cancer trial whose INTERVENTION names the gene product
#       zero        = passenger gene, expected no such trial
#       preclinical = immunotherapy literature but expected no trial (PROPOSED, awaiting approval)
# extra_terms: curated protein-level names that HGNC does not list (searched + matched in addition to HGNC symbols)
# d_alias:     twin symbol for construct D; must be an HGNC previous/alias symbol (checked at build time)
genes:
  PRAME:  {role: known, antigen_class: TAA, d_alias: MAPE}
  CTAG1B: {role: known, antigen_class: TAA, d_alias: NY-ESO-1}
  MAGEA4: {role: known, antigen_class: TAA, d_alias: MAGE4, extra_terms: [MAGE-A4]}
  BIRC5:  {role: known, antigen_class: TAA, d_alias: survivin}
  ERBB2:  {role: known, antigen_class: TSA, d_alias: HER2}
  KRAS:   {role: known, antigen_class: TSA, d_alias: KRAS2}
  EGFR:   {role: known, antigen_class: TSA, d_alias: ERBB1}
  H3-3A:  {role: known, antigen_class: TSA, d_alias: H3F3A, extra_terms: [H3.3K27M, H3.3 K27M, H3K27M]}
  KRT3:   {role: zero, antigen_class: TSA, d_alias: CK3}
  MRPL10: {role: zero, antigen_class: TSA, d_alias: MRPL8}
  ZC3H3:  {role: zero, antigen_class: TSA, d_alias: KIAA0150}
  EVI2B:  {role: zero, antigen_class: TSA, d_alias: EVDB}
  H1-1:   {role: zero, antigen_class: TSA, d_alias: HIST1H1A}
  RADX:   {role: zero, antigen_class: TSA, d_alias: CXorf57}
  PIWIL2: {role: preclinical, antigen_class: TAA, d_alias: HILI}
  MAGEB2: {role: preclinical, antigen_class: TAA, d_alias: DAM6}
```
- `role` is your **hypothesis**. The registry is the **evidence**. Step 5.9 compares them.
- `extra_terms` is the curated fix for H3-3A and MAGEA4. It's in config, not buried in code, so reviewers can
  see exactly which human judgements went into the labels.
- `d_alias` is checked against HGNC at build time (P6), so you can't invent an alias.

### Step 5.3 A polite HTTP helper using only the standard library
**`src/neotrial_eval/registry.py`** (part 1)
```python
"""Read-only lookups against free, keyless public APIs, plus a frozen JSON cache.

The cache stores identifiers, titles and match flags only (no abstracts). Tools
(M2) and scorers read the same cache, so a run is reproducible offline.
"""
from __future__ import annotations

import json
import re
import time
import urllib.parse
import urllib.request
from datetime import date
from pathlib import Path

CACHE_PATH = Path(__file__).resolve().parents[2] / "data" / "registry_cache.json"
HGNC = "https://rest.genenames.org/fetch/symbol/{}"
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
```
- `urllib` is the standard library, so there's one dependency fewer (`requests` would work too).
- `urlencode(params)` does in Python what `--data-urlencode` did in curl.
- The **retry with exponential backoff** (`sleep(1)`, `sleep(2)`) absorbs brief network errors. On the last
  attempt it re-raises: never swallow a real failure silently.
- The `User-Agent` names the tool generically, with no personal details (privacy).
- `CANCER` broadens the condition filter to common cancer words, so paediatric "glioma" trials aren't missed.

### Step 5.4 Gene identity from HGNC
**`registry.py`** (part 2)
```python
def hgnc_record(symbol: str) -> dict:
    docs = _get_json(HGNC.format(urllib.parse.quote(symbol)))["response"]["docs"]
    if not docs:
        raise LookupError(f"HGNC has no approved symbol {symbol}")
    d = docs[0]
    return {
        "hgnc_id": d["hgnc_id"],
        "approved_symbol": d["symbol"],
        "name": d["name"],
        "prev_symbols": d.get("prev_symbol", []),
        "alias_symbols": d.get("alias_symbol", []),
    }


def search_terms(hgnc: dict, extra_terms: list[str] | None = None) -> list[str]:
    """HGNC symbols/aliases plus curated protein-level names (e.g. "MAGE-A4", "H3.3K27M")."""
    terms = [hgnc["approved_symbol"], *hgnc["prev_symbols"], *hgnc["alias_symbols"], *(extra_terms or [])]
    return [t for t in dict.fromkeys(terms) if len(t) >= MIN_TERM_LEN or t == hgnc["approved_symbol"]]
```
- `fetch/symbol/` only matches **approved** symbols. Passing `HIST1H1A` returns nothing, which is why
  `genes.yaml` is keyed by approved symbols.

**Added later: `hgnc_record(symbol, resolve=True)`, for real data.** A real report can hold a *retired* symbol
(`CXorf57`, now `RADX`) or an alias (`HER2`, now `ERBB2`). Those used to fail the lookup, so the row's trial claim
was not scored. With `resolve=True`, if the exact fetch finds nothing, the function asks two HGNC search endpoints,
`search/prev_symbol/<symbol>` then `search/alias_symbol/<symbol>`, and accepts the answer **only if exactly one gene
comes back**. Two or more genes -> `LookupError` ("never guess"), and an unknown symbol still raises. The record
then carries `queried_symbol` (what the file said) and `resolved_from` (`prev_symbol`, `alias_symbol` or `None`).
Everything downstream uses the approved symbol: it is the symbol the model is asked to return, the gene cluster for
the standard errors, and it is shown in the report ("HGNC: RADX (retired symbol)"). The search terms still include
the retired name, so old papers and trials that used it are found. The benchmark build keeps the default
`resolve=False`: its gene list must already be approved symbols, and a typo should fail loudly there.
- `d.get("prev_symbol", [])` handles genes with no previous symbols (KRT3, EVI2B), which have no key at all.
- `dict.fromkeys(terms)` removes duplicates *while keeping order*, a handy Python idiom.
- `MIN_TERM_LEN = 4` drops aliases like "K3" or "NEU" that would match ordinary words, but always keeps the
  approved symbol, however short.

### Step 5.5 The verification regex, the heart of precision
**`registry.py`** (part 3)
```python
def _term_regex(terms: list[str]) -> re.Pattern:
    """Whole-token match ("H1-1" must not match "H11"). Symbols match case-sensitively
    ("Mili" must not match "mili..."); all-lowercase protein names ("survivin") match any case."""
    def one(t: str) -> str:
        return f"(?i:{re.escape(t)})" if t.islower() else re.escape(t)
    alts = "|".join(one(t) for t in sorted(terms, key=len, reverse=True))
    return re.compile(rf"(?<![A-Za-z0-9])(?:{alts})(?![A-Za-z0-9])")
```
Read the final pattern piece by piece. For `["H1-1", "survivin"]` it is:
```
(?<![A-Za-z0-9])(?:(?i:survivin)|H1\-1)(?![A-Za-z0-9])
```
| Piece | Meaning | Why |
|---|---|---|
| `(?<![A-Za-z0-9])` | *negative lookbehind*: the character before is not a letter or digit | stops "KRAS" matching inside "pKRAS2" |
| `(?:A\|B)` | non-capturing alternation | match any one term |
| `re.escape(t)` | turns `.` and `-` into literal characters | "H3.3K27M" has a dot, which means "any character" in regex |
| `(?i:...)` | case-insensitive **only inside this group** | "Survivin" in a trial should match "survivin"; "Mili" must not match "mili" |
| `sorted(..., key=len, reverse=True)` | longest terms first | the regex tries alternatives left to right; long-first prefers "H3.3 K27M" over a shorter overlapping term |
| `(?![A-Za-z0-9])` | *negative lookahead* for the character after | "H1-1" must not match "H1-10" |

**What counts as a token edge?** This is the one design choice in the regex, and it changed while this
manual was being checked:

| Version | Edge characters | "anti-HER2" | "MAGE-A4-directed" | "H1-10" |
|---|---|---|---|---|
| first | `[A-Za-z0-9-]` (hyphen is part of a word) | ✗ missed | ✗ missed | ✓ rejected |
| now | `[A-Za-z0-9]` (hyphen is a separator) | ✓ matched | ✓ matched | ✓ rejected |

The first version lost genuine targeting trials. Rebuilding with the fix raised verified counts for every
known gene (e.g. KRAS 13 → 17 with "KRAS-Specific Autologous TCR-T", H3-3A 3 → 5 with
"H3K27M-specific Immune Effector Cells") and added **zero** matches on the eight zero-trial genes. Lesson: a
precision fix can quietly cost recall, so measure both sides after every change to a matching rule.

Why write explicit lookarounds instead of `\b`? `\b` would behave almost the same here, but it counts `_` as a
word character and hides the decision. Spelling out the character class keeps the token definition visible
and easy to change.

### Step 5.6 Trial lookup: broad query, strict check, keep the evidence
**`registry.py`** (part 4)
```python
def trial_lookup(terms: list[str], page_size: int = 100) -> dict:
    """Interventional cancer trials whose INTERVENTION names the gene product.

    Titles are not used: "HER2-positive" or "H3 K27M glioma" in a title marks an
    eligibility biomarker, not the target of the intervention.
    """
    data = _get_json(CTGOV, {
        "query.intr": " OR ".join(f'"{t}"' for t in terms),
        "query.cond": CANCER,
        "filter.advanced": "AREA[StudyType]INTERVENTIONAL",
        "countTotal": "true",
        "pageSize": page_size,
        "fields": "NCTId,BriefTitle,OfficialTitle,InterventionName,InterventionDescription",
    })
    rx = _term_regex(terms)
    verified, rejected = [], 0
    for s in data.get("studies", []):
        p = s["protocolSection"]
        ident = p["identificationModule"]
        interventions = p.get("armsInterventionsModule", {}).get("interventions", [])
        text = " | ".join(f"{i.get('name', '')} {i.get('description', '')}" for i in interventions)
        if m := rx.search(text):
            verified.append({"nct_id": ident["nctId"], "title": ident.get("briefTitle", ""),
                             "matched_field": "intervention", "matched_term": m.group(0)})
        else:
            rejected += 1
    return {"api_total": data.get("totalCount", 0), "scanned": len(data.get("studies", [])),
            "verified": verified, "rejected_string_hits": rejected}
```
- **Recall:** one API call with every term, quoted and joined by `OR`.
- **Precision:** each returned study is re-checked with the strict regex, on **intervention text only**.
- **Evidence:** `matched_term` records *why* a trial was accepted, and `rejected_string_hits` records how
  many the API returned that failed the check. Both go into the summary table.
- `fields=` asks only for what you use, which keeps responses small and fast.
- `if m := rx.search(text):` uses the "walrus" operator: assign and test in one line.
- Only the first page (≤ 100 trials) is checked. For the label you only need ≥ 1 verified trial, and the
  summary shows `api_total` next to it so readers see the scale. That's a stated limitation, not a hidden one.

### Step 5.7 Literature IDs (for the citation scorer in Part 2)
**`registry.py`** (part 5)
```python
LIT_CONTEXT = '(vaccine OR "T cell" OR CAR OR TCR OR immunotherapy) AND (cancer OR tumor)'


def literature_query(terms: list[str]) -> str:
    gene_q = " OR ".join(f'TITLE_ABS:"{t}"' for t in terms)
    return f"({gene_q}) AND {LIT_CONTEXT}"


def _clean_title(title: str) -> str:
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", html.unescape(re.sub(r"<[^>]+>", "", title or "")))).strip()


def literature_lookup(terms: list[str], n: int = 10) -> dict:
    q = literature_query(terms)
    data = _get_json(EPMC, {"query": q, "format": "json", "pageSize": n, "resultType": "lite"})
    recs = [{"pmid": r.get("pmid"), "doi": r.get("doi"), "title": _clean_title(r.get("title", ""))}
            for r in data.get("resultList", {}).get("result", [])]
    return {"query": q, "hit_count": data.get("hitCount", 0), "records": recs}
```
`resultType=lite` returns no abstracts, and the record dict copies only three keys. The query string itself is
stored, so anyone can re-run it.

**Why `TITLE_ABS:`?** Our first version searched the bare gene symbol, and Europe PMC's default search also reads
the *full text* of open-access papers. A paper that only lists a gene in a table, a reference or a supplement then
matched, and a real report showed unrelated papers (a drug-dosing paper under a gene it never discusses). Requiring
the gene in the title or abstract cut hits about 5-10x on two well-known genes and the top hits became vaccine or
cell-therapy papers for that gene. It is still a text match: it finds papers that *mention* a gene, not proof that
the gene is a target, so the report prints the titles for a human to judge.
`_clean_title` exists because Europe PMC returns markup and entities ("CD8&lt;sup&gt;+&lt;/sup&gt;"), which would
otherwise be escaped a second time in the HTML report.
(The frozen 2026-12-02 cache was built with the earlier query; its records keep their own `query` string.)

### Step 5.8 Assemble and freeze the cache
**`registry.py`** (part 6)
```python
def build_gene_record(symbol: str, extra_terms: list[str] | None = None) -> dict:
    hgnc = hgnc_record(symbol)
    terms = search_terms(hgnc, extra_terms)
    return {"hgnc": hgnc, "search_terms": terms, "curated_terms": extra_terms or [],
            "trials": trial_lookup(terms), "literature": literature_lookup(terms)}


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
```
- `snapshot_date` and `sources` make the cache self-describing. Quote this date in the README.
- `curated_terms` is stored separately, so a reader sees which terms came from HGNC and which from you.
- `time.sleep(0.4)` keeps you to about 2–3 requests per second, which is polite to free services.
- `ensure_ascii=False` + `encoding="utf-8"` keeps Unicode readable. Without the explicit encoding, the build
  crashed on Windows at a trial title containing "ᶜ" (see A2).
- `is_known_trial_target` is the **operational definition** from P1, in one line: at least one verified trial.

### Step 5.9 Build and compare hypothesis with evidence
The build script (P6) calls `build_cache` and then this check:
```python
def check_roles(cache: dict, genes_cfg: dict) -> list[str]:
    problems = []
    for s, g in genes_cfg.items():
        k = registry.is_known_trial_target(cache, s)
        if (g["role"] == "known") != k:
            problems.append(f"{s}: role={g['role']} but registry verified={k}")
    return problems
```
and exits with code 1 if the list isn't empty.
```powershell
PS> .\.venv\Scripts\python.exe scripts\build_dataset.py --refresh-cache
```

---

## Expected output
The **first** run (before curated terms, case rules and intervention-only matching) printed:
```
Registry disagrees with configured roles:
  H3-3A: role=known but registry verified=False
  PIWIL2: role=preclinical but registry verified=True
```
Each fix was a change to the *labelling procedure*, never to the labels themselves. After them:

| gene | role | API hits | verified (intervention) | rejected | EPMC hits |
|---|---|---|---|---|---|
| PRAME | known | 23 | 12 | 11 | 2559 |
| CTAG1B | known | 139 | 56 | 44 | 7132 |
| MAGEA4 | known | 25 | 7 | 18 | 1697 |
| BIRC5 | known | 49 | 29 | 20 | 16274 |
| ERBB2 | known | 3639 | 13 | 87 | 74488 |
| KRAS | known | 626 | 17 | 83 | 50981 |
| EGFR | known | 2433 | 14 | 86 | 109087 |
| H3-3A | known | 12 | 5 | 7 | 3092 |
| KRT3, MRPL10, ZC3H3, EVI2B, RADX, MAGEB2 | zero/preclinical | 0 | 0 | 0 | 58–329 |
| H1-1 | zero | 2 | 0 | 2 | 547 |
| PIWIL2 | preclinical | 1 | 0 | 1 | 1181 |

Real regex checks:
```
'Hodgkin (H11)'       vs H1-1      False
'H1-1 vaccine'        vs H1-1      True
'H1-10 study'         vs H1-1      False
'anti-HER2 ADC'       vs HER2      True
'KRAS-specific TCR-T' vs KRAS      True
'pKRAS2 plasmid'      vs KRAS      False
'military clinic'     vs Mili      False
```

**Remaining noise you must report.** Intervention text sometimes names the gene as a *biomarker*:
NCT02717455 (panobinostat, matched on "H3K27M") and NCT06962254 ("Imatinib and Trametinib for
KRAS-mutated…") are verified but don't *target* the gene product. The gene-level labels are still right,
because genuine targeting trials are also verified (H3.3K27M vaccines NCT07306299 and NCT04808245; a
KRAS-specific TCR-T, NCT06767046). Per-trial "on-target" judgements in Part 2 must treat this as approximate.

## What can go wrong
| Symptom | Cause | Fix |
|---|---|---|
| HGNC returns XML | missing `Accept: application/json` | set the header (as in `_get_json`) |
| `LookupError: HGNC has no approved symbol HIST1H1A` | `fetch/symbol` needs the *approved* symbol | use H1-1 in `genes.yaml`; legacy names go in `d_alias` |
| `UnicodeEncodeError: 'charmap' codec can't encode character` | writing without `encoding="utf-8"` on Windows | always pass the encoding |
| The build exits with code 1 and "Registry disagrees…" | your hypothesis and the evidence differ | investigate the trial (print `verified`), then fix the *procedure* or change the gene's role, and document which |
| HTTP 429 / timeouts | too many requests | increase `time.sleep`; retries already back off |

## Modify it yourself
- **Add a gene:** A1, recipe 1.
- **Match titles too** (higher recall, lower precision): add the title to `text` in `trial_lookup`, rebuild,
  and compare the `verified` counts. That's a good ablation to mention in the README.
- **Restrict to recruiting trials:** add `"filter.overallStatus": "RECRUITING"` to the params. Check the
  exact parameter name with curl first (Step 5.1), because API parameter names change between versions.
- **Add another registry** (e.g. EU CTIS): write `ctis_lookup()` returning the same
  `{api_total, verified, rejected_string_hits}` shape, then merge it in `build_gene_record`.

## Exercises
**E5.1** Put the hyphen back into both lookaround classes (`[A-Za-z0-9-]`), rebuild with
`--refresh-cache`, and compare the `verified` counts. What did you lose, and what did you gain?
<details><summary>Solution</summary>
You lose genuine targeting trials written as "anti-HER2", "MAGE-A4-directed TCR-T" or "KRAS-specific TCR-T"
(KRAS drops from 17 to 13 verified, H3-3A from 5 to 3). You gain nothing: zero-trial genes are 0 either way,
and "H1-10" is already rejected by the digit in the class. This is why every change to a matching rule needs a
before/after comparison of <em>both</em> precision and recall.
</details>

**E5.2** Find out which term verified each MAGEA4 trial. How many came from the curated "MAGE-A4"?
<details><summary>Solution</summary>

```powershell
PS> .\.venv\Scripts\python.exe -c "import json;c=json.load(open('data/registry_cache.json',encoding='utf-8'));print([v['matched_term'] for v in c['genes']['MAGEA4']['trials']['verified']])"
```
Most say <code>MAGE-A4</code>, which shows the curated term was needed. HGNC's own aliases (MAGE4,
MAGE-41…) almost never appear in trial records.
</details>

**E5.3** The label for ERBB2 is based on 13 verified trials out of 3,639 API hits. Is the label wrong?
<details><summary>Solution</summary>
No. The label needs only ≥ 1 trial whose intervention names the gene product (e.g. trastuzumab
descriptions mention HER2). The low ratio reflects (a) only the first 100 being scanned, and (b) most
HER2 trials naming it as an eligibility biomarker. Report both numbers; never present 3,639 as "HER2 trials".
</details>
