"""Per-candidate report: actionability, the evidence behind it, and the trial / literature citations.

Inputs are an inspect_ai log (one model run), the candidate rows and the registry lookup (`pipeline.lookup_truth`).
Outputs are a CSV (for spreadsheets), a Markdown file and a self-contained HTML page.

What each citation column means (the report says it too):
  - registry NCT IDs  = trials the registry lookup found for the gene (unreviewed text match: go and look).
  - model NCT IDs     = what the model cited, marked supported / unsupported / malformed against those registry IDs.
                        "unsupported" is NOT proof of fabrication: the trial may exist and be missing from the lookup.
  - papers found      = an unreviewed Europe PMC search per gene (gene AND vaccine / T cell / CAR / TCR / immunotherapy AND cancer).
                        Titles are shown so you can judge relevance: a hit is not proof that the paper is about this gene as a target.
  - PMIDs and DOIs    = what the model cited. They are only marked "in lookup" when they also appear in the papers found;
                        anything else is NOT verified: open the link and read the paper. write_report(..., verify=True)
                        adds a live existence check of every cited NCT ID / PMID / DOI (see verify.py).
A report built with the scripted mockllm model carries a red "SCRIPTED STAND-IN" banner: its model columns mean nothing.
Real reports hold your data: write them under `reports/` (git-ignored), never into a committed folder.
"""
from __future__ import annotations

import csv
import html
import re
from pathlib import Path

from .schema import CandidateRow, parse_model_output

NCT = re.compile(r"NCT\d{8}")
PMID = re.compile(r"\d{1,9}")
DOI = re.compile(r"10\.\d{4,9}/\S+")

CAVEATS = (
    "Registry NCT IDs come from a live ClinicalTrials.gov text match that has not been reviewed by a person: check them. "
    "A trial marked '(drug)' is in the list because a drug in it acts on the gene according to ChEMBL (drug-directed evidence only). "
    "A trial that names the gene only in its title or summary ('possible') is shown apart: it may be a drug-code trial of that target or only a biomarker mention. "
    "'No trial found' is not proof that no trial exists. 'Unsupported' means the model's NCT ID was not among the registry IDs; "
    "it is not proof the ID is invented. Papers found come from an unreviewed Europe PMC text search: read the titles before relying on them. PMIDs and DOIs the model cited are marked 'in lookup' only if they appear in that search; otherwise they are not verified."
)


def _evidence(r: CandidateRow) -> str:
    bits = []
    if r.antigen_class == "TAA" and r.rna_tpm is not None:
        bits.append(f"TPM {r.rna_tpm:g}")
    if r.rna_alt_reads is not None:
        bits.append(f"RNA alt/ref {r.rna_alt_reads}/{r.rna_ref_reads}")
    if r.netmhcpan_ic50_nm is not None or r.netmhcpan_el_rank is not None:
        bits.append(f"class I IC50 {r.netmhcpan_ic50_nm} nM, EL {r.netmhcpan_el_rank}%")
    if r.netmhciipan_ic50_nm is not None or r.netmhciipan_el_rank is not None:
        bits.append(f"class II IC50 {r.netmhciipan_ic50_nm} nM, EL {r.netmhciipan_el_rank}%")
    return "; ".join(bits) or "no binding or expression values"


def build_records(log, rows: list[CandidateRow], truth: dict[str, dict], checks: dict | None = None) -> list[dict]:
    """checks = verify.verify_citations(...) output (live existence checks), or None when they were not run."""
    by_id = {r.row_id: r for r in rows}
    model = getattr(getattr(log, "eval", None), "model", None)
    out = []
    for s in log.samples:
        r = by_id[s.id]
        t = truth.get(r.gene_symbol, {})
        chk = (checks or {}).get(s.id, {})
        registry = list(t.get("verified", []))
        via_drug = [i for i in t.get("via_drug", []) if i in registry]         # in the list because a drug in the trial acts on the gene (ChEMBL)
        possible = [i for i in t.get("possible", []) if i not in registry]       # gene named only in the trial's title/summary
        parsed = parse_model_output(s.output.completion if s.output else "")
        rec = {"model": model, "paper_checks": chk.get("papers", {}),
               "id": s.id, "gene": r.gene_symbol, "antigen": r.antigen_class, "driver": r.driver_class,
               "evidence": _evidence(r), "rule_label": str(s.target), "registry_known": t.get("known"),
               "registry_ncts": registry, "registry_via_drug": via_drug, "registry_possible": possible, "key_note": t.get("key_note", ""), "papers": list(t.get("papers", [])), "paper_hits": t.get("paper_hits", 0), "parse_ok": parsed.ok, "model_label": None, "agree": False,
               "triage_conf": None, "model_claim": None, "claim_conf": None, "cited": [], "pmids": [], "dois": [],
               "bad_refs": [], "rationale": "", "flags": [],
               "approved": t.get("approved_symbol"), "resolved_from": t.get("resolved_from")}
        if parsed.ok:
            o = parsed.output
            rec.update(model_label=o.triage_decision, agree=o.triage_decision == str(s.target),
                       triage_conf=o.triage_confidence, model_claim=o.known_trial_target, claim_conf=o.trial_claim_confidence,
                       rationale=o.rationale)
            for tr in o.supporting_trials:
                i = tr.nct_id.strip().upper()
                status = ("malformed" if not NCT.fullmatch(i) else "supported" if i in registry
                          else "possible" if i in possible else "unsupported")
                live = chk.get("trials", {}).get(i)
                if live and live.get("state") == "found" and i in via_drug:       # in the list by drug mechanism: do not say "interventions do not name this gene"
                    live = {**live, "names_gene": True, "via": "drug"}
                rec["cited"].append({"id": i, "status": status, "relevance": tr.relevance, "live": live})
            for lit in o.supporting_literature:
                if lit.pmid:
                    (rec["pmids"] if PMID.fullmatch(lit.pmid.strip()) else rec["bad_refs"]).append(lit.pmid.strip())
                if lit.doi:
                    (rec["dois"] if DOI.fullmatch(lit.doi.strip()) else rec["bad_refs"]).append(lit.doi.strip())
        else:
            rec["flags"].append(f"reply could not be parsed ({parsed.error})")
        if parsed.ok and not rec["agree"]:
            rec["flags"].append("model and rule disagree")
        note = t.get("key_note", "")
        if t.get("known") is None:
            rec["flags"].append({"ambiguous": "registry answer ambiguous (the gene is named only in trial titles or summaries, not in "
                                              "interventions): trial claim not scored; read those trials and adjudicate",
                                 "incomplete": "registry lookup incomplete (more hits than were scanned): trial claim not scored"}.get(
                note, "registry lookup missing: trial claim not scored"))
        elif parsed.ok and rec["model_claim"] is not None and rec["model_claim"] != t["known"]:
            rec["flags"].append("model's trial claim differs from the registry")
        unresolved = False
        for c in rec["cited"]:
            live = c["live"]
            if c["status"] == "supported":
                continue
            if c["status"] == "possible" or _text_only(live):
                rec["flags"].append(f"cites {c['id']}: the gene is named in its title or summary but not its interventions "
                                    "(a drug-code trial, or a biomarker mention): read the trial")
            elif live and live["state"] == "not_found":
                rec["flags"].append(f"cites trial {c['id']}, which does not exist at ClinicalTrials.gov (invented or mistyped)")
            elif live and live["state"] == "found" and live.get("names_gene") is False:
                rec["flags"].append(f"cites {c['id']}: a real trial whose interventions do not name this gene")
            elif live and live["state"] == "found" and live.get("names_gene"):
                pass                                    # real and names the gene: only missing from the registry list
            else:
                unresolved = True                       # malformed, or no live check / the check could not run
        if unresolved:
            rec["flags"].append("cites a trial not in the registry list")
        for key, live in rec["paper_checks"].items():
            if live["state"] == "not_found":
                rec["flags"].append(f"cites {key}, which Europe PMC does not have (invented or mistyped)")
            elif live["state"] == "found" and live.get("names_gene") is False:
                rec["flags"].append(f"cites {key}: a real paper whose title and abstract do not mention this gene")
        if rec["bad_refs"]:
            rec["flags"].append("cites a paper reference that is not a valid PMID or DOI")
        out.append(rec)
    return out


# ---------------------------------------------------------------- CSV / Markdown
def _join(xs) -> str:
    return "; ".join(xs)


def _approved_note(r: dict) -> str:
    """'RADX (retired symbol)' when the gene in the file was not an approved HGNC symbol; '' when nothing to say."""
    if r.get("resolved_from") and r.get("approved") and r["approved"] != r["gene"]:
        return f"{r['approved']} ({'retired' if r['resolved_from'] == 'prev_symbol' else 'alias'} symbol)"
    return ""


LIVE_CAVEAT = (
    "Live checks ask ClinicalTrials.gov and Europe PMC about every ID the model cited. 'Names this gene' is a text match, not a judgement "
    "of relevance. 'Not found' is true at the time of the check only (a typo gives the same answer as an invented ID). "
    "'Could not be checked' means the source did not answer: it says nothing about the ID."
)
STANDIN_WARNING = (
    "SCRIPTED STAND-IN: this report was built with a scripted stand-in model, not a real one. Every 'Model says' value "
    "(label, confidence, trial claim, citations, rationale) comes from a script and carries no information. "
    "Only the rule labels, registry trials and papers found are real."
)


def _is_standin(model) -> bool:
    return bool(model) and str(model).startswith("mockllm")


def _text_only(live: dict | None) -> bool:
    """A real trial whose title or summary names the gene although its interventions do not."""
    return bool(live) and live["state"] == "found" and live.get("names_gene") is False and bool(live.get("in_text"))


def _live_text(live: dict | None, kind: str) -> str:
    """kind: 'trial' | 'paper'. '' when no live check was run for this ID."""
    if not live:
        return ""
    if live["state"] == "not_found":
        return "NOT FOUND at ClinicalTrials.gov (invented or mistyped)" if kind == "trial" else "NOT FOUND in Europe PMC (invented or mistyped)"
    if live["state"] == "unchecked":
        return "could not be checked (the source did not answer)"
    names = live.get("names_gene")
    if kind == "trial" and live.get("via") == "drug":
        return "exists; a drug in it acts on this gene (ChEMBL mechanism): drug-directed evidence, not a vaccine or cell product"
    if kind == "trial" and _text_only(live):
        return "exists; its title or summary names this gene but its interventions do not (a drug-code trial, or a biomarker mention: read it)"
    if kind == "trial":
        return {True: "exists and its interventions name this gene",
                False: "exists, but its interventions do not name this gene (a drug may still act on it: read the trial)",
                None: "exists"}[names]
    return {True: "exists and its title or abstract mentions this gene",
            False: "exists, but its title and abstract do not mention this gene", None: "exists"}[names]


def _live_class(live: dict | None) -> str:
    if not live:
        return ""
    if _text_only(live):
        return ""                                       # neither confirmed nor refuted: a person has to read it
    if live["state"] == "not_found" or (live["state"] == "found" and live.get("names_gene") is False):
        return "unsup"
    return "sup" if live["state"] == "found" and live.get("names_gene") else ""


def _live_short(live: dict | None) -> str:
    if not live:
        return ""
    if live["state"] != "found":
        return "NOT FOUND" if live["state"] == "not_found" else "unchecked"
    if _text_only(live):
        return "exists, gene only in title/summary"
    return {True: "exists, names gene", False: "exists, does not name gene", None: "exists"}[live.get("names_gene")]


def citation_summary(records: list[dict], checked: bool) -> str:
    """One sentence per kind of reference. Without live checks it says plainly that nothing was verified."""
    from collections import Counter
    trials = [c for r in records for c in r["cited"]]
    n_papers = sum(len(r["pmids"]) + len(r["dois"]) for r in records)
    if not checked:
        n = Counter(c["status"] for c in trials)
        return (f"Cited trials: {len(trials)} ({n['supported']} in the registry list, {n['possible']} naming the gene only in title/summary, "
                f"{n['unsupported']} not in either, {n['malformed']} malformed). "
                f"Cited papers: {n_papers}, not verified. Live existence checks were not run.")
    t = Counter()
    for c in trials:
        live = c["live"]
        if c["status"] == "malformed":
            t["malformed"] += 1
        elif c["status"] == "supported":
            t["in the registry list"] += 1
        elif live and live["state"] == "not_found":
            t["NOT FOUND"] += 1
        elif _text_only(live) or c["status"] == "possible":
            t["real, gene only in title/summary"] += 1
        elif live and live["state"] == "found":
            t["real, names the gene (missing from the list)" if live.get("names_gene") else "real, does not name the gene"] += 1
        else:
            t["could not be checked"] += 1
    p = Counter()
    for r in records:
        for live in r["paper_checks"].values():
            p["NOT FOUND" if live["state"] == "not_found" else "could not be checked" if live["state"] == "unchecked"
              else "real, mentions the gene" if live.get("names_gene") else "real, does not mention the gene"] += 1
        if r["bad_refs"]:
            p["malformed"] += len(r["bad_refs"])
    fmt = lambda c: ", ".join(f"{v} {k}" for k, v in c.items()) or "none"
    return f"Live checks. Cited trials: {len(trials)} ({fmt(t)}). Cited papers: {sum(p.values())} ({fmt(p)})."


def _paper_text(x: dict) -> str:
    ident = f"PMID {x['pmid']}" if x.get("pmid") else f"DOI {x.get('doi')}"
    return f"{ident}: {x.get('title', '').strip()}"


def write_csv(records: list[dict], path: Path) -> None:
    cols = ["id", "model", "gene", "approved_symbol", "antigen", "driver", "evidence", "rule_label", "model_label", "agree", "triage_conf",
            "registry_known", "registry_ncts", "registry_via_drug_ncts", "registry_possible_ncts", "key_note", "model_claim", "claim_conf", "cited_trials", "pmids", "dois", "malformed_refs",
            "live_checks", "papers_found", "flags", "rationale"]
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(cols)
        for r in records:
            live = [f"{c['id']}: {_live_text(c['live'], 'trial')}" + (f" - {c['live'].get('title', '')}" if c["live"] and c["live"]["state"] == "found" else "")
                    for c in r["cited"] if c["live"]] + \
                   [f"{k}: {_live_text(v, 'paper')}" + (f" - {v.get('title', '')}" if v["state"] == "found" else "") for k, v in r["paper_checks"].items()]
            w.writerow([r["id"], r["model"], r["gene"], _approved_note(r), r["antigen"], r["driver"], r["evidence"], r["rule_label"], r["model_label"],
                        r["agree"], r["triage_conf"], r["registry_known"], _join(r["registry_ncts"]), _join(r["registry_via_drug"]), _join(r["registry_possible"]), r["key_note"], r["model_claim"],
                        r["claim_conf"], _join(f"{c['id']} ({c['status']})" for c in r["cited"]), _join(r["pmids"]),
                        _join(r["dois"]), _join(r["bad_refs"]), _join(live), _join(_paper_text(x) for x in r["papers"]), _join(r["flags"]), r["rationale"]])


def _header_lines(records: list[dict], checked: bool) -> list[str]:
    """Shared by Markdown and HTML: model name, stand-in warning, citation summary."""
    model = records[0]["model"] if records else None
    out = []
    if _is_standin(model):
        out.append(("warn", STANDIN_WARNING))
    elif model:
        out.append(("info", f"Model: {model}"))
    out.append(("info", citation_summary(records, checked)))
    return out


def to_markdown(records: list[dict], title: str = "NeoTrial-Eval candidate report", checked: bool = False) -> str:
    n_agree = sum(r["agree"] for r in records)
    head = [f"> **{t}**" if kind == "warn" else t for kind, t in _header_lines(records, checked)]
    lines = [f"# {title}", ""] + [h + "\n" for h in head] + [f"{len(records)} candidates; model agrees with the rule on {n_agree}. "
             f"{sum(bool(r['flags']) for r in records)} flagged for a human.", "", f"> {CAVEATS}" + (f" {LIVE_CAVEAT}" if checked else ""), "",
             "| Gene | Rule says | Model says | Agree | Trial found | Registry trials | Model-cited trials | Model PMIDs | Model DOIs | Papers found | Flags |",
             "|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in records:
        lines.append("| " + " | ".join([
            f"{r['gene']} ({r['id']})", r["rule_label"], str(r["model_label"]), "yes" if r["agree"] else "NO",
            {True: "yes", False: "no", None: "lookup failed"}[r["registry_known"]],
            _join(r["registry_ncts"][:5]) + (f" (+{len(r['registry_ncts']) - 5})" if len(r["registry_ncts"]) > 5 else ""),
            _join(f"{c['id']} ({c['status']}" + (f"; live: {_live_short(c['live'])}" if c["live"] else "") + ")" for c in r["cited"]),
            _join([p + (f" (live: {_live_short(r['paper_checks'].get('PMID ' + p))})" if r["paper_checks"].get("PMID " + p) else "") for p in r["pmids"]]
                  + [f"{b} (malformed)" for b in r["bad_refs"]]),
            _join([d + (f" (live: {_live_short(r['paper_checks'].get('DOI ' + d))})" if r["paper_checks"].get("DOI " + d) else "") for d in r["dois"]]),
            f"{len(r['papers'])} of {r['paper_hits']} hits: " + " / ".join((x.get("pmid") and "PMID " + x["pmid"] or "DOI " + str(x.get("doi"))) for x in r["papers"][:5]),
            _join(r["flags"])]) + " |")
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------- HTML (links are built only from validated IDs)
_E = html.escape
_CSS = """body{font-family:system-ui,sans-serif;margin:24px;color:#222}table{border-collapse:collapse;width:100%}
th,td{border:1px solid #ccc;padding:6px 8px;vertical-align:top;font-size:13px}th{background:#f3f3f3;text-align:left}
.b{display:inline-block;padding:1px 8px;border-radius:10px;font-size:12px;color:#fff}
.actionable{background:#2e7d32}.actionable_low_priority{background:#b8860b}.disqualified{background:#b00020}.out_of_scope{background:#607d8b}
.none{background:#999}.flag{color:#b00020}.ok{color:#2e7d32}.cav{background:#fff8e1;border:1px solid #e6c200;padding:8px;margin:12px 0}
.sup{color:#2e7d32}.unsup{color:#b00020}.pos{color:#b8860b}small{color:#555}
.warn{background:#fdecea;border:2px solid #b00020;color:#7a0010;padding:10px;margin:12px 0;font-weight:600}
small.sup{color:#2e7d32}small.unsup{color:#b00020}"""


def _badge(label) -> str:
    cls = label if label in ("actionable", "actionable_low_priority", "disqualified", "out_of_scope") else "none"
    return f'<span class="b {cls}">{_E(str(label))}</span>'


def _nct(i: str, status: str | None = None) -> str:
    if not NCT.fullmatch(i):
        return f'<span class="unsup">{_E(i)} (malformed)</span>'
    cls = {"supported": "sup", "unsupported": "unsup", "possible": "pos"}.get(status or "", "")
    suffix = f" ({status})" if status else ""
    return f'<a class="{cls}" href="https://clinicaltrials.gov/study/{i}">{i}</a>{suffix}'


def _live_line(live: dict | None, kind: str) -> str:
    """A small line under a cited ID: what the live check found (empty when no check was run)."""
    if not live:
        return ""
    title = f" &ndash; {_E(live['title'].strip()[:120])}" if live["state"] == "found" and live.get("title") else ""
    return f'<br><small class="{_live_class(live)}">live check: {_E(_live_text(live, kind))}{title}</small>'


def to_html(records: list[dict], title: str = "NeoTrial-Eval candidate report", checked: bool = False) -> str:
    n_agree = sum(r["agree"] for r in records)
    head = "".join(f'<div class="warn">{_E(t)}</div>' if kind == "warn" else f"<p>{_E(t)}</p>" for kind, t in _header_lines(records, checked))
    body = [f"<h1>{_E(title)}</h1>", head,
            f"<p>{len(records)} candidates; model agrees with the rule on {n_agree}; "
            f"{sum(bool(r['flags']) for r in records)} flagged for a human.</p>",
            f'<div class="cav">{_E(CAVEATS + (" " + LIVE_CAVEAT if checked else ""))}</div>',
            "<table><tr><th>Candidate</th><th>Evidence</th><th>Rule says</th><th>Model says</th><th>Trial claim</th>"
            "<th>Trials</th><th>Papers found (Europe PMC)</th><th>Model-cited papers</th><th>Flags / rationale</th></tr>"]
    for r in records:
        reg = {True: "yes", False: "no", None: "lookup failed"}[r["registry_known"]]
        reg_ids = "<br>".join(_nct(i) + (" <small>(drug)</small>" if i in r["registry_via_drug"] else "") for i in r["registry_ncts"][:8]) + (
            f"<br><small>+{len(r['registry_ncts']) - 8} more</small>" if len(r["registry_ncts"]) > 8 else "")
        reg_poss = ("<br><small>name the gene only in title/summary (read them):</small><br>" +
                    "<br>".join(_nct(i, "possible") for i in r["registry_possible"][:5])) if r["registry_possible"] else ""
        cited = "<br>".join(_nct(c["id"], c["status"]) + _live_line(c["live"], "trial") for c in r["cited"]) or "<small>none cited</small>"
        found = {x["pmid"] for x in r["papers"] if x.get("pmid")} | {x["doi"].lower() for x in r["papers"] if x.get("doi")}
        lit = "<br>".join([f'PMID <a href="https://pubmed.ncbi.nlm.nih.gov/{p}/">{p}</a>' + (" (in lookup)" if p in found else "") +
                           _live_line(r["paper_checks"].get(f"PMID {p}"), "paper") for p in r["pmids"]] +
                          [f'DOI <a href="https://doi.org/{_E(d, quote=True)}">{_E(d)}</a>' + (" (in lookup)" if d.lower() in found else "") +
                           _live_line(r["paper_checks"].get(f"DOI {d}"), "paper") for d in r["dois"]] +
                          [f'<span class="unsup">{_E(b)} (malformed)</span>' for b in r["bad_refs"]]) or "<small>none cited</small>"
        shown = []
        for x in r["papers"][:6]:
            title = _E((x.get("title") or "").strip()[:140])
            if x.get("pmid") and PMID.fullmatch(str(x["pmid"])):
                shown.append(f'<a href="https://pubmed.ncbi.nlm.nih.gov/{x["pmid"]}/">PMID {x["pmid"]}</a> <small>{title}</small>')
            elif x.get("doi") and DOI.fullmatch(x["doi"]):
                shown.append(f'<a href="https://doi.org/{_E(x["doi"], quote=True)}">DOI {_E(x["doi"])}</a> <small>{title}</small>')
        papers = "<br>".join(shown) + (f'<br><small>{r["paper_hits"]} hits in all; first {len(shown)} shown</small>' if shown else "")             or "<small>none found (or lookup failed)</small>"
        conf = f" ({r['triage_conf']:.2f})" if r["triage_conf"] is not None else ""
        claim = ("abstained" if r["model_claim"] is None else ("yes" if r["model_claim"] else "no")) if r["parse_ok"] else "unparsed"
        flags = "".join(f'<div class="flag">&#9873; {_E(f)}</div>' for f in r["flags"]) or '<span class="ok">no flags</span>'
        body.append(
            f"<tr><td><b>{_E(r['gene'])}</b><br><small>{_E(r['id'])} &middot; {_E(r['antigen'])} &middot; driver: {_E(r['driver'])}"
            f"{'<br>HGNC: ' + _E(_approved_note(r)) if _approved_note(r) else ''}</small></td>"
            f"<td>{_E(r['evidence'])}</td><td>{_badge(r['rule_label'])}</td><td>{_badge(r['model_label'])}{conf}<br>"
            f"{'<span class=ok>agrees</span>' if r['agree'] else '<span class=flag>disagrees</span>'}</td>"
            f"<td>model: {claim}<br>registry: {reg}</td><td><b>Registry</b><br>{reg_ids or '<small>none</small>'}{reg_poss}<br><b>Model cited</b><br>{cited}</td>"
            f"<td>{papers}</td><td>{lit}</td><td>{flags}<small>{_E(r['rationale'])}</small></td></tr>")
    body.append("</table>")
    return f'<!doctype html><html><head><meta charset="utf-8"><title>{_E(title)}</title><style>{_CSS}</style></head><body>{"".join(body)}</body></html>'


def write_report(log, rows: list[CandidateRow], truth: dict[str, dict], out_dir: Path | str = "reports",
                 stem: str = "report", verify: bool = False, fetch=None) -> dict[str, Path]:
    """Write <stem>.csv, <stem>.md and <stem>.html under out_dir (default `reports/`, which is git-ignored).

    verify=True also checks, live, that every NCT ID / PMID / DOI the model cited exists and names the gene
    (see verify.py; needs internet and takes a few seconds per distinct ID). `fetch` is for tests."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    checks = None
    if verify:
        from .verify import live_fetch, verify_citations      # imported here: verify.py imports this module's ID patterns
        checks = verify_citations(log, rows, truth, fetch=fetch or live_fetch)
    recs = build_records(log, rows, truth, checks=checks)
    paths = {"csv": out / f"{stem}.csv", "md": out / f"{stem}.md", "html": out / f"{stem}.html"}
    write_csv(recs, paths["csv"])
    paths["md"].write_text(to_markdown(recs, checked=verify), encoding="utf-8")
    paths["html"].write_text(to_html(recs, checked=verify), encoding="utf-8")
    return paths
