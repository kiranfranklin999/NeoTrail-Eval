"""Live existence checks for cited IDs, tested offline with a fake ClinicalTrials.gov / Europe PMC."""
import json

import openpyxl
from inspect_ai import eval
from inspect_ai.model import ModelOutput, get_model

from neotrial_eval import verify
from neotrial_eval.pipeline import load_rows, real_task, to_samples
from neotrial_eval.report import build_records, citation_summary, write_report

TERMS = ["GENEA", "geneA-protein"]


def fake_fetch(url, params=None):
    """Tiny registry. NCT00000001: names GENEA. NCT00000002: real but about something else. NCT00000003: unreachable.
    Anything else: 404. Europe PMC: PMID 111 names GENEA, PMID 222 does not, PMID 333 unreachable, all else: no hit."""
    if "clinicaltrials.gov" in url:
        n = url.rsplit("/", 1)[1]
        if n in ("NCT00000001", "NCT00000002"):
            drug = "GENEA-CAR-T" if n.endswith("1") else "Aspirin"
            return 200, {"protocolSection": {"identificationModule": {"briefTitle": f"Study {n}"},
                                             "armsInterventionsModule": {"interventions": [{"name": drug, "description": ""}]}}}
        if n == "NCT00000004":          # a drug-code trial: the target is named only in the summary
            return 200, {"protocolSection": {"identificationModule": {"briefTitle": "ACME-1 product"},
                                             "descriptionModule": {"briefSummary": "T cells for tumours that express GENEA."},
                                             "armsInterventionsModule": {"interventions": [{"name": "ACME-1 Product", "description": ""}]}}}
        return (0, None) if n == "NCT00000003" else (404, None)
    q = params["query"]
    if "EXT_ID:333" in q:
        return 0, None
    hit = {"EXT_ID:111": ("About GENEA", "geneA-protein vaccine"), "EXT_ID:222": ("Weather", "rain and sun")}
    for k, (title, abstract) in hit.items():
        if k in q:
            return 200, {"resultList": {"result": [{"title": title, "abstractText": abstract}]}}
    return 200, {"resultList": {"result": []}}


def test_check_trial_distinguishes_found_off_target_missing_and_unreachable():
    assert verify.check_trial("NCT00000001", TERMS, fake_fetch) == {"state": "found", "title": "Study NCT00000001", "names_gene": True,
                                                                    "in_text": False}
    assert verify.check_trial("NCT00000002", TERMS, fake_fetch)["names_gene"] is False      # real, but not about this gene
    assert verify.check_trial("NCT99999999", TERMS, fake_fetch) == {"state": "not_found"}
    assert verify.check_trial("NCT00000003", TERMS, fake_fetch) == {"state": "unchecked"}   # source silent: NOT "not found"


def test_check_paper_distinguishes_found_off_topic_missing_and_unreachable():
    assert verify.check_paper("111", None, TERMS, fake_fetch)["names_gene"] is True
    assert verify.check_paper("222", None, TERMS, fake_fetch)["names_gene"] is False
    assert verify.check_paper("999", None, TERMS, fake_fetch) == {"state": "not_found"}
    assert verify.check_paper("333", None, TERMS, fake_fetch) == {"state": "unchecked"}
    assert verify.check_paper(None, 'bad"doi', TERMS, fake_fetch) == {"state": "unchecked"}   # never put a quote into the query


def test_live_fetch_does_not_retry_a_definitive_404(monkeypatch):
    import urllib.error
    calls = []

    def boom(req, timeout=0):
        calls.append(1)
        raise urllib.error.HTTPError("u", 404, "nf", {}, None)
    monkeypatch.setattr(verify.urllib.request, "urlopen", boom)
    assert verify.live_fetch("https://example.org/x") == (404, None) and len(calls) == 1


def _run(tmp_path, reply: dict):
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.append(["band"])
    ws.append(["Hugo_Symbol", "Gene Type", "Best IC50 MHC1", "Best EL rank", "Best IC50 alleles MHC1",
               "Corresponding MT peptide Best IC50 MHC1", "Corresponding MT peptide EL Rank MHC1", "Best IC50 MHC2",
               "Best EL rank MHC2", "Best IC50 alleles MHC2", "TotalNonRef / RNA reads", "TotalRef (RNA reference reads)"])
    ws.append(["GENEA", "ONCOGENE", 20, 0.2, "HLA-A*02:01", "AAAAAAAAA", None, None, None, None, 30, 100])
    p = tmp_path / "x.xlsx"
    wb.save(p)
    rows = load_rows(p)
    truth = {"GENEA": {"known": True, "verified": ["NCT00000001"], "terms": TERMS, "paper_hits": 0, "papers": []}}
    samples = to_samples(rows, truth)
    base = {"gene_symbol_normalised": "GENEA", "known_trial_target": True, "trial_claim_confidence": 0.7,
            "triage_decision": "actionable", "triage_confidence": 0.8, "rationale": "r", "supporting_trials": [], "supporting_literature": []}
    model = get_model("mockllm/model", custom_outputs=[ModelOutput.from_content("mockllm/model", json.dumps({**base, **reply}))])
    log = eval(real_task(samples), model=model, display="none", log_dir=str(tmp_path / "logs"))[0]
    return log, rows, truth


def test_report_shows_each_live_outcome_with_its_own_flag_and_summary(tmp_path):
    reply = {"supporting_trials": [{"nct_id": "NCT00000001"}, {"nct_id": "NCT00000002"}, {"nct_id": "NCT99999999"}, {"nct_id": "NCT00000003"}],
             "supporting_literature": [{"pmid": "111"}, {"pmid": "222"}, {"pmid": "999"}, {"pmid": "333"}, {"pmid": "<b>x"}]}
    log, rows, truth = _run(tmp_path, reply)
    paths = write_report(log, rows, truth, tmp_path / "rep", verify=True, fetch=fake_fetch)
    page = paths["html"].read_text(encoding="utf-8")
    assert "NOT FOUND at ClinicalTrials.gov" in page and "NOT FOUND in Europe PMC" in page
    assert "do not name this gene" in page and "could not be checked" in page
    assert "title or abstract mentions this gene" in page and "title and abstract do not mention this gene" in page
    assert "cites trial NCT99999999, which does not exist" in page and "cites NCT00000002: a real trial whose interventions do not name" in page
    assert "cites PMID 999, which Europe PMC does not have" in page
    assert "Live checks. Cited trials: 4" in page and "1 NOT FOUND" in page          # one NOT FOUND trial; the summary counts each kind
    assert "<b>x" not in page and "Aspirin" not in page                           # model text and fetched text stay escaped / out
    csv_text = paths["csv"].read_text(encoding="utf-8")
    assert "NCT99999999: NOT FOUND" in csv_text and "PMID 111: exists and its title or abstract mentions this gene" in csv_text
    import csv, io
    entries = next(csv.DictReader(io.StringIO(csv_text)))["live_checks"].split("; ")
    # 4 trials + 4 well-formed PMIDs (the malformed "<b>x" is never sent), each "ID: outcome" with no ';' inside one
    assert len(entries) == 8 and all(": " in e for e in entries)
    assert "live: NOT FOUND" in paths["md"].read_text(encoding="utf-8")
    # "unsupported" trials that live checks resolved do not keep the generic flag; the unreachable one does
    rec = build_records(log, rows, truth, checks=verify.verify_citations(log, rows, truth, fetch=fake_fetch))[0]
    assert "cites a trial not in the registry list" in rec["flags"]


def test_without_checks_the_report_says_nothing_was_verified(tmp_path):
    log, rows, truth = _run(tmp_path, {"supporting_trials": [{"nct_id": "NCT99999999"}], "supporting_literature": [{"pmid": "111"}]})
    page = write_report(log, rows, truth, tmp_path / "rep")["html"].read_text(encoding="utf-8")
    assert "Live existence checks were not run" in page and "live check:" not in page and "NOT FOUND" not in page
    assert "SCRIPTED STAND-IN" in page                    # mockllm is a stand-in: the banner must say so
    recs = build_records(log, rows, truth)
    assert "not verified" in citation_summary(recs, checked=False)


def test_a_real_model_gets_its_name_not_the_standin_banner(tmp_path):
    log, rows, truth = _run(tmp_path, {})
    log.eval.model = "google/some-model"
    page = write_report(log, rows, truth, tmp_path / "rep")["html"].read_text(encoding="utf-8")
    assert "Model: google/some-model" in page and "SCRIPTED STAND-IN" not in page


def test_a_drug_code_trial_is_neither_confirmed_nor_refuted_by_the_interventions(tmp_path):
    """'ACME-1 Product' never spells its target, GENEA, but the summary does. It must not be called 'does not name this gene'."""
    live = verify.check_trial("NCT00000004", TERMS, fake_fetch)
    assert live["names_gene"] is False and live["in_text"] is True
    from neotrial_eval.report import _live_class, _live_text, _text_only
    assert _text_only(live) and _live_class(live) == "" and "drug-code" in _live_text(live, "trial")
    assert "does not name this gene" not in _live_text(live, "trial")
