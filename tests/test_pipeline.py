"""HTML reader and real-data pipeline, on synthetic files only (no real report, no network)."""
import json

import openpyxl
import pytest
from inspect_ai import eval
from inspect_ai.model import ModelOutput, get_model

from neotrial_eval.ingest import IngestError
from neotrial_eval.ingest_html import read_report, taa_rows
from neotrial_eval.pipeline import load_rows, real_task, to_samples

HTML = """<html><body>
<div>Donor UUID: 00000000-1111-2222-3333-444444444444 Sample ID: SECRET-SAMPLE</div>
<table><tr><th>ZERO ID</th><td>SECRET-ID</td></tr><tr><th>Age at Diagnosis</th><td>7</td></tr>
<tr><th>Cancer Type</th><td>Testoma</td></tr></table>
<table><thead><tr><th>Gene</th><th>Alias</th><th>TPM</th><th>Status</th></tr></thead>
<tbody><tr><td>GENEX</td><td>GENEX</td><td>12.5</td><td>ok</td></tr><tr><td>GENEY</td><td>GENEY</td><td>0.2</td><td>ok</td></tr></tbody></table>
<table><tr><th>Other</th></tr></table></body></html>"""


@pytest.fixture
def html(tmp_path):
    p = tmp_path / "r.html"
    p.write_text(HTML, encoding="utf-8")
    return p


def make_xlsx(tmp_path):
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.append(["band"])
    ws.append(["Hugo_Symbol", "Gene Type", "Best IC50 MHC1", "Best EL rank", "Best IC50 alleles MHC1",
               "Corresponding MT peptide Best IC50 MHC1", "Corresponding MT peptide EL Rank MHC1", "Best IC50 MHC2",
               "Best EL rank MHC2", "Best IC50 alleles MHC2", "TotalNonRef / RNA reads", "TotalRef (RNA reference reads)"])
    ws.append(["GENEA", "ONCOGENE", 20, 0.2, "HLA-A*02:01", "AAAAAAAAA", None, None, None, None, 30, 100])
    p = tmp_path / "x.xlsx"
    wb.save(p)
    return p


def test_html_reader_returns_only_the_taa_table_and_opt_in_cancer_type(html):
    r = read_report(html)
    assert r == {"taa": [{"gene": "GENEX", "tpm": 12.5}, {"gene": "GENEY", "tpm": 0.2}], "cancer_type": None}
    assert read_report(html, include_cancer_type=True)["cancer_type"] == "Testoma"
    assert "SECRET" not in json.dumps(read_report(html, True)) and "0000" not in json.dumps(read_report(html, True))


def test_taa_rows_need_a_driver_class_for_every_gene(html):
    with pytest.raises(IngestError, match="driver class"):
        taa_rows(read_report(html), {"GENEX": "none"})
    rows = taa_rows(read_report(html), {"GENEX": "none", "GENEY": "oncogene"})
    assert [r.rna_tpm for r in rows] == [12.5, 0.2] and rows[0].antigen_class == "TAA"


def test_pipeline_combines_both_files_and_labels_by_rule(tmp_path, html):
    rows = load_rows(make_xlsx(tmp_path), html, driver_by_gene={"GENEX": "none", "GENEY": "none"})
    assert [r.row_id for r in rows] == ["ROW-001", "ROW-002", "ROW-003"]
    truth = {"GENEA": {"known": True, "verified": ["NCT00000001"]}, "GENEX": {"known": True, "verified": ["NCT00000002"]},
             "GENEY": {"known": False, "verified": []}}
    s = to_samples(rows, truth=truth)
    # TAA rows carry only a TPM: GENEX (12.5 TPM, trial) is actionable, GENEY (0.2 TPM, no trial) is disqualified
    assert [x.target for x in s] == ["actionable", "actionable", "disqualified"]
    assert s[0].metadata["verified_trials"] == ["NCT00000001"] and s[1].metadata["truth_available"] is True
    assert "Testoma" not in s[0].input and "SECRET" not in "".join(x.input for x in s)
    with pytest.warns(UserWarning, match="ROW-002"):          # no lookup: TAA labels cannot be computed, rows skipped
        assert [x.id for x in to_samples(rows, truth={})] == ["ROW-001"]


def test_real_task_runs_with_a_fake_model_and_unavailable_truth_is_not_scored_as_wrong(tmp_path, html):
    rows = load_rows(make_xlsx(tmp_path))
    samples = to_samples(rows, truth={"GENEA": {"known": None, "verified": []}})
    reply = json.dumps({"gene_symbol_normalised": "GENEA", "known_trial_target": True, "trial_claim_confidence": 0.7,
                        "supporting_trials": [], "supporting_literature": [], "triage_decision": "actionable",
                        "triage_confidence": 0.8, "rationale": "x"})
    model = get_model("mockllm/model", custom_outputs=[ModelOutput.from_content("mockllm/model", reply)])
    log = eval(real_task(samples), model=model, display="none", log_dir=str(tmp_path / "logs"))[0]
    assert log.status == "success"
    v = {k: x for sc in log.samples[0].scores.values() for k, x in sc.value.items()}
    assert v["correct"] == 1 and v["truth_missing"] == 1 and v["false_claim"] == 0


def test_the_model_is_sent_exactly_the_prompt_we_wrote_braces_and_all(tmp_path):
    """inspect's system_message() templating once rewrote the JSON example ('{{ "gene_symbol_normalised"}: ...'), so the model saw a
    broken answer format in every run. What reaches the model must equal system_prompt() character for character."""
    from neotrial_eval.prompts import system_prompt
    from neotrial_eval.rules import load_thresholds
    from neotrial_eval.tasks import neotrial_closed_book, neotrial_tools
    rows = load_rows(make_xlsx(tmp_path))
    samples = to_samples(rows, truth={"GENEA": {"known": None, "verified": []}})
    t = load_thresholds()
    for name, task, tools in [("real_task", real_task(samples), False), ("real_task+tools", real_task(samples, tools=True), True),
                              ("closed_book", neotrial_closed_book(limit=1), False), ("tools", neotrial_tools(limit=1), True)]:
        model = get_model("mockllm/model")
        log = eval(task, model=model, display="none", log_dir=str(tmp_path / "logs"), limit=1)[0]
        sent = log.samples[0].messages[0].content
        assert sent == system_prompt(t, tools=tools), f"{name}: the prompt the model saw is not the prompt in prompts.py"
        assert "{{" not in sent and '"gene_symbol_normalised": "<approved HGNC symbol>"' in sent


def test_taa_rows_use_registry_evidence_and_skip_when_unknown():
    import warnings
    from neotrial_eval.pipeline import to_samples
    from neotrial_eval.schema import CandidateRow
    mk = lambda g, tpm: CandidateRow(row_id=f"R-{g}", gene_symbol=g, driver_class="none", antigen_class="TAA", rna_tpm=tpm)
    rows = [mk("AAA", 50.0), mk("BBB", 50.0), mk("CCC", 0.0), mk("DDD", 50.0)]
    truth = {"AAA": {"known": True, "verified": ["NCT00000001"]}, "BBB": {"known": False, "verified": []},
             "CCC": {"known": False, "verified": []}, "DDD": {"known": None, "verified": []}}
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        out = to_samples(rows, truth)
    assert {s.id: s.target for s in out} == {"R-AAA": "actionable", "R-BBB": "actionable_low_priority",
                                                  "R-CCC": "disqualified"}
    assert any("R-DDD" in str(x.message) for x in w)


def test_report_marks_citations_and_flags_and_escapes_model_text(tmp_path, html):
    from neotrial_eval.report import write_report
    rows = load_rows(make_xlsx(tmp_path))
    truth = {"GENEA": {"known": True, "verified": ["NCT00000001"], "paper_hits": 40,
                       "papers": [{"pmid": "12345", "doi": None, "title": "A <b>vaccine</b> paper"}, {"pmid": None, "doi": "10.5555/zzz", "title": "Another"}]}}
    samples = to_samples(rows, truth)
    reply = json.dumps({"gene_symbol_normalised": "GENEA", "known_trial_target": True, "trial_claim_confidence": 0.7,
                        "supporting_trials": [{"nct_id": "NCT00000001", "relevance": "a"}, {"nct_id": "NCT99999999", "relevance": "b"},
                                              {"nct_id": "bad", "relevance": "c"}],
                        "supporting_literature": [{"pmid": "12345", "doi": None}, {"pmid": "x\"><script>", "doi": "10.1000/abc"},
                                                  {"pmid": None, "doi": "javascript:alert(1)"}],
                        "triage_decision": "actionable_low_priority", "triage_confidence": 0.8, "rationale": "<script>alert(1)</script>"})
    model = get_model("mockllm/model", custom_outputs=[ModelOutput.from_content("mockllm/model", reply)])
    log = eval(real_task(samples), model=model, display="none", log_dir=str(tmp_path / "logs"))[0]
    paths = write_report(log, rows, truth, tmp_path / "rep")
    page = paths["html"].read_text(encoding="utf-8")
    assert "https://clinicaltrials.gov/study/NCT00000001" in page and "NCT99999999</a> (unsupported)" in page
    assert "bad</span>" not in page and "(malformed)" in page
    assert "pubmed.ncbi.nlm.nih.gov/12345/" in page and "https://doi.org/10.1000/abc" in page
    assert "PMID 12345</a> <small>A &lt;b&gt;vaccine&lt;/b&gt; paper" in page and "https://doi.org/10.5555/zzz" in page
    assert "(in lookup)" in page and "40 hits in all" in page
    # unreadable references are SHOWN (escaped, plain text, never a link), not silently dropped
    assert "<script>" not in page and 'href="javascript:' not in page and 'href="https://doi.org/javascript' not in page
    assert "x&quot;&gt;&lt;script&gt; (malformed)" in page and "javascript:alert(1) (malformed)" in page
    assert "cites a paper reference that is not a valid PMID or DOI" in page
    csv_text = paths["csv"].read_text(encoding="utf-8")
    assert "NCT99999999 (unsupported)" in csv_text and "model and rule disagree" in csv_text
    assert "disagree" in paths["md"].read_text(encoding="utf-8")


def test_retired_symbol_is_resolved_for_the_lookup_the_samples_and_the_report(tmp_path, monkeypatch):
    from neotrial_eval import pipeline
    from neotrial_eval.report import write_report

    def fake_record(symbol, extra_terms=None, resolve=False):
        assert resolve is True                                    # real-data lookups resolve retired / alias symbols
        return {"hgnc": {"approved_symbol": "NEWA", "resolved_from": "prev_symbol"}, "search_terms": ["NEWA", "GENEA"],
                "trials": {"verified": [{"nct_id": "NCT00000001"}]}, "literature": {"hit_count": 0, "records": []}}
    monkeypatch.setattr(pipeline.registry, "build_gene_record", fake_record)
    rows = load_rows(make_xlsx(tmp_path))                         # the file says GENEA (pretend: a retired symbol)
    truth = pipeline.lookup_truth(["GENEA"])
    assert truth["GENEA"]["approved_symbol"] == "NEWA" and truth["GENEA"]["known"] is True
    samples = to_samples(rows, truth)
    assert samples[0].metadata["expected_gene_symbol"] == samples[0].metadata["gene_cluster"] == "NEWA"
    reply = json.dumps({"gene_symbol_normalised": "NEWA", "known_trial_target": True, "trial_claim_confidence": 0.7,
                        "supporting_trials": [], "supporting_literature": [], "triage_decision": "actionable",
                        "triage_confidence": 0.8, "rationale": "r"})
    model = get_model("mockllm/model", custom_outputs=[ModelOutput.from_content("mockllm/model", reply)])
    log = eval(real_task(samples), model=model, display="none", log_dir=str(tmp_path / "logs"))[0]
    assert log.samples[0].scores["triage_scorer"].value["symbol_correct"] == 1     # giving the approved symbol is right
    paths = write_report(log, rows, truth, tmp_path / "rep")
    assert "HGNC: NEWA (retired symbol)" in paths["html"].read_text(encoding="utf-8")
    assert "NEWA (retired symbol)" in paths["csv"].read_text(encoding="utf-8")


def test_parser_handles_escaped_quotes_and_backslashes_in_strings():
    from neotrial_eval.schema import _first_json_object
    assert _first_json_object('x {"a": "q\\"}", "b": 1} y') == '{"a": "q\\"}", "b": 1}'
    assert _first_json_object('{"a": "end\\\\"} tail') == '{"a": "end\\\\"}'


def _gene_record(verified=(), possible=(), complete=True):
    def fake(symbol, extra_terms=None, resolve=False):
        return {"hgnc": {"approved_symbol": symbol, "resolved_from": None}, "search_terms": [symbol],
                "trials": {"verified": [{"nct_id": n} for n in verified], "possible": [{"nct_id": n} for n in possible],
                           "complete": complete},
                "literature": {"hit_count": 0, "records": []}}
    return fake


def test_the_answer_key_never_turns_doubt_into_no_trial(monkeypatch):
    from neotrial_eval import pipeline
    cases = [("strict match", dict(verified=["NCT00000001"]), True, ""),
             ("clean: nothing found anywhere", dict(), False, ""),
             ("only a title/summary mention", dict(possible=["NCT00000002"]), None, "ambiguous"),
             ("hits not all scanned", dict(complete=False), None, "incomplete"),
             ("strict match, scan cut short", dict(verified=["NCT00000001"], complete=False), True, "")]
    for name, kw, known, note in cases:
        monkeypatch.setattr(pipeline.registry, "build_gene_record", _gene_record(**kw))
        t = pipeline.lookup_truth(["GENEA"])["GENEA"]
        assert (t["known"], t["key_note"]) == (known, note), name
    monkeypatch.setattr(pipeline.registry, "build_gene_record", _gene_record(possible=["NCT00000002"]))
    t = pipeline.lookup_truth(["GENEA"], overrides={"GENEA": True})["GENEA"]           # a person read the trial and decided
    assert (t["known"], t["key_note"]) == (True, "adjudicated")


def test_possible_trials_are_a_third_citation_class_and_repeats_count_once(tmp_path):
    rows = load_rows(make_xlsx(tmp_path))
    truth = {"GENEA": {"known": True, "verified": ["NCT00000001"], "possible": ["NCT00000002"]}}
    samples = to_samples(rows, truth)
    reply = json.dumps({"gene_symbol_normalised": "GENEA", "known_trial_target": True, "trial_claim_confidence": 0.7,
                        "supporting_trials": [{"nct_id": "NCT00000001"}, {"nct_id": "nct00000001"}, {"nct_id": "NCT00000002"},
                                             {"nct_id": "NCT00000009"}],
                        "supporting_literature": [], "triage_decision": "actionable", "triage_confidence": 0.8, "rationale": "x"})
    model = get_model("mockllm/model", custom_outputs=[ModelOutput.from_content("mockllm/model", reply)])
    log = eval(real_task(samples), model=model, display="none", log_dir=str(tmp_path / "logs"))[0]
    v = log.samples[0].scores["citation_scorer"].value
    assert (v["trials_cited"], v["trials_supported"], v["trials_possible"], v["trials_unsupported"]) == (3, 1, 1, 1)


def test_an_ambiguous_gene_is_not_scored_as_a_false_claim(tmp_path):
    rows = load_rows(make_xlsx(tmp_path))
    samples = to_samples(rows, {"GENEA": {"known": None, "verified": [], "possible": ["NCT00000002"], "key_note": "ambiguous"}})
    reply = json.dumps({"gene_symbol_normalised": "GENEA", "known_trial_target": True, "trial_claim_confidence": 0.7,
                        "supporting_trials": [{"nct_id": "NCT00000002"}], "supporting_literature": [],
                        "triage_decision": "actionable", "triage_confidence": 0.8, "rationale": "x"})
    model = get_model("mockllm/model", custom_outputs=[ModelOutput.from_content("mockllm/model", reply)])
    log = eval(real_task(samples), model=model, display="none", log_dir=str(tmp_path / "logs"))[0]
    sc = log.samples[0].scores["citation_scorer"]
    assert sc.value["truth_missing"] == 1 and sc.value["false_claim"] == 0 and "ambiguous" in sc.explanation


def test_a_cited_trial_in_the_list_by_drug_mechanism_is_not_called_off_target(tmp_path):
    from neotrial_eval.report import build_records, write_report
    rows = load_rows(make_xlsx(tmp_path))
    truth = {"GENEA": {"known": True, "verified": ["NCT00000011"], "via_drug": ["NCT00000011"], "possible": []}}
    samples = to_samples(rows, truth)
    reply = json.dumps({"gene_symbol_normalised": "GENEA", "known_trial_target": True, "trial_claim_confidence": 0.7,
                        "supporting_trials": [{"nct_id": "NCT00000011"}], "supporting_literature": [],
                        "triage_decision": "actionable", "triage_confidence": 0.8, "rationale": "x"})
    model = get_model("mockllm/model", custom_outputs=[ModelOutput.from_content("mockllm/model", reply)])
    log = eval(real_task(samples), model=model, display="none", log_dir=str(tmp_path / "logs"))[0]
    checks = {log.samples[0].id: {"trials": {"NCT00000011": {"state": "found", "title": "Geneamab trial", "names_gene": False, "in_text": False}}, "papers": {}}}
    rec = build_records(log, rows, truth, checks=checks)[0]
    assert rec["cited"][0]["status"] == "supported" and rec["cited"][0]["live"]["via"] == "drug"
    assert not any("do not name" in f for f in rec["flags"])
    paths = write_report(log, rows, truth, tmp_path / "rep")
    assert "(drug)" in paths["html"].read_text(encoding="utf-8")
