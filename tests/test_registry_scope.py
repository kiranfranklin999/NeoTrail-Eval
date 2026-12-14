"""Evidence lookups must stay cancer-type-agnostic: a gene's trials and papers in ANY cancer count."""
import inspect

from neotrial_eval import registry


def test_lookups_take_no_cancer_type_parameter():
    for fn in (registry.trial_lookup, registry.literature_lookup, registry.build_gene_record, registry.is_known_trial_target):
        assert not any("cancer" in p or "disease" in p for p in inspect.signature(fn).parameters), fn.__name__


def test_literature_query_needs_the_gene_in_title_or_abstract_and_stays_pan_cancer():
    q = registry.literature_query(["PRAME", "MAPE"])
    assert q.startswith('(TITLE_ABS:"PRAME" OR TITLE_ABS:"MAPE") AND ')       # no bare full-text gene term
    assert q.count("TITLE_ABS:") == 2
    assert "(cancer OR tumor)" in q and "glioma" not in q                      # not restricted to one cancer type


def test_literature_lookup_cleans_titles_and_keeps_the_query(monkeypatch):
    seen = {}

    def fake(url, params=None, retries=3):
        seen.update(params)
        return {"hitCount": 7, "resultList": {"result": [
            {"pmid": "1", "doi": None, "title": "CD8&lt;sup&gt;+&lt;/sup&gt; T cells <i>in</i>  vitro"}]}}
    monkeypatch.setattr(registry, "_get_json", fake)
    out = registry.literature_lookup(["KRAS"])
    assert out["records"][0]["title"] == "CD8+ T cells in vitro"
    assert out["query"] == seen["query"] == registry.literature_query(["KRAS"]) and out["hit_count"] == 7


def _fake_hgnc(monkeypatch):
    """Tiny HGNC: RADX (was CXorf57), ERBB2 (alias HER2), and two genes that both claim the alias 'DUP'."""
    genes = {"RADX": {"hgnc_id": "HGNC:1", "symbol": "RADX", "name": "x", "prev_symbol": ["CXorf57"]},
             "ERBB2": {"hgnc_id": "HGNC:2", "symbol": "ERBB2", "name": "y", "alias_symbol": ["HER2"]},
             "AAA1": {"hgnc_id": "HGNC:3", "symbol": "AAA1", "name": "z", "alias_symbol": ["DUP"]},
             "BBB1": {"hgnc_id": "HGNC:4", "symbol": "BBB1", "name": "w", "alias_symbol": ["DUP"]}}

    def fake(url, params=None, retries=3):
        kind, _, sym = url.split("rest.genenames.org/")[1].rpartition("/")
        if kind == "fetch/symbol":
            docs = [genes[sym]] if sym in genes else []
        else:
            field = kind.split("/")[1]
            docs = [{"symbol": g["symbol"]} for g in genes.values() if sym in g.get(field, [])]
        return {"response": {"docs": docs}}
    monkeypatch.setattr(registry, "_get_json", fake)


def test_hgnc_resolves_retired_and_alias_symbols_only_when_asked_and_unambiguous(monkeypatch):
    _fake_hgnc(monkeypatch)
    r = registry.hgnc_record("CXorf57", resolve=True)
    assert (r["approved_symbol"], r["resolved_from"], r["queried_symbol"]) == ("RADX", "prev_symbol", "CXorf57")
    assert registry.hgnc_record("HER2", resolve=True)["resolved_from"] == "alias_symbol"
    assert registry.hgnc_record("ERBB2", resolve=True)["resolved_from"] is None        # already approved
    import pytest
    with pytest.raises(LookupError, match="several genes"):
        registry.hgnc_record("DUP", resolve=True)                                       # two genes: never guess
    with pytest.raises(LookupError, match="no approved symbol"):
        registry.hgnc_record("CXorf57")                                                 # strict by default (benchmark build)
    with pytest.raises(LookupError, match="nor a previous or alias"):
        registry.hgnc_record("NOPE1", resolve=True)


def test_resolved_terms_include_the_symbol_from_the_file(monkeypatch):
    _fake_hgnc(monkeypatch)
    terms = registry.search_terms(registry.hgnc_record("CXorf57", resolve=True))
    assert terms[0] == "RADX" and "CXorf57" in terms        # the retired name still finds old papers and trials


def test_trial_filter_is_pan_cancer():
    for word in ("glioma", "leukemia", "lymphoma", "sarcoma", "carcinoma"):
        assert word in registry.CANCER


def _study(nct, interventions, summary="", title="t"):
    return {"protocolSection": {"identificationModule": {"nctId": nct, "briefTitle": title},
                                "descriptionModule": {"briefSummary": summary},
                                "armsInterventionsModule": {"interventions": [{"name": interventions, "description": ""}]}}}


def test_trial_lookup_follows_every_page_and_keeps_strict_and_possible_apart(monkeypatch):
    pages = {None: {"totalCount": 3, "nextPageToken": "p2",
                    "studies": [_study("NCT00000001", "GENEA-CAR-T"),
                                _study("NCT00000002", "IMA-1 Product", summary="Cells for tumours that express GENEA.")]},
             "p2": {"totalCount": 3, "studies": [_study("NCT00000003", "Aspirin", summary="unrelated")]}}

    def fake(url, params=None, retries=3):
        return {"studies": []} if "query.term" in params else pages[params.get("pageToken")]
    monkeypatch.setattr(registry, "_get_json", fake)
    out = registry.trial_lookup(["GENEA"])
    assert [t["nct_id"] for t in out["verified"]] == ["NCT00000001"]              # strict: the intervention names it
    assert [t["nct_id"] for t in out["possible"]] == ["NCT00000002"]              # drug code: only the summary names it
    assert (out["scanned"], out["api_total"], out["rejected_string_hits"], out["complete"]) == (3, 3, 1, True)


def test_a_scan_cut_short_by_the_page_cap_says_incomplete_instead_of_no_trial(monkeypatch):
    counter = iter(range(1, 10_000))

    def fake(url, params=None, retries=3):
        if "query.term" in params:
            return {"studies": []}
        return {"totalCount": 999, "nextPageToken": "more", "studies": [_study(f"NCT{next(counter):08d}", "Aspirin")]}
    monkeypatch.setattr(registry, "_get_json", fake)
    out = registry.trial_lookup(["GENEA"], max_pages=3)
    assert out["scanned"] == 3 and out["complete"] is False and out["verified"] == []


def test_a_drug_code_trial_that_only_an_all_fields_query_returns_lands_in_possible(monkeypatch):
    """'IMA-1 Product' is never returned by an intervention query (its interventions do not name the gene); query.term finds it."""
    def fake(url, params=None, retries=3):
        if "query.term" in params:
            return {"totalCount": 1, "studies": [_study("NCT00000002", "IMA-1 Product", summary="express GENEA")]}
        return {"totalCount": 0, "studies": []}
    monkeypatch.setattr(registry, "_get_json", fake)
    out = registry.trial_lookup(["GENEA"])
    assert out["verified"] == [] and [t["nct_id"] for t in out["possible"]] == ["NCT00000002"] and out["complete"] and out["broad_ok"]


def test_if_the_all_fields_pass_fails_the_strict_answer_still_stands(monkeypatch):
    def fake(url, params=None, retries=3):
        if "query.term" in params:
            raise OSError("down")
        return {"totalCount": 1, "studies": [_study("NCT00000001", "GENEA-CAR-T")]}
    monkeypatch.setattr(registry, "_get_json", fake)
    out = registry.trial_lookup(["GENEA"])
    assert [t["nct_id"] for t in out["verified"]] == ["NCT00000001"] and out["broad_ok"] is False
