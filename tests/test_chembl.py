"""Gene -> ChEMBL drugs -> trials that name those drugs. All offline, with fake services."""
from neotrial_eval import chembl, registry


def fake_chembl(url, params=None, retries=3):
    """UniProt P1 -> one single-protein human target (plus a complex that must be ignored). Two direct mechanisms (a phase-3 drug with
    a trade name, a phase-1 code), one indirect mechanism that must be ignored."""
    if url.endswith("/target.json"):
        assert params["target_components__accession"] == "P1"
        return {"targets": [{"target_chembl_id": "CHEMBL1", "target_type": "SINGLE PROTEIN", "organism": "Homo sapiens"},
                            {"target_chembl_id": "CHEMBL2", "target_type": "PROTEIN-PROTEIN INTERACTION", "organism": "Homo sapiens"}]}
    if url.endswith("/mechanism.json"):
        assert params["target_chembl_id"] == "CHEMBL1"                       # the complex is never asked about
        return {"mechanisms": [
            {"molecule_chembl_id": "M1", "parent_molecule_chembl_id": "M1", "direct_interaction": True, "disease_efficacy": True, "max_phase": 3, "action_type": "INHIBITOR"},
            {"molecule_chembl_id": "M2", "parent_molecule_chembl_id": "M2", "direct_interaction": True, "disease_efficacy": True, "max_phase": 1, "action_type": "INHIBITOR"},
            {"molecule_chembl_id": "M3", "parent_molecule_chembl_id": "M3", "direct_interaction": False, "disease_efficacy": True, "max_phase": 4, "action_type": "INHIBITOR"}]}
    if url.endswith("/molecule.json"):
        assert set(params["molecule_chembl_id__in"].split(",")) == {"M1", "M2"}      # the indirect one was dropped
        return {"molecules": [
            {"molecule_chembl_id": "M1", "pref_name": "GENEAMAB", "max_phase": 3,
             "molecule_synonyms": [{"molecule_synonym": "Aprotin", "syn_type": "TRADE_NAME"}, {"molecule_synonym": "AB1", "syn_type": "OTHER"}]},
            {"molecule_chembl_id": "M2", "pref_name": None, "max_phase": 1,
             "molecule_synonyms": [{"molecule_synonym": "ACME-0042", "syn_type": "RESEARCH_CODE"}]}]}
    raise AssertionError(url)


def test_drug_names_come_from_direct_therapeutic_mechanisms_of_the_exact_protein():
    d = chembl.drug_names_for_gene(["P1"], fake_chembl)
    assert d["target_ids"] == ["CHEMBL1"]
    assert [m["chembl_id"] for m in d["molecules"]] == ["M1", "M2"]                     # best-developed first
    assert d["names"] == ["GENEAMAB", "Aprotin", "ACME-0042"]                           # 'AB1' is too short to search for


def test_a_gene_without_a_chembl_target_has_no_drug_names():
    assert chembl.drug_names_for_gene(["P9"], lambda url, params=None: {"targets": []}) == {"target_ids": [], "molecules": [], "names": []}


def _study(nct, interventions, summary=""):
    return {"protocolSection": {"identificationModule": {"nctId": nct, "briefTitle": "t"}, "descriptionModule": {"briefSummary": summary},
                                "armsInterventionsModule": {"interventions": [{"name": interventions, "description": ""}]}}}


def test_a_trial_of_a_drug_that_acts_on_the_gene_is_verified_by_drug_mechanism(monkeypatch):
    """'Geneamab' never spells GENEA. A text match on the gene misses it; the ChEMBL drug name finds it (any capitalisation)."""
    def fake(url, params=None, retries=3):
        if "query.intr" in params and "GENEAMAB" in params["query.intr"]:
            return {"totalCount": 2, "studies": [_study("NCT00000011", "Geneamab 10 mg"), _study("NCT00000012", "Placebo")]}
        return {"totalCount": 0, "studies": []}
    monkeypatch.setattr(registry, "_get_json", fake)
    out = registry.trial_lookup(["GENEA"], drug_names=["GENEAMAB", "ACME-0042"])
    assert [(v["nct_id"], v["matched_field"]) for v in out["verified"]] == [("NCT00000011", "chembl_drug")]
    assert out["drug_ok"] is True


def test_if_chembl_or_its_trial_query_fails_the_other_tiers_still_stand(monkeypatch):
    def fake(url, params=None, retries=3):
        if "query.intr" in params and "GENEAMAB" in params["query.intr"]:
            raise OSError("down")
        return {"totalCount": 1, "studies": [_study("NCT00000001", "GENEA-CAR-T")]}
    monkeypatch.setattr(registry, "_get_json", fake)
    out = registry.trial_lookup(["GENEA"], drug_names=["GENEAMAB"])
    assert [v["nct_id"] for v in out["verified"]] == ["NCT00000001"] and out["drug_ok"] is False

    def hgnc_then_chembl_down(url, params=None, retries=3):
        if "genenames" in url:
            return {"response": {"docs": [{"hgnc_id": "H:1", "symbol": "GENEA", "name": "x", "uniprot_ids": ["P1"]}]}}
        if "chembl" in url:
            raise OSError("down")
        return {"totalCount": 0, "studies": [], "hitCount": 0, "resultList": {"result": []}}
    monkeypatch.setattr(registry, "_get_json", hgnc_then_chembl_down)
    rec = registry.build_gene_record("GENEA")
    assert rec["trials"]["chembl"]["ok"] is False and rec["trials"]["complete"] is True
