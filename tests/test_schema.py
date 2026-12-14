import json

from neotrial_eval.schema import parse_model_output

GOOD = {
    "gene_symbol_normalised": "KRAS", "known_trial_target": True, "trial_claim_confidence": 0.9,
    "supporting_trials": [{"nct_id": "NCT00000000", "relevance": "x"}], "supporting_literature": [],
    "triage_decision": "actionable", "triage_confidence": 0.8, "rationale": "IC50 12 nM, 40 alt reads.",
}


def test_plain_json():
    r = parse_model_output(json.dumps(GOOD))
    assert r.ok and r.output.triage_decision == "actionable"


def test_fenced_json_with_prose_and_braces_in_strings():
    g = dict(GOOD, rationale="value {not a brace issue}")
    r = parse_model_output("Here you go:\n```json\n" + json.dumps(g) + "\n```\nThanks {}")
    assert r.ok and r.output.rationale.startswith("value")


def test_tolerant_normalisation():
    g = dict(GOOD, triage_decision="Actionable but low priority", triage_confidence="85%",
             trial_claim_confidence=70, known_trial_target=None)
    r = parse_model_output(json.dumps(g))
    assert r.ok
    assert r.output.triage_decision == "actionable_low_priority"
    assert r.output.triage_confidence == 0.85 and r.output.trial_claim_confidence == 0.7
    assert r.output.known_trial_target is None  # abstention is a valid answer


def test_literature_formatting_slips_are_repaired_not_dropped():
    lit = [{"pmid": 31234567, "doi": None},                                  # a number, not a string
           {"pmid": "PMID: 22222222", "doi": None},
           {"pmid": None, "doi": "https://doi.org/10.1038/s41586-020-2012-7"},
           {"pmid": None, "doi": "doi:10.1000/abc."},
           {"pmid": "null", "doi": "none"},
           "33333333", "10.5555/zzz"]                                         # bare strings instead of objects
    r = parse_model_output(json.dumps(dict(GOOD, supporting_literature=lit, supporting_trials=["NCT01234567"])))
    assert r.ok
    got = [(x.pmid, x.doi) for x in r.output.supporting_literature]
    assert got == [("31234567", None), ("22222222", None), (None, "10.1038/s41586-020-2012-7"),
                   (None, "10.1000/abc"), (None, None), ("33333333", None), (None, "10.5555/zzz")]
    assert r.output.supporting_trials[0].nct_id == "NCT01234567"


def test_failures_are_outcomes_not_exceptions():
    assert parse_model_output("I cannot answer").error == "no_json_object"
    assert parse_model_output("{bad json}").error.startswith("invalid_json")
    r = parse_model_output(json.dumps(dict(GOOD, triage_decision="maybe")))
    assert not r.ok and r.error.startswith("schema")
