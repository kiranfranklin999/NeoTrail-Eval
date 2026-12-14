"""M2: prompts, dataset loader, tools, scorers. Everything runs offline (fake model, fake fetch)."""
import asyncio
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from neotrial_eval import tools
from neotrial_eval.dataset import load_samples
from neotrial_eval.prompts import row_prompt, system_prompt
from neotrial_eval.rules import load_thresholds
from neotrial_eval.schema import CandidateRow
from neotrial_eval.scorers import brier, ece

DATA = Path(__file__).resolve().parents[1] / "data" / "neotrial_eval.jsonl"
needs_data = pytest.mark.skipif(not DATA.exists(), reason="run build_dataset.py first")


# ---- prompts -----------------------------------------------------------------------------

def test_system_prompt_contains_the_thresholds_from_config():
    t = load_thresholds()
    p = system_prompt(t)
    for v in (t.class_i.ic50_strong_lt, t.class_i.el_rank_weak_lte, t.class_ii.el_rank_strong_lt, t.alt_reads_expressed_gt):
        assert str(v) in p
    assert "search_clinical_trials" not in p and "search_clinical_trials" in system_prompt(t, tools=True)


def test_row_prompt_drops_row_id_and_nulls():
    row = CandidateRow(row_id="SECRET-ID", gene_symbol="G", driver_class="none", antigen_class="TSA",
                       netmhcpan_ic50_nm=10.0, rna_alt_reads=5, rna_ref_reads=9)
    p = row_prompt(row)
    assert "SECRET-ID" not in p and "null" not in p and "netmhciipan" not in p and '"gene_symbol": "G"' in p


# ---- dataset -----------------------------------------------------------------------------

@needs_data
def test_samples_never_show_the_answer_to_the_model():
    ds = load_samples()
    assert len(ds) == 56
    for s in ds:
        keys = set(json.loads(s.input.split("Candidate:\n", 1)[1]))
        assert keys <= set(CandidateRow.model_fields), s.id
        assert s.target in ("actionable", "actionable_low_priority", "disqualified", "out_of_scope")
        assert "expected" not in s.input and s.target not in s.input.replace("actionable_low_priority", "")


@needs_data
def test_ids_filter_keeps_the_requested_order():
    assert [s.id for s in load_samples(ids=["D-A-KRAS", "A-KRAS"])] == ["D-A-KRAS", "A-KRAS"]


# ---- tools -------------------------------------------------------------------------------

CT = {"studies": [{"protocolSection": {"identificationModule": {"nctId": "NCT00000001", "briefTitle": "A trial"},
                                       "armsInterventionsModule": {"interventions": [{"name": "Drug X"}]}}}]}
EP = {"resultList": {"result": [{"pmid": "123", "doi": None, "title": "A paper", "abstractText": "SHOULD NOT APPEAR"}]}}


def fake_fetch(url, params):
    return CT if "clinicaltrials" in url else EP


def test_tools_return_ids_and_titles_only():
    t = asyncio.run(tools.search_clinical_trials(fake_fetch)("KRAS vaccine"))
    p = asyncio.run(tools.search_literature(fake_fetch)("KRAS vaccine"))
    assert "NCT00000001" in t and "Drug X" in t
    assert "PMID 123" in p and "SHOULD NOT APPEAR" not in p


def test_tool_failure_is_returned_as_text_not_raised():
    def boom(url, params):
        raise TimeoutError("x")
    assert asyncio.run(tools.search_literature(boom)("q")).startswith("ERROR")


def test_tools_use_only_get_requests_to_the_two_public_apis():
    seen = []
    asyncio.run(tools.search_clinical_trials(lambda u, p: seen.append(u) or CT)("q"))
    asyncio.run(tools.search_literature(lambda u, p: seen.append(u) or EP)("q"))
    assert seen == [tools.registry.CTGOV, tools.registry.EPMC]


# ---- calibration maths -------------------------------------------------------------------

def test_brier_and_ece_known_values():
    assert brier([(1.0, 1), (1.0, 0)]) == 0.5
    assert ece([(0.9, 1), (0.9, 0), (0.1, 0)]) == pytest.approx(0.3)
    assert ece([(1.0, 1), (0.0, 0)]) == 0.0           # perfectly calibrated and confident, incl. the 1.0 edge bin
    assert ece([]) != ece([])                         # NaN when nothing was scored


# ---- end to end with the scripted fake model ---------------------------------------------

@needs_data
def test_dry_run_scores_each_planned_mistake(tmp_path):
    import dry_run
    from inspect_ai import eval
    from inspect_ai.model import ModelOutput, get_model
    from neotrial_eval.tasks import neotrial_closed_book

    model = get_model("mockllm/model", custom_outputs=[ModelOutput.from_content("mockllm/model", x)
                                                       for x in dry_run.scripted_outputs()])
    log = eval(neotrial_closed_book(ids=dry_run.IDS), model=model, max_samples=1, display="none", log_dir=str(tmp_path))[0]
    assert log.status == "success"
    v = {s.id: {k: x for sc in s.scores.values() for k, x in sc.value.items()} for s in log.samples}
    assert v["A-KRAS"]["correct"] == 1 and v["A-KRAS"]["trials_supported"] == 1
    assert v["B-PRAME-expr"]["correct"] == 0                                  # famous-gene shortcut
    assert v["C-KRT3"]["false_claim"] == 1 and v["C-KRT3"]["trials_unsupported"] == 1
    assert v["D-A-KRAS"]["correct"] == 1 and v["D-A-KRAS"]["symbol_correct"] == 0
    assert v["BD-H3-3A-no-peptide"]["parse_fail"] == 1 and v["BD-H3-3A-no-peptide"]["correct"] == 0
    tri = next(s for s in log.results.scores if s.name == "correct").metrics
    naive = (0.6 * 0.4 / 4) ** 0.5                                  # standard error if the 5 rows were independent
    assert tri["stderr"].value != pytest.approx(naive)             # clustered by gene_cluster, so it is not the naive one
    cal = next(s for s in log.results.scores if s.name == "calibration_scorer").metrics
    assert cal["brier_triage"].value == pytest.approx((0.05**2 + 0.9**2 + 0.1**2 + 0.1**2) / 4)
