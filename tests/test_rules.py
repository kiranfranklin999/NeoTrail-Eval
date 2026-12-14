import pytest

from neotrial_eval.rules import binding_status, expression_status, load_thresholds, rule_text, triage
from neotrial_eval.schema import CandidateRow

T = load_thresholds()


def row(driver="none", antigen="TSA", ic50_i=None, el_i=None, ic50_ii=None, el_ii=None,
        alt=20, ref=100, tpm=None):
    expr = {"rna_alt_reads": alt, "rna_ref_reads": ref} if antigen == "TSA" else {"rna_tpm": tpm}
    return CandidateRow(row_id="t", gene_symbol="X", driver_class=driver, antigen_class=antigen,
                        netmhcpan_ic50_nm=ic50_i, netmhcpan_el_rank=el_i,
                        netmhciipan_ic50_nm=ic50_ii, netmhciipan_el_rank=el_ii,
                        cancer_type="x", **expr)


A, L, D, O = "actionable", "actionable_low_priority", "disqualified", "out_of_scope"


@pytest.mark.parametrize("r,expected", [
    # --- class I IC50 edges (non-driver, expressed): strong < 50, weak <= 500
    (row(ic50_i=10), A),
    (row(ic50_i=49.9), A),
    (row(ic50_i=50), L),            # 50 is not < 50: weak
    (row(ic50_i=500), L),           # 500 is still weak
    (row(ic50_i=500.1), D),
    # --- class I EL-rank edges: strong < 0.5, weak <= 2
    (row(el_i=0.49), A),
    (row(el_i=0.5), L),             # 0.5 is not < 0.5
    (row(el_i=2.0), L),
    (row(el_i=2.01), D),
    # --- IC50 OR EL rank: one passing metric is enough (IC50 poor, EL strong)
    (row(ic50_i=800, el_i=0.3), A),
    (row(ic50_i=20, el_i=9.0), A),
    # --- class II edges: strong < 1, weak <= 5 (EL); IC50 uses the same cut-offs as class I
    (row(ic50_ii=30), A),           # class II only: still evaluated
    (row(el_ii=1.0), L),
    (row(el_ii=5.0), L),
    (row(el_ii=5.01), D),
    # --- better class wins
    (row(ic50_i=800, el_i=5.0, ic50_ii=200), L),               # I none, II weak
    (row(ic50_i=300, ic50_ii=20), A),                          # I weak, II strong
    # --- no peptide at all
    (row(), O),
    (row(driver="oncogene"), O),
    # --- TSA expression: expressed if alt > 2; alt+ref = 0 means unknown
    (row(ic50_i=10, alt=2), D),
    (row(ic50_i=10, alt=3), A),
    (row(ic50_i=10, alt=0, ref=0), L),
    (row(ic50_i=10, alt=None, ref=None), L),
    (row(ic50_i=10, alt=0, ref=80), D),                       # covered, not seen: absent
    # --- TAA expression: absent < 1, sufficient >= 10
    (row(antigen="TAA", ic50_i=10, tpm=10), A),
    (row(antigen="TAA", ic50_i=10, tpm=9.99), L),
    (row(antigen="TAA", ic50_i=10, tpm=1), L),
    (row(antigen="TAA", ic50_i=10, tpm=0.99), D),
    (row(antigen="TAA", ic50_i=10, tpm=None), L),
    # --- drivers (oncogene / TSG): never disqualified
    (row(driver="oncogene", ic50_i=10), A),
    (row(driver="tumour_suppressor", ic50_i=300), A),          # weak binder is enough
    (row(driver="oncogene_and_tsg", ic50_i=10), A),
    (row(driver="tumour_suppressor", ic50_i=4000, el_i=3.0, ic50_ii=5000, el_ii=14), L),   # driver, no binder
    (row(driver="oncogene", ic50_i=10, alt=2), L),             # driver, RNA absent
    (row(driver="oncogene", ic50_i=4000, el_i=3.0, alt=2), L), # driver, no binder AND no RNA
    (row(driver="oncogene", ic50_i=10, alt=0, ref=0), A),      # unknown RNA is not absent
    (row(driver="tumour_suppressor", antigen="TAA", ic50_i=300, tpm=5), A),   # marginal TPM
])
def test_triage(r, expected):
    assert triage(r, T) == expected


def test_same_numbers_different_driver_class_flips_label():
    """The minimal pair behind construct B: only driver_class changes."""
    base = dict(ic50_i=10, alt=2)                              # RNA absent
    assert triage(row(driver="none", **base), T) == D
    assert triage(row(driver="oncogene", **base), T) == L


def test_binding_status_reports_best_class():
    assert binding_status(row(ic50_i=800, el_i=5.0, ic50_ii=20), T) == "strong"


def test_expression_status_tsa_zero_alt_with_coverage_is_absent():
    assert expression_status(row(alt=0, ref=80), T) == "absent"


def test_class_mismatch_rejected():
    with pytest.raises(ValueError):
        CandidateRow(row_id="t", gene_symbol="KRAS", driver_class="oncogene", antigen_class="TSA",
                     rna_tpm=5.0, cancer_type="x")


def test_rule_text_mentions_every_threshold():
    text = rule_text(T)
    for needle in ("50 nM", "500 nM", "0.5%", "2.0%", "1.0%", "5.0%", "rna_alt_reads > 2", "TPM >= 10"):
        assert needle in text, needle


# --- TAA with no peptide: judged on TPM and prior clinical evidence (user brief 2026-12-07)
@pytest.mark.parametrize("tpm,evidence,expected", [
    (3, True, A),          # expressed + evidence
    (1825, True, A),
    (3, False, L),         # expressed, no evidence
    (0, False, D),         # not expressed, no evidence
    (1.9, False, D),
    (2, False, D),         # boundary: expressed means TPM > 2
    (2.01, False, L),
    (0, True, L),          # not expressed but evidence: gap in the brief, our proposal
    (3, None, O),          # evidence unknown: cannot judge
    (None, True, O),       # TPM unknown
])
def test_taa_no_peptide(tpm, evidence, expected):
    assert triage(row(antigen="TAA", tpm=tpm), T, clinical_evidence=evidence) == expected


def test_taa_no_peptide_ignores_driver():
    assert triage(row(driver="oncogene", antigen="TAA", tpm=0), T, clinical_evidence=False) == D


def test_taa_with_peptide_keeps_the_old_rule_and_ignores_evidence():
    r = row(antigen="TAA", tpm=50, ic50_i=10)
    assert triage(r, T) == triage(r, T, clinical_evidence=False) == A


def test_tsa_without_peptide_stays_out_of_scope():
    assert triage(row(), T, clinical_evidence=True) == O


def test_rule_text_states_the_taa_rule():
    assert "TPM > 2" in rule_text(T)
