"""Ingest tests use a synthetic workbook built in tmp_path: no real file, no real values."""
import openpyxl
import pytest

from neotrial_eval.ingest import COLUMNS, IngestError, read_candidates
from neotrial_eval.rules import load_thresholds, triage

HEADER = list(COLUMNS.values()) + ["Chromosome", "Start_Position"]


def make(tmp_path, rows, header=HEADER):
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.append(["Band"] + [None] * (len(header) - 1))      # merged-band style first line
    ws.append(header)
    for r in rows:
        ws.append([dict(zip(HEADER, r)).get(h) for h in header])
    p = tmp_path / "x.xlsx"
    wb.save(p)
    return p


def row(gene="GENEA", gt="ONCOGENE", ic50=20, el=0.2, alt=30, ref=100):
    d = {"Hugo_Symbol": gene, "Gene Type": gt, "Best IC50 MHC1": ic50, "Best EL rank": el,
         "Best IC50 alleles MHC1": "HLA-A*02:01", "Corresponding MT peptide Best IC50 MHC1": "AAAAAAAAA",
         "TotalNonRef / RNA reads": alt, "TotalRef (RNA reference reads)": ref, "Chromosome": "9", "Start_Position": 1}
    return [d.get(h) for h in HEADER]


@pytest.mark.parametrize("gt,want", [("Others", "none"), ("ONCOGENE", "oncogene"), ("TSG", "tumour_suppressor"),
                                     ("ONCOGENE_AND_TSG", "oncogene_and_tsg"), (" tsg ", "tumour_suppressor")])
def test_gene_type_maps_to_driver_class(tmp_path, gt, want):
    assert read_candidates(make(tmp_path, [row(gt=gt)]))[0].driver_class == want


@pytest.mark.parametrize("gt", [None, "", "Driver", "ONCOGENIC"])
def test_blank_or_unknown_gene_type_is_an_error(tmp_path, gt):
    with pytest.raises(IngestError, match="Gene Type"):
        read_candidates(make(tmp_path, [row(gt=gt)]))


def test_missing_gene_type_column_is_an_error(tmp_path):
    header = [h for h in HEADER if h != "Gene Type"]
    with pytest.raises(IngestError, match="missing columns"):
        read_candidates(make(tmp_path, [row()], header))


def test_ids_are_sequential_and_location_columns_are_not_read(tmp_path):
    out = read_candidates(make(tmp_path, [row("G1"), row("G2")]))
    assert [r.row_id for r in out] == ["ROW-001", "ROW-002"]
    assert "Start_Position" not in out[0].model_dump_json() and "Chromosome" not in out[0].model_dump_json()


def test_prioritisation_follows_gene_type(tmp_path):
    t = load_thresholds()
    # same weak evidence (no binder, no RNA): driver is low priority, 'Others' is disqualified
    rows = [row("D1", "TSG", ic50=900, el=9, alt=0 + 1, ref=100), row("N1", "Others", ic50=900, el=9, alt=1, ref=100)]
    labels = [triage(r, t) for r in read_candidates(make(tmp_path, rows))]
    assert labels == ["actionable_low_priority", "disqualified"]


def test_silent_mutation_has_no_binding(tmp_path):
    r = read_candidates(make(tmp_path, [row(ic50=None, el=None)]))[0]
    assert triage(r, load_thresholds()) == "out_of_scope"
