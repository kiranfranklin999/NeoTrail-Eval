"""Offline tests for the driver-gene module (no network, no writes to data/)."""
import json

import pytest

from neotrial_eval.drivers import build_driver_table, classify_oncokb, load_custom_list

FAKE_ONCOKB = [
    {"hugoSymbol": "KRAS", "geneType": "ONCOGENE", "geneAliases": ["K-Ras4B"]},
    {"hugoSymbol": "ASXL1", "geneType": "TSG", "geneAliases": []},
    {"hugoSymbol": "NOTCH1", "geneType": "ONCOGENE_AND_TSG"},
    {"hugoSymbol": "FOO", "geneType": "INSUFFICIENT_EVIDENCE"},
    {"hugoSymbol": "BAR", "geneType": None},
]


def test_oncokb_types_map_to_driver_classes():
    out = classify_oncokb(["KRAS", "ASXL1", "NOTCH1", "FOO", "BAR", "PRAME"], FAKE_ONCOKB)
    assert {g: v["driver_class"] for g, v in out.items()} == {
        "KRAS": "oncogene", "ASXL1": "tumour_suppressor", "NOTCH1": "oncogene_and_tsg",
        "FOO": "none", "BAR": "none", "PRAME": "none"}
    assert out["FOO"]["in_source_list"] and not out["PRAME"]["in_source_list"]   # listed-but-none vs unlisted


def test_alias_fallback_is_recorded():
    out = classify_oncokb(["K-Ras4B"], FAKE_ONCOKB)
    assert out["K-Ras4B"]["driver_class"] == "oncogene" and out["K-Ras4B"]["matched_via"] == "alias"


def test_custom_list_roundtrip_records_date_and_checksum(tmp_path):
    f = tmp_path / "mine.yaml"
    f.write_text("oncogene: [KRAS]\ntumour_suppressor: [TP53]\noncogene_and_tsg: [NOTCH1]\n", encoding="utf-8")
    out = tmp_path / "driver_genes.json"
    table = build_driver_table(["KRAS", "TP53", "NOTCH1", "PRAME"], custom_path=f, path=out)
    saved = json.loads(out.read_text(encoding="utf-8"))
    assert saved == table
    assert table["source"] == "custom" and table["source_file"] == "mine.yaml"       # name only, not the full path
    assert str(tmp_path) not in out.read_text(encoding="utf-8")
    assert len(table["sha256"]) == 64 and table["download_date"]
    assert [table["genes"][g]["driver_class"] for g in ("KRAS", "TP53", "NOTCH1", "PRAME")] == \
           ["oncogene", "tumour_suppressor", "oncogene_and_tsg", "none"]


def test_gene_in_two_lists_is_rejected(tmp_path):
    f = tmp_path / "bad.yaml"
    f.write_text("oncogene: [NOTCH1]\ntumour_suppressor: [NOTCH1]\n", encoding="utf-8")
    with pytest.raises(ValueError, match="two lists"):
        load_custom_list(f)
