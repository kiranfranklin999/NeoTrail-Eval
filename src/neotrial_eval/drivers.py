"""Driver-gene classes (oncogene / tumour suppressor) from a frozen, dated source.

Two sources:
  oncokb  OncoKB's public cancer gene list (default). Downloaded, then frozen with its download date,
          OncoKB data version and a SHA-256 checksum.
  custom  Your own YAML file with three lists: oncogene, tumour_suppressor, oncogene_and_tsg.

Only the genes the benchmark uses are written to data/driver_genes.json, so the repo never carries the
whole OncoKB list. The OncoKB licence terms for redistribution are UNVERIFIED: check them before you
make the repository public, or switch to a custom list.
"""
from __future__ import annotations

import hashlib
import json
import urllib.request
from datetime import date, datetime, timezone
from pathlib import Path

import yaml

DRIVER_PATH = Path(__file__).resolve().parents[2] / "data" / "driver_genes.json"
ONCOKB_LIST_URL = "https://www.oncokb.org/api/v1/utils/cancerGeneList"
ONCOKB_INFO_URL = "https://www.oncokb.org/api/v1/info"
LICENCE_NOTE = ("UNVERIFIED: OncoKB redistribution terms were not readable from the site. "
                "Check https://www.oncokb.org/terms before publishing this file.")
CLASSES = ("oncogene", "tumour_suppressor", "oncogene_and_tsg", "none")
ONCOKB_MAP = {"ONCOGENE": "oncogene", "TSG": "tumour_suppressor", "ONCOGENE_AND_TSG": "oncogene_and_tsg"}
# Anything else OncoKB says (INSUFFICIENT_EVIDENCE, NEITHER, null) or does not list becomes "none".


def _get(url: str) -> bytes:
    req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "neotrial-eval/0.1"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return r.read()


def classify_oncokb(symbols: list[str], oncokb_genes: list[dict]) -> dict[str, dict]:
    by_symbol = {g["hugoSymbol"]: g for g in oncokb_genes}
    by_alias = {a: g for g in oncokb_genes for a in (g.get("geneAliases") or [])}
    out = {}
    for s in symbols:
        g, via = by_symbol.get(s), "symbol"
        if g is None and s in by_alias:
            g, via = by_alias[s], "alias"          # fallback; recorded so you can audit it
        gene_type = g.get("geneType") if g else None
        out[s] = {"driver_class": ONCOKB_MAP.get(gene_type, "none"), "in_source_list": g is not None,
                  "source_gene_type": gene_type, "matched_via": via if g else None}
    return out


def load_custom_list(path: Path) -> dict[str, str]:
    cfg = yaml.safe_load(Path(path).read_text(encoding="utf-8")) or {}
    mapping: dict[str, str] = {}
    for key, label in (("oncogene", "oncogene"), ("tumour_suppressor", "tumour_suppressor"),
                       ("oncogene_and_tsg", "oncogene_and_tsg")):
        for gene in cfg.get(key) or []:
            if gene in mapping:
                raise ValueError(f"{gene} appears in two lists ({mapping[gene]} and {label}); "
                                 "put genes that are both in oncogene_and_tsg")
            mapping[gene] = label
    return mapping


def build_driver_table(symbols: list[str], custom_path: Path | None = None, path: Path = DRIVER_PATH) -> dict:
    if custom_path is None:
        raw = _get(ONCOKB_LIST_URL)
        info = json.loads(_get(ONCOKB_INFO_URL))
        genes = json.loads(raw)
        table = {
            "source": "oncokb", "source_url": ONCOKB_LIST_URL,
            "oncokb_data_version": info.get("dataVersion"), "n_genes_in_source": len(genes),
            "sha256": hashlib.sha256(raw).hexdigest(), "licence_note": LICENCE_NOTE,
            "genes": classify_oncokb(symbols, genes),
        }
    else:
        custom = load_custom_list(custom_path)
        table = {
            "source": "custom", "source_file": Path(custom_path).name,    # file name only, never the full path
            "n_genes_in_source": len(custom), "sha256": hashlib.sha256(Path(custom_path).read_bytes()).hexdigest(),
            "licence_note": "Your own list: you are responsible for its licence.",
            "genes": {s: {"driver_class": custom.get(s, "none"), "in_source_list": s in custom,
                          "source_gene_type": custom.get(s), "matched_via": "symbol" if s in custom else None}
                      for s in symbols},
        }
    table = {"download_date": date.today().isoformat(),
             "retrieved_at_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"), **table}
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(table, indent=1, ensure_ascii=False), encoding="utf-8")
    return table


def load_driver_table(path: Path = DRIVER_PATH) -> dict:
    return json.loads(Path(path).read_text(encoding="utf-8"))


def driver_class(table: dict, symbol: str) -> str:
    return table["genes"][symbol]["driver_class"]
