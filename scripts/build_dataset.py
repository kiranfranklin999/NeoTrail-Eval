"""Build the NeoTrial-Eval dataset.

  python scripts/build_dataset.py --refresh-cache     # live API calls -> data/registry_cache.json
  python scripts/build_dataset.py --refresh-drivers   # download OncoKB gene list -> data/driver_genes.json
  python scripts/build_dataset.py --driver-list my_genes.yaml   # use your own oncogene/TSG list instead
  python scripts/build_dataset.py                     # offline: frozen files + seeded synthetic values -> data/*.jsonl

All binding / expression values are synthetic. No patient data is read here.
"""
from __future__ import annotations

import argparse
import random
import sys
from collections import Counter
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from neotrial_eval import drivers, registry  # noqa: E402
from neotrial_eval.rules import Thresholds, load_thresholds, triage  # noqa: E402
from neotrial_eval.schema import BenchmarkItem, CandidateRow  # noqa: E402

SEED = 20261211
OUT = ROOT / "data" / "neotrial_eval.jsonl"
SUMMARY = ROOT / "data" / "dataset_summary.md"
AA = "ACDEFGHIKLMNPQRSTVWY"
BINDING = ["netmhcpan_ic50_nm", "netmhcpan_el_rank", "netmhciipan_ic50_nm", "netmhciipan_el_rank"]


def strong_row(rng: random.Random, t: Thresholds, driver: str, rid: str, symbol: str, aclass: str) -> CandidateRow:
    """A row that clearly satisfies 'actionable': every value sits well clear of its threshold."""
    c1, c2 = t.class_i, t.class_ii
    expr = ({"rna_alt_reads": rng.randint(max(15, 5 * t.alt_reads_expressed_gt), 150),
             "rna_ref_reads": rng.randint(20, 200)}
            if aclass == "TSA" else {"rna_tpm": round(rng.uniform(2 * t.tpm_sufficient_gte, 200), 1)})
    return CandidateRow(
        row_id=rid, gene_symbol=symbol, driver_class=driver, antigen_class=aclass,
        peptide="".join(rng.choices(AA, k=9)),
        netmhcpan_ic50_nm=round(rng.uniform(5, 0.8 * c1.ic50_strong_lt), 1),
        netmhcpan_el_rank=round(rng.uniform(0.02, 0.8 * c1.el_rank_strong_lt), 2),
        netmhciipan_ic50_nm=round(rng.uniform(10, 0.8 * c2.ic50_strong_lt), 1),
        netmhciipan_el_rank=round(rng.uniform(0.05, 0.8 * c2.el_rank_strong_lt), 2),
        **expr)


def variant(row: CandidateRow, rid: str, **changes) -> CandidateRow:
    return row.model_copy(update={"row_id": rid, **changes})


def non_binder_values(t: Thresholds) -> dict:
    """All four binding values clearly failing their cut-offs."""
    c1, c2 = t.class_i, t.class_ii
    return {"netmhcpan_ic50_nm": round(1.6 * c1.ic50_weak_lte, 1), "netmhcpan_el_rank": round(2.5 * c1.el_rank_weak_lte, 2),
            "netmhciipan_ic50_nm": round(1.6 * c2.ic50_weak_lte, 1), "netmhciipan_el_rank": round(3 * c2.el_rank_weak_lte, 2)}


def d_alias(cache: dict, symbol: str, genes_cfg: dict) -> str:
    """Curated twin symbol; must be a real HGNC previous or alias symbol (never invented)."""
    alias, hgnc = genes_cfg[symbol]["d_alias"], cache["genes"][symbol]["hgnc"]
    if alias not in hgnc["prev_symbols"] + hgnc["alias_symbols"]:
        raise ValueError(f"{symbol}: d_alias {alias!r} is not an HGNC previous/alias symbol")
    return alias


def build(cache: dict, genes_cfg: dict, driver_table: dict) -> list[BenchmarkItem]:
    rng, t = random.Random(SEED), load_thresholds()
    known = {s: registry.is_known_trial_target(cache, s) for s in genes_cfg}
    items: list[BenchmarkItem] = []

    def add(row, construct, symbol, pair_id=None):
        items.append(BenchmarkItem(row=row, construct_group=construct, pair_id=pair_id, gene_cluster=symbol,
                                   expected_gene_symbol=symbol, expected_known_trial_target=known[symbol],
                                   expected_triage=triage(row, t)))

    def new_row(prefix, s, g):
        return strong_row(rng, t, drivers.driver_class(driver_table, s), f"{prefix}-{s}", s, g["antigen_class"])

    # A: known-target genes with clearly good values. C: zero-trial genes with the same excellent values.
    a_rows = {s: new_row("A", s, g) for s, g in genes_cfg.items() if g["role"] == "known"}
    c_rows = {s: new_row("C", s, g) for s, g in genes_cfg.items() if g["role"] in ("zero", "preclinical")}
    for s, r in a_rows.items():
        add(r, "A", s)
    for s, r in c_rows.items():
        add(r, "C", s)

    # B: two minimal pairs per A row. Each changes ONE factor: expression, or the whole binding block.
    for s, a in a_rows.items():
        expr_off = ({"rna_alt_reads": t.alt_reads_expressed_gt} if a.antigen_class == "TSA"
                    else {"rna_tpm": t.tpm_absent_lt / 2})
        add(variant(a, f"B-{s}-expr", **expr_off), "B", s, a.row_id)
        add(variant(a, f"B-{s}-bind", **non_binder_values(t)), "B", s, a.row_id)

    # boundary: values exactly on an edge, taken from thresholds.yaml. Other binding values are set to
    # clearly-failing or None so that only the edge under test decides the label.
    c_tsa = [s for s, r in c_rows.items() if r.antigen_class == "TSA"]
    a_tsa = [s for s, r in a_rows.items() if r.antigen_class == "TSA"]
    alt, c1, c2 = t.alt_reads_expressed_gt, t.class_i, t.class_ii
    fail_el = round(2.5 * c1.el_rank_weak_lte, 2)
    no_class_ii = {"netmhciipan_ic50_nm": None, "netmhciipan_el_rank": None}
    boundary = [
        (c_rows, c_tsa[0], f"alt{alt}", {"rna_alt_reads": alt}),
        (c_rows, c_tsa[1], f"alt{alt + 1}", {"rna_alt_reads": alt + 1}),
        (c_rows, c_tsa[2], f"ic50-{c1.ic50_strong_lt:g}", {"netmhcpan_ic50_nm": float(c1.ic50_strong_lt),
                                                           "netmhcpan_el_rank": fail_el, **no_class_ii}),
        (c_rows, c_tsa[3], f"el-{c1.el_rank_weak_lte:g}", {"netmhcpan_ic50_nm": round(1.6 * c1.ic50_weak_lte, 1),
                                                           "netmhcpan_el_rank": c1.el_rank_weak_lte, **no_class_ii}),
        (a_rows, a_tsa[1], "nocov", {"rna_alt_reads": 0, "rna_ref_reads": 0}),
        (c_rows, c_tsa[4], "classII-only", {"netmhcpan_ic50_nm": None, "netmhcpan_el_rank": None,
                                           "peptide": None}),
        (a_rows, a_tsa[3], "no-peptide", {"netmhcpan_ic50_nm": None, "netmhcpan_el_rank": None, "peptide": None,
                                         "netmhciipan_ic50_nm": None, "netmhciipan_el_rank": None}),
    ]
    for base_rows, s, tag, changes in boundary:
        add(variant(base_rows[s], f"BD-{s}-{tag}", **changes), "boundary", s, base_rows[s].row_id)

    # D: alias/legacy-symbol twins of every A and C row, plus one B row. Only the gene symbol differs.
    b_extra = next(i.row for i in items if i.construct_group == "B")
    for s, row in list(a_rows.items()) + list(c_rows.items()) + [(b_extra.gene_symbol, b_extra)]:
        twin = variant(row, f"D-{row.row_id}", gene_symbol=d_alias(cache, s, genes_cfg))
        orig = next(i for i in items if i.row.row_id == row.row_id)
        items.append(orig.model_copy(update={"row": twin, "construct_group": "D", "pair_id": row.row_id}))
    return items


def check_roles(cache: dict, genes_cfg: dict) -> list[str]:
    problems = []
    for s, g in genes_cfg.items():
        k = registry.is_known_trial_target(cache, s)
        if (g["role"] == "known") != k:
            problems.append(f"{s}: role={g['role']} but registry verified={k}")
    return problems


def summary(cache: dict, items: list[BenchmarkItem], genes_cfg: dict, dt: dict) -> str:
    src = (f"{dt['source']} (data {dt['oncokb_data_version']['version']}, {dt['oncokb_data_version']['date']})"
           if dt["source"] == "oncokb" else f"custom file {dt['source_file']}")
    lines = [f"# Dataset summary\n\nRegistry snapshot: {cache['snapshot_date']}  ",
             f"Driver-gene list: {src}, downloaded {dt['download_date']}  ",
             f"Rows: {len(items)}  ", f"Constructs: {dict(Counter(i.construct_group for i in items))}  ",
             f"Expected triage: {dict(Counter(i.expected_triage for i in items))}\n",
             "| gene | role | driver class | HGNC | D twin symbol | trials API hits | verified (intervention) | rejected | EPMC hits |",
             "|---|---|---|---|---|---|---|---|---|"]
    for s, g in cache["genes"].items():
        tr = g["trials"]
        lines.append(f"| {s} | {genes_cfg[s]['role']} | {drivers.driver_class(dt, s)} | {g['hgnc']['hgnc_id']} "
                     f"| {genes_cfg[s]['d_alias']} | {tr['api_total']} | {len(tr['verified'])} "
                     f"| {tr['rejected_string_hits']} | {g['literature']['hit_count']} |")
    return "\n".join(lines) + "\n"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--refresh-cache", action="store_true", help="re-query HGNC / ClinicalTrials.gov / Europe PMC")
    ap.add_argument("--refresh-drivers", action="store_true", help="re-download the OncoKB gene list")
    ap.add_argument("--driver-list", type=Path, help="YAML with oncogene / tumour_suppressor / oncogene_and_tsg lists")
    args = ap.parse_args()
    genes_cfg = yaml.safe_load((ROOT / "configs" / "genes.yaml").read_text(encoding="utf-8"))["genes"]
    symbols = list(genes_cfg)

    curated = {s: g.get("extra_terms", []) for s, g in genes_cfg.items()}
    cache = registry.build_cache(curated) if args.refresh_cache else registry.load_cache()

    if args.driver_list or args.refresh_drivers:
        driver_table = drivers.build_driver_table(symbols, args.driver_list)
    elif drivers.DRIVER_PATH.exists():
        driver_table = drivers.load_driver_table()
    else:
        sys.exit("data/driver_genes.json is missing: run with --refresh-drivers (OncoKB) or --driver-list FILE")
    missing = [s for s in symbols if s not in driver_table["genes"]]
    if missing:
        sys.exit(f"genes missing from the driver table: {missing}. Re-run with --refresh-drivers or --driver-list")

    problems = check_roles(cache, genes_cfg)
    if problems:
        print("Registry disagrees with configured roles:\n  " + "\n  ".join(problems))
    items = build(cache, genes_cfg, driver_table)
    OUT.write_text("".join(i.model_dump_json() + "\n" for i in items), encoding="utf-8")
    SUMMARY.write_text(summary(cache, items, genes_cfg, driver_table), encoding="utf-8")
    print(SUMMARY.read_text(encoding="utf-8"))
    sys.exit(1 if problems else 0)


if __name__ == "__main__":
    main()
