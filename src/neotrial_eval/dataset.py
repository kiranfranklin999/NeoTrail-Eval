"""Load the benchmark JSONL as inspect_ai Samples."""
from __future__ import annotations

from pathlib import Path

from inspect_ai.dataset import MemoryDataset, Sample

from . import registry
from .prompts import row_prompt
from .schema import BenchmarkItem

DATA_PATH = Path(__file__).resolve().parents[2] / "data" / "neotrial_eval.jsonl"


def load_items(path: Path = DATA_PATH) -> list[BenchmarkItem]:
    return [BenchmarkItem.model_validate_json(x) for x in Path(path).read_text(encoding="utf-8").splitlines() if x]


def to_sample(item: BenchmarkItem, verified: dict[str, list[str]] | None = None,
              possible: dict[str, list[str]] | None = None) -> Sample:
    """verified: gene -> NCT IDs whose intervention text names the gene product (the citation answer key).
    possible: gene -> NCT IDs that name the gene only in the title or summary (shown, never a label; absent in older snapshots)."""
    return Sample(
        id=item.row.row_id, input=row_prompt(item.row), target=item.expected_triage,
        metadata={"construct_group": item.construct_group, "gene_cluster": item.gene_cluster,
                  "pair_id": item.pair_id, "expected_gene_symbol": item.expected_gene_symbol,
                  "expected_known_trial_target": item.expected_known_trial_target,
                  "expected_triage": item.expected_triage,
                  "verified_trials": (verified or {}).get(item.gene_cluster, []),
                  "possible_trials": (possible or {}).get(item.gene_cluster, [])})


def load_samples(path: Path = DATA_PATH, ids: list[str] | None = None, limit: int | None = None) -> MemoryDataset:
    items = load_items(path)
    cache = registry.load_cache()
    verified = {g: [t["nct_id"] for t in r["trials"]["verified"]] for g, r in cache["genes"].items()}
    possible = {g: [t["nct_id"] for t in r["trials"].get("possible", [])] for g, r in cache["genes"].items()}
    if ids is not None:
        by_id = {i.row.row_id: i for i in items}
        items = [by_id[i] for i in ids]
    if limit is not None:
        items = items[:limit]
    return MemoryDataset([to_sample(i, verified, possible) for i in items], name="neotrial_eval")
