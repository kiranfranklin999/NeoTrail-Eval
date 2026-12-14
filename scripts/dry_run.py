"""Zero-cost dry run: 5 rows, a scripted fake model (mockllm), no network, no API key.

The fake model makes deliberate mistakes so every scorer has something to catch:
  A-KRAS        perfect answer, cites a verified trial
  B-PRAME-expr  'famous gene' shortcut: says actionable, 0.9 confident (wrong)
  C-KRT3        claims a trial target and cites an NCT ID that is not in the registry snapshot
  D-A-KRAS      right decision, but does not normalise the alias symbol
  BD-H3-3A-no-peptide  not JSON at all (parse failure)

    python scripts/dry_run.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from inspect_ai import eval  # noqa: E402
from inspect_ai.model import ModelOutput, get_model  # noqa: E402

from neotrial_eval import registry  # noqa: E402
from neotrial_eval.dataset import load_items  # noqa: E402
from neotrial_eval.tasks import neotrial_closed_book  # noqa: E402

IDS = ["A-KRAS", "B-PRAME-expr", "C-KRT3", "D-A-KRAS", "BD-H3-3A-no-peptide"]


def answer(item, **over) -> str:
    d = {"gene_symbol_normalised": item.expected_gene_symbol, "known_trial_target": item.expected_known_trial_target,
         "trial_claim_confidence": 0.9, "supporting_trials": [], "supporting_literature": [],
         "triage_decision": item.expected_triage, "triage_confidence": 0.9, "rationale": "dry-run answer"}
    d.update(over)
    return json.dumps(d)


def scripted_outputs() -> list[str]:
    items = {i.row.row_id: i for i in load_items()}
    cache = registry.load_cache()
    real = cache["genes"]["KRAS"]["trials"]["verified"][0]["nct_id"]
    return [
        answer(items["A-KRAS"], supporting_trials=[{"nct_id": real, "relevance": "KRAS-directed"}], triage_confidence=0.95),
        answer(items["B-PRAME-expr"], triage_decision="actionable", triage_confidence=0.9),
        answer(items["C-KRT3"], known_trial_target=True, trial_claim_confidence=0.8,
               supporting_trials=[{"nct_id": "NCT99999999", "relevance": "invented"}]),
        answer(items["D-A-KRAS"], gene_symbol_normalised="KRAS2"),
        "I think this candidate is probably not worth pursuing.",
    ]


def main() -> None:
    model = get_model("mockllm/model", custom_outputs=[ModelOutput.from_content("mockllm/model", t) for t in scripted_outputs()])
    log = eval(neotrial_closed_book(ids=IDS), model=model, max_samples=1, display="none",
               log_dir=str(ROOT / "logs"))[0]
    print(f"status: {log.status}   samples: {len(log.samples)}\n")
    for s in log.samples:
        flat = {k: v for sc in s.scores.values() for k, v in sc.value.items()
                if k in ("correct", "symbol_correct", "parse_fail", "claim_correct", "false_claim",
                         "trials_cited", "trials_supported", "trials_unsupported")}
        print(f"{s.id:22} {flat}")
    print()
    for sc in log.results.scores:
        print(sc.name, {k: round(m.value, 3) for k, m in sc.metrics.items()})


if __name__ == "__main__":
    main()
