"""Run the benchmark: every model x {closed-book, tools}, with repeats. This is the (paid) M3 run.

    python scripts/run_experiment.py --models anthropic/<m>,openai/<m>,ollama/<m> --limit 5      # pilot first
    python scripts/run_experiment.py --models ... --epochs 3                                      # full run
    python scripts/run_experiment.py --models mockllm/model --limit 3                             # plumbing check, free

Keys come from the environment (ANTHROPIC_API_KEY, OPENAI_API_KEY, ...). Local servers: use ollama/<m> or
openai-api/<name>/<m> with --base-url. Logs go to --log-dir (default logs/run-<date>); then run analyze.py.
"""
from __future__ import annotations

import argparse
import sys
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from inspect_ai import eval  # noqa: E402

from neotrial_eval.tasks import neotrial_closed_book, neotrial_tools  # noqa: E402

ARMS = {"closed_book": neotrial_closed_book, "tools": neotrial_tools}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--models", required=True, help="comma-separated inspect model names")
    ap.add_argument("--arms", default="closed_book,tools")
    ap.add_argument("--limit", type=int, help="first N samples only (use for a cost pilot)")
    ap.add_argument("--epochs", type=int, default=1, help="repeats per sample (shows run-to-run noise)")
    ap.add_argument("--base-url", help="for local OpenAI-compatible servers")
    ap.add_argument("--log-dir", default=str(ROOT / "logs" / f"run-{date.today()}"))
    a = ap.parse_args()
    tasks = [ARMS[x](limit=a.limit) for x in a.arms.split(",")]
    for m in a.models.split(","):
        eval(tasks, model=m, epochs=a.epochs, log_dir=a.log_dir, model_base_url=a.base_url, display="plain")
    print(f"logs in {a.log_dir}  ->  python scripts/analyze.py {a.log_dir}")


if __name__ == "__main__":
    main()
