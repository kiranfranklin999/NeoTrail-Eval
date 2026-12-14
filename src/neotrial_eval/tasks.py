"""inspect_ai tasks: the same dataset and scorers, with and without tools.

    inspect eval src/neotrial_eval/tasks.py@neotrial_closed_book --model <provider/model>
    inspect eval src/neotrial_eval/tasks.py@neotrial_tools       --model <provider/model>
"""
from __future__ import annotations

from inspect_ai import Task, task
from inspect_ai.solver import generate, system_message, use_tools

from .dataset import DATA_PATH, load_samples
from .prompts import as_template, system_prompt
from .rules import load_thresholds
from .scorers import calibration_scorer, citation_scorer, triage_scorer
from .tools import search_clinical_trials, search_literature


def _scorers():
    return [triage_scorer(), citation_scorer(), calibration_scorer()]


@task
def neotrial_closed_book(path: str = str(DATA_PATH), limit: int | None = None, ids: list[str] | None = None) -> Task:
    """The model sees only the candidate and the rubric. No tools."""
    return Task(dataset=load_samples(path, ids=ids, limit=limit),
                solver=[system_message(as_template(system_prompt(load_thresholds()))), generate()],
                scorer=_scorers(), message_limit=10)


@task
def neotrial_tools(path: str = str(DATA_PATH), limit: int | None = None, ids: list[str] | None = None) -> Task:
    """Same prompt plus two read-only search tools; generate() runs the tool loop until the model answers."""
    return Task(dataset=load_samples(path, ids=ids, limit=limit),
                solver=[system_message(as_template(system_prompt(load_thresholds(), tools=True))),
                        use_tools([search_clinical_trials(), search_literature()]), generate()],
                scorer=_scorers(), message_limit=30)
