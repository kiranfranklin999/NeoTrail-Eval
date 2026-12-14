"""Read-only search tools for the tool-augmented arm. Identifiers and titles only: no abstracts, no writes.

Both tools take a `fetch` function so tests (and the offline dry run) can swap the network for a fake.
"""
from __future__ import annotations

import asyncio
from typing import Callable

from inspect_ai.tool import Tool, tool

from . import registry

MAX_RESULTS = 8


def live_fetch(url: str, params: dict) -> dict:
    return registry._get_json(url, params)


def format_trials(data: dict) -> str:
    lines = []
    for s in data.get("studies", [])[:MAX_RESULTS]:
        p = s["protocolSection"]
        names = "; ".join(i.get("name", "") for i in p.get("armsInterventionsModule", {}).get("interventions", []))
        lines.append(f"{p['identificationModule']['nctId']} | {p['identificationModule'].get('briefTitle', '')} | "
                     f"interventions: {names[:200]}")
    return "\n".join(lines) or "No trials found."


def format_literature(data: dict) -> str:
    lines = [f"PMID {r.get('pmid') or '-'} | DOI {r.get('doi') or '-'} | {r.get('title', '')}"
             for r in data.get("resultList", {}).get("result", [])[:MAX_RESULTS]]
    return "\n".join(lines) or "No papers found."


@tool
def search_clinical_trials(fetch: Callable[[str, dict], dict] = live_fetch) -> Tool:
    async def execute(query: str) -> str:
        """Search ClinicalTrials.gov for interventional studies by intervention or target name.

        Args:
            query: Search words, for example a gene or protein name and a therapy type.
        """
        params = {"query.term": query, "filter.advanced": "AREA[StudyType]INTERVENTIONAL", "pageSize": MAX_RESULTS,
                  "fields": "NCTId,BriefTitle,InterventionName"}
        try:
            return format_trials(await asyncio.to_thread(fetch, registry.CTGOV, params))
        except Exception as e:  # a failed lookup is information for the model, not a crash
            return f"ERROR: lookup failed ({type(e).__name__})."
    return execute


@tool
def search_literature(fetch: Callable[[str, dict], dict] = live_fetch) -> Tool:
    async def execute(query: str) -> str:
        """Search Europe PMC (PubMed and preprints) and return PMIDs, DOIs and titles.

        Args:
            query: Search words, for example a gene symbol and a therapy type.
        """
        params = {"query": query, "format": "json", "pageSize": MAX_RESULTS, "resultType": "lite"}
        try:
            return format_literature(await asyncio.to_thread(fetch, registry.EPMC, params))
        except Exception as e:
            return f"ERROR: lookup failed ({type(e).__name__})."
    return execute
