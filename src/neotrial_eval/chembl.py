"""Gene -> drugs that act on it (ChEMBL mechanisms), so a trial of "osimertinib" can count for EGFR.

Why: the trial lookup asks whether a trial's INTERVENTIONS name the gene. A trial of a named drug or a research code
("BAY-1161909") never spells its target, so a text match on the gene misses it. ChEMBL curates mechanisms of action:
drug -> target. We go the other way round: gene -> UniProt (from HGNC) -> ChEMBL single-protein human target ->
mechanisms with a DIRECT interaction and a therapeutic role (`direct_interaction` and `disease_efficacy`) -> drug names.
registry.trial_lookup then looks for those drug names in trial interventions.

Limits (also stated in the report and the paper):
  - ChEMBL curates mechanisms for approved drugs and many clinical candidates, not all of them. A code-named compound it
    does not hold (checked: it lists two clinical TTK inhibitors, and not CFI-402257) is still missed.
  - A drug trial is "drug-directed" evidence (an inhibitor or antibody against the gene product). It says nothing about
    vaccines or cell therapies. Cell products ("IMA203 Product") are not in ChEMBL: they stay in the `possible` tier.
  - Polypharmacology: a multi-target drug counts for every target ChEMBL curates for it.
  - Only the best-developed MAX_MOLECULES drugs per gene are used (highest `max_phase` first), and a few names each.
"""
from __future__ import annotations

from typing import Callable

CHEMBL = "https://www.ebi.ac.uk/chembl/api/data"
MAX_MOLECULES = 40
NAMES_PER_MOLECULE = 4
MIN_NAME_LEN = 4
# synonym types worth searching for, best first (research codes and generic names are what trials use)
_TYPE_RANK = {"INN": 0, "USAN": 1, "BAN": 2, "JAN": 3, "RESEARCH_CODE": 4, "TRADE_NAME": 5, "FDA": 6, "OTHER": 7}

Get = Callable[..., dict]


def _usable(name: str) -> bool:
    return len(name) >= MIN_NAME_LEN and any(c.isalpha() for c in name)


def drug_names_for_gene(uniprot_ids: list[str], get: Get) -> dict:
    """{"target_ids": [...], "molecules": [{"chembl_id", "name", "max_phase", "action"}], "names": [...]}.

    Empty lists when ChEMBL has no single-protein human target for the gene. Raises if ChEMBL cannot be reached; the caller
    decides what that means (trial_lookup records chembl_ok = False and carries on)."""
    out = {"target_ids": [], "molecules": [], "names": []}
    mech: dict[str, dict] = {}
    for acc in uniprot_ids[:2]:
        for t in get(f"{CHEMBL}/target.json", {"target_components__accession": acc, "limit": 20}).get("targets", []):
            if t.get("target_type") != "SINGLE PROTEIN" or t.get("organism") != "Homo sapiens":
                continue                                    # not a protein complex or a PPI pair: those mix in other proteins
            out["target_ids"].append(t["target_chembl_id"])
            for m in get(f"{CHEMBL}/mechanism.json", {"target_chembl_id": t["target_chembl_id"], "limit": 200}).get("mechanisms", []):
                if m.get("direct_interaction") and m.get("disease_efficacy"):
                    mol = m.get("parent_molecule_chembl_id") or m.get("molecule_chembl_id")
                    if mol and (mol not in mech or (m.get("max_phase") or 0) > (mech[mol].get("max_phase") or 0)):
                        mech[mol] = m
    best = sorted(mech.items(), key=lambda kv: -(kv[1].get("max_phase") or 0))[:MAX_MOLECULES]
    if not best:
        return out
    mols = get(f"{CHEMBL}/molecule.json", {"molecule_chembl_id__in": ",".join(k for k, _ in best), "limit": MAX_MOLECULES}).get("molecules", [])
    seen: set[str] = set()
    for mol in mols:
        cands = ([(-1, mol["pref_name"])] if mol.get("pref_name") else []) + sorted(
            (_TYPE_RANK.get(s.get("syn_type"), 9), s["molecule_synonym"]) for s in mol.get("molecule_synonyms", []) if s.get("molecule_synonym"))
        picked = []
        for _, name in cands:
            if _usable(name) and name.lower() not in seen:
                seen.add(name.lower())
                picked.append(name)
            if len(picked) >= NAMES_PER_MOLECULE:
                break
        if picked:
            m = mech[mol["molecule_chembl_id"]] if mol["molecule_chembl_id"] in mech else {}
            out["molecules"].append({"chembl_id": mol["molecule_chembl_id"], "name": picked[0], "max_phase": mol.get("max_phase"),
                                     "action": m.get("action_type")})
            out["names"] += picked
    return out
