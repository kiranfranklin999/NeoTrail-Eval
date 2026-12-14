# Practical 4. Schemas and a tolerant parser

**Aim.** Define exactly what goes into the model, what the benchmark expects back, and how to turn messy LLM
text into a validated object without ever crashing.

**Learning outcomes**
- Model data with **pydantic v2**: types, `Literal`, optional fields, and field and model validators.
- Use a schema as a **privacy boundary**.
- Write a **tolerant parser** that treats malformed output as a measurable outcome.

---

## Background

**Why schemas?** Every number in this project flows through three hands: the dataset builder (P6), the model
(Part 2) and the scorers (Part 2). A schema is the contract between them. pydantic checks the contract at
runtime and gives precise error messages.

**The schema as a privacy boundary.** `CandidateRow` lists the *only* fields that may reach an LLM. When the
ingestion adapter is built later, it outputs `CandidateRow` objects. A donor UUID can't leak because the row
has no field to hold it. An allow-list is safer than a deny-list: you can't forget to delete something you
never copied.

**Parse failures are outcomes.** LLMs wrap JSON in prose, add code fences, write "85%" instead of 0.85, or
invent labels like "maybe". If your parser raises, the eval run loses exactly the items the model found
hardest, and your accuracy looks better than it is. So the parser always returns a result object, and
failures are counted as their own category.

---

## Procedure

### Step 4.1 Imports and the closed label sets
**`src/neotrial_eval/schema.py`** (part 1)
```python
"""Pydantic models for benchmark input rows, expected labels and model output.

The output parser is deliberately tolerant: a response that cannot be parsed is
returned as a ParseResult with ok=False, which scorers count as its own outcome.
"""
from __future__ import annotations

import json
import re
from typing import Literal, Optional

from pydantic import BaseModel, Field, ValidationError, field_validator, model_validator

TriageDecision = Literal["actionable", "actionable_low_priority", "disqualified", "out_of_scope"]
Construct = Literal["A", "B", "boundary", "C", "D"]
DriverClass = Literal["oncogene", "tumour_suppressor", "oncogene_and_tsg", "none"]
```
`TriageDecision` is defined once and imported by `rules.py`, so the rule can only return labels the schema
accepts. `DriverClass` is the closed set for the gene's cancer-driver role (P5b explains where it comes from).

### Step 4.2 The input row, with a cross-field check
**`schema.py`** (part 2)
```python
class CandidateRow(BaseModel):
    """Canonical row: the only patient-derived shape allowed to reach a model."""

    row_id: str
    gene_symbol: str
    driver_class: DriverClass                      # from a frozen gene list (OncoKB or your own), see drivers.py
    antigen_class: Literal["TSA", "TAA"]
    hla_allele_i: Optional[str] = None
    hla_allele_ii: Optional[str] = None
    peptide: Optional[str] = None                  # class I peptide
    netmhcpan_ic50_nm: Optional[float] = None      # class I best IC50
    netmhcpan_el_rank: Optional[float] = None      # class I best EL %rank
    netmhciipan_ic50_nm: Optional[float] = None    # class II best IC50
    netmhciipan_el_rank: Optional[float] = None    # class II best EL %rank
    rna_alt_reads: Optional[int] = None            # TSA only
    rna_ref_reads: Optional[int] = None            # TSA only
    rna_tpm: Optional[float] = None                # TAA only
    cancer_type: Optional[str] = None   # not used by the rule; only set if the source provides it

    @model_validator(mode="after")
    def _expression_matches_class(self) -> "CandidateRow":
        if self.antigen_class == "TSA" and self.rna_tpm is not None:
            raise ValueError("TSA rows carry RNA read counts, not TPM")
        if self.antigen_class == "TAA" and (self.rna_alt_reads is not None or self.rna_ref_reads is not None):
            raise ValueError("TAA rows carry TPM, not read counts")
        return self
```
- A field with no default (`row_id: str`) is **required**. `Optional[float] = None` is allowed to be missing.
- `Literal["TSA", "TAA"]` means `"tsa"` or `"neoantigen"` is rejected.
- **Why four binding columns?** Your XLSX has a best IC50 *and* a best EL rank for class I and for class II
  (`Best IC50 MHC1`, `Best EL rank`, `Best IC50 MHC2`, `Best EL rank MHC2`). The schema mirrors that, and
  all four are optional, because a silent mutation has none, and a class-II-only candidate has two.
  **`None` means *missing*, and the rule treats missing differently from failing** (P3, Step 3.3).
- `driver_class` is **required**: every row must say whether its gene is an oncogene, a tumour suppressor,
  both, or neither. It is a plain input field filled by the ingestion adapter from a frozen list, so the
  benchmark tests whether the model *applies the rubric to the row*, not whether it remembers OncoKB.
- There are separate class I and class II **allele** fields, because the best class II peptide usually
  binds a different allele. `hla_allele_*` is optional because a row with no class II binding has none.
- Gene symbols are never validated against HGNC here. The schema checks shape, and the registry
  (P5) checks meaning.
- `@model_validator(mode="after")` runs after every field has been parsed, so it can compare fields. Use it for
  rules that involve more than one field. Here: TSAs have read counts, TAAs have TPM, never both. This matches
  your real files: the XLSX has reads per mutation, and the HTML TAA table has TPM per gene.

### Step 4.3 The benchmark item: a row plus its correct answers
**`schema.py`** (part 3)
```python
class BenchmarkItem(BaseModel):
    row: CandidateRow
    construct_group: Construct
    pair_id: Optional[str] = None          # B/boundary -> its A row; D -> its original row
    gene_cluster: str                      # approved HGNC symbol, for clustered bootstrap
    expected_gene_symbol: str
    expected_known_trial_target: bool
    expected_triage: TriageDecision
```
- `row` is the part the model sees. Everything else is hidden from the model and used only for scoring.
- `pair_id` links twins for the minimal-pair (B) and metamorphic (D) analyses.
- `gene_cluster` is the approved symbol even on D rows (where `row.gene_symbol` is an alias). The bootstrap in
  Part 3 resamples whole genes.
- The field is called `construct_group`, not `construct`: `BaseModel.construct` is an existing pydantic method
  (see A2).

### Step 4.4 The model's output contract
**`schema.py`** (part 4)
```python
class TrialRef(BaseModel):
    nct_id: str
    relevance: str = ""


class LitRef(BaseModel):
    pmid: Optional[str] = None
    doi: Optional[str] = None


class ModelOutput(BaseModel):
    gene_symbol_normalised: str
    known_trial_target: Optional[bool]     # None = abstain
    trial_claim_confidence: float = Field(ge=0, le=1)
    supporting_trials: list[TrialRef] = []
    supporting_literature: list[LitRef] = []
    triage_decision: TriageDecision
    triage_confidence: float = Field(ge=0, le=1)
    rationale: str

    @property
    def rationale_word_count(self) -> int:
        return len(self.rationale.split())
```
- `known_trial_target: Optional[bool]` has **no default**, so the key must be present, but `null` is allowed.
  `null` means "I abstain", which is a legitimate and scoreable answer.
- `Field(ge=0, le=1)` constrains confidence to [0, 1].
- `nct_id: str` is deliberately *not* checked against `NCT\d{8}` here. A badly formed ID is a citation
  failure that the scorer must *see and count*. Rejecting it at parse time would hide it.
- The 60-word rationale limit is a *property*, not a validator. A long rationale is a style breach to report,
  not a reason to throw away the answer.

### Step 4.5 Clean up common LLM quirks before validation
**`schema.py`** (part 5, inside `class ModelOutput`)
```python
    @field_validator("trial_claim_confidence", "triage_confidence", mode="before")
    @classmethod
    def _percent_to_unit(cls, v):
        # tolerate "85%" or 85 meaning 0.85
        if isinstance(v, str):
            v = float(v.strip().rstrip("%"))
        if isinstance(v, (int, float)) and 1 < v <= 100:
            v = v / 100
        return v

    @field_validator("triage_decision", mode="before")
    @classmethod
    def _normalise_triage(cls, v):
        if isinstance(v, str):
            key = re.sub(r"[^a-z]+", "_", v.lower()).strip("_")
            aliases = {
                "actionable_but_low_priority": "actionable_low_priority",
                "low_priority": "actionable_low_priority",
                "out_of_scope_class_ii": "out_of_scope",
                "not_applicable": "out_of_scope",
            }
            return aliases.get(key, key)
        return v
```
- `mode="before"` runs on the raw value, before the type check. This is where you repair formatting.
- `re.sub(r"[^a-z]+", "_", ...)` turns "Actionable but low priority" into `actionable_but_low_priority`,
  which the alias table maps to the canonical label.
- **Where to draw the line:** repair *formatting* ("85%", capitalisation, spaces), never *meaning*. "maybe"
  is not mapped to anything, so it fails validation and is counted as a parse failure.

### Step 4.6 Find the JSON in free text, and never raise
**`schema.py`** (part 6)
```python
class ParseResult(BaseModel):
    ok: bool
    output: Optional[ModelOutput] = None
    error: Optional[str] = None


def _first_json_object(text: str) -> Optional[str]:
    """Return the first balanced {...} block, ignoring braces inside strings."""
    start = text.find("{")
    while start != -1:
        depth, in_str, esc = 0, False, False
        for i in range(start, len(text)):
            ch = text[i]
            if in_str:
                esc = (ch == "\\") and not esc
                if ch == '"' and not esc:
                    in_str = False
                continue
            if ch == '"':
                in_str = True
            elif ch == "{":
                depth += 1
            elif ch == "}":
                depth -= 1
                if depth == 0:
                    return text[start : i + 1]
        start = text.find("{", start + 1)
    return None


def parse_model_output(text: str) -> ParseResult:
    block = _first_json_object(text or "")
    if block is None:
        return ParseResult(ok=False, error="no_json_object")
    try:
        data = json.loads(block)
    except json.JSONDecodeError as e:
        return ParseResult(ok=False, error=f"invalid_json: {e.msg}")
    try:
        return ParseResult(ok=True, output=ModelOutput.model_validate(data))
    except ValidationError as e:
        return ParseResult(ok=False, error=f"schema: {e.errors()[0]['loc']} {e.errors()[0]['msg']}")
```
How `_first_json_object` works: a small **state machine** reading one character at a time.
- `depth` counts open braces. When it returns to 0, the object is complete.
- `in_str` tracks whether we're inside a JSON string, where `{` and `}` are just text (e.g.
  `"rationale": "value {x}"`).
- `esc` handles `\"` inside strings, so an escaped quote doesn't end the string.
- If the first `{` never balances, it tries the next `{`.

A regex like `\{.*\}` can't do this, because regular expressions can't count nesting.

The three failure types are distinct strings (`no_json_object`, `invalid_json: …`, `schema: …`), so Part 2 can
report *why* models fail to comply, not just *that* they fail.

### Step 4.7 Test the parser
**`tests/test_schema.py`**
```python
import json

from neotrial_eval.schema import parse_model_output

GOOD = {
    "gene_symbol_normalised": "KRAS", "known_trial_target": True, "trial_claim_confidence": 0.9,
    "supporting_trials": [{"nct_id": "NCT00000000", "relevance": "x"}], "supporting_literature": [],
    "triage_decision": "actionable", "triage_confidence": 0.8, "rationale": "IC50 12 nM, 40 alt reads.",
}


def test_plain_json():
    r = parse_model_output(json.dumps(GOOD))
    assert r.ok and r.output.triage_decision == "actionable"


def test_fenced_json_with_prose_and_braces_in_strings():
    g = dict(GOOD, rationale="value {not a brace issue}")
    r = parse_model_output("Here you go:\n```json\n" + json.dumps(g) + "\n```\nThanks {}")
    assert r.ok and r.output.rationale.startswith("value")


def test_tolerant_normalisation():
    g = dict(GOOD, triage_decision="Actionable but low priority", triage_confidence="85%",
             trial_claim_confidence=70, known_trial_target=None)
    r = parse_model_output(json.dumps(g))
    assert r.ok
    assert r.output.triage_decision == "actionable_low_priority"
    assert r.output.triage_confidence == 0.85 and r.output.trial_claim_confidence == 0.7
    assert r.output.known_trial_target is None  # abstention is a valid answer


def test_failures_are_outcomes_not_exceptions():
    assert parse_model_output("I cannot answer").error == "no_json_object"
    assert parse_model_output("{bad json}").error.startswith("invalid_json")
    r = parse_model_output(json.dumps(dict(GOOD, triage_decision="maybe")))
    assert not r.ok and r.error.startswith("schema")
```
`dict(GOOD, key=value)` copies the good example and changes one key: the minimal-pair idea again, applied to
tests. The "Thanks {}" after the fence checks that a later stray brace doesn't confuse the parser.

---

## Expected output
```powershell
PS> .\.venv\Scripts\python.exe -m pytest tests\test_schema.py -q
....
4 passed
```
Real parser results for four inputs:
```
"Sure!\n```json\n{...Actionable but low priority, 85, "70%"...}\n```"
  -> True  None  ('actionable_low_priority', 0.85, 0.7)
"I can't help"
  -> False no_json_object
"{bad}"
  -> False invalid_json: Expecting property name enclosed in double quotes
{... "triage_decision": "maybe" ...}
  -> False schema: ('triage_decision',) Input should be 'actionable', 'actionable_low_priority', 'disqualified' or 'out_of_scope'
```
And the cross-field validator:
```
1 validation error for CandidateRow
  Value error, TSA rows carry RNA read counts, not TPM [type=value_error, ...]
```

## What can go wrong
| Symptom | Cause | Fix |
|---|---|---|
| `UserWarning: Field name "construct" ... shadows an attribute in parent "BaseModel"` | `construct` is a pydantic method name | rename the field (`construct_group`) |
| A confidence of `1` becomes `0.01` | someone changed `1 < v` to `1 <= v` | `1` must stay 1.0; the condition is deliberately `1 < v <= 100` |
| The parser takes the wrong object when a model returns two JSON objects | it takes the *first* balanced one | intended; Part 2's prompt asks for exactly one object |

## Modify it yourself
- **Add an output field** (e.g. `hla_restriction_ok: bool`): add it to `ModelOutput`, give it a default if
  older outputs must still parse, describe it in the prompt (Part 2), and add a test with and without it.
- **Accept another label spelling:** add one entry to the `aliases` dict, plus a test line in
  `test_tolerant_normalisation`.
- **Add an input field** (e.g. `rna_vaf`): add it to `CandidateRow`, extend the cross-field validator if it
  only applies to one antigen class, and update P7's privacy check if it could carry identifiers.

## Exercises
**E4.1** Why is `known_trial_target` `Optional[bool]` with no default, rather than `Optional[bool] = None`?
<details><summary>Solution</summary>
With <code>= None</code>, a response that simply <em>forgot</em> the key would be read as an abstention.
Without a default the key is required, so forgetting it is a schema failure, while explicitly writing
<code>null</code> is a deliberate abstention. That keeps two different behaviours apart.
</details>

**E4.2** Write a test proving that a confidence of exactly `1` stays `1.0`.
<details><summary>Solution</summary>

```python
def test_confidence_one_is_not_rescaled():
    r = parse_model_output(json.dumps(dict(GOOD, triage_confidence=1)))
    assert r.ok and r.output.triage_confidence == 1.0
```
</details>

**E4.3** A model returns `"triage_decision": "Disqualified (IC50 > 500)"`. What happens, and should you add
an alias for it?
<details><summary>Solution</summary>
It normalises to <code>disqualified_ic</code> (digits and symbols all become <code>_</code>, then trailing
<code>_</code> is stripped), which isn't a valid label, so it's a schema failure.
Don't add a narrow alias for this one case. A better rule is to try a prefix match against the four labels,
but only once you've seen how often it actually happens in dry runs. Count first, then decide how tolerant to be.
</details>
