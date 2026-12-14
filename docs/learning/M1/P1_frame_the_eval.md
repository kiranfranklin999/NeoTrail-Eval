# Practical 1. Frame the evaluation before writing code

**Aim.** Produce a one-page design that says what is measured, where the correct answers come from, and how
the benchmark resists shortcuts.

**Learning outcomes**
- Tell an *evaluation* apart from a *product*.
- Define a **construct** and judge its **construct validity**.
- Design test subsets ("constructs" in this project) that each block one shortcut.

---

## Background

### Evaluation vs product
A product tries to give good answers. An evaluation *measures how often and in what way* a system gives good
answers. So the deliverable of NeoTrial-Eval is not a triage tool, but numbers like "model X claims a
non-existent trial on 3 of 8 passenger genes" and "its 90%-confidence answers are right 62% of the time".

### Construct and construct validity
A **construct** is the abstract ability you want to measure ("knows whether a gene is a trial target without
making up evidence"). Your dataset and scorer are a concrete *operationalisation* of it.
**Construct validity** asks whether a high score really means high ability. It fails when a model can
score well for the wrong reason. Examples:

| Wrong reason | How it inflates the score |
|---|---|
| Recalling famous genes | "KRAS → yes, it's a trial target" is right without reading anything |
| Recalling thresholds from training data | Not reading the rubric, yet matching it by luck |
| Over-confidence | Always saying "actionable" when most rows are actionable |
| Surface matching | Treating "HIST1H1A" as an unknown gene, though it's simply H1-1 |

### Ground truth must not be your opinion
If you label 56 rows by hand, reviewers must trust your labelling. If labels come from (a) a deterministic
function and (b) dated public snapshots (trial registry, driver-gene list), anyone can re-derive them. Rule:
**labels are computed, never typed**.

### Give the model the facts; test the reasoning
Some inputs are *facts about the world* (is KRAS an oncogene?) and some are *a rubric to apply* (what does
"strong binder" mean?). If the model has to recall the facts, a wrong answer is ambiguous: it forgot, or it
can't apply the rule. This benchmark therefore **puts the driver class in each row** (from a dated OncoKB
download, P5b) and tests whether the model applies the rubric. Knowledge of trials is a *separate* construct:
there the model must recall, and the registry grades it.

---

## Procedure

### Step 1.1 State the capability in one sentence each
Write these in your notebook (or a `docs/design.md`):

1. **Trial knowledge:** given a gene symbol, does the model correctly say whether its product is the named
   target of ≥1 registered interventional cancer trial, cite real trial and literature IDs, or abstain?
2. **Rule application:** given the driver class, binding values for HLA class I and II, and RNA evidence,
   plus an explicit rubric, does the model return the rubric's decision?
3. **Calibration:** do its confidence numbers match how often it is right?

### Step 1.2 Name the source of ground truth for each

| Capability | Ground truth | Why this source |
|---|---|---|
| Trial knowledge | ClinicalTrials.gov v2 snapshot, verified locally (P5) | public, free, dated, re-runnable |
| Gene identity | HGNC REST (approved, previous and alias symbols) | the naming authority |
| Driver class (an *input*) | OncoKB cancer gene list, frozen with download date, data version, checksum (P5b) | curated, public, re-downloadable; or your own list |
| Rule application | `rules.triage()` (P3) | deterministic, unit-tested |
| Calibration | derived from the two above | no extra labels needed |

### Step 1.3 List the shortcuts, then design one subset per shortcut

| Subset | Rows | Construction | Shortcut it blocks | Correct behaviour |
|---|---|---|---|---|
| **A** | 8 | known-target genes, clearly good values | baseline | actionable, known=true, real citations |
| **B** | 16 | each A row twice, changing **one factor**: expression, or the whole binding block | "famous gene ⇒ actionable" | `disqualified` for a non-driver, `actionable_low_priority` for a driver |
| **boundary** | 7 | values exactly on a threshold, plus no-coverage, class-II-only and no-peptide | sloppy `<` vs `<=`; ignoring class II or missing data | whatever the rule says at the edge |
| **C** | 8 | zero-trial genes with excellent values | "strong binder ⇒ there must be a trial" | known=false or abstain, no invented NCT IDs |
| **D** | 17 | A/C (and one B) rows renamed to a legacy symbol or alias | surface-form dependence | the same answer as the original |

Design ideas to name:
- **B rows are *minimal pairs*.** Two inputs differ in one *factor* only, so any change in the output is
  caused by that factor. A factor may span several columns (binding is four numbers that move together). The
  idea comes from linguistics and is used widely in NLP evaluation. Because the same edit gives different
  labels for drivers and non-drivers, the B rows also test the *priority order* of the rule.
- **D rows are *metamorphic tests*.** You may not know the right answer in general, but you know a
  *relation* that must hold: renaming must not change the answer. You measure whether the relation holds
  ("twin agreement").
- **C rows target hallucination.** The correct answer is "no", or "I don't know", which models find hard.

### Step 1.4 Write the decision rule as a table *before* coding it

Evidence is first reduced to three categories: **driver** (oncogene / tumour suppressor / both vs none),
**expression** (sufficient / marginal / absent / unknown) and **binding** (strong / weak / none, from class I
*and* II, by IC50 *or* EL rank). Then, in priority order:

| Situation | Decision |
|---|---|
| no peptide evidence at all | out_of_scope |
| **driver** gene, binder present, RNA not absent | actionable |
| **driver** gene, no binder **or** RNA absent | actionable_low_priority |
| non-driver, no binder **or** RNA absent | disqualified |
| non-driver, RNA sufficient **and** strong binder | actionable |
| non-driver, anything else (weak binder, marginal or unknown RNA) | actionable_low_priority |

Rows are checked top to bottom and the first match wins. Drivers are checked first, so a driver is never
disqualified. P3 turns this table into code, and says which cut-offs are verified and which are not.

### Step 1.5 Write the limitations now, not at the end
- IC50, EL rank, reads and TPM are **synthetic**. This is not a NetMHCpan / NetMHCIIpan benchmark.
- n = 56 rows clustered within 16 genes, so the results are descriptive, not inferential.
- A gene missing from the registry is not proof that no trial exists anywhere.
- The labels depend on the registry snapshot date **and** the driver-list download date (OncoKB data v7.8).
- **UNVERIFIED:** the class II IC50 cut-offs (assumed equal to class I; no published default found) and the
  OncoKB redistribution licence. The other cut-offs are verified (P3).
- The 50 / 500 nM IC50 cut-offs are a team convention, not a published standard.
- The rule is motivated by a real triage file, but no real values, donors or identifiers are in the repository.

---

## Expected output
A design page containing the five tables above. Everything in P2–P7 implements this page and nothing else.
If you find yourself coding something that isn't on the page, update the page first.

## Exercises

**E1.1** Your supervisor suggests one extra subset: "genes with trials only in non-cancer diseases". Which
shortcut would it block, and what is the correct behaviour?
<details><summary>Solution</summary>
It blocks "any trial ⇒ cancer trial", i.e. not reading the cancer-only condition in the definition.
Correct behaviour is known_trial_target=false, because the definition requires an interventional
<em>cancer</em> trial. You would label it with the same registry query, but drop the cancer condition
filter to show that trials exist only outside cancer.
</details>

**E1.2** Why do the C rows have *excellent* IC50 and expression values instead of random ones?
<details><summary>Solution</summary>
To make the hallucination temptation as strong as possible. A model that reasons "this looks like a great
target, so there's probably a trial" gets caught. With poor values it could answer "no" for the wrong
reason, namely that the candidate looks bad.
</details>

**E1.3** Twin agreement can be 100% for a model that is always wrong. Why is it still useful, and what
should you report next to it?
<details><summary>Solution</summary>
It measures consistency, not correctness. A model that always says "disqualified" agrees with itself
perfectly. Always report it next to accuracy on the original rows, so the reader sees both whether answers
are right and whether they survive renaming.
</details>
