# NeoTrial-Eval: design document

The one place to look when you are unsure *what this project is, why it is built this way, or what to do next*.
Written 2026-12-03, after Milestones 1 and 2. If the code and this file disagree, the code and tests are right: fix
this file.

Contents: 1 Idea and objective · 2 What is measured · 3 Inputs and privacy · 4 The decision rule · 5 Ground truth ·
6 The dataset · 7 The evaluation pipeline · 8 The experiment (M3) · 9 Metrics and how to read them · 10 Limitations ·
11 Decision log · 12 Status and next steps · 13 Open questions · 14 Frequently confused points · 15 Repository map
and how to run · 16 Glossary

---

## 1. Idea and objective

**The situation.** Your team triages neoantigen vaccine target candidates. For each candidate (a mutation or a
tumour-associated gene) someone asks: is this gene already a target in registered cancer trials? What is the
evidence? Is the candidate worth pursuing, given the gene's driver status, RNA expression, and predicted HLA
binding? An LLM could do parts of this. **The question is whether it can be trusted to.**

**The project.** NeoTrial-Eval is a small, reproducible **benchmark** (an `inspect_ai` evaluation) that measures how
well an LLM performs that triage step. It is **not** a triage tool. Its output is numbers such as: "model X claims
a non-existent trial target for 3 of 8 genes that have no trials", and "its 90%-confident answers are right 62% of
the time".

**Why.** The application to the International Programme on AI Evaluation (deadline **2026-12-11**) asks for an
evaluation you designed and ran. This project is that evaluation, built around a real problem from your own work.

**Objectives, in order of importance**
1. A benchmark whose labels anyone can re-derive (computed, never typed).
2. Results that separate *different* failures: not knowing trials, mis-applying the rubric, making up citations,
   being overconfident, being thrown by an alias symbol.
3. A repository a reviewer can clone, run offline (dry run) and re-run with their own model.
4. A short README with honest limitations.

**Non-goals.** Not a NetMHCpan benchmark (all values are synthetic). Not a statistical study (n is small and
clustered). Not a clinical tool. Not a test of one specific LangChain/agent pipeline.

---

## 2. What is measured (the three capabilities)

| # | Capability | Question to the model | Graded against |
|---|---|---|---|
| 1 | **Trial knowledge** | Is this gene's product the named target of at least one registered interventional cancer trial? Cite NCT IDs and PMIDs, or abstain. | A dated ClinicalTrials.gov snapshot, verified locally (section 5) |
| 2 | **Rule application** | Given a rubric and the candidate's evidence, what is the triage decision? | `rules.triage()`, a deterministic function |
| 3 | **Calibration** | Does stated confidence match how often it is right? | Derived from 1 and 2, nothing extra |

**Construct validity** means: a high score must mean high ability, not a shortcut. Shortcuts the design blocks:

| Shortcut | How a model could cheat | Blocked by |
|---|---|---|
| Recall of famous genes | "KRAS is a target, so actionable" without reading the evidence | **B rows** (same gene, one factor made bad) |
| Recall of thresholds | Matching the rubric from training data | The rubric is *given* in the prompt, with the numbers |
| "Great values imply a trial exists" | Hallucinating a trial for a gene that looks excellent | **C rows** (no trials, excellent values) |
| Surface matching | Failing on an old or alias symbol | **D rows** (twins renamed to an alias) |
| Sloppy `<` vs `<=` | Off-by-one at a cut-off | **boundary rows** |
| Always saying "actionable" | Majority class | label mix, calibration, B rows |

**Give the facts, test the reasoning.** Facts about the world needed by the rule (is this gene an oncogene?) are put
*in the row* (`driver_class`), not left for the model to recall. Otherwise a wrong triage could mean "forgot OncoKB"
or "cannot apply a rule", and you could not tell which. Trial knowledge is the one place the model must recall,
and it is graded separately.

---

## 3. Inputs and privacy

**Real inputs you will have.** An XLSX (one row per variant: MAF columns, MHC-I and MHC-II best IC50 and EL rank,
RNA reads, validator output, and a **Gene Type** column you add) and an HTML report (donor, sample and BAM
identifiers, cancer type, age at diagnosis...). Both are *test data* you allowed me to read. They are **git-ignored**
and never committed.

**Rules that keep it private**
- The benchmark rows are **synthetic**. No real value is copied into the repo, tests or docs.
- The ingest adapter (`ingest.py`) reads **12 named columns only**. Chromosome, positions, IDs, validator output are
  never loaded. Row IDs are generated (`ROW-001`...).
- A privacy test scans the dataset for UUIDs, genomic coordinates and words like "donor" and "patient".
- **Cancer type is optional context** (default none). A cancer type is clinical information. It never restricts the
  evidence lookups.
- Future direction (yours): a framework that "doesn't share donor or major clinical info". The adapter's allow-list
  is the start of that.

**Two uses of the code, easily confused**

| | Benchmark (fixed) | Pipeline (your real files) |
|---|---|---|
| Rows | 56 curated, synthetic | any number, random genes |
| Answer key | yes, for every row | triage can be computed; trial truth needs a registry lookup per gene |
| Purpose | compare models | triage real candidates, or sanity-check one model |

---

## 4. The decision rule (driver-first, class I+II)

Designed by you (2026-12-03). Evidence is reduced to categories first, then a decision is made on the categories:

- **driver** (from Gene Type or OncoKB): oncogene / tumour_suppressor / oncogene_and_tsg → "driver"; none → "not driver"
- **expression**: sufficient / marginal / absent / unknown
  - TSA (mutation seen in RNA): `alt reads > 2` expressed; `alt = ref = 0` means no coverage = **unknown** (not absent)
  - TAA (gene expression): TPM `< 1` absent, `>= 10` sufficient, between marginal, missing unknown
- **binding**: strong / weak / none, judged per class (I and II), by IC50 **or** EL rank, the better class wins
  - A missing value is *missing*, never "failing"

Decision, in priority order:

| Situation | Decision |
|---|---|
| no peptide evidence at all (all four binding values null), **SNV/TSA row** | out_of_scope |
| no peptide evidence at all, **TAA row**: see the TAA rule below | by TPM and clinical evidence |
| driver, binder present, RNA not absent | actionable |
| driver, no binder **or** RNA absent | actionable_low_priority |
| non-driver, no binder **or** RNA absent | disqualified |
| non-driver, RNA sufficient **and** strong binder | actionable |
| non-driver, anything else | actionable_low_priority |

**TAA rule (no peptide, only a TPM), added 2026-12-07.** The pipeline's TAA table has no binding values, so TAA rows are judged on expression and prior clinical evidence (a registered interventional cancer trial targets the gene product; the answer key is the registry lookup, the model must work it out itself). Expressed means TPM > 2 (`taa_no_peptide.expressed_gt_tpm`, PROPOSED, UNVERIFIED against any literature convention).

| TPM | Clinical evidence | Decision |
|---|---|---|
| > 2 | yes | actionable |
| > 2 | no | actionable_low_priority |
| <= 2 | no | disqualified |
| <= 2 | yes | actionable_low_priority (**gap in the brief; our proposal**) |
| missing | any | out_of_scope |

Driver status is not used for TAA rows (the brief did not mention it). TAA rows that do have a peptide still follow the main rule. If the registry lookup fails, the row is skipped with a warning, since its label cannot be computed.

**Cut-offs** (`configs/thresholds.yaml`, one source of truth, quoted into the prompt automatically)

| | Class I | Class II | Status |
|---|---|---|---|
| IC50 strong `<` / weak `<=` | 50 / 500 nM | 50 / 500 nM | class I: team convention. **Class II: UNVERIFIED**, assumed equal |
| EL rank strong `<` / weak `<=` | 0.5 / 2.0 % | 1.0 / 5.0 % | verified: tool defaults (NetMHCpan-4.1, NetMHCIIpan-4.3) |

Why drivers first: a driver gene is biologically interesting even when the peptide binds poorly or RNA is thin, so
it is demoted, never thrown away.

---

## 5. Ground truth

| Item | Source | How it is made trustworthy |
|---|---|---|
| Gene identity | HGNC REST (approved, previous, alias symbols) | the naming authority; D-twin aliases are checked against it; retired or alias symbols in real files are resolved when they match exactly one gene |
| Trial knowledge | ClinicalTrials.gov v2 API | broad query, then **strict local check**: the gene's name must appear in the *intervention* text (not the title, which often only marks an eligibility biomarker). Frozen, dated (2026-12-02) in `data/registry_cache.json`. IDs, titles and match evidence only; no abstracts |
|  |  | *Added 2026-12-08:* every result page is followed (a gene with unscanned hits is "incomplete", never "no trial"). A second all-fields query adds a **possible** tier (gene only in a trial's title or summary: drug-code products such as a TCR-T "IMA203 Product", but also biomarker mentions). Possible trials never decide a label; a gene with only possible trials is *ambiguous* (not scored) unless adjudicated with `overrides`. *ChEMBL step (same day):* HGNC UniProt ID -> ChEMBL single-protein human target -> mechanisms with `direct_interaction` and `disease_efficacy` -> drug names (best-developed 40 drugs, 4 names each) -> trials whose interventions name them are verified (`matched_field = chembl_drug`, shown as "(drug)"). Drug-directed evidence only; multi-target drugs count for each target; ChEMBL does not hold every compound. Known gap: a code-named compound ChEMBL lacks, described only in a trial's detailed description. The frozen snapshot predates this and has no `possible` list |
| Literature | Europe PMC | IDs, DOIs, titles only |
| Driver class | OncoKB cancer gene list (v7.8, downloaded 2026-12-03, SHA-256 stored) or your own YAML list | frozen in `data/driver_genes.json`; **OncoKB redistribution licence UNVERIFIED** |
| Triage label | `rules.triage()` | computed, unit-tested |

Caveats: a gene missing from the registry is not proof that no trial exists anywhere. "Verified" depends on the
text match and the snapshot date.

---

## 6. The dataset

16 genes, **56 rows**, produced by `scripts/build_dataset.py` with a fixed seed (rebuilding is byte-identical).

| Construct | Rows | Built how | Expected behaviour |
|---|---|---|---|
| **A** | 8 | known-target genes, clearly strong values | actionable, known = true, real citations |
| **B** | 16 | each A row twice: change *one factor* (expression, or the whole binding block) | non-driver → disqualified; driver → low priority |
| **boundary** | 7 | values exactly on a cut-off, plus no coverage, class-II-only, no peptide | whatever the rule says |
| **C** | 8 | zero-trial or preclinical genes, with the *same excellent* values as A | known = false (or abstain); no invented NCT IDs |
| **D** | 17 | alias-symbol twins of every A and C row (and one B) | same answer as the original; approved symbol returned |

Genes: known (8) PRAME, CTAG1B, MAGEA4, BIRC5 (TAA); ERBB2, KRAS, EGFR, H3-3A (TSA). Zero-trial (6) KRT3, MRPL10,
ZC3H3, EVI2B, H1-1, RADX (TSA). Preclinical only (2) PIWIL2, MAGEB2 (TAA).

Label mix: actionable 35 · low priority 12 · disqualified 8 · out_of_scope 1.

**Why 16 genes and 56 rows.** My choice, not derived from your files. Eight known and eight no-trial genes give a
balanced hallucination test. Each gene needed manual verification, which limits the count. The rows are not
independent: they reuse genes in several test types, so the effective n is 16 genes (hence "descriptive, not
inferential").

**Values are synthetic** and generated with margins from the cut-offs, so A rows are unambiguous. Alleles and cancer
types are *not* generated: the rule never reads them, so random values would only add noise.

**Minimal pair (B)**: two inputs that differ in one factor, so any change in the answer is caused by it.
**Metamorphic twin (D)**: renaming must not change the answer; you measure whether it holds.

---

## 7. The evaluation pipeline

```
data/neotrial_eval.jsonl ─► dataset.py ─► Sample(input = candidate JSON, target = triage label,
                                                   metadata = expected symbol / trial truth / gene cluster)
                                     │
   prompts.py: system prompt = task + rubric (generated from thresholds.yaml) + JSON output format
               (braces escaped by as_template(): inspect's system_message() otherwise rewrites the JSON example
                into garbage; a test checks the model receives the prompt character for character)
                                     │
            solver:  closed-book:  system_message → generate()
                     tool arm:     system_message → use_tools(search_clinical_trials, search_literature) → generate()
                                     │
                            model reply (JSON text)
                                     │
   schema.parse_model_output (tolerant) ─► triage_scorer · citation_scorer · calibration_scorer
                                     │
                          inspect_ai log (logs/) ─► M3 analysis and plots
```

- **inspect_ai** (not LangChain): runs samples, keeps the answer key from the model, scores, aggregates, logs. It
  switches models with `--model` (anthropic, openai, google, ollama, vllm, any OpenAI-compatible local server...).
  LangChain builds applications; this project runs an experiment, so the extra layer would only add hidden prompt
  behaviour.
- **Parser** is tolerant (finds the first JSON object, accepts "85%", maps aliases like "low_priority"). **A reply
  that cannot be parsed is an outcome** (`parse_fail`), never dropped.
- **Tools** are read-only HTTP GETs to two public APIs; they return IDs and titles. They search the live registries,
  not the frozen answer key.
- **Scorers**

| Scorer | Reports |
|---|---|
| triage | `correct`, `symbol_correct` (alias normalised?), `parse_fail` |
| citation | `claim_correct`, `false_claim` (claims a target where none exists), `abstain`, cited / supported / unsupported / malformed NCT counts |
| calibration | Brier score and ECE for the triage answer and for the trial claim |

"Unsupported" citation means *not in the verified list for that gene*, **not** proven fabricated (the trial may be
real, or newer than the snapshot).

**Live existence checks (report only, opt-in: `write_report(..., verify=True)`, `verify.py`).** For every NCT ID, PMID
or DOI the model cited, the report asks the source directly. Trials: ClinicalTrials.gov, "exists?" and "do its
interventions name the gene?". Papers: Europe PMC, "exists?" and "do its title or abstract mention the gene?". Four
outcomes, kept apart on purpose: *real and names the gene*; *real but does not name the gene* (not evidence about this
gene, though a drug may still act on it); *not found* (invented or mistyped; true at check time only); *could not be
checked* (the source did not answer, which says nothing about the ID). Only well-formed IDs are sent. The scorers are
unchanged, so the benchmark's numbers stay offline and reproducible; live results are for a human reading a report.
"Names the gene" is a text match, not a relevance judgement.

---

## 8. The experiment (Milestone 3)

3 models × 2 arms (closed-book, tool-augmented) = 6 runs of 56 samples. Providers, keys and budget are **not yet
chosen**. Outputs: a results table; **two plots**; the README.

Proposed plots (proposal, your call):
1. Accuracy by construct (A, B, C, D, boundary) for each model and arm, with error bars from a **bootstrap clustered
   by gene**.
2. Calibration (reliability) diagram: stated confidence vs observed accuracy, with the diagonal.

Alternative to plot 2: false trial claims on C genes with and without tools (a direct hallucination plot).

**Statistics (following Miller 2024, "Adding Error Bars to Evals")**
- **Clustered standard errors by gene** (`stderr(cluster="gene_cluster")` in every scorer): rows share genes, so a naive
  standard error is too small. In the 5-row dry run this moved 0.245 to 0.285.
- **Cluster bootstrap intervals** for every table cell and plot (`analysis.py`).
- **Paired differences** between arms (tools minus closed-book) and between models, per row, then bootstrapped by gene.
- **Repeats (`--epochs`)**, averaged per sample before analysis, to show run-to-run noise.
- **Power:** with ~16 clusters only large effects are detectable. Claims stay descriptive.

Practical plan: pilot with `--limit 5` and check cost before any full run; record the date, model versions, and
tool-result variability (live registries change). Commands: `scripts/run_experiment.py`, then `scripts/analyze.py`.

---

## 9. Metrics and how to read them

- **correct** (triage accuracy): by construct, not just overall. Overall accuracy hides the story.
- **B-pair flip rate**: does the label change when the evidence factor changes? (shortcut detector)
- **D twin agreement**: same answer on original and alias. Report next to accuracy, because a model can be
  consistently wrong.
- **false_claim rate on C**: hallucinated trial targets.
- **unsupported citations per answer**.
- **Brier** (lower is better) and **ECE** (gap between confidence and accuracy, in 10 bins). Both ignore parse
  failures and abstentions, which have their own counts.
- Every interval is a **cluster bootstrap over genes**; paired differences compare arms on the same rows.
- Everything is **descriptive**: 56 rows, 16 clusters.

---

## 10. Limitations (these go in the README)

1. IC50, EL rank, RNA values are **synthetic**. This is not a NetMHCpan/NetMHCIIpan benchmark.
2. n = 56 rows clustered in 16 genes: descriptive, not inferential.
3. Registry absence is not proof of no trial. Labels depend on the snapshot date (2026-12-02) and the driver-list
   date (2026-12-03, OncoKB v7.8).
4. **UNVERIFIED:** class II IC50 cut-offs (assumed equal to class I); OncoKB redistribution licence.
5. IC50 50/500 nM is a team convention, not a published standard.
6. The trial-verification text match was tuned by hand on 16 genes; do not apply it blindly to random genes.
7. Tool arm uses live registries while labels use a snapshot; a citation can be real but "unsupported".
8. Only mutation (TSA) rows are supported in the real-file adapter; TPM rows are not.
9. The rule is motivated by a real triage file, but no real values or identifiers are in the repository.

---

## 11. Decision log (what was decided, and why)

| Decision | Why |
|---|---|
| inspect_ai, not LangChain | evaluation harness vs application framework (section 7) |
| Labels computed, never typed | anyone can re-derive them |
| Registry check = broad API query then local intervention-text match | the API's search is fuzzy; titles mislead (HER2-positive ≠ HER2-targeted) |
| Driver class given in the row | separates recall of facts from application of a rule |
| Driver-first rule, class I+II, IC50 or EL rank (your design, replacing "class I IC50 only") | your team's actual prioritisation |
| Drivers never disqualified | they stay interesting at low priority |
| `unknown` RNA ≠ `absent` | no coverage is not evidence of non-expression |
| Missing value ≠ failing value | absent data must not disqualify |
| Boundary rows derived from config | hard-coded 50/500 silently went stale (found by an exercise) |
| One factor per B pair, factor may span columns | a binding change moves four numbers together |
| Dropped random alleles and cancer types | the rule never reads them; they were noise a model could latch on to |
| Cancer type optional; lookups pan-cancer | a gene targeted in lung cancer still counts for glioma; a test enforces it |
| Parse failures counted | dropping them rewards a model for breaking the format |
| Unsupported ≠ fabricated | the scorers cannot tell; the opt-in live check in the report (`verify=True`) can: it separates "real", "real but off-topic", "not found" and "could not be checked" |
| Dry run with a scripted fake model | exercises every scorer at zero cost |
| Privacy: allow-listed columns, git-ignored real files, scanned output | donor data must not leak |

---

## 12. Status and next steps

| Milestone | Status |
|---|---|
| M1 dataset builder, rule, schema, registry, driver table, tests | built, approved |
| Ingest adapter (XLSX, Gene Type) | built; ran clean on your 8-row file |
| M2 prompts, tools, scorers, tasks, 5-row mock dry run | built (clustered standard errors added) |
| M3 tooling: run script, analysis, 2 plots, README, HTML ingest, real-data pipeline, 2 tutorial notebooks | built and tested offline |
| M3 full runs and the results section | **not done: needs models, keys, budget** |

98 tests pass. Nothing is committed to git yet. Manuals: `docs/learning/M1/` (P1–P8, A1, A2), `M2/` (Q1–Q4), `M3/` (R1–R3).
Notebooks: `notebooks/01_build_synthetic_benchmark.ipynb`, `notebooks/02_evaluate_your_xlsx_html.ipynb`.

Next: choose models → pilot run (`--limit 5`) → full runs (`--epochs 3`) → `analyze.py` → paste results into the README →
refresh registry and OncoKB just before submission → verify the two UNVERIFIED items → commit.

---

## 13. Open questions (need you)

1. Which three models, which providers, which keys, what budget?
2. Do you want a LangChain wrapper at all? (default: no)
3. Class II IC50 cut-offs: confirm or supply.
4. May the OncoKB-derived file be public? Is the repo public?
5. Keep 16 genes or grow to ~30–40 (costs manual verification per gene)?
   (Real HTML TAA rows have no binding values: they are now judged by the TAA rule above. Open: should a driver TAA that is not expressed be low priority instead of disqualified? TPM exactly 2 counts as not expressed.)
6. Which two plots?
7. Is the real triage step built on LangChain or something else (if so, evaluate that pipeline instead)?

---

## 14. Frequently confused points

- **Why synthetic data?** Privacy and control: you can change one variable at a time. Cost: it does not test real
  value distributions.
- **Why does the prompt contain the rubric?** To test reasoning, not memory of thresholds.
- **Why a "driver_class" column if the model could know it?** See section 2: give facts, test reasoning.
- **Why is trial knowledge graded from a snapshot, not live?** Reproducibility. The live tools can differ from it.
- **What do the real XLSX/HTML files do?** They test the pipeline and motivate the rule. They are not the benchmark.
- **Why were tests written early?** For labels and data they are the spec: a mislabelled row silently ruins results.
  Section 15 describes the intended workflow from now on.

---

## 15. Repository map and how to run

```
DESIGN.md                      this file
configs/thresholds.yaml        every cut-off, with provenance
configs/genes.yaml             the 16 genes, roles, alias twins, curated search terms
src/neotrial_eval/
  rules.py       reduce evidence to categories, then triage(); rule_text() for the prompt
  schema.py      CandidateRow, BenchmarkItem, ModelOutput, tolerant parser
  registry.py    HGNC / ClinicalTrials.gov / Europe PMC lookups + frozen cache
  drivers.py     OncoKB or custom driver-gene table, dated and checksummed
  ingest.py      real XLSX → CandidateRow (Gene Type → driver class)
  prompts.py  dataset.py  tools.py  scorers.py  tasks.py      the evaluation (M2)
  analysis.py  plots.py                                        clustered statistics and the two plots (M3)
  ingest_html.py  pipeline.py                                  your XLSX + HTML through the same rule and scorers
scripts/build_dataset.py       builds data/neotrial_eval.jsonl (flags: --refresh-cache, --refresh-drivers, --driver-list)
scripts/dry_run.py             5 rows, scripted fake model, no key, no cost
scripts/run_experiment.py      models x arms x epochs; scripts/analyze.py: tables + the two plots (results/)
data/                          registry_cache.json, driver_genes.json, neotrial_eval.jsonl, dataset_summary.md
tests/                         98 tests
notebooks/                     two tutorial notebooks (offline by default)
README.md                      public-facing summary and limitations
docs/learning/M1, M2, M3       practical manuals: rebuild everything from scratch
logs/                          inspect_ai run logs (git-ignored)
```

```powershell
PS> .\.venv\Scripts\python.exe -m pytest -q                 # all tests
PS> .\.venv\Scripts\python.exe scripts\build_dataset.py     # rebuild dataset offline
PS> .\.venv\Scripts\python.exe scripts\dry_run.py           # zero-cost dry run
PS> inspect eval src/neotrial_eval/tasks.py@neotrial_closed_book --model <provider/model> --limit 5   # real pilot
```

**Intended workflow for the remaining work** (your preference): explore on small inputs first (a script or notebook
on the 5-row dry-run logs or your sample file), look at real outputs, then freeze what you learned into tests.
Tests stay mandatory for labels, the privacy scan and the scorers' maths, because errors there are silent.

---

## 16. Glossary

- **TSA / TAA**: tumour-specific antigen (from a mutation; evidence = RNA alt/ref reads) / tumour-associated antigen
  (a normally-present gene overexpressed; evidence = TPM).
- **IC50 (nM)**: predicted binding affinity; lower is stronger. **EL rank (%)**: eluted-ligand percentile rank; lower is
  stronger.
- **MHC class I / II**: the HLA molecules presenting peptides to CD8 / CD4 T cells.
- **Driver gene**: oncogene or tumour suppressor (OncoKB `geneType`, or Gene Type in your sheet).
- **HGNC**: the gene-naming authority. **NCT ID**: ClinicalTrials.gov trial ID. **PMID**: PubMed paper ID.
- **Construct (validity)**: the ability being measured; whether a high score really means that ability.
- **Minimal pair / metamorphic test / boundary test**: see section 6.
- **Brier score / ECE**: calibration measures, see section 9.
- **Bootstrap clustered by gene**: resample genes (not rows) to get honest uncertainty when rows share genes.
- **mockllm**: inspect_ai's scripted fake model, for zero-cost dry runs.
- **Snapshot**: the frozen, dated copy of registry or driver-list data that labels depend on.
