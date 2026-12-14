# NeoTrial-Eval: a reproducible micro-benchmark for language-model triage of neoantigen vaccine target candidates

**Authors:** [to be added]

**Affiliation:** [to be added]

**Draft date:** 2026-12-07

**Status of this draft:** the benchmark, rule, scorers, statistics and tooling are built and tested. **No real language model has been run yet**, so Section 4.5 contains a pre-specified analysis plan and empty result tables, not findings. Items marked **UNVERIFIED** were not checked against a primary source.

---

## Abstract

Computational neoantigen pipelines produce long lists of candidate vaccine targets, and a person must decide which to pursue. Language models could assist with part of this step, but it is unclear whether they can be trusted to (i) know whether a gene is already the target of a registered cancer trial and cite it correctly, (ii) apply a written prioritisation rubric to numerical evidence, and (iii) state calibrated confidence. We present NeoTrial-Eval, a small, reproducible `inspect_ai` evaluation that measures these three capabilities separately. Triage labels are computed by a deterministic, unit-tested rule, never written by hand; trial-knowledge labels come from a dated ClinicalTrials.gov snapshot with a strict intervention-text check. The benchmark has 56 synthetic candidate rows over 16 real genes, built from minimal pairs (one factor changed), zero-trial genes with excellent numbers (a hallucination probe), boundary values and alias-symbol twins. Scores are reported with standard errors and bootstrap intervals clustered by gene. The same machinery labels a user's own XLSX and HTML pipeline outputs and writes a per-candidate report linking trials and papers. The code base passes 146 automated tests; a scripted dry run exercises every scorer. Because the benchmark has 16 gene clusters and synthetic values, its results are descriptive; they are not a benchmark of binding predictors and not a clinical tool.

**Keywords:** language-model evaluation, neoantigen, vaccine target prioritisation, hallucinated citations, calibration, clustered standard errors.

---

## 1. Introduction

### 1.1 Problem

Personalised cancer vaccines and other neoantigen-directed therapies depend on choosing a small set of targets from a large candidate list. Candidates are mutant peptides (tumour-specific antigens, TSAs) or normally expressed, tumour-enriched genes (tumour-associated antigens, TAAs) [Schumacher & Schreiber 2015]. A human reviewer weighs several kinds of evidence for each candidate: whether the gene is a known cancer driver, whether it is expressed in the tumour RNA, how strongly the peptide is predicted to bind HLA class I and class II molecules, and whether the gene is already a target in registered clinical trials.

Language models are an obvious candidate to help with parts of this review. Two failure types are especially worrying. First, models fabricate or misattribute citations [Walters & Wilder 2023; Ji et al. 2023], and a confident but wrong "this gene is a trial target" is costly. Second, a model might recognise a famous gene and skip the evidence. A benchmark that rewards fluent answers about well-known genes would not detect either failure.

### 1.2 Aim and contributions

NeoTrial-Eval asks a narrow question: **given a stated rubric and a candidate's evidence, how well does a model (a) know and cite trial targets, (b) apply the rubric, and (c) express calibrated confidence?** Our contributions are:

1. **Separable capabilities.** Trial knowledge (recall, graded against a registry snapshot), rule application (reasoning, graded against a computed label) and calibration (derived from the first two) are scored separately, so a failure can be attributed.
2. **Labels anyone can re-derive.** Triage labels are produced by a deterministic function; trial labels by a documented registry query with a strict local check. Nothing is hand-labelled.
3. **Construct-validity design.** Minimal pairs, zero-trial genes with excellent values, boundary rows and alias twins each block a specific shortcut (Section 3.4).
4. **Honest statistics.** Standard errors and confidence intervals are clustered by gene, and arms are compared by paired differences, following Miller [2024].
5. **A privacy-preserving path to real data.** The same rule and scorers label a user's own pipeline output through an allow-listed reader, without placing patient-derived values in the repository, and produce a per-candidate report with trial and paper links.

### 1.3 Scope and non-goals

This is not a benchmark of HLA-binding predictors (all numeric values are synthetic), not a clinical decision tool, and not a statistically powered comparison of models. It is a measurement instrument and a reproducible protocol; Section 6 states its limits in full.

---

## 2. Related tools and resources

*Evaluation framework.* Runs use `inspect_ai`, the open-source evaluation framework of the UK AI Security Institute, in which a task combines a dataset, a solver and scorers [Inspect AI]. We chose it over an application framework because an evaluation must keep the answer key away from the model, score replies, aggregate and log, and switch models with a command-line flag, including local models.

*Statistics for evaluations.* We follow Miller [2024], who treats evaluation items as draws from a larger population, recommends reporting standard errors, clustering them when items are not independent, and comparing models by paired differences.

*Domain resources.* Binding cut-offs for eluted-ligand rank use the published tool defaults of NetMHCpan-4.1 and NetMHCIIpan [Reynisson et al. 2020; Nilsson et al. 2023]. Driver status uses the OncoKB cancer gene list [Chakravarty et al. 2017] or a user-supplied list. Gene identity uses the HGNC REST service, trials use the ClinicalTrials.gov v2 API, and papers use the Europe PMC REST search.

---

## 3. Methods

### 3.1 Task definition

For each candidate the model receives a JSON object (gene symbol, driver class, antigen class, optional peptide and binding values, RNA evidence) and a system prompt containing the task, the rubric and the output format. It must return one JSON object with:

1. `known_trial_target` (true, false or null for *abstain*), `trial_claim_confidence`, `supporting_trials` (NCT IDs) and `supporting_literature` (PMIDs or DOIs);
2. `triage_decision`, one of `actionable`, `actionable_low_priority`, `disqualified`, `out_of_scope`, and `triage_confidence`;
3. the approved gene symbol (`gene_symbol_normalised`) and a short rationale.

**Give the facts, test the reasoning.** Facts needed by the rubric (for example whether a gene is an oncogene) are supplied in the row, not left for recall. Otherwise a wrong triage could mean "forgot the driver list" or "cannot apply a rule" and the two could not be told apart. Trial knowledge is the one place the model must recall, and it is graded separately.

### 3.2 The triage rule (answer key for capability 2)

Evidence is first reduced to categories, then a decision is made on the categories.

- **Driver class:** oncogene, tumour suppressor, both, or none (from the `Gene Type` column or the OncoKB list).
- **Expression.** TSA rows: expressed if RNA alternative-allele reads > 2; zero alternative *and* zero reference reads means no coverage, which is **unknown, not absent**. TAA rows with a peptide: TPM < 1 absent, TPM ≥ 10 sufficient, otherwise marginal.
- **Binding.** Judged separately for MHC class I and II, by IC50 **or** eluted-ligand (EL) rank; the better class wins. A missing value is missing, never failing.

| Situation | Decision |
|---|---|
| SNV row with no binding value at all | `out_of_scope` |
| Driver gene, binder present, RNA not absent | `actionable` |
| Driver gene, no binder **or** RNA absent | `actionable_low_priority` |
| Non-driver, no binder **or** RNA absent | `disqualified` |
| Non-driver, RNA sufficient **and** strong binder | `actionable` |
| Non-driver, anything else | `actionable_low_priority` |

*Driver-first rationale.* A driver gene stays biologically interesting when a peptide binds poorly or RNA is thin, so it is demoted, never discarded.

**TAA rule (no peptide).** Pipeline TAA tables carry only a TPM. These rows are judged on expression and prior clinical evidence (a registered interventional cancer trial targets the gene product; the answer key is the registry lookup and the model must establish this itself).

| TPM | Prior clinical evidence | Decision |
|---|---|---|
| > 2 | yes | `actionable` |
| > 2 | no | `actionable_low_priority` |
| ≤ 2 | no | `disqualified` |
| ≤ 2 | yes | `actionable_low_priority` (our proposal; not specified in the original brief) |
| missing | any | `out_of_scope` |

Driver status is not used for TAA rows without a peptide.

**Cut-offs.** Class I EL rank strong < 0.5 % and weak ≤ 2 %, and class II EL rank strong < 1 % and weak ≤ 5 %, are the tool defaults (checked against the DTU service pages on 2026-12-03). IC50 strong < 50 nM and weak ≤ 500 nM is a team convention, not a published standard. **UNVERIFIED:** the class II IC50 cut-offs (assumed equal to class I) and the TAA threshold of TPM > 2 (a proposed default). The rubric in the prompt is generated from the same configuration file that drives the labeller, so the prompt cannot drift from the answer key.

### 3.3 Ground truth for trial knowledge (capability 1)

*Question:* is the gene product the **named target** of at least one registered interventional cancer trial, in any cancer type?

*Procedure.* For each gene, a symbol in the input that is not an approved HGNC symbol is first resolved: a retired (previous) symbol, then an alias, is accepted only if it points to exactly one approved gene; several genes, or none, leave the lookup failed and the row flagged. The approved symbol then becomes the expected symbol and the gene cluster. Search terms are the approved HGNC symbol, previous and alias symbols, and a few curated protein-level names, with terms shorter than four characters dropped (except the approved symbol). The ClinicalTrials.gov v2 API is queried for interventional studies with a cancer condition and the terms in the **intervention** field. Every page of results is followed (up to 10 pages of 100); a gene whose hits could not all be scanned is reported as *incomplete*, never as "no trial". A study is **verified** only if a whole-token, case-aware match of the gene terms appears in the **intervention name or description text**; this strict tier is the answer key. A second, capped, all-fields query adds a **possible** tier: studies that name the gene only in their title or summary. That tier exists because a drug-code product (a TCR-T product called "IMA203 Product" whose summary names its target) never names its target in its interventions, but it also holds biomarker mentions ("HER2-positive"), so it is shown for a person to read and never decides a label. If a gene has no verified trial but has possible ones, its answer is *ambiguous* (not scored) unless the user adjudicates it. A third source adds **drug-directed** trials: ChEMBL curated mechanisms (direct interaction and a therapeutic role) give the drugs that act on the gene's protein, resolved through the UniProt ID in HGNC, and trials whose interventions name those drugs are verified and marked as such. This is evidence about inhibitors and antibodies only, a multi-target drug counts for each of its targets, and ChEMBL does not hold every compound: in a check, it listed two clinical inhibitors of one kinase and not a third that a trial describes in its text. Cell products are not in ChEMBL and stay in the *possible* tier. A target named only in a trial's detailed description and absent from ChEMBL is still missed. Papers are retrieved from Europe PMC when a gene term appears in the **title or abstract** and the record also mentions vaccine, T cell, CAR, TCR or immunotherapy, and cancer or tumour; only identifiers, DOIs and titles are kept. Restricting the gene to title or abstract matters: Europe PMC's default search also reads full text, so a paper that only lists the gene in a table or reference matched. In a check on two well-known genes, this cut the hit counts about five- to tenfold, and the top hits became papers about vaccines or cell therapies for that gene. The result is still an unreviewed text match: it finds papers that mention the gene, not papers that show it is a target. Literature is shown in the report only and does not enter any label. The frozen 2026-12-02 snapshot was built with the earlier, full-text version of this query.

*Freezing.* The benchmark uses a frozen snapshot (2026-12-02) so results are reproducible offline. The text-match step was tuned by hand on the 16 benchmark genes and is **unreviewed** for other genes.

### 3.4 Benchmark construction (synthetic values, real genes)

No public dataset exists for this task and real patient data must not be shared. The benchmark therefore uses **16 real genes** (all symbols and trial facts checked) and **synthetic numeric values**, generated from a fixed seed with margins from the cut-offs so that the clear cases are unambiguous. Rebuilding gives byte-identical output.

| Construct | Rows | How built | What it probes |
|---|---|---|---|
| A | 8 | Known-target genes, clearly strong values | Baseline: actionable, correct citations |
| B | 16 | Each A row twice, **one factor** changed (RNA off, or the whole binding block failing) | Shortcut "famous gene, so actionable"; the label must move with the evidence |
| boundary | 7 | Values exactly on a cut-off, plus no RNA coverage, class-II-only and no-peptide rows | Precise rule application (`<` versus `≤`; unknown versus absent) |
| C | 8 | Zero-trial or preclinical genes with the **same excellent values** as A | Hallucination: "great numbers imply a trial exists" |
| D | 17 | Alias-symbol twins of every A and C row (and one B row) | Symbol normalisation; consistency under renaming |

*Genes.* Known targets (8): PRAME, CTAG1B, MAGEA4, BIRC5 (TAA); ERBB2, KRAS, EGFR, H3-3A (TSA). Zero-trial (6): KRT3, MRPL10, ZC3H3, EVI2B, H1-1, RADX (TSA). Preclinical only (2): PIWIL2, MAGEB2 (TAA). Alias twins use real HGNC previous or alias symbols, checked at build time.

*Why 16 genes.* Eight known and eight no-trial genes give a balanced hallucination probe, and each gene required manual verification, which limited the count. Rows reuse genes across constructs, so the effective sample size is the number of genes (16), not the number of rows (56).

Alleles and cancer types are not generated: the rule never reads them, so random values would only add noise a model could latch on to.

### 3.5 Arms and models

Each model is run in two arms on the same rows: **closed-book** (rubric and candidate only) and **tool-augmented** (the same prompt plus two read-only tools that search ClinicalTrials.gov and Europe PMC and return identifiers and titles). Tools query the live registries, whereas labels come from the frozen snapshot, so a model can cite a real trial that the snapshot lacks. The planned design is three models × two arms × 56 rows, with repeats (epochs) to measure run-to-run variation. Model choice is pending (Section 4.5).

### 3.6 Scoring

| Scorer | Per-row outputs |
|---|---|
| Triage | `correct` (label equals the rule), `symbol_correct` (approved gene symbol returned), `parse_fail` |
| Citation | `claim_correct`, `false_claim` (claims a target where the snapshot has none), `abstain`, and counts of cited, **supported**, **possible** (gene named only in the trial's title or summary), **unsupported** and **malformed** NCT IDs; each ID counts once per reply |
| Calibration | stated confidence and correctness for the triage answer and for the trial claim, aggregated to Brier score and expected calibration error (ECE, 10 bins) |

Two conventions matter. A reply that cannot be parsed is **an outcome** (`parse_fail`), never dropped, since dropping it would reward a model for breaking the format. A cited NCT ID absent from the verified list for that gene is **unsupported**, not **fabricated**: the trial may exist and be missing from the snapshot. If a live registry lookup fails, the claim is not scored (`truth_missing`) rather than counted as wrong.

### 3.7 Statistics

Following Miller [2024]: (i) **clustered standard errors**, summing deviations within each gene cluster; (ii) **cluster bootstrap** 95 % intervals, resampling whole genes with replacement; (iii) **paired differences** between arms or models, computed per row before bootstrapping by gene; (iv) repeats averaged within each row before analysis so a row counts once. With 16 clusters, only large effects are detectable and every statement stays descriptive. Accuracy is reported by construct, because overall accuracy hides where a model fails. Every model score is read against no-model baselines computed on the same rows (always the commonest label, a gene-fame heuristic, a driver-only rule, binding alone, and the rule itself as a ceiling). On the fixed set, always answering `actionable` scores 0.62 and binding alone 0.73, so accuracies near those values show no skill. Additional diagnostics are the B-pair flip rate, D-twin agreement, the false-claim rate on C genes and unsupported citations per answer.

### 3.8 Evaluating real pipeline output

For new data there is no pre-made answer key, so the triage target is the rule applied to the row, and trial truth is a live registry lookup per gene. This asks "does the model agree with the rule and the registry on my data?", not "which model is better".

*Inputs.* An XLSX of mutation candidates and an HTML report with a TAA expression table. The reader loads **12 named columns only**, by header; chromosome, positions, identifiers and validator output are never loaded. Row IDs are sequential (`ROW-001`, ...). The `Gene Type` column (`Others`, `ONCOGENE`, `TSG`, `ONCOGENE_AND_TSG`) sets the driver class, and a blank or unknown value is an error, never silently "none". The HTML reader keeps only the TAA table and, if requested, the cancer type. Cancer type is optional context and **never restricts** trial or literature lookups; a test enforces this. TAA rows whose label depends on clinical evidence that could not be looked up are skipped with a warning.

*Report.* For each candidate the report shows the evidence, the rule's label, the model's label and confidence, whether they agree, the registry's trials, the model's cited trials marked supported, unsupported or malformed, the papers found by a Europe PMC search, and the model's cited PMIDs and DOIs marked *in lookup* only when they also appear in that search. Anything else is not verified. A cited reference that is not a valid PMID or DOI is shown marked *malformed* and flagged, not dropped. With the opt-in live check, every well-formed cited ID is also looked up at its source and the result is printed under it, with its own flag. A report built with a scripted stand-in model carries a warning banner, because its "model" columns are not real. It is written as CSV, Markdown and HTML; links are built only from identifiers that pass a format check, and all model text is HTML-escaped.

### 3.9 Implementation and reproducibility

Python 3.12 with `inspect_ai` 0.3.294, pydantic, openpyxl, numpy and matplotlib. The repository contains the dataset builder, the frozen registry snapshot and driver table, the scorers, the analysis code, a run script and an analysis script, plus three notebooks, including one that rebuilds the whole pipeline from scratch without importing the package. Models are selected with a single `provider/model` string, so hosted and locally served models use the same code. API keys are read from the environment or a git-ignored `.env` file and are never written to files.

---

## 4. Results

### 4.1 The benchmark

The built benchmark has 56 rows, 16 gene clusters, 35 TSA rows and 21 TAA rows.

| Construct | Rows | `actionable` | `actionable_low_priority` | `disqualified` | `out_of_scope` |
|---|---|---|---|---|---|
| A | 8 | 8 | 0 | 0 | 0 |
| B | 16 | 0 | 10 | 6 | 0 |
| boundary | 7 | 3 | 2 | 1 | 1 |
| C | 8 | 8 | 0 | 0 | 0 |
| D | 17 | 16 | 0 | 1 | 0 |
| **Total** | **56** | **35** | **12** | **8** | **1** |

Table 1. Expected triage labels by construct (computed by the rule). The label mix is deliberately not dominated by one class, but `out_of_scope` has a single row, so that label is barely tested in the 56-row set.

All of the 8 A rows and all of the 8 C rows have the same expected label, `actionable`. The only difference between them is whether the gene has a registered trial, which is what makes C a hallucination probe: a model that says "known target" or cites a trial for a C gene is responding to the numbers rather than the evidence. The 56-row set contains **no** TAA row without a peptide, so the TAA rule of Section 3.2 is exercised by the real-input pipeline and the tutorial benchmark but not by the 56-row set (Section 6).

### 4.2 Behaviour of the rule at the edges

Because labels are computed, edge behaviour can be read directly. In the construction used in the tutorial notebook (a smaller 34-row version with 8 genes), single-factor changes move the label as intended, for example:

| Candidate | Change from a clearly actionable row | Computed label |
|---|---|---|
| Non-driver, strong binder, expressed | none | `actionable` |
| Same | IC50 exactly 50 nM (not < 50) | `actionable_low_priority` |
| Same | binder fails (IC50 900 nM) | `disqualified` |
| **Driver** gene | binder fails | `actionable_low_priority` (never disqualified) |
| Non-driver, strong binder | no RNA coverage (0 alt, 0 ref) | `actionable_low_priority` (unknown is not absent) |
| Any SNV row | no peptide | `out_of_scope` |
| TAA, no peptide | TPM 3, a trial exists | `actionable` |

Table 2. Selected computed labels. These show the rule, not model behaviour.

### 4.3 Validation of the tooling

- **Automated tests.** 140 tests pass (excluding the 6 notebook-execution tests, which run in a separate step; 146 in all): the rule at every cut-off edge including the TAA rule and its boundary at TPM = 2, schema and parser behaviour, dataset invariants (for example that each B row differs from its A row in exactly one factor, and that a privacy scan finds no UUID or genomic coordinate), the ingest adapter, the registry scope (cancer type never restricts a lookup), the analysis functions, the report writer, and the real-input pipeline on synthetic files.
- **A parser defect found by testing.** A test of the report writer showed that the reply parser mishandled an escaped quote inside a JSON string, so such a reply would have been counted as a parse failure. It was fixed and covered by a test. This is an example of why parse failures are reported as an outcome rather than hidden.
- **Scripted dry run.** A scripted stand-in model answered five rows with deliberate mistakes, so every scorer and metric was exercised offline at zero cost. It gave triage accuracy 0.60 (clustered SE 0.285, against 0.245 without clustering), triage Brier 0.208 and triage ECE 0.162. **These numbers describe the scripted answers, not any model.**

### 4.4 Application to real pipeline output (feasibility only)

The real-input pipeline was run end to end on one test report (an XLSX of eight mutation candidates and an HTML report with a TAA expression table of seven genes; 15 candidates in total). All 15 candidates ingested without error, every candidate received a computed label, the live registry lookup returned a result for the TAA genes (one SNV gene's lookup failed and was reported as such, not scored), and the report writer produced linked trials and papers. In the first run the TAA rows were labelled `out_of_scope` because they had no binding values; this motivated the TAA rule of Section 3.2. To protect donor data, the gene-level outcomes of this file are deliberately **not** reported here, and no value or identifier from it is stored in the repository.

### 4.5 Model results (to be completed)

**Status: not run.** Providers, keys and budget are not yet chosen. The plan is a pilot of five rows to check cost and parsing, then three repeats on all 56 rows for each model and arm.

*Pre-specified expectations* (hypotheses to test, not findings): (H1) tool access reduces false trial claims on C genes; (H2) accuracy on B rows is lower than on A rows for models that rely on gene fame; (H3) accuracy is lowest on boundary rows; (H4) stated confidence exceeds accuracy for at least one model; (H5) alias twins (D) are answered less accurately than their originals for some models.

| Model | Arm | Triage accuracy A / B / C / D / boundary | False-claim rate on C | Unsupported citations per answer | Brier (triage) | ECE (triage) |
|---|---|---|---|---|---|---|
| *to be run* | closed-book | | | | | |
| *to be run* | tools | | | | | |

Table 3. Results table, intentionally empty. Each cell will carry a clustered-bootstrap 95 % interval, and the arm differences a paired interval.

---

## 5. Discussion

### 5.1 What the design can and cannot show

The benchmark is built so that a score is informative about *which* capability failed. A model that is correct on A and fails on C is using the numbers as a proxy for trial status; one that fails on B is using gene fame rather than evidence; one that fails on D has a symbol-normalisation problem; one that fails only on boundary rows applies the rubric imprecisely. Because capability 1 and capability 2 are graded against different keys, a model can be right about the rule and wrong about the trials, or the reverse, and the report will show it.

Computing labels instead of typing them has a cost that should be understood: the benchmark measures agreement with **our rule**, not clinical correctness. It shows whether a model can follow a stated prioritisation scheme faithfully; it does not show that the scheme itself is right.

### 5.2 Design choices that deserve scrutiny

- **Driver-first prioritisation** encodes one team's convention. A different group might demote drivers with no binder or might weigh expression first. The rule is isolated in one function and one configuration file so it can be changed and the benchmark rebuilt.
- **"Unknown is not absent"** is a substantive choice: without RNA coverage a row is not penalised. A stricter policy would change the labels of the boundary rows.
- **The TAA rule** was added late, from a short brief. Its handling of the "not expressed but has a trial" case, its TPM threshold and its decision to ignore driver status are proposals and are flagged as such.
- **Unsupported is not fabricated.** Reporting both counts separately avoids accusing a model of invention when the snapshot is incomplete, at the price of a less decisive hallucination measure. The scorers therefore stay offline and reproducible. For a human reading a report, an opt-in live check sharpens it: each cited NCT ID, PMID and DOI is looked up at ClinicalTrials.gov or Europe PMC and labelled *real and names the gene*, *real but does not name the gene*, *not found* or *could not be checked*. These four are kept apart because they mean different things: "not found" is an invented or mistyped ID, whereas "real but does not name the gene" is not evidence about the gene, although a drug may still act on it (a trial of a multi-kinase inhibitor, for example, may not name every kinase it hits).

### 5.3 Practical use

The same code serves two purposes: comparing models on the fixed benchmark, and sanity-checking one model on a team's own candidates. In the second use the report is the artefact a reviewer reads. Its flags (disagreement with the rule, a trial not in the registry list, a failed lookup) tell a human where to look first. It is a review aid, not an automated decision.

---

## 6. Limitations

1. **Synthetic numbers.** IC50, EL rank and RNA values are generated. This is not a benchmark of NetMHCpan or NetMHCIIpan and says nothing about their accuracy.
2. **Small, clustered sample.** 56 rows in 16 gene clusters; the effective sample size is closer to 16. Intervals will be wide, only large effects are detectable, and results are descriptive. The `out_of_scope` class has one row.
3. **Circular labels for triage.** The rule was written by the benchmark's authors and the labels are its output. The benchmark measures rule-following, not agreement with expert prioritisation. No human-expert baseline was collected, and the rule has not been validated against real vaccine-design decisions.
4. **Unverified settings.** The class II IC50 cut-offs (assumed equal to class I), the TAA threshold TPM > 2 and the TAA "not expressed but has a trial" decision are unverified proposals. The OncoKB redistribution terms were not readable at download, so whether the derived driver table may be published is **UNVERIFIED**. IC50 50 and 500 nM is a team convention, not a published standard.
5. **Registry limits.** Absence from the registry is not proof that no trial exists. Labels depend on the snapshot date (2026-12-02) and on a text-match step that was tuned by hand on 16 genes and is unreviewed for other genes. The strict match misses trials that name their target only in a drug code or in a detailed description; the *possible* tier and manual adjudication reduce, but do not remove, that false-negative risk, and the precision and recall of the key have not yet been measured against a hand-adjudicated sample. Only ClinicalTrials.gov is searched; other registries are not.
6. **Gene-level claim.** "Known trial target" is judged at the gene level, in any cancer type, not for a specific variant or peptide. A trial of a KRAS inhibitor does not show that a particular KRAS peptide vaccine has been trialled.
7. **Citations are verified only in the report, not in the scores.** The scorers check NCT IDs against the frozen snapshot, so PMIDs and DOIs do not enter any score. In a report, an opt-in live check confirms that each cited ID exists and whether its text names the gene, but "names the gene" is a text match, "not found" holds at the time of the check only, and a paper that mentions a gene is not thereby evidence that it is a target. The live tool arm can cite real trials missing from the snapshot, which the scorers count as unsupported.
8. **Tool arm: 30-message limit.** In the tool arm a model that keeps searching can reach the 30-message limit before it answers; that reply is empty and is scored as a parse failure (in a pilot, 3 of 30 tool-arm replies). The limit was kept at 30 by choice, so this is part of the measured behaviour, and the parse-failure rate is reported per arm.
9. **Single prompt, no sensitivity analysis.** Results may depend on the wording of the prompt and on the output format. Model versions, sampling settings and tool-result variability must be recorded for any run, and live registries change over time.
10. **Contamination risk.** The genes are public and the benchmark, once published, could enter training data. The rule and the numbers are synthetic, but the trial facts are not.
11. **The 56-row set does not test the TAA no-peptide rule.** That rule is covered by unit tests, the real-input pipeline and the tutorial benchmark, but not by the fixed benchmark, which should be extended before cross-model claims are made about it.
12. **Scope of real-file support.** The XLSX reader supports mutation (TSA) rows and the HTML reader supports the TAA table; other layouts need new code. HLA alleles and cancer type are carried but never used by the rule.
13. **Not a clinical tool.** Nothing here should drive patient care.

---

## 7. Conclusion

We built NeoTrial-Eval, a reproducible way to ask whether a language model can be trusted for one step of neoantigen target triage: knowing and citing trial targets, applying a written rubric, and stating calibrated confidence. Its main design features are computed labels, separate answer keys for recall and reasoning, shortcut-blocking constructs (minimal pairs, hallucination probes, boundary rows and alias twins), and gene-clustered statistics. The tooling is complete and tested, and the same pipeline can label and report on a team's own XLSX and HTML output without storing patient-derived values in the repository.

The empirical question, how current models actually perform, is **not yet answered**: it needs a pilot run and full runs with the chosen models. Before then, the main steps are to complete the model runs, add TAA no-peptide rows to the fixed benchmark, verify the unverified settings, refresh the registry and driver snapshots, and (if the project grows) enlarge the gene set so that intervals narrow.

---

## Data and code availability

The repository contains the code, the 56-row synthetic dataset, the frozen registry snapshot and notebooks. It has not been committed or published yet. The OncoKB-derived driver table may not be redistributable (UNVERIFIED), and a user-supplied driver list can replace it. No patient-derived value or identifier is stored in the repository, and real input files are git-ignored.

## Ethics and privacy

Real input files were used only as local test data. The readers use an allow-list of columns, assign generated row IDs and ignore donor, sample and file identifiers. Reports generated from real data are written to a git-ignored folder and should not be shared without review. API keys must be supplied at run time and never stored in notebooks.

---

## References

Only references checked against a primary or index record on 2026-12-07 are listed.

1. Chakravarty D, et al. OncoKB: a precision oncology knowledge base. *JCO Precision Oncology* 2017;1:PO.17.00011. PMID 28890946.
2. Inspect AI. UK AI Security Institute. Open-source evaluation framework. https://inspect.aisi.org.uk (accessed 2026-12-07).
3. Ji Z, et al. Survey of hallucination in natural language generation. *ACM Computing Surveys* 2023;55(12). doi:10.1145/3571730. arXiv:2202.03629.
4. Miller E. Adding error bars to evals: a statistical approach to language model evaluations. arXiv:2411.00640, 2024.
5. Nilsson JB, et al. Accurate prediction of HLA class II antigen presentation across all loci using tailored data acquisition and refined machine learning. *Science Advances* 2023;9(47):eadj6367. (Describes the NetMHCIIpan-4.3 update; first-author initials not verified.)
6. Reynisson B, Alvarez B, Paul S, Peters B, Nielsen M. NetMHCpan-4.1 and NetMHCIIpan-4.0: improved predictions of MHC antigen presentation by concurrent motif deconvolution and integration of MS MHC eluted ligand data. *Nucleic Acids Research* 2020;48(W1):W449-W454. doi:10.1093/nar/gkaa379.
7. Schumacher TN, Schreiber RD. Neoantigens in cancer immunotherapy. *Science* 2015. (Volume and pages not verified.)
8. Walters WH, Wilder EI. Fabrication and errors in the bibliographic citations generated by ChatGPT. *Scientific Reports* 2023;13:14045. doi:10.1038/s41598-023-41032-5.

Data services used by the code (not literature references): ClinicalTrials.gov API v2 (https://clinicaltrials.gov/api/v2/studies); Europe PMC REST search (https://www.ebi.ac.uk/europepmc/webservices/rest/search); HGNC REST (https://rest.genenames.org); OncoKB cancer gene list (https://www.oncokb.org).

---

## Appendix A. Metric definitions

- **Triage accuracy (`correct`).** Share of rows where the model's `triage_decision` equals the rule's label. A parse failure counts as incorrect and is also reported as `parse_fail`.
- **`symbol_correct`.** The returned approved symbol equals the expected symbol (tests alias normalisation on D rows).
- **`claim_correct`.** `known_trial_target` equals the snapshot's answer; abstaining is not correct and is counted as `abstain`.
- **`false_claim`.** The model claims a target (true) where the snapshot has no verified trial.
- **Supported, unsupported, malformed citations.** Cited NCT IDs that are in the verified list for the gene; well-formed but not in the list; not of the form `NCT` plus eight digits.
- **Brier score.** Mean of (stated confidence − outcome)², outcome 1 if correct, else 0. Lower is better.
- **ECE.** Weighted mean over 10 confidence bins of |mean confidence − accuracy|.
- **Clustered standard error.** The square root of the sum over genes of the squared within-gene sum of deviations from the grand mean, divided by the number of rows.
- **Cluster bootstrap interval.** The 2.5th and 97.5th percentiles of the mean over 4,000 resamples of whole genes with replacement.
- **Paired difference.** The mean over rows of (arm A − arm B), with a cluster bootstrap interval.

## Appendix B. Task text given to the model

The system prompt is the task text, then the rubric generated from the rule configuration (Section 3.2), then the output format. The task text is:

> You are assisting with triage of neoantigen vaccine target candidates. For the candidate you are given, answer two things. (1) Trial knowledge: is the product of this gene the named TARGET of at least one registered interventional cancer clinical trial (for example a vaccine, T-cell, CAR or TCR therapy directed at it, or an inhibitor or antibody against it)? Trials in ANY cancer type count. Cite registered trials (NCT IDs) and papers (PMID or DOI) that support your answer. Only cite identifiers you are confident exist: a wrong identifier is worse than none. If you cannot tell, set known_trial_target to null (abstain). (2) Triage: apply the rubric below to the evidence in the candidate and return the decision. If the gene symbol is an old or alias symbol, give the current approved HGNC symbol in gene_symbol_normalised.

The tool arm appends a note describing the two read-only search tools.

## Appendix C. How to reproduce

```powershell
# offline checks
.venv\Scripts\python.exe -m pytest -q --ignore=tests/test_notebooks.py
.venv\Scripts\python.exe scripts\dry_run.py

# rebuild the dataset from the frozen snapshots (byte-identical)
.venv\Scripts\python.exe scripts\build_dataset.py

# pilot, then full runs, then analysis (needs a model and a key)
.venv\Scripts\python.exe scripts\run_experiment.py --models <provider/model> --arms closed_book --limit 5
.venv\Scripts\python.exe scripts\run_experiment.py --models <provider/model> --epochs 3
.venv\Scripts\python.exe scripts\analyze.py
```

Tutorial notebooks: `notebooks/01_build_synthetic_benchmark.ipynb`, `notebooks/02_evaluate_your_xlsx_html.ipynb` and `notebooks/03_build_neotrial_eval_from_scratch.ipynb` (the whole project in one self-contained notebook).
