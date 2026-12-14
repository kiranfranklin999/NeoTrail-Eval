# NeoTrial-Eval: expert review (bugs, clinical validity, NeoPepFlow fit, publication standard)

Review date: 2026-12-08. Scope: the whole repository (code, rule, benchmark, scorers, statistics, reports, notebooks, draft paper).
Method: read all source files; re-ran the statistics in simulation; inspected the frozen registry cache and the saved Gemini run logs;
checked claims against live sources (ClinicalTrials.gov record view, ChEMBL, PubMed). Anything not checked against a source is marked **UNVERIFIED**.
No real patient values or identifiers from the user's input files appear in this document.

---

## 0. Verdict in five lines

1. **Engineering is sound** (computed labels, tests, offline scorers, honest parse-failure handling). Today's review found **one serious bug that is already fixed** (garbled prompt) and **two answer-key defects** that change what the benchmark measures.
2. **As an oncology tool, the triage rule is a prototype**, not current practice: it omits clonality, VAF/depth, wild-type comparison, peptide-MHC stability, patient HLA match, normal-tissue expression (TAA safety) and variant-level driver status.
3. **"Known trial target" mixes two different questions** (a drug acts on this gene vs. an immunotherapy is directed at this antigen). A clinician cares about the second.
4. **For Science / Nature / Cell it is not close**, and no amount of polishing changes that: those journals need new biology or a large, prospectively validated clinical or experimental result. Realistic targets are listed in section 4. The 2026-12-11 application is better served by finishing a small, honest pilot than by chasing a top-tier format.
5. **Best path:** keep the deterministic rule in code, use the language model only where it adds value (evidence synthesis, citation checking, flagging), and make the benchmark measure *that*.

---

## 1. Bugs and defects (ranked)

| # | Severity | Finding | Evidence | Fix |
|---|---|---|---|---|
| B1 | **High, partly fixed 2026-12-08** | **Answer key misses trials whose intervention is a drug code.** The key accepts a trial only if the gene name appears in the *intervention* text. A PRAME-directed TCR-T trial lists its interventions as "IMA203 Product" and names the target only in the summary. A kinase-inhibitor trial states its target only in the description. A model that correctly cites such a trial is scored *unsupported* and may be scored a *false claim*. | ClinicalTrials.gov record view (NCT03686124): interventions "IMA203 Product, IMA203CD8 Product, Nivolumab"; summary says "express ... PRAME". A second real trial (a code-named kinase inhibitor) names its target only in the detailed description. The live checks in the 2026-12-08 reports flagged both as "does not name this gene". | **Done:** a second all-fields query plus a `possible` tier (gene in the title or summary, never a label), a three-way citation class (supported / possible / unsupported), and live checks that no longer call such a trial "does not name this gene". The PRAME-directed IMA203 trial now lands in `possible` (checked live). **ChEMBL step added later the same day** (gene -> UniProt -> ChEMBL mechanisms -> drug names -> trials naming those drugs, marked "(drug)"; checked live: a TTK inhibitor trial that the old key missed is now verified, and BRAF gained 264 drug-directed trials, including multi-target drugs such as sorafenib, which is the polypharmacology caveat). **Still open:** a code-named compound that ChEMBL does not hold and that a trial describes only in its detailed description (checked: ChEMBL lists two clinical TTK inhibitors, not CFI-402257) is not caught. Build the key from **drug to target** mappings (ChEMBL mechanism, NCI Thesaurus, DrugBank, OncoKB drug lists) plus the trial's summary and official title; then **adjudicate disagreements by hand** and report the key's sensitivity and precision (see B4). |
| B2 | **High (latent), fixed 2026-12-08** | **No pagination in the trial lookup.** `trial_lookup` makes one request of 100 studies and stops. A gene with more than 100 text hits but no match in the first 100 is labelled "no trial". | The frozen cache has genes with 139, 626, 2,433 and 3,639 API hits that scanned only 100. Harmless for the 16 benchmark genes (every zero-trial gene has at most 2 hits) but it can silently mislabel any real-data gene. | **Done:** follows `nextPageToken` (up to 10 pages) and records `complete`; an incomplete or ambiguous answer is `None`, never "no trial"; `overrides={gene: bool}` lets you adjudicate. Live, one benchmark gene went from 56 to 73 verified trials once all 139 hits were scanned. Original advice: follow `nextPageToken` record `scanned == api_total`; mark the lookup "incomplete" otherwise. |
| B3 | **High (fixed today)** | **The JSON template shown to the model was garbled** by inspect's `system_message()` templating (`{{ "gene_symbol_normalised"}: ...`). Every run before 2026-12-08 22:00 saw it. | Saved log vs. `prompts.py`; fixed with `as_template()` and a regression test that compares the delivered prompt with the source (it fails without the fix). | Done. **Treat all earlier real-model results as invalid.** |
| B4 | Medium | **Precision of the key is unmeasured.** The text match cannot tell a target from a biomarker mention in an intervention description (an imatinib + trametinib trial for a KRAS-mutated cohort is on the verified list for KRAS). The label for such genes is probably still right, but the check is not proven. | First verified trials for KRAS in `data/registry_cache.json`. | Hand-adjudicate a random sample (for example 50 verified and 50 rejected trials) with two reviewers; report precision, recall and Cohen's kappa for the key itself. |
| B5 | Medium | **Circularity in the tool arm.** The tools query the same ClinicalTrials.gov source as the answer key. A model that searches the intervention field reproduces the key's own method. The arm measures "can a model run our query", not clinical knowledge. | `tools.py` vs `registry.trial_lookup`. | Use a different source or a time-split: key from a later snapshot than the one the tools see, or key from adjudicated trials. State the limitation. |
| B6 | Medium | **Interval coverage is below nominal.** Cluster-bootstrap and analytic clustered intervals under-cover at few clusters. Simulation (400 repeats, binary outcome, within-gene correlation): **8 clusters 0.89, 16 clusters 0.92, 32 clusters 0.94** (nominal 0.95). `cluster_se` has no small-sample correction. | Simulation run on 2026-12-08 using `analysis.py`. | Use a small-sample correction (CR2/CR3 or t with G-1 degrees of freedom) or a wild-cluster bootstrap-t. Report per-construct intervals only with a warning (A, C have 8 genes). |
| B7 | Medium, fixed 2026-12-08 | **No baselines.** Always answering `actionable` scores **62.5 %** (35 of 56) on the fixed set. A model's accuracy means nothing without this and a deterministic reference. | Table 1 of the paper. | **Done** (`baselines.py`, printed by `scripts/analyze.py`). Binding alone scores 0.73 and majority 0.62 on the fixed set; the gene-fame heuristic scores 0.32 overall and 0 on the B and C rows. Report: majority-class, "gene fame" heuristic, the rule reimplemented in code (100 % by construction), and the model with a code tool. |
| B8 | Low-Medium | **ECE with 10 bins on 56 rows is unstable.** Many bins hold 0-3 rows. | `scorers.ece`. | Report Brier with a Murphy decomposition and a reliability plot with intervals; use ECE only above a few hundred items, or use adaptive bins. |
| B9 | Low-Medium | **Two capabilities are coupled in the TAA no-peptide rule.** The prompt tells the model to judge by "your own known_trial_target answer" but the label uses the registry key, so a trial-knowledge error becomes a triage error. | `rules.rule_text`, `scorers.triage_scorer`. | Either supply the clinical-evidence fact in the row (test reasoning) or score the two steps conditionally. |
| B10 | Low, fixed 2026-12-08 | `citation_scorer` counts a repeated NCT ID twice (no de-duplication). | `scorers.py`, `ids` list. | **Done.** |
| B11 | Low | The paper is out of date: 112 tests (now 131), "no real model has been run" (one pilot exists, with the garbled prompt), prompt appendix. | `docs/paper/`. | Update after the next real run. |
| B12 | Info | `taa_no_peptide` threshold (TPM > 2), class II IC50 cut-offs and the "not expressed but has a trial" decision remain **UNVERIFIED** conventions. | `configs/thresholds.yaml`. | Obtain team sign-off; cite a source or call them conventions. |

Verified working (no change needed): parse failures counted as outcomes; truth-missing is not scored as wrong; reports escape model text; live ID checks separate "not found" from "could not be checked"; privacy guards on notebooks; tests do not write to `reports/`.

---

## 2. Review as an oncology scientist and clinician

### 2.1 What the rule gets right
Driver-first ordering, "unknown is not absent", class I and II assessed separately, and refusing to guess when a lookup fails are all defensible and clinically sensible.

### 2.2 What a neoantigen board would ask that the rule cannot answer

| Gap | Why it matters | Standard / evidence |
|---|---|---|
| **Clonality / cancer cell fraction (CCF), DNA VAF** | Subclonal neoantigens are poor vaccine targets; the rule has no tumour-abundance term | TESLA (Cell 2020, doi:10.1016/j.cell.2020.09.015, verified): a consortium of pipelines was scored against T-cell assays on 608 epitopes; features of presentation and recognition improved prediction, and pipelines weighting those features did better. Binding alone was not enough. |
| **RNA evidence as `alt reads > 2`** | A raw read count depends on depth; 3 reads at 20x and 3 reads at 2000x mean different things | Use RNA VAF with depth and a minimum coverage, and keep DNA-RNA concordance. |
| **Wild-type comparison (agretopicity), anchor vs TCR-facing position** | A mutation at an anchor residue changes binding but not TCR recognition; WT-like peptides are tolerised | Carry mutant and WT IC50/rank, fold change, mutated position. |
| **Peptide-MHC stability, processing, immunogenicity scores** | Predicted binding is the weakest single predictor of immunogenicity | TESLA (above). |
| **Patient HLA typing and HLA LOH** | The allele is read from the file but never used; a peptide restricted to an allele the patient lacks, or lost in the tumour, is not actionable | Require `peptide allele in patient HLA` and flag LOH. (Method names such as LOHHLA: **UNVERIFIED**.) |
| **Mutation type** | Frameshift/indel neoantigens and fusions are often higher value than missense; the row has no mutation type | Add variant class and protein change. |
| **Driver *gene* vs driver *mutation*** | A passenger missense in a driver gene is not a driver event; hotspots such as the KRAS G12 family or H3 K27M carry the clinical rationale | Use variant-level annotation (OncoKB oncogenicity, hotspot lists, CIViC). Frequently shared (public) hotspot neoantigens are HLA-restricted. |
| **Normal-tissue expression for TAAs** | The TAA rule uses tumour TPM only. On-target/off-tumour and cross-reactive toxicity can be fatal: affinity-enhanced MAGE-A3 TCR cells caused cardiogenic shock and death in the first two patients through cross-reactivity with a titin peptide (Blood 2013, doi:10.1182/blood-2013-03-490565, verified; also Sci Transl Med, doi:10.1126/scitranslmed.3006034, verified) | Add a normal-tissue expression filter (GTEx / Human Protein Atlas; **UNVERIFIED** as the exact sources to use), and a cross-reactivity check for any TCR-directed TAA. |
| **Trial evidence quality** | "A registered trial exists" ignores phase, status (withdrawn, terminated), results and the type of agent | Record phase, status, results flag, sponsor; weight immunotherapy-directed trials above small-molecule trials. |
| **Two meanings of "target"** | The prompt counts "an inhibitor/antibody against it". For a *vaccine* decision, what matters is whether a vaccine, TCR-T, CAR-T or TIL product was directed at the antigen. Mixing them inflates "known target" for kinases and receptors | Split into `immunotherapy_directed` and `drug_directed` (separate fields and scores). |
| **Histology and line of therapy** | The lookup is deliberately pan-cancer; a clinician also wants same-histology evidence | Keep pan-cancer as the default; add a same-histology flag. |

### 2.3 Clinical context to anchor the work
Personalised neoantigen therapy is now tested in randomised settings: mRNA-4157 (V940) plus pembrolizumab vs pembrolizumab in resected high-risk melanoma (Lancet 2024, doi:10.1016/S0140-6736(23)02268-7; phase 2b, 157 patients, hazard ratio 0.561, 95 % CI 0.309-1.017, p=0.053; verified from the abstract), and a phase I adjuvant personalised RNA vaccine in pancreatic cancer (Nature 2023, doi:10.1038/s41586-023-06063-y; up to 20 neoantigens per patient; de novo T cells in 8 of 16 patients; verified). A tool aimed at clinicians should be able to explain *how its prioritisation differs from the selection logic used in such trials*, which is a documentation task, not a code task.

---

## 3. Integration with NeoPepFlow

Assumption (from the files used so far; please correct): NeoPepFlow emits an XLSX of mutation candidates (gene, driver type, class I/II IC50 and EL rank, alleles, RNA alt/ref reads, peptide) and an HTML report with a TAA expression table and the cancer type. I have not seen the pipeline code.

1. **Emit a machine-readable, versioned file** (TSV or Parquet or JSON with a schema version) next to the XLSX/HTML. Scraping an HTML report is brittle; a schema lets NeoTrial-Eval and other tools consume it without ad hoc readers.
2. **One row per (variant, peptide, allele)**, with: Ensembl transcript and protein change, genome build, variant class, DNA VAF and depth, RNA VAF and depth, CCF if available, mutant and WT binding values, patient HLA genotype (and LOH calls), and software versions. This closes most of the gaps in section 2.2.
3. **Be compatible with community outputs** (for example pVACseq's all-epitopes table; the column names should be taken from its documentation: **UNVERIFIED** here). pVACtools is described in Cancer Immunology Research (doi:10.1158/2326-6066.CIR-19-0401, verified).
4. **Keep the decision in code.** The rule in `rules.py` is a function; run it inside NeoPepFlow as the single source of truth, version it, and treat the language model as a *reviewer* whose output is a flagged note for a human, never a label.
5. **Where a model genuinely helps:** summarising trial and paper evidence per target with links, spotting a drug code that maps to a target (B1), and flagging disagreement with the rule. Log model, version, prompt hash and date for every report.
6. **QC gates before the model step:** HGNC resolution succeeded, lookup complete (B2), HLA typing present, RNA depth adequate.
7. **Privacy:** keep the allow-listed reader, generated row IDs and git-ignored reports. Never put a key or a patient identifier in a notebook.
8. **Regulatory:** anything used for patient care raises medical-device and data-protection questions (**UNVERIFIED** here; take local advice). Keep the "not a clinical tool" statement.

---

## 4. Publication standard (Science, Nature, Cell)

**Honest assessment.** These journals publish new biology or a major, validated advance. A micro-benchmark of 16 genes with synthetic values, rule-derived labels and no human expert baseline will not meet that bar, and the paper itself states why (section 6 of the draft). I would not frame the project that way. This is my judgement, not a journal statement; check each journal's current author guidelines (**UNVERIFIED**).

**What those journals would need (the gap).**

| Requirement | Today | To close it |
|---|---|---|
| Real, independent test data | Synthetic numbers | Use public TESLA data (peptide-level T-cell results, Cell 2020) and other published cohorts to test the *whole* chain |
| Gold standard from experts | None; labels are the rule's own output | Blinded panel of at least three oncologists/immunologists; report inter-rater agreement; compare the model with experts |
| Sample size | 56 rows, 16 clusters | Hundreds of genes and variants; power analysis; pre-specified tests |
| Multiple models, repeats | None run validly yet | At least three models, three epochs, prompt-sensitivity runs, versions recorded |
| Pre-registration | Hypotheses H1-H5 in the draft | Register before the final run (OSF or similar) |
| Contamination analysis | Stated as a risk | Held-out items kept private; test for memorisation |
| Clinical utility | None | A reader study: time saved, decisions changed, errors caught |
| Reporting standard | Custom | Complete **TRIPOD-LLM** (Nature Medicine 2025, doi:10.1038/s41591-024-03425-5, verified: 19 main items and 50 subitems) |
| Data and code | Not published; OncoKB redistribution **UNVERIFIED** | Public code and data under a clear licence; replace the OncoKB table with a redistributable source or a user-supplied list |
| Journal formats | n/a | Nature: reporting summary and data/code statements; Cell: STAR Methods key resources table; Science: data and materials availability (**UNVERIFIED** details; check current guides) |
| Fairness | Not assessed | Per-allele and per-ancestry performance: predictor training data and HLA allele frequencies differ across populations (**UNVERIFIED** magnitude) |

**Realistic venues (my suggestions, scope UNVERIFIED).** A bioRxiv preprint; a benchmark or datasets workshop or track at a machine-learning venue; a clinical-informatics or bioinformatics journal; an immunotherapy journal if a clinician co-author and real cohort are added. A top-tier journal becomes plausible only after the "gap" table above is largely closed *and* there is a result that changes practice.

---

## 5. Prioritised plan

**Before 2026-12-11 (three days).**
1. Rerun the pilot on both arms with the fixed prompt, one or two models, three epochs on a small number of rows; record model versions. *(Prompt fixed; one fixed-prompt run exists.)*
2. Fix B2 (pagination) and B10 (de-duplication); add baselines (B7) and a small-sample interval correction (B6).
3. Adjudicate a small sample of trials by hand and report the key's precision and recall (B1/B4); say plainly that the key has false negatives.
4. Update the paper: validity of earlier runs, limitations (section 2.2), numbers (131 tests).

**After the application.**
5. Replace the intervention-text key with drug-to-target mapping plus adjudication (B1).
6. Add normal-tissue expression, trial status/phase, and the immunotherapy/drug split (section 2.2).
7. Extend the benchmark with real, public, validated peptides (TESLA) and an expert panel.
8. Agree the NeoPepFlow schema (section 3) and version the rule.
