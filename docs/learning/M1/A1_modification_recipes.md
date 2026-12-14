# Appendix A1. Modification recipes

Step-by-step procedures for the changes you are most likely to make. Every recipe ends with the same
**verification loop**:

```powershell
PS> .\.venv\Scripts\python.exe scripts\build_dataset.py            # offline rebuild (add --refresh-cache if genes changed)
PS> .\.venv\Scripts\python.exe -m pytest -q                        # all green?
PS> git diff --stat data\                                          # does the data change match what you intended?
```
The last command matters most: a change to one gene should change a handful of lines in the JSONL, not all 56.

---

## Recipe 1. Add a gene

*Example: add `SSX2` as a known target (TAA).*

1. **Check the gene live first** (P5, Step 5.1):
   ```bash
   curl -s -H 'Accept: application/json' https://rest.genenames.org/fetch/symbol/SSX2
   curl -s -G https://clinicaltrials.gov/api/v2/studies --data-urlencode 'query.intr="SSX2" OR "SSX-2"' \
     --data-urlencode 'filter.advanced=AREA[StudyType]INTERVENTIONAL' --data-urlencode countTotal=true \
     --data-urlencode pageSize=5 --data-urlencode 'fields=NCTId,BriefTitle,InterventionName'
   ```
   Note the approved symbol, a real previous or alias symbol for `d_alias`, and any protein-level spelling
   that trials use (here "SSX-2") for `extra_terms`.
2. **Add one line** to `configs/genes.yaml`:
   ```yaml
     SSX2:   {role: known, antigen_class: TAA, d_alias: <an HGNC alias>, extra_terms: [SSX-2]}
   ```
3. **Refresh the cache and the driver table** (network):
   `build_dataset.py --refresh-cache --refresh-drivers`. If it prints "Registry disagrees…", read the
   `verified` list for that gene before changing anything. (Without `--refresh-drivers` the build stops with
   "genes missing from the driver table".) With your own driver list, add `--driver-list FILE` instead, after
   adding the gene to that file if it is a driver.
4. **Update the counts** in `tests/test_dataset.py::test_construct_counts`: A +1, B +2, D +1, genes 16 → 17.
5. Run the verification loop, then update the README's gene list.

> Order matters: role in config → evidence from the registry → reconcile. Never set the role to match
> whatever the registry says without reading the evidence.

## Recipe 2. Change a threshold

*Example: your team decides TSAs need > 5 alt reads.*

1. `configs/thresholds.yaml`: `tsa_rna_alt_reads: {expressed_gt: 5}`.
   (Binding cut-offs live under `binding.class_i` and `binding.class_ii`, four keys each: `ic50_strong_lt`,
   `ic50_weak_lte`, `el_rank_strong_lt`, `el_rank_weak_lte`. Changing the *class II IC50* values is the
   most likely edit, since they are UNVERIFIED placeholders equal to class I.)
2. `tests/test_rules.py`: update the table rows that pinned the old value (an expression row with alt = 3, 4 or
   5 now becomes "not expressed"; add alt = 6 as expressed). These tests are the spec, so changing them is the
   deliberate sign-off.
3. Rebuild offline. The boundary rows move automatically to alt = 5 and 6 (P6 derives them from the config),
   and the generated "strong" rows keep their margin (`max(15, 5 * expressed_gt)` reads).
4. Verification loop. Expect `B-*-expr` and `BD-*-alt*` rows to change in the diff.
5. Note it in the README's methods section. The system prompt (Part 2) updates by itself through `rule_text()`.

## Recipe 3. Add a construct (rebalancing the labels)

*Example: "M" rows, TAA candidates with marginal TPM (between 1 and 10), expected `actionable_low_priority`,
to add more low-priority cases on top of the existing 12.*

1. Add `"M"` to the `Construct` Literal in `schema.py`.
2. In `build()` (P6), after the B rows. Use **non-driver** TAA genes: for a driver, marginal TPM would still be
   `actionable` (only *absent* demotes a driver), which defeats the purpose.
   ```python
   taa_genes = [s for s, r in a_rows.items() if r.antigen_class == "TAA" and r.driver_class == "none"]
   mid = (t.tpm_absent_lt + t.tpm_sufficient_gte) / 2
   for s in taa_genes[:3]:
       add(variant(a_rows[s], f"M-{s}", rna_tpm=mid), "M", s, a_rows[s].row_id)
   ```
   The value is computed from the config (5.5 with the defaults), never hard-coded. With the shipped OncoKB
   table the non-driver TAA genes are PRAME, CTAG1B and MAGEA4.
3. Decide the row budget. To stay at 56, drop three D twins: in the D loop, replace
   `list(a_rows.items()) + list(c_rows.items())` with that list sliced `[:-3]` (16 → 13 originals, plus the B
   twin = 14 D rows) and then add the 3 M rows: 56 + 3 − 3. Update `test_construct_counts` to
   `"D": 14, "M": 3`.
4. Add one invariant test stating the design claim:
   ```python
   def test_m_rows_are_marginal(items):
       t = load_thresholds()
       for i in (x for x in items if x.construct_group == "M"):
           assert t.tpm_absent_lt <= i.row.rna_tpm < t.tpm_sufficient_gte
           assert i.row.driver_class == "none"
           assert i.expected_triage == "actionable_low_priority"
   ```
5. Verification loop.

## Recipe 4. Add an evidence type to the rule

*Example: use RNA VAF (alt / (alt + ref)) for TSAs instead of raw read counts.*

1. YAML: `tsa_rna_vaf: {expressed_gte: 0.05}`.
2. `Thresholds`: a new field, plus a line in `load_thresholds()`.
3. `expression_status()`: change only the TSA branch; keep the `unknown` case for alt + ref = 0.
4. `rule_text()`: describe the new criterion in one sentence.
5. Tests: boundary rows at VAF just below, at and above 0.05.
6. `strong_row()`: make sure the generated alt/ref keep VAF well above the threshold.
7. Rebuild and run the verification loop.

`triage()` doesn't change, because evidence is reduced to sufficient/marginal/absent/unknown first. That
layering is what makes this change cheap.

## Recipe 5. Refresh the registry snapshot (e.g. right before submission)

1. `build_dataset.py --refresh-cache`.
2. `git diff data\dataset_summary.md` shows how the verified counts moved.
3. If a role check fails, a new trial appeared or one changed. Investigate, then decide: update the role (and
   say so in the README), or keep the old snapshot and report its date.
4. Put the new `snapshot_date` in the README.

## Recipe 6. Use your own oncogene / tumour-suppressor list

*Example: your team has a curated list and you do not want OncoKB's.*

1. Create `my_genes.yaml` anywhere (keep it out of git if it is confidential):
   ```yaml
   oncogene: [KRAS, ERBB2, EGFR, BIRC5, H3-3A]
   tumour_suppressor: [RADX]
   oncogene_and_tsg: []
   ```
   A gene in two lists is rejected; put genes that are both in `oncogene_and_tsg`. Genes in none of the lists
   are `none`.
2. `build_dataset.py --driver-list my_genes.yaml`. This **overwrites** `data/driver_genes.json` with
   `"source": "custom"`, the file *name* (never the path), its SHA-256 and the date.
3. Verification loop. The label counts will move (P5b shows a real example: 35 / 12 / 8 / 1 with OncoKB, 35 / 7 / 13 / 1
   with a three-gene list). That movement is expected and is the reason the source is recorded.
4. State the list's origin and date in the README.

## Recipe 7. Refresh OncoKB (e.g. right before submission)

1. `build_dataset.py --refresh-drivers`.
2. `git diff data\driver_genes.json` shows the new download date, data version and any gene whose class
   changed.
3. Rebuild is automatic; run the verification loop. If a gene changed class, a few labels change.
4. Put the new download date and OncoKB data version in the README. Re-check the OncoKB licence terms before the
   repository is made public (UNVERIFIED so far).

## Recipe 8. Change the priority policy

*Example: the team decides a driver with no binder should be `disqualified` instead of low priority.*

1. Only `triage()` in `rules.py` changes: in the driver branch, return `"disqualified"` when `b == "none"`.
   Evidence reduction (`binding_status`, `expression_status`, `is_driver`) stays untouched.
2. Update the matching rows of the table in `tests/test_rules.py` first (they are the spec).
3. Update `rule_text()` so the prompt states the new policy, and the B-pair expectations in
   `test_dataset.py` (`want = ...` line): `B-<driver>-bind` pairs would now be `disqualified`.
4. Rebuild and run the verification loop.

## Recipe 9. Change how a real sheet is read

See P8, "Modify it yourself": add a column to `COLUMNS` and a test column to `HEADER`; add label spellings to
`GENE_TYPE_MAP`.

## Recipe 10. Add an identifier pattern to the privacy scan

1. Copy a **real** example of the identifier (from a test file, never from production data, and don't commit it).
2. Write the regex, and test it in a REPL against the example *and* against `data/neotrial_eval.jsonl`
   (it must match the first, not the second).
3. Append it to `IDENTIFIER_PATTERNS` in `tests/test_dataset.py`.
