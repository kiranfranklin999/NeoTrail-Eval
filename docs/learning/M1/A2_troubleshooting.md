# Appendix A2. Troubleshooting

Every error below actually happened while building M1, or is a direct variant of one that did.

## Environment

### "Python was not found; run without arguments to install from the Microsoft Store"
**Cause.** Only the Windows Store placeholder (`%LOCALAPPDATA%\Microsoft\WindowsApps\python.exe`) is on PATH.
**Fix.** Don't rely on a system Python. Use uv:
```powershell
PS> & "$env:USERPROFILE\.local\bin\uv.exe" python install 3.12
PS> & "$env:USERPROFILE\.local\bin\uv.exe" venv --python 3.12 .venv
```
Then always call `.\.venv\Scripts\python.exe` explicitly.

### "uv: Python interpreter not found at …\cpython-3.12…\python.exe"
**Cause.** The uv-managed Python folder exists but its `python.exe` is missing (deleted, or quarantined by
security software).
**Fix.** `uv python install 3.12 --reinstall`. If it disappears again, ask IT to allow it.

### Finding which Python an existing venv uses
```powershell
PS> Get-Content C:\path\to\.venv\pyvenv.cfg
```
The `home =` line names the base interpreter. That's how the uv install was found here.

## Encoding

### `UnicodeEncodeError: 'charmap' codec can't encode character '\u1d9c'`
**Cause.** On Windows, `Path.write_text()` without an encoding uses cp1252, and a trial title contained "ᶜ".
**Fix.** Always pass `encoding="utf-8"` to `read_text` and `write_text`. For quick one-off scripts:
`$env:PYTHONUTF8 = "1"`.

## pydantic

### `UserWarning: Field name "construct" in "BenchmarkItem" shadows an attribute in parent "BaseModel"`
**Cause.** `BaseModel.construct` is an existing (deprecated) method.
**Fix.** Rename the field (`construct_group`). Other names to avoid: `model_*` (reserved prefix), `json`,
`dict`, `copy`, `schema`.

### `1 validation error for CandidateRow … TSA rows carry RNA read counts, not TPM`
**Cause.** A TSA row was given `rna_tpm` (or a TAA row was given read counts).
**Fix.** This is the cross-field validator doing its job. Check which factory or variant created the row.

## Registry and labels

### `Registry disagrees with configured roles: …` (exit code 1)
**Cause.** Your hypothesis (`role`) and the verified evidence differ.
**Procedure.**
1. Print the evidence:
   ```powershell
   PS> .\.venv\Scripts\python.exe -c "import json;c=json.load(open('data/registry_cache.json',encoding='utf-8'));g=c['genes']['PIWIL2'];print(g['search_terms']);print(g['trials'])"
   ```
2. Read each verified trial's `matched_term` and title. Is the gene product really the *target* of the intervention?
3. If the match is spurious, fix the **procedure** (regex, terms, fields) and say so in the README.
4. If the match is real, change the **role** (the gene is not zero-trial after all) and say so.

Real cases: PIWIL2 matched via the alias "Mili" → case-sensitive symbols. H3-3A had no symbol matches →
curated "H3.3K27M" terms.

### HGNC `LookupError: HGNC has no approved symbol X`
**Cause.** `fetch/symbol/` accepts approved symbols only (`H1-1`, not `HIST1H1A`).
**Fix.** Look the gene up with `https://rest.genenames.org/search/prev_symbol/HIST1H1A`, and use the
approved symbol it returns in `genes.yaml`.

## Driver genes

### `data/driver_genes.json is missing: run with --refresh-drivers …`
**Cause.** First offline build; the driver table is created by a download (or by `--driver-list`).
**Fix.** `build_dataset.py --refresh-drivers`.

### `genes missing from the driver table: ['XYZ1']`
**Cause.** A gene was added to `configs/genes.yaml` after the table was frozen.
**Fix.** Re-run with `--refresh-drivers` (or `--driver-list FILE`) so the table covers all genes.

### `ValueError: X appears in two lists (oncogene and tumour_suppressor)`
**Cause.** A gene is listed twice in your custom YAML.
**Fix.** Move it to `oncogene_and_tsg`.

### `HTTPError 401/403` when refreshing OncoKB
**Cause.** The public endpoint started requiring a token.
**Fix.** Use `--driver-list` with your own file, or export the list from the OncoKB website by hand and
convert it to the three-list YAML. Do not put a token into the repository.

### A gene is `none` in the table but you expected a driver
**Fix.** Open `data/driver_genes.json` and read that gene: `source_gene_type` is OncoKB's own word
(INSUFFICIENT_EVIDENCE and NEITHER map to `none`), `in_source_list` says whether OncoKB lists it at all, and
`matched_via` says whether it matched by symbol or alias.

### Labels changed after a refresh
Expected: the labels are a function of the driver list. `git diff data/driver_genes.json` shows which genes
changed class; `git diff --stat data/` shows how many rows moved.

### Licence
The OncoKB redistribution terms are **UNVERIFIED**. Until checked, do not make a repository that contains
`data/driver_genes.json` public, or use `--driver-list` with a list you may share.

## Decision rule

### A row you expect to be `disqualified` comes out `actionable_low_priority`
**Cause.** The gene is a driver (`driver_class` is not `none`). Drivers are never disqualified (P3).
**Check.** Print `row.driver_class` and `binding_status`, `expression_status` for the row.

### A class II-only candidate is `actionable` and you expected `out_of_scope`
**Cause.** By design, class II binding counts. Only "no peptide evidence at all" is out of scope.

### `unknown` vs `absent` expression
`alt = ref = 0` means *no RNA coverage* (`unknown`), which never disqualifies and never counts as
"sufficient". `alt <= 2` *with* reads covering the site means `absent`.

## Reading the XLSX

See the table in P8 ("What can go wrong"): missing `Gene Type` column, blank cells, a workbook open in Excel,
and mismatched column names.

## pytest

### All dataset tests show "SKIPPED (run build_dataset.py first)"
Run `scripts\build_dataset.py`. The skip is deliberate, so a fresh clone doesn't show 11 confusing failures.

### `ModuleNotFoundError: No module named 'neotrial_eval'`
**Cause.** The package isn't installed and `tests/conftest.py` is missing.
**Fix.** `uv pip install --python .venv\Scripts\python.exe -e ".[dev]"`, and keep `conftest.py`.

## PowerShell gotchas
- **`&&` doesn't work** in Windows PowerShell 5.1. Use `;` or `if ($?) { … }`.
- **Multi-line `python -c "…"`** breaks on quotes. Put the code in a `.py` file and run that.
- **Excel lock files** (`~$file.xlsx`) appear while a workbook is open. `.gitignore` has `~$*`.
