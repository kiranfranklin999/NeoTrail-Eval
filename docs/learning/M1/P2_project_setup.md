# Practical 2. Project setup

**Aim.** An empty folder becomes an installable Python package with a virtual environment, a test runner and
a privacy-safe `.gitignore`.

**Learning outcomes**
- Use the `src/` package layout and say why it is safer.
- Declare dependencies in `pyproject.toml` and install in editable mode.
- Create virtual environments with `uv`.
- Put privacy controls in place *before* any data arrives.

---

## Background

**A virtual environment** (`.venv`) is a private copy of Python plus packages for one project. Projects
can't break each other, and reviewers can recreate yours exactly.

**`uv`** is a fast installer and Python manager. It can download Python itself, which helped here: the
machine had no working system Python, and `uv python install 3.12` needs no admin rights.

**The `src/` layout** puts importable code in `src/<package>/`. Without it, `import neotrial_eval` can
silently pick up the folder in your current directory instead of the installed package, and tests pass on
your machine but fail elsewhere.

**Editable install** (`pip install -e .`) links the installed package to your source files. Edits apply
immediately and you never re-install.

---

## Procedure

### Step 2.1 Create the folder structure
```powershell
PS> mkdir src\neotrial_eval, scripts, data, configs, tests, results, docs
PS> git init
```

### Step 2.2 Write `.gitignore` FIRST
**`.gitignore`**
```gitignore
# Real patient-derived reports: never commit
test_report*.html
test_report*.xlsx
*.bam
# Python
__pycache__/
*.egg-info/
.venv/
.pytest_cache/
# inspect logs (large)
logs/
~$*
.claude/
```
Line by line:
- `test_report*` ignores the real NeoPepFlow outputs. They contain donor and BAM UUIDs. Ignoring them
  *before* they're in the folder means a careless `git add .` can never commit them.
- `~$*` ignores Excel lock files (`~$test_report_data.xlsx` appears while the file is open in Excel).
- `.venv/`, `__pycache__/` and `*.egg-info/` are machine-specific build products.

> **Rule:** privacy controls go in at the start. Removing data from git history later is hard, and the data
> may already have been pushed.

Check it works: `PS> git status --short` must **not** list `test_report.html`.

### Step 2.3 Declare the package
**`pyproject.toml`**
```toml
[project]
name = "neotrial-eval"
version = "0.1.0"
description = "Micro-benchmark for LLM neoantigen target triage (inspect_ai)"
requires-python = ">=3.11"
dependencies = ["pydantic>=2.6", "pyyaml>=6.0", "inspect-ai>=0.3"]

[project.optional-dependencies]
dev = ["pytest>=8"]

[build-system]
requires = ["setuptools>=68"]
build-backend = "setuptools.build_meta"

[tool.setuptools.packages.find]
where = ["src"]

[tool.pytest.ini_options]
testpaths = ["tests"]
```
- `dependencies` are what the code needs at runtime. `pydantic` validates data (P4), `pyyaml` reads configs
  (P3), and `inspect-ai` is the eval framework (Part 2).
- `optional-dependencies.dev` holds tools only developers need. Install them with `.[dev]`.
- `[tool.setuptools.packages.find] where = ["src"]` is what makes the `src/` layout work.
- `testpaths` lets you run plain `pytest` from the root.

**`src/neotrial_eval/__init__.py`** (one line, which makes the folder a package):
```python
"""NeoTrial-Eval: micro-benchmark for LLM neoantigen target triage."""
```

### Step 2.4 Create the environment and install
```powershell
PS> $uv = "$env:USERPROFILE\.local\bin\uv.exe"
PS> & $uv python install 3.12
PS> & $uv venv --python 3.12 .venv
PS> & $uv pip install --python .venv\Scripts\python.exe -e ".[dev]"
```
if it throws error while installing python
```powershell
PS> & $uv python uninstall 3.12
PS> & $uv python install 3.12 --force
PS> & $uv venv --python 3.12 .venv
PS> & $uv pip install --python .venv\Scripts\python.exe -e ".[dev]"
```
If you have a normal Python on PATH, the classic equivalent is:
```powershell
PS> python -m venv .venv
PS> .\.venv\Scripts\pip install -e ".[dev]"
```

### Step 2.5 Let tests find the package without installing (belt and braces)
**`tests/conftest.py`**
```python
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
```
pytest runs `conftest.py` before any test. `parents[1]` is the project root (`tests/` → root), so `src/`
is importable even in a fresh clone where someone forgot the editable install.

---

## Expected output
```powershell
PS> .\.venv\Scripts\python.exe -c "import inspect_ai, pydantic, sys; print(sys.version.split()[0], inspect_ai.__version__, pydantic.__version__)"
3.12.13 0.3.294 2.14.4
```

## What can go wrong
| Symptom | Cause | Fix |
|---|---|---|
| `Python was not found; run without arguments to install from the Microsoft Store` | Only the Windows Store placeholder `python.exe` is on PATH | use `uv python install 3.12` and call `.venv\Scripts\python.exe` explicitly |
| `uv: Python interpreter not found at ...\cpython-3.12...\python.exe` | uv's managed Python lost its `python.exe` (deleted or quarantined) | `uv python install 3.12 --reinstall` |
| `uv` not recognised | `~/.local/bin` isn't on PATH | call it by full path, or run `uv python update-shell` |

## Modify it yourself
- **Add a dependency** (e.g. pandas for Part 3): add `"pandas>=2"` to `dependencies`, then re-run the
  `pip install -e ".[dev]"` line.
- **Pin exact versions for the final submission:**
  `PS> .\.venv\Scripts\python.exe -m pip freeze > requirements.lock.txt`

## Exercises
**E2.1** Delete `tests/conftest.py`, uninstall the package (`uv pip uninstall neotrial-eval --python
.venv\Scripts\python.exe`) and run pytest. What happens and why?
<details><summary>Solution</summary>
<code>ModuleNotFoundError: No module named 'neotrial_eval'</code>. With the <code>src/</code> layout the package is only
importable if it's installed or <code>src</code> is on <code>sys.path</code>. This is the protection the layout gives you:
you can't accidentally test un-installed code. Re-install and restore the file afterwards.
</details>

**E2.2** Why are `test_report*` patterns in `.gitignore` even though the reports are "only test data"?
<details><summary>Solution</summary>
The habit has to be identical for real data. The HTML still contains donor and BAM UUIDs. In future you'll
drop real reports into the same folder, so the protection must already be there.
</details>
