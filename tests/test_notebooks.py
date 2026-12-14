"""The tutorial notebooks must run top to bottom, offline, on their synthetic inputs."""
from pathlib import Path

import pytest

nbformat = pytest.importorskip("nbformat")
nbclient = pytest.importorskip("nbclient")

NB = Path(__file__).resolve().parents[1] / "notebooks"


@pytest.mark.parametrize("name", ["01_build_synthetic_benchmark.ipynb", "02_evaluate_your_xlsx_html.ipynb", "03_build_neotrial_eval_from_scratch.ipynb"])
def test_notebook_runs_clean(name):
    nb = nbformat.read(NB / name, as_version=4)
    import re
    reports = NB.parent / "reports"                       # the user's REAL reports live here: a test run must never touch them
    before = {p.name: p.stat().st_mtime_ns for p in reports.glob("*")} if reports.exists() else {}
    for c in nb.cells:                                    # run offline whatever switches the user saved: no real files, no network, no model
        if c.cell_type == "code":
            c.source = re.sub(r"out_dir=ROOT / (\"reports\"|'reports')", "out_dir=Path(tempfile.mkdtemp())", c.source)
            c.source = re.sub(r"(USE_REAL_FILES|LOOKUP|INCLUDE_CANCER_TYPE|VERIFY_CITATIONS) = True", lambda m: m.group(1) + " = False", c.source)
            c.source = re.sub(r'MODEL = "[^"]*"', 'MODEL = "scripted"', c.source)
            c.source = re.sub(r'DRIVER_BY_GENE = \{.*?\}(\s*#)',
                              lambda m: 'DRIVER_BY_GENE = {"PRAME": "none", "GENEF": "oncogene"}' + m.group(1), c.source, flags=re.S)
    try:
        nbclient.NotebookClient(nb, timeout=300, kernel_name="neotrial-eval", resources={"metadata": {"path": str(NB)}}).execute()
    except nbclient.exceptions.CellExecutionError as e:
        pytest.fail(str(e)[-1500:])
    except Exception as e:                                   # kernel not installed on this machine
        pytest.skip(f"cannot start kernel 'neotrial-eval': {type(e).__name__}")
    after = {p.name: p.stat().st_mtime_ns for p in reports.glob("*")} if reports.exists() else {}
    assert after == before, "a notebook test wrote into reports/ (that folder holds real reports)"


def test_setup_cells_forget_a_stale_copy_of_the_package():
    """Python caches imported modules, so a long-running kernel kept running OLD package code after the source changed
    (an 'unexpected keyword argument' error after an upgrade). The setup cell of notebooks 1 and 2 drops those cached modules.
    Checked in a subprocess, so removing modules cannot disturb this test run's own imports."""
    import subprocess
    import sys
    for name in ("01_build_synthetic_benchmark.ipynb", "02_evaluate_your_xlsx_html.ipynb"):
        src = nbformat.read(NB / name, as_version=4).cells[2].source
        start = src.index("# Forget any copy of the package")
        end = src.index("del sys.modules[_m]", start) + len("del sys.modules[_m]")
        script = ("import sys\nsys.path.insert(0, %r)\nimport neotrial_eval.report as old\n" % str(NB.parent / "src")
                  + src[start:end] + "\nassert 'neotrial_eval.report' not in sys.modules and 'neotrial_eval' not in sys.modules\n"
                  "import neotrial_eval.report as new\nassert new is not old, 'still the cached module'\nprint('ok')\n")
        r = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True, timeout=120)
        assert r.returncode == 0 and "ok" in r.stdout, f"{name}: {r.stderr[-500:]}"


def test_committed_notebooks_hold_no_real_looking_identifiers():
    import re
    text = "".join((NB / n).read_text(encoding="utf-8") for n in ("01_build_synthetic_benchmark.ipynb", "02_evaluate_your_xlsx_html.ipynb", "03_build_neotrial_eval_from_scratch.ipynb"))
    assert not re.search(r"[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}", text, re.I)
    assert not re.search(r"chr[0-9XYM]+:\d+|Medulloblastoma|donor uuid", text, re.I)


def test_notebooks_hold_no_api_keys():
    import re
    text = "".join((NB / n).read_text(encoding="utf-8") for n in ("01_build_synthetic_benchmark.ipynb", "02_evaluate_your_xlsx_html.ipynb", "03_build_neotrial_eval_from_scratch.ipynb"))
    assert not re.search(r"(sk-[A-Za-z0-9_-]{16,}|AIza[0-9A-Za-z_-]{20,}|AQ\.[0-9A-Za-z_-]{20,})", text)
    assert not re.search(r'_API_KEY"\]\s*=\s*"[^"]+"', text)
