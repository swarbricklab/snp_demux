"""Shared helpers for the unit tests of workflow/scripts/*.py.

Snakemake runs those scripts with an injected global `snakemake`; without it
they only define functions, so the tests import them by path.

workflow/scripts is also put on sys.path, as Snakemake does for a script rule,
so a test can `import qc_tables`, and so can a script it loads.
"""
import importlib.util
import sys
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parents[2] / "workflow" / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))


def load_script(name):
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod
