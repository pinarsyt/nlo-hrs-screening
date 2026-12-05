# SPDX-License-Identifier: GPL-3.0-only
"""Execute every case study, so the release gate runs them as part of the suite.

Each study is run as a separate process, as `scripts/run_case_studies.py` does, because
a study's exit status and its own assertions are what is under test here. The studies
read the deposited archive and redraw the figures, so they are marked slow and are
excluded by ``pytest -m "not slow"``.
"""
import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
STUDIES = sorted((ROOT / "case_studies").glob("[0-9][0-9]_*/run.py"))


def test_the_case_study_directory_is_not_empty():
    assert STUDIES, "no numbered case study was found"


def test_every_study_is_mapped_in_the_claim_inventory():
    """A study that no claim points at would be a study of nothing."""
    inventory = (ROOT / "case_studies/CLAIMS.md").read_text(encoding="utf-8")
    for study in STUDIES:
        assert study.parent.name in inventory, f"{study.parent.name} is absent from CLAIMS.md"


@pytest.mark.slow
@pytest.mark.parametrize("study", STUDIES, ids=[study.parent.name for study in STUDIES])
def test_the_case_study_runs_and_its_assertions_hold(study: Path):
    completed = subprocess.run(
        [sys.executable, str(study)],
        cwd=ROOT,
        env={**os.environ, "PYTHONIOENCODING": "utf-8"},
        capture_output=True,
        encoding="utf-8",
        errors="replace",
        check=False,
    )
    assert completed.returncode == 0, completed.stdout + completed.stderr
