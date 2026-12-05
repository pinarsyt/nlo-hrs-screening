# SPDX-License-Identifier: GPL-3.0-only
"""Run every case study in order and report the wall-clock time of each.

    python scripts/run_case_studies.py

Each study is executed as a separate process so that one failing study does not leave
imported state behind for the next, and so that the exit status of each is the study's
own. The command exits non-zero when any study fails.
"""
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CASE_STUDIES = ROOT / "case_studies"


def discover() -> list[Path]:
    """Every ``run.py`` under a numbered study directory, in reading order."""
    return sorted(CASE_STUDIES.glob("[0-9][0-9]_*/run.py"))


def main() -> int:
    studies = discover()
    if not studies:
        print(f"No case studies found under {CASE_STUDIES}", file=sys.stderr)
        return 1

    failed: list[str] = []
    for study in studies:
        name = study.parent.name
        print(f"=== {name}", flush=True)
        started = time.perf_counter()
        completed = subprocess.run(
            [sys.executable, str(study)],
            cwd=ROOT,
            # A legacy console code page cannot encode every character a report may
            # carry; UTF-8 output keeps a study's own report readable in the log.
            env={**os.environ, "PYTHONIOENCODING": "utf-8"},
            check=False,
        )
        elapsed = time.perf_counter() - started
        verdict = "passed" if completed.returncode == 0 else "FAILED"
        print(f"--- {name}: {verdict} in {elapsed:.1f} s", flush=True)
        if completed.returncode != 0:
            failed.append(name)

    print(f"\n{len(studies) - len(failed)} of {len(studies)} case studies passed")
    for name in failed:
        print(f"  failed: {name}")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
