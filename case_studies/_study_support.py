# SPDX-License-Identifier: GPL-3.0-only
"""Shared plumbing for the case studies: import path, report file, reference compare.

Every ``run.py`` is executable on its own from any working directory, so the
repository is located relative to the study directory rather than assumed to be
importable. Nothing here computes a result; the measurement stays in each study.
"""
from __future__ import annotations

import sys
from pathlib import Path

CASE_STUDIES_DIR = Path(__file__).resolve().parent
REPO_ROOT = CASE_STUDIES_DIR.parent
OBSERVED_NAME = "observed_output.txt"
REFERENCE_NAME = "expected_output.txt"


def add_package_to_path() -> Path:
    """Put the package source on the import path and return the repository root."""
    source = REPO_ROOT / "src"
    if str(source) not in sys.path:
        sys.path.insert(0, str(source))
    return REPO_ROOT


def _print(text: str) -> None:
    """Write the report to stdout without depending on the console code page.

    A Windows console in a legacy code page cannot encode every character a report may
    carry; the report file itself is always UTF-8.
    """
    stream = sys.stdout
    if hasattr(stream, "reconfigure"):
        stream.reconfigure(encoding="utf-8", errors="replace")
    print(text, end="")


def write_report(study_file: str | Path, lines: list[str]) -> str:
    """Write the study's report beside its ``run.py`` and check it against the reference.

    The report is written with ``newline=""`` so the bytes do not depend on the
    platform, and the committed reference is compared byte for byte. That comparison is
    the study's reproducibility anchor: a reader whose numbers differ sees which line
    differs rather than a bare pass or fail.
    """
    study = Path(study_file).resolve().parent
    text = "\n".join(lines) + "\n"
    (study / OBSERVED_NAME).write_text(text, encoding="utf-8", newline="")
    _print(text)

    reference = study / REFERENCE_NAME
    if not reference.exists():
        _print(f"\n{REFERENCE_NAME} is absent; wrote {OBSERVED_NAME} without comparing.\n")
        return text

    expected = reference.read_bytes()
    observed = text.encode("utf-8")
    if observed != expected:
        observed_lines = text.splitlines()
        expected_lines = expected.decode("utf-8").splitlines()
        for number, (left, right) in enumerate(zip(expected_lines, observed_lines), start=1):
            if left != right:
                raise AssertionError(
                    f"{OBSERVED_NAME} differs from {REFERENCE_NAME} at line {number}:\n"
                    f"  expected: {left}\n  observed: {right}"
                )
        raise AssertionError(
            f"{OBSERVED_NAME} has {len(observed_lines)} lines, "
            f"{REFERENCE_NAME} has {len(expected_lines)}"
        )
    _print(f"\n{OBSERVED_NAME} matches the committed {REFERENCE_NAME}.\n")
    return text
