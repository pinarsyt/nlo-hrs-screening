# SPDX-License-Identifier: GPL-3.0-only
"""Run every stage: extraction, input regeneration, validation, statistics, tables and figures."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from nlo_screening.pipeline import run_pipeline  # noqa: E402

if __name__ == "__main__":
    result = run_pipeline(ROOT)
    print(f"Archived Gaussian outputs parsed: {result['n_archived_outputs']}")
    print(f"Gaussian inputs written: {result['n_gaussian_inputs']}")
    print(f"Processed tables written: {len(result['processed_tables'])}")
    print(f"Figures written: {len(result['figures'])}")
    print(f"Result tables written: {len(result['tables'])}")
    print(f"Output validation passed: {result['validation_passed']}")
