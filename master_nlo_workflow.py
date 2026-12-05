# SPDX-License-Identifier: GPL-3.0-only
"""Run the complete analysis.

Parse every archived Gaussian output, rebuild the processed tables and the Gaussian
inputs, recompute the statistics, and redraw the figures and ranked tables.
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))

from nlo_screening.pipeline import run_pipeline  # noqa: E402

if __name__ == "__main__":
    result = run_pipeline(ROOT)
    print(f"Reference level of theory: {result['reference_level_of_theory']}")
    print(f"Archived Gaussian outputs parsed: {result['n_archived_outputs']}")
    print(f"Gaussian inputs written: {result['n_gaussian_inputs']}")
    print(f"Processed tables written: {len(result['processed_tables'])}")
    for name in result["processed_tables"]:
        print(f"  data/processed/{name}")
    print(f"Figures written: {len(result['figures'])}")
    print(f"Result tables written: {len(result['tables'])}")
    print(f"Output validation passed: {result['validation_passed']}")
    print(f"HRS averaging cross-check passed: {result['hrs_averaging_passed']}")
    print(
        "  closed form vs quadrature, largest relative difference: "
        f"{result['max_quadrature_relative_difference']:.2e}"
    )
    print(
        "  input vs dipole orientation, largest relative difference: "
        f"{result['max_orientation_relative_difference']:.2e}"
    )
