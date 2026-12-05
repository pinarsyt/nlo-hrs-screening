# SPDX-License-Identifier: GPL-3.0-only
"""Regenerate every figure from the processed descriptor table."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from nlo_screening.figures import generate_all_figures  # noqa: E402
from nlo_screening.pipeline import load_master  # noqa: E402

if __name__ == "__main__":
    df = load_master(ROOT / "data/processed/master_molecular_descriptors.csv")
    for path in generate_all_figures(df, ROOT / "results/figures"):
        print(path)
