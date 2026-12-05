# SPDX-License-Identifier: GPL-3.0-only
"""Recompute the correlation matrices, family tests, PCA and ridge summary."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from nlo_screening.pipeline import load_master, write_statistics  # noqa: E402
from nlo_screening.statistics import complete_statistics  # noqa: E402

if __name__ == "__main__":
    df = load_master(ROOT / "data/processed/master_molecular_descriptors.csv")
    write_statistics(complete_statistics(df), ROOT / "results/statistics")
    print("Statistics written to results/statistics")
