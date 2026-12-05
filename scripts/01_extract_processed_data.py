# SPDX-License-Identifier: GPL-3.0-only
"""Rebuild every processed descriptor table from the archived Gaussian outputs."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from nlo_screening.extract import validate_raw_outputs, write_processed  # noqa: E402

if __name__ == "__main__":
    tables = write_processed(ROOT)
    for name, frame in tables.items():
        print(f"data/processed/{name}: {len(frame)} rows, {len(frame.columns)} columns")
    report = validate_raw_outputs(ROOT)
    target = ROOT / "results/tables/raw_output_validation.csv"
    target.parent.mkdir(parents=True, exist_ok=True)
    report.to_csv(target, index=False, encoding="utf-8", lineterminator="\n")
    print(f"{len(report)} archived outputs checked; all passed: {bool(report['pass'].all())}")
