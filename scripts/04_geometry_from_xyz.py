# SPDX-License-Identifier: GPL-3.0-only
"""Recompute the geometry descriptors straight from a directory of optimized XYZ files."""
import argparse
import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from nlo_screening.geometry import descriptors_from_xyz  # noqa: E402

DEFAULT_OUTPUT = ROOT / "results/tables/geometric_descriptors_from_xyz.csv"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("xyz_dir", type=Path, help="Directory containing M1.xyz ... M30.xyz")
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()

    paths = sorted(args.xyz_dir.glob("M*.xyz"), key=lambda p: int(p.stem[1:]))
    if not paths:
        raise SystemExit(f"No M*.xyz files found in {args.xyz_dir}")

    rows = [
        {"Molecule": path.stem, **descriptors_from_xyz(path).__dict__}
        for path in paths
    ]

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(args.output)


if __name__ == "__main__":
    main()
