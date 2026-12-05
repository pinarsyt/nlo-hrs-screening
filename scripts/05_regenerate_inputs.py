# SPDX-License-Identifier: GPL-3.0-only
"""Rebuild the Gaussian input tree and both provenance manifests from the archive."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from nlo_screening.extract import write_optimized_xyz  # noqa: E402
from nlo_screening.inputs import regenerate_inputs, regenerate_raw_manifest  # noqa: E402

if __name__ == "__main__":
    geometries = write_optimized_xyz(ROOT, ROOT / "inputs/geometries/optimized_xyz")
    inputs = regenerate_inputs(ROOT)
    raw = regenerate_raw_manifest(ROOT)
    print(f"{len(geometries)} optimized geometries written")
    print(f"{len(inputs)} Gaussian inputs written to inputs/gaussian")
    print(f"{len(raw)} archived outputs indexed in data/raw/file_manifest.csv")
