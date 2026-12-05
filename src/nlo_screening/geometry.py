# SPDX-License-Identifier: GPL-3.0-only
"""Orientation-independent molecular geometry descriptors."""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np


@dataclass(frozen=True)
class GeometryDescriptors:
    max_distance_A: float
    pca_length_A: float
    pca_width_A: float
    thickness_A: float
    plane_RMSD_A: float
    Rg_A: float
    length_width_ratio: float


def read_xyz(path: str | Path) -> tuple[list[str], np.ndarray]:
    lines = Path(path).read_text(encoding="utf-8", errors="replace").splitlines()
    if len(lines) < 3:
        raise ValueError(f"Invalid XYZ file: {path}")
    try:
        n = int(lines[0].strip())
    except ValueError as exc:
        raise ValueError(f"First XYZ line must contain an atom count: {path}") from exc
    atoms: list[str] = []
    xyz: list[list[float]] = []
    for line in lines[2:2 + n]:
        p = line.split()
        if len(p) < 4:
            continue
        atoms.append(p[0])
        xyz.append([float(p[1]), float(p[2]), float(p[3])])
    if len(atoms) != n:
        raise ValueError(f"Expected {n} atoms but parsed {len(atoms)} from {path}")
    return atoms, np.asarray(xyz, dtype=float)


def calculate_geometry_descriptors(elements: list[str], coordinates_A: np.ndarray) -> GeometryDescriptors:
    coords = np.asarray(coordinates_A, dtype=float)
    if coords.ndim != 2 or coords.shape[1] != 3 or len(elements) != len(coords):
        raise ValueError("elements and coordinates must describe the same N×3 structure")
    heavy = np.array([str(e).upper() != "H" for e in elements], dtype=bool)
    xyz = coords[heavy]
    if len(xyz) < 3:
        raise ValueError("At least three heavy atoms are required.")
    centered = xyz - xyz.mean(axis=0)
    # Pairwise maximum distance without scipy dependency.
    delta = centered[:, None, :] - centered[None, :, :]
    max_distance = float(np.sqrt(np.sum(delta * delta, axis=2)).max())
    cov = centered.T @ centered / len(centered)
    eigvals, eigvecs = np.linalg.eigh(cov)
    order = np.argsort(eigvals)[::-1]
    axes = eigvecs[:, order]
    projected = centered @ axes
    spans = np.ptp(projected, axis=0)
    length, width, thickness = (float(x) for x in spans)
    plane_rmsd = float(np.sqrt(np.mean(projected[:, 2] ** 2)))
    rg = float(np.sqrt(np.mean(np.sum(centered * centered, axis=1))))
    ratio = float(length / width) if width else float("nan")
    return GeometryDescriptors(max_distance, length, width, thickness, plane_rmsd, rg, ratio)


def descriptors_from_xyz(path: str | Path) -> GeometryDescriptors:
    return calculate_geometry_descriptors(*read_xyz(path))
