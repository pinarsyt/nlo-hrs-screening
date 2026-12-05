# SPDX-License-Identifier: GPL-3.0-only
"""Rebuild the Gaussian input files and the provenance manifests from the archive.

Gaussian echoes the Link 0 directives, the route section, the title card, the charge
state and the input geometry of every job it runs. Each input written here is
therefore reconstructed from the output it produced rather than retyped.
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

from . import gaussian
from .levels import (
    ALL_LEVELS,
    DYNAMIC_SHG,
    MOLECULES,
    SHG_FUNDAMENTAL_AU,
    Level,
)

# `geom=connectivity` makes Gaussian read a bond-order block that the output does not
# echo, so the keyword is dropped and the geometry alone drives the optimization.
DROPPED_ROUTE_KEYWORDS = ("geom=connectivity",)


def _route_for_input(route: str) -> tuple[str, str]:
    """Return the route to write plus a note naming any keyword that was dropped."""
    tokens = route.split()
    dropped = [token for token in tokens if token.lower() in DROPPED_ROUTE_KEYWORDS]
    if not dropped:
        return route, "reconstructed from the echoed route, title card and input geometry"
    kept = [token for token in tokens if token.lower() not in DROPPED_ROUTE_KEYWORDS]
    return (
        " ".join(kept),
        f"{' '.join(dropped)} dropped; the connectivity block is not echoed in the output",
    )


def render_input(level: Level, molecule: str, text: str) -> tuple[str, str, str]:
    """Render one Gaussian input. Returns the text, the route used and a provenance note."""
    header = gaussian.parse_job_header(text)
    geometry = gaussian.parse_input_geometry(text)
    route, note = _route_for_input(header.route)

    lines: list[str] = []
    if header.checkpoint:
        lines.append(f"%chk={header.checkpoint}")
    if header.processors:
        lines.append(f"%nprocshared={header.processors}")
    if header.memory:
        lines.append(f"%mem={header.memory}")
    lines.append(route)
    lines.append("")
    lines.append(header.title)
    lines.append("")
    lines.append(f"{header.charge} {header.multiplicity}")
    for element, x, y, z in geometry:
        lines.append(f"{element:<2s} {x:>14.8f} {y:>14.8f} {z:>14.8f}")
    lines.append("")
    if level.stage == DYNAMIC_SHG.stage:
        # CPHF=RdFreq reads the fundamental frequency after the molecule specification.
        lines.append(f"{SHG_FUNDAMENTAL_AU:.10f}")
        lines.append("")
    return "\n".join(lines) + "\n", route, note


def regenerate_inputs(repo_root: str | Path) -> pd.DataFrame:
    """Write every Gaussian input and return the provenance manifest."""
    root = Path(repo_root)
    rows = []
    for level in ALL_LEVELS:
        outdir = root / "inputs/gaussian" / level.input_subdirectory
        outdir.mkdir(parents=True, exist_ok=True)
        for molecule in MOLECULES:
            source = root / "data/raw" / level.directory / f"{molecule}.out"
            text = gaussian.read_text(source)
            rendered, route, note = render_input(level, molecule, text)
            path = outdir / f"{molecule}.gjf"
            path.write_text(rendered, encoding="utf-8", newline="")
            rows.append(
                {
                    "Molecule": molecule,
                    "stage": level.stage,
                    "method": level.slug,
                    "level_of_theory": level.label,
                    "input_file": f"inputs/gaussian/{level.input_subdirectory}/{molecule}.gjf",
                    "route": route,
                    "source_output": f"data/raw/{level.directory}/{molecule}.out",
                    "provenance": note,
                }
            )
    manifest = pd.DataFrame(rows)
    manifest.to_csv(
        root / "inputs/input_manifest.csv", index=False, encoding="utf-8", lineterminator="\n"
    )
    return manifest


def regenerate_raw_manifest(repo_root: str | Path) -> pd.DataFrame:
    """Index every archived Gaussian output with its stage, level and route."""
    root = Path(repo_root)
    rows = []
    for level in ALL_LEVELS:
        for molecule in MOLECULES:
            path = root / "data/raw" / level.directory / f"{molecule}.out"
            text = gaussian.read_text(path)
            rows.append(
                {
                    "Molecule": molecule,
                    "stage": level.stage,
                    "method": level.slug,
                    "functional": level.functional,
                    "basis_set": level.basis_set,
                    "file": f"data/raw/{level.directory}/{molecule}.out",
                    "route": gaussian.parse_route(text),
                    "normal_termination": gaussian.normal_termination(text),
                }
            )
    manifest = pd.DataFrame(rows)
    manifest.to_csv(
        root / "data/raw/file_manifest.csv", index=False, encoding="utf-8", lineterminator="\n"
    )
    return manifest
