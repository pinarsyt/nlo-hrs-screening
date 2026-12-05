# SPDX-License-Identifier: GPL-3.0-only
"""Rebuild every Gaussian input from its own output and compare with the deposited one.

    python case_studies/07_input_and_geometry_provenance/run.py

Nothing is written into ``inputs/``: each input is rendered in memory and compared with
the committed file, so the study verifies the deposited tree rather than replacing it.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _study_support import add_package_to_path, write_report  # noqa: E402

REPO_ROOT = add_package_to_path()

from nlo_screening.gaussian import (  # noqa: E402
    parse_input_geometry,
    parse_last_standard_orientation,
    parse_route,
    read_text,
)
from nlo_screening.geometry import calculate_geometry_descriptors, read_xyz  # noqa: E402
from nlo_screening.inputs import DROPPED_ROUTE_KEYWORDS, render_input  # noqa: E402
from nlo_screening.levels import (  # noqa: E402
    ALL_LEVELS,
    DYNAMIC_SHG,
    FREQUENCY,
    MOLECULES,
    OPTIMIZATION,
    REFERENCE_STATIC,
    SHG_FUNDAMENTAL_AU,
)

EXPECTED_INPUTS = len(ALL_LEVELS) * len(MOLECULES)
# Gaussian echoes and the deposited XYZ files carry eight decimals, but the agreement
# between two frames of the same structure is limited by the printed precision of the
# coordinates the later job was started from.
PRINTED_COORDINATE_PRECISION_A = 1e-5
# Below this the two optimization stages would be interchangeable.
STAGE_SEPARATION_A = 0.2


def _descriptors(elements, coordinates):
    return calculate_geometry_descriptors(elements, np.asarray(coordinates, dtype=float))


def _input_geometry_descriptors(text: str):
    atoms = parse_input_geometry(text)
    return _descriptors(
        [atom[0] for atom in atoms], [[atom[1], atom[2], atom[3]] for atom in atoms]
    )


def main() -> None:
    mismatched: list[str] = []
    dropped_keyword: list[str] = []
    frequency_line: list[str] = []
    archived_routes: dict[str, dict[str, list[str]]] = {}

    for level in ALL_LEVELS:
        for molecule in MOLECULES:
            source = REPO_ROOT / "data/raw" / level.directory / f"{molecule}.out"
            text = read_text(source)
            rendered, _, note = render_input(level, molecule, text)
            deposited = REPO_ROOT / "inputs/gaussian" / level.input_subdirectory / f"{molecule}.gjf"
            if deposited.read_text(encoding="utf-8") != rendered:
                mismatched.append(f"{level.directory}/{molecule}")
            if "dropped" in note:
                dropped_keyword.append(molecule)
            if level.stage == DYNAMIC_SHG.stage and f"{SHG_FUNDAMENTAL_AU:.10f}" in rendered:
                frequency_line.append(molecule)
            archived_routes.setdefault(level.directory, {}).setdefault(
                parse_route(text), []
            ).append(molecule)

    manifest_routes = set(
        pd.read_csv(REPO_ROOT / "data/raw/file_manifest.csv")["route"].astype(str)
    )
    archived = {route for groups in archived_routes.values() for route in groups}

    deposited_plane: dict[str, float] = {}
    echoed_plane: dict[str, float] = {}
    loose_plane: dict[str, float] = {}
    for molecule in MOLECULES:
        elements, coordinates = read_xyz(
            REPO_ROOT / "inputs/geometries/optimized_xyz" / f"{molecule}.xyz"
        )
        deposited_plane[molecule] = _descriptors(elements, coordinates).plane_RMSD_A

        static_text = read_text(
            REPO_ROOT / "data/raw" / REFERENCE_STATIC.directory / f"{molecule}.out"
        )
        echoed_plane[molecule] = _input_geometry_descriptors(static_text).plane_RMSD_A

        loose_text = read_text(REPO_ROOT / "data/raw" / OPTIMIZATION.directory / f"{molecule}.out")
        records = parse_last_standard_orientation(loose_text)
        loose_plane[molecule] = _descriptors(
            [atom[0] for atom in parse_input_geometry(loose_text)],
            [[record[2], record[3], record[4]] for record in records],
        ).plane_RMSD_A

    echoed_difference = {
        molecule: abs(deposited_plane[molecule] - echoed_plane[molecule])
        for molecule in MOLECULES
    }
    loose_difference = {
        molecule: abs(deposited_plane[molecule] - loose_plane[molecule]) for molecule in MOLECULES
    }
    worst_loose = max(loose_difference, key=loose_difference.get)

    lines = [
        "Study 07: provenance of the regenerated inputs and of the deposited geometries",
        "",
        f"inputs rebuilt from their own output    {EXPECTED_INPUTS}",
        f"inputs differing from the deposited one {len(mismatched)}",
        f"inputs with a dropped route keyword     {len(dropped_keyword)}"
        f" ({', '.join(DROPPED_ROUTE_KEYWORDS)})",
        f"SHG inputs carrying the read-in frequency {len(frequency_line)}"
        f" ({SHG_FUNDAMENTAL_AU:.10f} a.u.)",
        "",
        "distinct routes per archived stage and level, with the minority groups named",
    ]
    for directory, groups in sorted(archived_routes.items()):
        lines.append(f"  {directory:<42} {len(groups)}")
        ordered = sorted(groups.items(), key=lambda item: (-len(item[1]), item[0]))
        for route, molecules in ordered[1:]:
            lines.append(f"    {len(molecules):>2} molecule(s): {', '.join(molecules)}")
            lines.append(f"       {route}")
    lines += [
        "",
        f"distinct routes in the archive          {len(archived)}",
        f"of those recorded in file_manifest.csv  {len(archived & manifest_routes)}",
        "",
        "global plane RMSD of the deposited geometry against two other frames (angstrom)",
        f"  echoed input geometry of the property job, largest difference "
        f"{max(echoed_difference.values()):.2e}",
        f"  plain optimization stage, largest difference                 "
        f"{max(loose_difference.values()):.4f} ({worst_loose})",
        f"  plain optimization stage, median difference                  "
        f"{float(np.median(list(loose_difference.values()))):.4f}",
    ]
    write_report(__file__, lines)

    # Falsification: the claim is false if any deposited input differs from the input
    # rebuilt out of the output it produced, if the recorded deviations are not the ones
    # the documentation names, or if the deposited geometry is not the structure the
    # property jobs were run on.
    assert not mismatched, f"{len(mismatched)} deposited inputs differ: {mismatched[:3]}"
    assert len(frequency_line) == len(MOLECULES), "an SHG input lacks the read-in frequency"
    assert len(dropped_keyword) > 0, "no input records a dropped keyword"
    assert archived <= manifest_routes, "a route in the archive is absent from the manifest"
    assert max(echoed_difference.values()) < PRINTED_COORDINATE_PRECISION_A, (
        "the deposited geometry is not the structure the property jobs were run on"
    )
    assert max(loose_difference.values()) > STAGE_SEPARATION_A, (
        "the two optimization stages give interchangeable structures"
    )
    assert len(archived_routes[FREQUENCY.directory]) > 1, (
        "the frequency stage ran one route for every molecule"
    )
    assert len(archived_routes[OPTIMIZATION.directory]) > 1, (
        "the optimization stage ran one route for every molecule"
    )


if __name__ == "__main__":
    main()
