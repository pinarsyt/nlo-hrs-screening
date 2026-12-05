# SPDX-License-Identifier: GPL-3.0-only
from pathlib import Path

import pandas as pd
import pytest

from nlo_screening.gaussian import parse_input_geometry, parse_job_header, parse_route
from nlo_screening.inputs import render_input
from nlo_screening.levels import (
    ALL_LEVELS,
    DYNAMIC_SHG,
    MOLECULES,
    OPTIMIZATION,
    SHG_FUNDAMENTAL_AU,
)

ROOT = Path(__file__).resolve().parents[1]


def _output_text(level, molecule: str) -> str:
    return (ROOT / "data/raw" / level.directory / f"{molecule}.out").read_text(
        encoding="utf-8", errors="replace"
    )


def test_an_input_exists_for_every_archived_output():
    for level in ALL_LEVELS:
        for molecule in MOLECULES:
            path = ROOT / "inputs/gaussian" / level.input_subdirectory / f"{molecule}.gjf"
            assert path.is_file(), f"missing {path}"


def test_the_input_manifest_indexes_every_input():
    manifest = pd.read_csv(ROOT / "inputs/input_manifest.csv")
    assert len(manifest) == len(ALL_LEVELS) * len(MOLECULES)
    for relative in manifest["input_file"]:
        assert (ROOT / relative).is_file()


def test_the_raw_manifest_indexes_every_archived_output():
    manifest = pd.read_csv(ROOT / "data/raw/file_manifest.csv")
    assert len(manifest) == len(ALL_LEVELS) * len(MOLECULES)
    assert manifest["normal_termination"].all()
    for relative in manifest["file"]:
        assert (ROOT / relative).is_file()


def test_a_rendered_input_reproduces_the_header_and_geometry_of_its_output():
    text = _output_text(DYNAMIC_SHG, "M12")
    rendered, route, _ = render_input(DYNAMIC_SHG, "M12", text)
    header = parse_job_header(text)

    assert route == parse_route(text)
    assert rendered.startswith(f"%chk={header.checkpoint}")
    assert header.title in rendered
    assert f"{header.charge} {header.multiplicity}" in rendered
    for element, x, _y, _z in parse_input_geometry(text)[:3]:
        assert f"{element:<2s} {x:>14.8f}" in rendered


def test_the_shg_input_carries_the_read_in_fundamental_frequency():
    rendered, _, _ = render_input(DYNAMIC_SHG, "M1", _output_text(DYNAMIC_SHG, "M1"))
    assert f"{SHG_FUNDAMENTAL_AU:.10f}" in rendered
    assert SHG_FUNDAMENTAL_AU == pytest.approx(0.042823, abs=5e-7)


def test_the_connectivity_keyword_is_dropped_with_a_recorded_reason():
    """The connectivity block is not echoed, so the keyword cannot be honoured."""
    text = _output_text(OPTIMIZATION, "M1")
    rendered, route, note = render_input(OPTIMIZATION, "M1", text)
    assert "geom=connectivity" in parse_route(text)
    assert "geom=connectivity" not in route
    assert "geom=connectivity" not in rendered
    assert "dropped" in note


def test_the_deposited_geometries_cover_the_library():
    for molecule in MOLECULES:
        path = ROOT / "inputs/geometries/optimized_xyz" / f"{molecule}.xyz"
        lines = path.read_text(encoding="utf-8").splitlines()
        assert int(lines[0]) == len(lines) - 2
