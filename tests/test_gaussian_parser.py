# SPDX-License-Identifier: GPL-3.0-only
import math
from pathlib import Path

import pandas as pd
import pytest

from nlo_screening.gaussian import (
    normal_termination,
    parse_dynamic_shg,
    parse_harmonic_frequencies,
    parse_input_geometry,
    parse_job_header,
    parse_last_standard_orientation,
    parse_route,
    parse_static_hyperpolarizability,
    parse_static_polarizability,
)
from nlo_screening.levels import DYNAMIC_SHG, FREQUENCY, OPTIMIZATION, REFERENCE_STATIC

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw"


def _output(level, molecule: str) -> Path:
    return RAW / level.directory / f"{molecule}.out"


def _processed(name: str) -> pd.DataFrame:
    return pd.read_csv(ROOT / "data/processed" / name)


def test_a_route_wrapped_on_a_space_keeps_the_space():
    """Gaussian hard-wraps the echoed route mid-token, sometimes on a space.

    Stripping trailing whitespace before rejoining silently fuses two keywords,
    which is why the unwrap keeps the line verbatim.
    """
    route = parse_route(RAW / "static/B3PW91_6-31G(d,p)/M1.out")
    assert "MaxCycle=512) NoSymm" in route
    assert "512)NoSymm" not in route


def test_a_route_wrapped_mid_token_is_rejoined():
    route = parse_route(_output(REFERENCE_STATIC, "M1"))
    assert route.startswith("#p CAM-B3LYP/6-31+G(d,p) Polar")
    assert route.endswith("NoSymm")
    assert "MaxCycle=512" in route


def test_the_job_header_carries_the_link_zero_directives_and_charge_state():
    header = parse_job_header(_output(REFERENCE_STATIC, "M1"))
    assert header.checkpoint.endswith(".chk")
    assert header.processors > 0
    assert header.memory.endswith("GB")
    assert (header.charge, header.multiplicity) == (0, 1)
    assert header.title


def test_the_echoed_geometry_and_the_final_orientation_describe_the_same_molecule():
    text = (_output(OPTIMIZATION, "M1")).read_text(encoding="utf-8", errors="replace")
    assert len(parse_input_geometry(text)) == len(parse_last_standard_orientation(text))


def test_static_beta_is_the_norm_of_the_reported_vector():
    beta = parse_static_hyperpolarizability(_output(REFERENCE_STATIC, "M25"))
    norm = math.sqrt(beta.beta_x_au ** 2 + beta.beta_y_au ** 2 + beta.beta_z_au ** 2)
    assert beta.beta_total_au == pytest.approx(norm, rel=1e-12)


def test_static_values_match_the_processed_table():
    table = _processed("static_electronic_nlo.csv")
    row = table.loc[
        (table["Molecule"] == "M25") & (table["method"] == REFERENCE_STATIC.slug)
    ].iloc[0]
    path = _output(REFERENCE_STATIC, "M25")
    assert normal_termination(path)
    assert parse_static_hyperpolarizability(path).beta_total_au == pytest.approx(
        float(row["beta_static_au"]), rel=1e-9
    )
    assert parse_static_polarizability(path).alpha_iso_au == pytest.approx(
        float(row["alpha_iso_au"]), rel=1e-9
    )


def test_dynamic_shg_matches_the_processed_table():
    table = _processed("dynamic_SHG_1064nm_M1-M30.csv")
    row = table.loc[table["Molecule"] == "M25"].iloc[0]
    path = _output(DYNAMIC_SHG, "M25")
    assert normal_termination(path)

    result = parse_dynamic_shg(path, wavelength_nm=1064.0, occurrence="first")

    assert result.wavelength_nm == pytest.approx(1064.0, abs=0.2)
    assert result.beta_total_au == pytest.approx(float(row["beta_SHG_1064_au"]), rel=1e-9)


def test_the_two_printed_orientations_give_the_same_shg_magnitude():
    """Gaussian prints the block in input and dipole orientations; the norm is invariant."""
    path = _output(DYNAMIC_SHG, "M12")
    first = parse_dynamic_shg(path, wavelength_nm=1064.0, occurrence="first")
    last = parse_dynamic_shg(path, wavelength_nm=1064.0, occurrence="last")
    assert first.beta_total_au == pytest.approx(last.beta_total_au, rel=1e-5)


def test_an_uncomputed_wavelength_raises_instead_of_returning_a_nearby_block():
    with pytest.raises(ValueError):
        parse_dynamic_shg(_output(DYNAMIC_SHG, "M1"), wavelength_nm=800.0)


def test_a_missing_section_raises_rather_than_returning_a_default():
    with pytest.raises(ValueError):
        parse_static_hyperpolarizability("Normal termination of Gaussian 16\n")


def test_the_frequency_output_reports_three_n_minus_six_modes():
    text = (_output(FREQUENCY, "M1")).read_text(encoding="utf-8", errors="replace")
    atoms = len(parse_input_geometry(text))
    assert len(parse_harmonic_frequencies(text)) == 3 * atoms - 6
