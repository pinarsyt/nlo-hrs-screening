# SPDX-License-Identifier: GPL-3.0-only
"""Assembly and validation of the master analysis table, on synthetic inputs.

The frames here are built by hand rather than read from ``data/processed`` so that the
join and the guard conditions are exercised without the archive, and so that a wrong
join shows up as a swapped value instead of hiding behind thirty consistent rows.
"""
import numpy as np
import pandas as pd
import pytest

from nlo_screening.extract import STATIC_PER_METHOD_COLUMNS, build_master
from nlo_screening.levels import MOLECULES, REFERENCE_STATIC_SLUG, STATIC_LEVELS
from nlo_screening.pipeline import REQUIRED_MASTER_COLUMNS, load_master

THREE = ("M1", "M2", "M3")


def _families() -> pd.DataFrame:
    return pd.DataFrame({"Molecule": list(THREE), "Family": ["Ar-substituted"] * 3})


def _static() -> pd.DataFrame:
    """One row per molecule and static level, with a value unique to each cell.

    The payload of every per-method column is ``index + offset``, where the offset
    differs per level, so a column taken from the wrong level is visible as a number
    rather than as a plausible duplicate.
    """
    rows = []
    for offset, level in enumerate(STATIC_LEVELS):
        for index, molecule in enumerate(THREE, start=1):
            row = {
                "Molecule": molecule,
                "Formula": f"C{index}H{index}",
                "method": level.slug,
            }
            for position, name in enumerate(STATIC_PER_METHOD_COLUMNS):
                row[name] = float(100 * offset + 10 * position + index)
            rows.append(row)
    return pd.DataFrame(rows)


def _td_summary() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "Molecule": list(THREE),
            "n_states": [10, 10, 10],
            "lambda_max_nm": [310.0, 320.0, 330.0],
            "fmax": [0.1, 0.2, 0.3],
        }
    )


def _dynamic() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "Molecule": list(THREE),
            "method": ["dyn"] * 3,
            "source_file": ["a", "b", "c"],
            "fundamental_nm": [1064.0] * 3,
            "beta_SHG_1064_au": [60.0, 62.0, 126.0],
            "beta_HRS_1064_au": [600.0, 1240.0, 630.0],
            "depolarization_ratio_1064": [1.5, 1.6, 1.7],
        }
    )


def _geometry() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "Molecule": list(THREE),
            "source_file": ["x", "y", "z"],
            "plane_RMSD_A": [0.01, 0.02, 0.03],
        }
    )


def _frequency() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "Molecule": list(THREE),
            "n_imaginary_frequencies": [0, 0, 0],
            "lowest_frequency_cm1": [12.0, 13.0, 14.0],
        }
    )


def _master(**overrides: pd.DataFrame) -> pd.DataFrame:
    frames = {
        "families": _families(),
        "static": _static(),
        "td_summary": _td_summary(),
        "dynamic": _dynamic(),
        "geometry": _geometry(),
        "frequency": _frequency(),
    }
    frames.update(overrides)
    return build_master(**frames)


def test_build_master_keeps_one_row_per_molecule_in_molecule_order():
    master = _master()
    assert list(master["Molecule"]) == list(THREE)
    assert len(master) == len(THREE)


def test_build_master_joins_on_the_molecule_column_and_not_on_row_position():
    """Every auxiliary frame is reversed; a positional join would mix the molecules up."""
    reversed_master = _master(
        td_summary=_td_summary().iloc[::-1].reset_index(drop=True),
        dynamic=_dynamic().iloc[::-1].reset_index(drop=True),
        geometry=_geometry().iloc[::-1].reset_index(drop=True),
        frequency=_frequency().iloc[::-1].reset_index(drop=True),
    )
    assert reversed_master.set_index("Molecule")["lambda_max_nm"].to_dict() == {
        "M1": 310.0,
        "M2": 320.0,
        "M3": 330.0,
    }
    assert reversed_master.equals(_master())


def test_build_master_copies_the_reference_level_into_the_unsuffixed_columns():
    master = _master()
    for name in STATIC_PER_METHOD_COLUMNS:
        assert master[name].equals(master[f"{name}_{REFERENCE_STATIC_SLUG}"])


def test_build_master_carries_one_column_set_per_archived_static_level():
    master = _master()
    for level in STATIC_LEVELS:
        for name in STATIC_PER_METHOD_COLUMNS:
            assert f"{name}_{level.slug}" in master.columns


def test_build_master_derives_the_two_enhancement_factors_from_the_joined_columns():
    master = _master().set_index("Molecule")
    expected_vector = master["beta_SHG_1064_au"] / master["beta_static_au"]
    expected_hrs = master["beta_HRS_1064_au"] / master["beta_HRS_au"]
    assert master["Fdisp_1064"].to_numpy() == pytest.approx(expected_vector.to_numpy())
    assert master["F_HRS_1064"].to_numpy() == pytest.approx(expected_hrs.to_numpy())


def test_build_master_ranks_every_response_measure_in_descending_order():
    """Rank 1 is the largest value, and the vector and HRS ranks need not agree.

    The synthetic payload gives M3 the largest 1064 nm vector and M2 the largest
    1064 nm amplitude, so the two rank columns disagree by construction.
    """
    master = _master().set_index("Molecule")
    assert master["dynamic_rank"].to_dict() == {"M1": 3, "M2": 2, "M3": 1}
    assert master["dynamic_HRS_rank"].to_dict() == {"M1": 3, "M2": 1, "M3": 2}


def test_build_master_takes_the_base_ten_logarithm_of_both_static_measures():
    master = _master()
    assert master["log10_beta_static"].to_numpy() == pytest.approx(
        np.log10(master["beta_static_au"].to_numpy())
    )
    assert master["log10_beta_HRS"].to_numpy() == pytest.approx(
        np.log10(master["beta_HRS_au"].to_numpy())
    )


def _valid_master_csv(tmp_path, rows=None):
    """Write a master table that satisfies every ``load_master`` requirement."""
    molecules = list(MOLECULES) if rows is None else rows
    frame = pd.DataFrame({"Molecule": molecules})
    for position, name in enumerate(sorted(REQUIRED_MASTER_COLUMNS - {"Molecule", "Family"})):
        frame[name] = [float(position + index) for index in range(len(molecules))]
    frame["Family"] = "Ar-substituted"
    path = tmp_path / "master.csv"
    frame.to_csv(path, index=False, encoding="utf-8", lineterminator="\n")
    return path


def test_load_master_sorts_by_molecule_number_rather_than_by_string(tmp_path):
    """``M10`` sorts before ``M2`` as a string, so the key has to read the number."""
    shuffled = ["M10", "M2", "M1"] + [name for name in MOLECULES if name not in {"M1", "M2", "M10"}]
    master = load_master(_valid_master_csv(tmp_path, rows=shuffled))
    assert list(master["Molecule"]) == list(MOLECULES)
    assert list(master.index) == list(range(len(MOLECULES)))


@pytest.mark.parametrize("missing", sorted(REQUIRED_MASTER_COLUMNS - {"Molecule"}))
def test_load_master_names_the_required_column_that_is_absent(tmp_path, missing):
    path = _valid_master_csv(tmp_path)
    pd.read_csv(path).drop(columns=[missing]).to_csv(path, index=False, lineterminator="\n")
    with pytest.raises(ValueError, match=f"missing required columns.*{missing}"):
        load_master(path)


def test_load_master_rejects_a_table_with_a_repeated_molecule(tmp_path):
    path = _valid_master_csv(tmp_path)
    frame = pd.read_csv(path)
    frame.loc[frame.index[-1], "Molecule"] = "M1"
    frame.to_csv(path, index=False, lineterminator="\n")
    with pytest.raises(ValueError, match="exactly one row"):
        load_master(path)


def test_load_master_rejects_a_table_that_is_short_of_a_molecule(tmp_path):
    path = _valid_master_csv(tmp_path, rows=list(MOLECULES)[:-1])
    with pytest.raises(ValueError, match="exactly one row"):
        load_master(path)


def test_load_master_rejects_a_table_carrying_an_extra_row(tmp_path):
    path = _valid_master_csv(tmp_path, rows=[*MOLECULES, "M31"])
    with pytest.raises(ValueError, match="exactly one row"):
        load_master(path)
