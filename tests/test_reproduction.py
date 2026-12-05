# SPDX-License-Identifier: GPL-3.0-only
from pathlib import Path

import pandas as pd
import pytest
from scipy.stats import spearmanr

from nlo_screening.extract import validate_hrs_averaging, validate_raw_outputs
from nlo_screening.levels import (
    ALL_LEVELS,
    MOLECULES,
    REFERENCE_STATIC_SLUG,
    STATIC_LEVELS,
)
from nlo_screening.pipeline import load_master
from nlo_screening.statistics import (
    STATIC_BETA_COLUMNS,
    STATIC_HRS_COLUMNS,
    cross_method_hrs_ranks,
    cross_method_static_beta,
    cross_method_static_hrs,
    descriptor_response_spearman,
)

ROOT = Path(__file__).resolve().parents[1]
MASTER = ROOT / "data/processed/master_molecular_descriptors.csv"

DESCRIPTORS_AGAINST_BETA = [
    "Eg_eV",
    "mu_D",
    "alpha_iso_au",
    "delta_alpha_au",
    "lambda_max_nm",
    "fmax",
    "plane_RMSD_A",
]


@pytest.fixture(scope="module")
def master() -> pd.DataFrame:
    return load_master(MASTER)


@pytest.fixture(scope="module")
def hrs_averaging() -> pd.DataFrame:
    """Re-reads 150 archived outputs, so it is built once for the whole module.

    Only the tests marked ``slow`` request it, so ``pytest -m "not slow"`` never
    touches the archive.
    """
    return validate_hrs_averaging(ROOT)


def test_master_table_covers_the_whole_library(master):
    assert list(master["Molecule"]) == list(MOLECULES)
    assert set(master["Family"]) == {"Ar-substituted", "R-substituted", "π-bridge"}
    assert master.groupby("Family").size().unique().tolist() == [10]


def test_the_unsuffixed_columns_carry_the_reference_level(master):
    for name in ("HOMO_eV", "LUMO_eV", "Eg_eV", "mu_D", "alpha_iso_au", "beta_static_au"):
        assert master[name].equals(master[f"{name}_{REFERENCE_STATIC_SLUG}"])


def test_the_dispersion_factor_is_the_dynamic_to_static_ratio(master):
    expected = master["beta_SHG_1064_au"] / master["beta_static_au"]
    assert master["Fdisp_1064"].to_numpy() == pytest.approx(expected.to_numpy(), rel=1e-12)


def test_every_archived_level_is_present_for_every_molecule(master):
    for level in ALL_LEVELS:
        for molecule in MOLECULES:
            path = ROOT / "data/raw" / level.directory / f"{molecule}.out"
            assert path.is_file(), f"missing {path}"


def test_static_and_dynamic_rankings_agree_on_the_leading_candidate(master):
    assert master.loc[master.beta_static_au.idxmax(), "Molecule"] == "M25"
    assert master.loc[master.beta_SHG_1064_au.idxmax(), "Molecule"] == "M25"


def test_the_frontier_gap_is_the_strongest_rank_predictor_of_beta(master):
    """At the reference level the gap outranks every other descriptor against log10(beta)."""
    strengths = {
        name: abs(spearmanr(master[name], master["log10_beta_static"]).statistic)
        for name in DESCRIPTORS_AGAINST_BETA
    }
    assert max(strengths, key=strengths.get) == "Eg_eV"


def test_the_static_ranking_survives_the_change_of_functional_and_basis_set(master):
    rho, pvalues = cross_method_static_beta(master)
    assert list(rho.columns) == STATIC_BETA_COLUMNS
    for first in STATIC_BETA_COLUMNS:
        for second in STATIC_BETA_COLUMNS:
            assert rho.loc[first, second] > 0.9
            assert pvalues.loc[first, second] < 1e-10


def test_every_molecule_sits_at_a_true_minimum(master):
    assert master["n_imaginary_frequencies"].sum() == 0
    assert (master["lowest_frequency_cm1"] > 0).all()


STATIC_HRS_TARGETS = {
    "M27": 9826.22,
    "M12": 7495.37,
    "M28": 7308.55,
    "M22": 7204.52,
    "M25": 5509.34,
    "M24": 4922.70,
    "M26": 3084.99,
}

STATIC_DEPOLARIZATION_TARGETS = {
    "M24": 2.282864,
    "M25": 2.259320,
    "M26": 2.735814,
    "M27": 1.502729,
    "M28": 1.500291,
}

DYNAMIC_HRS_TARGETS = {
    "M27": 32297.74,
    "M28": 24466.97,
    "M12": 22326.59,
    "M25": 19550.08,
    "M29": 16965.68,
}

DYNAMIC_DEPOLARIZATION_TARGETS = {"M24": 2.332112, "M25": 2.338223, "M26": 2.572899}


def _by_molecule(master: pd.DataFrame, column: str) -> dict[str, float]:
    return dict(zip(master["Molecule"], master[column]))


@pytest.mark.parametrize("molecule,expected", sorted(STATIC_HRS_TARGETS.items()))
def test_the_static_hrs_amplitude_matches_the_deposited_value(master, molecule, expected):
    assert _by_molecule(master, "beta_HRS_au")[molecule] == pytest.approx(expected, rel=2e-6)


@pytest.mark.parametrize("molecule,expected", sorted(STATIC_DEPOLARIZATION_TARGETS.items()))
def test_the_static_depolarization_ratio_matches_the_deposited_value(master, molecule, expected):
    assert _by_molecule(master, "depolarization_ratio")[molecule] == pytest.approx(
        expected, rel=2e-6
    )


@pytest.mark.parametrize("molecule,expected", sorted(DYNAMIC_HRS_TARGETS.items()))
def test_the_1064_nm_hrs_amplitude_matches_the_deposited_value(master, molecule, expected):
    assert _by_molecule(master, "beta_HRS_1064_au")[molecule] == pytest.approx(expected, rel=2e-6)


@pytest.mark.parametrize("molecule,expected", sorted(DYNAMIC_DEPOLARIZATION_TARGETS.items()))
def test_the_1064_nm_depolarization_ratio_matches_the_deposited_value(master, molecule, expected):
    assert _by_molecule(master, "depolarization_ratio_1064")[molecule] == pytest.approx(
        expected, rel=2e-6
    )


def test_the_vector_and_the_hrs_amplitude_lead_with_different_molecules(master):
    """The finding the two response measures exist to separate.

    M25 has the largest vector contraction and M27 the largest scattering amplitude,
    in the static limit and at the fundamental alike.
    """
    assert master.loc[master.beta_static_au.idxmax(), "Molecule"] == "M25"
    assert master.loc[master.beta_HRS_au.idxmax(), "Molecule"] == "M27"
    assert master.loc[master.beta_SHG_1064_au.idxmax(), "Molecule"] == "M25"
    assert master.loc[master.beta_HRS_1064_au.idxmax(), "Molecule"] == "M27"


def test_the_three_leading_hrs_candidates_are_the_same_at_every_functional(master):
    """CAM-B3LYP, M06-2X and B3PW91 at 6-31G(d,p) all put M27, M28 and M12 first.

    Adding diffuse functions to CAM-B3LYP keeps the same three and interchanges the
    second and third, which is the sensitivity the comparison is there to expose.
    """
    ranks = cross_method_hrs_ranks(master).set_index("Molecule")
    common_basis = [level for level in STATIC_LEVELS if level.basis_set == "6-31G(d,p)"]
    for level in common_basis:
        column = f"HRS_rank_{level.slug}"
        assert [ranks.loc[name, column] for name in ("M27", "M28", "M12")] == [1, 2, 3]
    diffuse = "HRS_rank_CAM-B3LYP_6-31plusGdp"
    assert [ranks.loc[name, diffuse] for name in ("M27", "M12", "M28")] == [1, 2, 3]


def test_twenty_seven_molecules_sit_in_the_narrow_depolarization_band(master):
    band = master["depolarization_ratio"].between(1.500, 1.512)
    assert int(band.sum()) == 27
    assert set(master.loc[~band, "Molecule"]) == {"M24", "M25", "M26"}


def test_the_static_hrs_amplitudes_span_the_reported_range(master):
    assert master["beta_HRS_au"].min() == pytest.approx(235.02, rel=1e-4)
    assert master["beta_HRS_au"].max() == pytest.approx(9826.22, rel=1e-4)


def test_the_hrs_amplitude_rises_at_the_fundamental_for_all_but_one_molecule(master):
    """M4 is the exception; its scattering amplitude falls by about 3.4 per cent."""
    rising = master["F_HRS_1064"] > 1.0
    assert int(rising.sum()) == 29
    assert master.loc[~rising, "Molecule"].tolist() == ["M4"]
    assert float(master.loc[master.Molecule == "M4", "F_HRS_1064"].iloc[0]) == pytest.approx(
        0.966, rel=1e-3
    )


def test_the_enhancement_of_the_two_measures_can_disagree(master):
    """M29 and M20 are the cases that separate a flat vector from a rising amplitude."""
    enhancement = master.set_index("Molecule")[["Fdisp_1064", "F_HRS_1064"]]
    assert enhancement.loc["M29", "Fdisp_1064"] == pytest.approx(1.016, rel=1e-3)
    assert enhancement.loc["M29", "F_HRS_1064"] == pytest.approx(3.050, rel=1e-3)
    assert enhancement.loc["M20", "Fdisp_1064"] == pytest.approx(0.934, rel=1e-3)
    assert enhancement.loc["M20", "F_HRS_1064"] == pytest.approx(2.524, rel=1e-3)


def test_the_two_response_measures_order_the_library_differently(master):
    """Positively but imperfectly correlated: the choice of measure changes the shortlist."""
    assert spearmanr(master["beta_static_au"], master["beta_HRS_au"]).statistic == pytest.approx(
        0.744, abs=5e-4
    )
    assert spearmanr(
        master["beta_HRS_au"], master["beta_HRS_1064_au"]
    ).statistic == pytest.approx(0.989, abs=5e-4)


def test_the_gap_tracks_the_hrs_amplitude_in_only_one_family(master):
    """Pooled association against the family-resolved ones, unadjusted and exploratory."""
    table = descriptor_response_spearman(master)
    gap_hrs = table.loc[
        (table["predictor"] == "orbital gap") & (table["response"] == "static HRS")
    ].set_index("scope")
    assert gap_hrs.loc["M1-M30", "spearman_rho"] == pytest.approx(-0.930, abs=5e-4)
    assert gap_hrs.loc["M1-M10", "spearman_rho"] == pytest.approx(-0.370, abs=5e-4)
    assert gap_hrs.loc["M1-M10", "p_unadjusted"] == pytest.approx(0.293, abs=5e-4)
    assert gap_hrs.loc["M11-M20", "spearman_rho"] == pytest.approx(-0.976, abs=5e-4)
    assert gap_hrs.loc["M11-M20", "p_unadjusted"] == pytest.approx(1.47e-6, rel=5e-3)
    assert gap_hrs.loc["M21-M30", "spearman_rho"] == pytest.approx(-0.564, abs=5e-4)
    assert gap_hrs.loc["M21-M30", "p_unadjusted"] == pytest.approx(0.090, abs=5e-4)


def test_the_dipole_tracks_the_two_measures_in_opposite_directions_in_one_family(master):
    table = descriptor_response_spearman(master)
    dipole = table.loc[table["predictor"] == "permanent dipole"].set_index(["scope", "response"])
    assert dipole.loc[("M1-M30", "static HRS"), "spearman_rho"] == pytest.approx(0.560, abs=5e-4)
    assert dipole.loc[("M21-M30", "static vector"), "spearman_rho"] == pytest.approx(
        0.794, abs=5e-4
    )
    assert dipole.loc[("M21-M30", "static HRS"), "spearman_rho"] == pytest.approx(-0.648, abs=5e-4)


def test_the_static_hrs_ranking_survives_the_change_of_functional_and_basis_set(master):
    rho, pvalues = cross_method_static_hrs(master)
    assert list(rho.columns) == STATIC_HRS_COLUMNS
    off_diagonal = [
        float(rho.loc[first, second])
        for first in STATIC_HRS_COLUMNS
        for second in STATIC_HRS_COLUMNS
        if first != second
    ]
    assert min(off_diagonal) > 0.98
    assert pvalues.to_numpy().max() < 1e-20


def test_the_leading_hrs_amplitude_is_reported_at_every_functional(master):
    """The amplitude of M27 at the three 6-31G(d,p) functionals, in atomic units.

    The tolerance is looser than for the reference level because the cross-functional
    amplitudes carry a reconstruction difference of a few parts per million against
    the values they are checked against.
    """
    row = master.loc[master.Molecule == "M27"].iloc[0]
    assert row["beta_HRS_au_CAM-B3LYP_6-31Gdp"] == pytest.approx(8375.79, rel=5e-6)
    assert row["beta_HRS_au_M06-2X_6-31Gdp"] == pytest.approx(8750.97, rel=5e-6)
    assert row["beta_HRS_au_B3PW91_6-31Gdp"] == pytest.approx(17741.48, rel=5e-6)


@pytest.mark.slow
def test_every_hyper_rayleigh_result_survives_three_independent_checks(hrs_averaging):
    """Closed form against quadrature, input frame against dipole frame, and the printed vector."""
    report = hrs_averaging
    assert len(report) == (len(STATIC_LEVELS) + 1) * len(MOLECULES) == 150
    assert report["quadrature_relative_difference"].max() < 1e-12
    assert report["orientation_relative_difference"].max() < 1e-4
    assert report["printed_vector_relative_residual"].max() < 1e-4
    assert report["pass"].all()


@pytest.mark.slow
def test_the_static_tensors_are_kleinman_symmetric_and_the_dynamic_ones_are_not(hrs_averaging):
    report = hrs_averaging
    static = report.loc[report["response_block"] == "Beta(0;0,0)", "kleinman_asymmetry"]
    dynamic = report.loc[report["response_block"] != "Beta(0;0,0)", "kleinman_asymmetry"]
    assert static.max() < 1e-14
    assert dynamic.min() > 1e-5


@pytest.mark.slow
def test_every_archived_output_parses_and_terminates_normally():
    report = validate_raw_outputs(ROOT)
    assert len(report) == len(ALL_LEVELS) * len(MOLECULES) == 240
    assert report["normal_termination"].all()
    assert report["required_section_found"].all()
    assert report["pass"].all()
