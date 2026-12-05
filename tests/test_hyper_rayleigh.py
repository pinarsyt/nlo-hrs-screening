# SPDX-License-Identifier: GPL-3.0-only
"""Hyper-Rayleigh averaging: analytic limits, invariances, and the printed tensors."""
import math
from pathlib import Path

import numpy as np
import pytest

from nlo_screening.gaussian import (
    BETA_SHG_COMPONENT_LABELS,
    BETA_STATIC_COMPONENT_LABELS,
    parse_dynamic_shg,
    parse_shg_beta_components,
    parse_static_beta_components,
    parse_static_hyperpolarizability,
    read_text,
)
from nlo_screening.hyper_rayleigh import (
    closed_form_averages,
    gaussian_beta_vector,
    irreducible_parts,
    kleinman_asymmetry,
    quadrature_averages,
    shg_beta_tensor,
    static_beta_tensor,
)
from nlo_screening.levels import DYNAMIC_SHG, REFERENCE_STATIC, SHG_FUNDAMENTAL_NM

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw"


def _output(level, molecule: str) -> Path:
    return RAW / level.directory / f"{molecule}.out"


def _random_static_tensor(seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    labels = BETA_STATIC_COMPONENT_LABELS
    return static_beta_tensor(dict(zip(labels, rng.normal(size=len(labels)))))


def _random_shg_tensor(seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    labels = BETA_SHG_COMPONENT_LABELS
    return shg_beta_tensor(dict(zip(labels, rng.normal(size=len(labels)))))


@pytest.mark.parametrize("seed", range(6))
def test_the_closed_form_and_the_quadrature_agree_on_a_static_tensor(seed):
    beta = _random_static_tensor(seed)
    closed = closed_form_averages(beta)
    numerical = quadrature_averages(beta)
    assert numerical.parallel_mean_square == pytest.approx(closed.parallel_mean_square, rel=1e-12)
    assert numerical.perpendicular_mean_square == pytest.approx(
        closed.perpendicular_mean_square, rel=1e-12
    )


@pytest.mark.parametrize("seed", range(6))
def test_the_closed_form_and_the_quadrature_agree_without_kleinman_symmetry(seed):
    """The SHG tensor is symmetric only in its input indices, which the contraction must respect."""
    beta = _random_shg_tensor(seed)
    assert kleinman_asymmetry(beta) > 1e-3
    closed = closed_form_averages(beta)
    numerical = quadrature_averages(beta)
    assert numerical.beta_hrs == pytest.approx(closed.beta_hrs, rel=1e-12)
    assert numerical.depolarization_ratio == pytest.approx(
        closed.depolarization_ratio, rel=1e-12
    )


@pytest.mark.parametrize("seed", range(4))
def test_both_observables_are_invariant_under_rotation_of_the_molecule(seed):
    beta = _random_shg_tensor(seed)
    reference = closed_form_averages(beta)
    rotation, _ = np.linalg.qr(np.random.default_rng(100 + seed).normal(size=(3, 3)))
    rotated = np.einsum("ia,jb,kc,abc->ijk", rotation, rotation, rotation, beta)
    turned = closed_form_averages(rotated)
    assert turned.beta_hrs == pytest.approx(reference.beta_hrs, rel=1e-12)
    assert turned.depolarization_ratio == pytest.approx(
        reference.depolarization_ratio, rel=1e-12
    )


def test_a_single_diagonal_component_reproduces_the_one_dimensional_limit():
    """Only beta_zzz non-zero: the textbook rod, beta_HRS = sqrt(6/35) beta_zzz, DR = 5."""
    beta = static_beta_tensor({label: 0.0 for label in BETA_STATIC_COMPONENT_LABELS} | {"zzz": 7.0})
    result = closed_form_averages(beta)
    assert result.beta_hrs == pytest.approx(math.sqrt(6 / 35) * 7.0, rel=1e-12)
    assert result.depolarization_ratio == pytest.approx(5.0, rel=1e-12)


def test_a_purely_dipolar_tensor_gives_a_depolarization_ratio_of_nine():
    """The J = 1 irreducible part alone: beta_ijk proportional to the three delta terms."""
    axis = np.array([0.0, 0.0, 1.0])
    delta = np.eye(3)
    beta = (
        np.einsum("ij,k->ijk", delta, axis)
        + np.einsum("ik,j->ijk", delta, axis)
        + np.einsum("jk,i->ijk", delta, axis)
    )
    assert kleinman_asymmetry(beta) == pytest.approx(0.0, abs=1e-14)
    assert closed_form_averages(beta).depolarization_ratio == pytest.approx(9.0, rel=1e-12)


def test_a_planar_octupolar_tensor_gives_a_depolarization_ratio_of_three_halves():
    """The J = 3 limit a static, fully symmetric, in-plane tensor approaches."""
    amplitude = 11.0
    components = {label: 0.0 for label in BETA_STATIC_COMPONENT_LABELS}
    components["xxx"] = amplitude
    components["yxy"] = -amplitude  # the printed label for beta_xyy
    beta = static_beta_tensor(components)
    result = closed_form_averages(beta)
    assert result.depolarization_ratio == pytest.approx(1.5, rel=1e-12)
    assert result.beta_hrs == pytest.approx(math.sqrt(8 / 21) * amplitude, rel=1e-12)
    assert np.linalg.norm(gaussian_beta_vector(beta)) == pytest.approx(0.0, abs=1e-12)


@pytest.mark.parametrize("seed", range(6))
def test_the_irreducible_norms_rebuild_both_polarized_averages(seed):
    beta = _random_static_tensor(seed)
    closed = closed_form_averages(beta)
    rebuilt = irreducible_parts(beta).hyper_rayleigh()
    assert rebuilt.parallel_mean_square == pytest.approx(closed.parallel_mean_square, rel=1e-12)
    assert rebuilt.perpendicular_mean_square == pytest.approx(
        closed.perpendicular_mean_square, rel=1e-12
    )


@pytest.mark.parametrize("seed", range(6))
def test_the_dipolar_norm_is_fixed_by_the_printed_vector(seed):
    """|beta_J=1| = sqrt(3/5) |b|, and the printed vector is 3b for a symmetric tensor."""
    beta = _random_static_tensor(seed)
    vector_norm = float(np.linalg.norm(gaussian_beta_vector(beta)))
    assert irreducible_parts(beta).dipolar_norm == pytest.approx(
        math.sqrt(3 / 5) * vector_norm / 3, rel=1e-12
    )


@pytest.mark.parametrize("seed", range(6))
def test_the_two_irreducible_parts_split_the_squared_norm(seed):
    beta = _random_static_tensor(seed)
    parts = irreducible_parts(beta)
    assert parts.dipolar_norm**2 + parts.octupolar_norm**2 == pytest.approx(
        float(np.einsum("ijk,ijk->", beta, beta)), rel=1e-12
    )


def test_the_one_dimensional_tensor_has_anisotropy_root_two_thirds():
    """beta_zzz alone is 3/5 dipolar by squared norm, so rho = sqrt(2/3) and DR = 5."""
    beta = static_beta_tensor({label: 0.0 for label in BETA_STATIC_COMPONENT_LABELS} | {"zzz": 7.0})
    parts = irreducible_parts(beta)
    assert parts.octupolar_dipolar_ratio == pytest.approx(math.sqrt(2 / 3), rel=1e-12)
    assert parts.hyper_rayleigh().depolarization_ratio == pytest.approx(5.0, rel=1e-12)


def test_the_planar_octupolar_tensor_has_no_dipolar_part():
    components = {label: 0.0 for label in BETA_STATIC_COMPONENT_LABELS}
    components["xxx"] = 11.0
    components["yxy"] = -11.0
    parts = irreducible_parts(static_beta_tensor(components))
    assert parts.dipolar_norm == pytest.approx(0.0, abs=1e-12)
    assert parts.dipolar_fraction == pytest.approx(0.0, abs=1e-12)
    assert parts.octupolar_dipolar_ratio > 1e12


def test_the_irreducible_split_rejects_the_zero_tensor():
    with pytest.raises(ValueError, match="zero tensor"):
        irreducible_parts(np.zeros((3, 3, 3)))


def test_the_irreducible_split_rejects_a_tensor_without_full_symmetry():
    with pytest.raises(ValueError, match="fully symmetric"):
        irreducible_parts(_random_shg_tensor(0))


def test_the_shg_builder_does_not_impose_full_permutation_symmetry():
    components = {label: 0.0 for label in BETA_SHG_COMPONENT_LABELS}
    components["xyy"] = 1.0
    beta = shg_beta_tensor(components)
    assert beta[0, 1, 1] == 1.0
    assert beta[1, 0, 1] == 0.0
    assert beta[1, 1, 0] == 0.0


def test_the_static_builder_fills_every_permutation():
    components = {label: 0.0 for label in BETA_STATIC_COMPONENT_LABELS}
    components["yxz"] = 1.0  # the printed label for beta_xyz
    beta = static_beta_tensor(components)
    assert np.count_nonzero(beta) == 6
    assert kleinman_asymmetry(beta) == pytest.approx(0.0, abs=1e-14)


def test_the_printed_static_vector_is_recovered_from_the_printed_components():
    """Gaussian's x, y, z rows are sum_j (beta_ijj + beta_jij + beta_jji) for the same block.

    Recovering them from the component rows is what confirms the label-to-index
    mapping; a transposed reading would not reproduce a quantity Gaussian computed.
    """
    text = read_text(_output(REFERENCE_STATIC, "M27"))
    printed = parse_static_hyperpolarizability(text)
    beta = static_beta_tensor(parse_static_beta_components(text))
    recovered = gaussian_beta_vector(beta)
    scale = float(np.abs(beta).max())
    expected = np.array([printed.beta_x_au, printed.beta_y_au, printed.beta_z_au])
    assert np.abs(recovered - expected).max() < 1e-4 * scale


def test_the_printed_shg_vector_is_recovered_from_the_printed_components():
    text = read_text(_output(DYNAMIC_SHG, "M27"))
    printed = parse_dynamic_shg(text, wavelength_nm=SHG_FUNDAMENTAL_NM, occurrence="first")
    _, components = parse_shg_beta_components(text, SHG_FUNDAMENTAL_NM)
    beta = shg_beta_tensor(components)
    recovered = gaussian_beta_vector(beta)
    scale = float(np.abs(beta).max())
    expected = np.array([printed.beta_x_au, printed.beta_y_au, printed.beta_z_au])
    assert np.abs(recovered - expected).max() < 1e-4 * scale


def test_the_two_printed_orientations_give_the_same_hrs_observables():
    text = read_text(_output(REFERENCE_STATIC, "M27"))
    first = closed_form_averages(static_beta_tensor(parse_static_beta_components(text, "input")))
    second = closed_form_averages(static_beta_tensor(parse_static_beta_components(text, "dipole")))
    assert second.beta_hrs == pytest.approx(first.beta_hrs, rel=1e-5)
    assert second.depolarization_ratio == pytest.approx(first.depolarization_ratio, rel=1e-5)


def test_the_static_tensor_is_kleinman_symmetric_and_the_shg_tensor_is_not():
    static = static_beta_tensor(parse_static_beta_components(_output(REFERENCE_STATIC, "M24")))
    _, components = parse_shg_beta_components(_output(DYNAMIC_SHG, "M24"), SHG_FUNDAMENTAL_NM)
    assert kleinman_asymmetry(static) == pytest.approx(0.0, abs=1e-14)
    assert kleinman_asymmetry(shg_beta_tensor(components)) > 1e-3


def test_a_block_the_job_did_not_compute_raises():
    with pytest.raises(ValueError):
        parse_shg_beta_components(_output(DYNAMIC_SHG, "M1"), wavelength_nm=800.0)


def test_the_static_job_carries_no_frequency_dependent_block():
    with pytest.raises(ValueError):
        parse_shg_beta_components(_output(REFERENCE_STATIC, "M1"), SHG_FUNDAMENTAL_NM)


def test_the_eope_block_is_not_read_as_the_shg_block():
    """The DCSHG job also prints beta(-w;w,0), whose component labels overlap the SHG set."""
    text = read_text(_output(DYNAMIC_SHG, "M27"))
    _, components = parse_shg_beta_components(text, SHG_FUNDAMENTAL_NM)
    # The SHG xxx row of M27; the electro-optic block prints a different value there.
    assert components["xxx"] == pytest.approx(-46813.6, rel=1e-6)
