# SPDX-License-Identifier: GPL-3.0-only
"""Hyper-Rayleigh scattering observables from a Cartesian hyperpolarizability tensor.

A single molecule in an isotropic sample scatters the second harmonic with an
intensity set by two orientational averages of its first-hyperpolarizability tensor:
the average of the squared harmonic amplitude polarized parallel to the incident
field, and the average of the squared amplitude polarized perpendicular to it. For a
unit incident-polarization direction n in the molecular frame the induced harmonic
amplitude is

    A_i(n) = sum_jk beta_ijk n_j n_k,

the parallel mean square is the spherical average of ``(n . A)**2``, and the
perpendicular mean square is half the spherical average of ``|A|**2 - (n . A)**2``.
The scattering amplitude and the depolarization ratio follow as

    beta_HRS = sqrt(<beta_ZZZ**2> + <beta_XZZ**2>),
    DR       = <beta_ZZZ**2> / <beta_XZZ**2>,

with uppercase indices in the laboratory frame.

Both averages are polynomials of degree six in n, so they are evaluated here in two
independent ways: in closed form by contracting with the isotropic sixth- and
fourth-rank averages of n (:func:`closed_form_averages`), and by product quadrature
over the sphere (:func:`quadrature_averages`). The two routes share no code beyond
the tensor itself, which makes their agreement a real check on the contraction rather
than a restatement of it.
"""
from __future__ import annotations

from dataclasses import dataclass
from itertools import permutations
from typing import Final, Mapping

import numpy as np

AXIS_INDEX: Final[dict[str, int]] = {"x": 0, "y": 1, "z": 2}

# A degree-six polynomial in the two spherical angles is integrated exactly by a
# Gauss-Legendre rule of this order in cos(theta) and by this many equally spaced
# azimuths, with a wide margin in both directions.
QUADRATURE_POLAR_NODES: Final = 12
QUADRATURE_AZIMUTH_NODES: Final = 24


def _indices(label: str) -> tuple[int, int, int]:
    if len(label) != 3 or any(character not in AXIS_INDEX for character in label):
        raise ValueError(f"{label!r} is not a Cartesian component label.")
    first, second, third = (AXIS_INDEX[character] for character in label)
    return first, second, third


def static_beta_tensor(components: Mapping[str, float]) -> np.ndarray:
    """Build the static tensor from printed components under full permutation symmetry.

    The static first hyperpolarizability is symmetric in all three indices, so each of
    the ten printed components fixes every permutation of its index triple.
    """
    beta = np.full((3, 3, 3), np.nan)
    for label, value in components.items():
        for permutation in set(permutations(_indices(label))):
            beta[permutation] = value
    if np.isnan(beta).any():
        raise ValueError("The printed components do not determine the whole static tensor.")
    return beta


def shg_beta_tensor(components: Mapping[str, float]) -> np.ndarray:
    """Build the SHG tensor from printed components, symmetric only in its input indices.

    Only the two equal-frequency input indices are interchanged. Full Kleinman
    symmetry is a low-dispersion approximation and is deliberately not imposed, so a
    frequency-dependent tensor keeps whatever asymmetry the calculation produced.
    """
    beta = np.full((3, 3, 3), np.nan)
    for label, value in components.items():
        harmonic, first, second = _indices(label)
        beta[harmonic, first, second] = value
        beta[harmonic, second, first] = value
    if np.isnan(beta).any():
        raise ValueError("The printed components do not determine the whole SHG tensor.")
    return beta


def kleinman_asymmetry(beta: np.ndarray) -> float:
    """Return the largest departure from full permutation symmetry, relative to the tensor norm.

    Zero for a static tensor by construction; a positive value for an SHG tensor
    measures how far the calculation sits from the Kleinman limit.
    """
    symmetric = np.zeros_like(beta)
    for permutation in permutations(range(3)):
        symmetric += np.transpose(beta, permutation)
    symmetric /= 6.0
    norm = float(np.linalg.norm(beta))
    if norm == 0.0:
        return 0.0
    return float(np.abs(beta - symmetric).max() / norm)


def gaussian_beta_vector(beta: np.ndarray) -> np.ndarray:
    """Return the vector Gaussian prints as the ``x``, ``y`` and ``z`` rows of a Beta block.

    Gaussian reports ``beta_i = sum_j (beta_ijj + beta_jij + beta_jji)``, which reduces
    to ``3 sum_j beta_ijj`` whenever the tensor is fully permutation symmetric. Keeping
    the three traces separate makes the same expression correct for the SHG tensor.
    """
    return (
        np.einsum("ijj->i", beta)
        + np.einsum("iji->j", beta)
        + np.einsum("iij->j", beta)
    )


@dataclass(frozen=True)
class HyperRayleigh:
    """The two polarized orientational averages and the quantities derived from them."""

    parallel_mean_square: float
    perpendicular_mean_square: float

    @property
    def beta_hrs(self) -> float:
        return float(np.sqrt(self.parallel_mean_square + self.perpendicular_mean_square))

    @property
    def depolarization_ratio(self) -> float:
        return float(self.parallel_mean_square / self.perpendicular_mean_square)


def closed_form_averages(beta: np.ndarray) -> HyperRayleigh:
    """Evaluate both averages exactly by contracting with the isotropic averages of n.

    The spherical average of a product of six direction cosines is the sum of the
    fifteen distinct pairings of their indices into Kronecker deltas, divided by 105.
    Six of those pairings connect the two tensor copies index for index and give the
    six permutation contractions below; the remaining nine pair one index inside each
    copy, and their sum collapses to the squared length of the Gaussian vector,
    because that vector is exactly the sum of the three single-trace contractions.
    The fourth-rank average, used for ``|A|**2``, is the three pairings over 15.
    """
    permutation_terms = (
        np.einsum("ijk,ijk->", beta, beta)
        + np.einsum("ijk,ikj->", beta, beta)
        + np.einsum("ijk,jik->", beta, beta)
        + np.einsum("ijk,kji->", beta, beta)
        + np.einsum("ijk,jki->", beta, beta)
        + np.einsum("ijk,kij->", beta, beta)
    )
    vector = gaussian_beta_vector(beta)
    parallel = float((permutation_terms + vector @ vector) / 105.0)

    input_trace = np.einsum("ijj->i", beta)
    amplitude_square = float(
        (
            input_trace @ input_trace
            + np.einsum("ijk,ijk->", beta, beta)
            + np.einsum("ijk,ikj->", beta, beta)
        )
        / 15.0
    )
    return HyperRayleigh(parallel, 0.5 * (amplitude_square - parallel))


def quadrature_averages(
    beta: np.ndarray,
    polar_nodes: int = QUADRATURE_POLAR_NODES,
    azimuth_nodes: int = QUADRATURE_AZIMUTH_NODES,
) -> HyperRayleigh:
    """Evaluate both averages by product quadrature over the unit sphere.

    Gauss-Legendre nodes in cos(theta) times equally spaced azimuths. The integrand is
    a polynomial of degree six in the direction cosines, so the rule is exact and the
    result is an independent check on :func:`closed_form_averages` rather than an
    approximation to it.
    """
    cosine, weights = np.polynomial.legendre.leggauss(polar_nodes)
    azimuth = 2.0 * np.pi * np.arange(azimuth_nodes) / azimuth_nodes
    sine = np.sqrt(1.0 - cosine**2)
    directions = np.stack(
        [
            np.outer(sine, np.cos(azimuth)).ravel(),
            np.outer(sine, np.sin(azimuth)).ravel(),
            np.outer(cosine, np.ones(azimuth_nodes)).ravel(),
        ],
        axis=1,
    )
    # Gauss-Legendre weights sum to 2 and the azimuths each carry 1/azimuth_nodes, so
    # the product weights sum to 2 and are halved to average rather than integrate.
    node_weights = np.repeat(weights, azimuth_nodes) / (2.0 * azimuth_nodes)

    amplitude = np.einsum("ijk,nj,nk->ni", beta, directions, directions)
    projection = np.einsum("ni,ni->n", directions, amplitude)
    parallel = float(node_weights @ projection**2)
    amplitude_square = float(node_weights @ np.einsum("ni,ni->n", amplitude, amplitude))
    return HyperRayleigh(parallel, 0.5 * (amplitude_square - parallel))


def relative_difference(first: HyperRayleigh, second: HyperRayleigh) -> float:
    """Return the larger of the two relative differences in beta_HRS and in DR."""
    return max(
        abs(first.beta_hrs - second.beta_hrs) / abs(second.beta_hrs),
        abs(first.depolarization_ratio - second.depolarization_ratio)
        / abs(second.depolarization_ratio),
    )
