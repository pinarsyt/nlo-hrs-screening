# SPDX-License-Identifier: GPL-3.0-only
"""Re-derive every hyper-Rayleigh result by independent routes and report the spread.

    python case_studies/02_hyper_rayleigh_averaging_routes/run.py
"""
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _study_support import add_package_to_path, write_report  # noqa: E402

REPO_ROOT = add_package_to_path()

from nlo_screening.extract import validate_hrs_averaging  # noqa: E402
from nlo_screening.gaussian import BETA_STATIC_COMPONENT_LABELS  # noqa: E402
from nlo_screening.hyper_rayleigh import (  # noqa: E402
    closed_form_averages,
    static_beta_tensor,
)
from nlo_screening.levels import MOLECULES, STATIC_LEVELS  # noqa: E402

STATIC_BLOCK = "Beta(0;0,0)"
EXPECTED_ROWS = (len(STATIC_LEVELS) + 1) * len(MOLECULES)

# Tolerances the pipeline itself enforces, restated here so the study fails on the same
# condition the workflow does rather than on a looser one.
QUADRATURE_TOLERANCE = 1e-12
ORIENTATION_TOLERANCE = 1e-4
PRINTED_VECTOR_TOLERANCE = 1e-4
# Below this a difference is floating-point round-off.
ROUND_OFF_BOUND = QUADRATURE_TOLERANCE


def _below_round_off(value: float) -> str:
    """Report a round-off-level difference as a bound.

    Its exact digits depend on the NumPy build's summation order, so printing them
    would make the committed reference environment-specific.
    """
    assert value < ROUND_OFF_BOUND, f"{value:.3e} is not at round-off level"
    return f"< {ROUND_OFF_BOUND:.0e}"


def _analytic_limits() -> list[tuple[str, float, float, float, float]]:
    """Three tensors whose averages are known in closed form, for an absolute anchor.

    The agreement of the two numerical routes with each other cannot detect a common
    error in the contraction, so the same code is also run on the one-dimensional rod,
    the purely dipolar tensor and the planar octupolar tensor, whose depolarization
    ratios are 5, 9 and 3/2.
    """
    rod_amplitude = 7.0
    rod = static_beta_tensor(
        {label: 0.0 for label in BETA_STATIC_COMPONENT_LABELS} | {"zzz": rod_amplitude}
    )

    axis = np.array([0.0, 0.0, 1.0])
    delta = np.eye(3)
    dipolar = (
        np.einsum("ij,k->ijk", delta, axis)
        + np.einsum("ik,j->ijk", delta, axis)
        + np.einsum("jk,i->ijk", delta, axis)
    )

    octupolar_amplitude = 11.0
    components = {label: 0.0 for label in BETA_STATIC_COMPONENT_LABELS}
    components["xxx"] = octupolar_amplitude
    components["yxy"] = -octupolar_amplitude  # the printed label for beta_xyy
    octupolar = static_beta_tensor(components)

    rows = []
    for name, tensor, ratio, amplitude in (
        ("one-dimensional rod", rod, 5.0, math.sqrt(6 / 35) * rod_amplitude),
        ("purely dipolar", dipolar, 9.0, None),
        ("planar octupolar", octupolar, 1.5, math.sqrt(8 / 21) * octupolar_amplitude),
    ):
        result = closed_form_averages(tensor)
        rows.append((name, result.depolarization_ratio, ratio, result.beta_hrs, amplitude))
    return rows


def main() -> None:
    report = validate_hrs_averaging(REPO_ROOT)
    static = report.loc[report["response_block"] == STATIC_BLOCK]
    dynamic = report.loc[report["response_block"] != STATIC_BLOCK]

    lines = [
        "Study 02: hyper-Rayleigh averaging by independent routes",
        "",
        f"molecule and response blocks checked   {len(report)} (expected {EXPECTED_ROWS})",
        f"blocks passing all three checks        {int(report['pass'].sum())}/{len(report)}",
        "",
        "largest relative difference over all blocks",
        f"  closed form vs product quadrature    {_below_round_off(report['quadrature_relative_difference'].max())}",
        f"  input vs dipole orientation          {report['orientation_relative_difference'].max():.3e}",
        f"  printed vector vs reconstruction     {report['printed_vector_relative_residual'].max():.3e}",
        "",
        "departure from full permutation (Kleinman) symmetry, relative to the tensor norm",
        f"  static blocks, largest               {_below_round_off(static['kleinman_asymmetry'].max())}",
        f"  1064 nm blocks, smallest             {dynamic['kleinman_asymmetry'].min():.3e}",
        f"  1064 nm blocks, median               {dynamic['kleinman_asymmetry'].median():.3e}",
        f"  1064 nm blocks, largest              {dynamic['kleinman_asymmetry'].max():.3e}"
        f" ({100 * dynamic['kleinman_asymmetry'].max():.2f} per cent)",
        "",
        "analytic limits of the same contraction",
    ]
    limits = _analytic_limits()
    for name, ratio, ratio_reference, amplitude, amplitude_reference in limits:
        lines.append(f"  {name:<22} DR = {ratio:.6f} (exact {ratio_reference:.6f})")
        if amplitude_reference is not None:
            lines.append(
                f"  {'':<22} beta_HRS = {amplitude:.6f} (exact {amplitude_reference:.6f})"
            )
    write_report(__file__, lines)

    # Falsification: the claim is false if the closed-form contraction and the product
    # quadrature disagree beyond round-off, if the reconstruction is not rotation
    # invariant, if the reconstructed tensor fails to reproduce the vector Gaussian
    # printed in the same block, or if the contraction misses a known analytic limit.
    assert len(report) == EXPECTED_ROWS, f"checked {len(report)} blocks"
    assert report["quadrature_relative_difference"].max() < QUADRATURE_TOLERANCE
    assert report["orientation_relative_difference"].max() < ORIENTATION_TOLERANCE
    assert report["printed_vector_relative_residual"].max() < PRINTED_VECTOR_TOLERANCE
    assert report["pass"].all(), "a block failed one of the three checks"
    assert static["kleinman_asymmetry"].max() < ROUND_OFF_BOUND, "a static tensor is not symmetric"
    assert dynamic["kleinman_asymmetry"].min() > 1e-5, "a 1064 nm tensor is Kleinman symmetric"
    for name, ratio, ratio_reference, amplitude, amplitude_reference in limits:
        assert abs(ratio - ratio_reference) < 1e-12, f"{name}: DR = {ratio}"
        if amplitude_reference is not None:
            assert abs(amplitude - amplitude_reference) < 1e-12, f"{name}: {amplitude}"


if __name__ == "__main__":
    main()
