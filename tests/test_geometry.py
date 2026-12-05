# SPDX-License-Identifier: GPL-3.0-only
import math

import numpy as np
import pytest

from nlo_screening.geometry import calculate_geometry_descriptors

SQUARE = np.array([[-1, -1, 0], [1, -1, 0], [1, 1, 0], [-1, 1, 0]], dtype=float)

# A square has degenerate in-plane principal axes, so length/width are not unique for it.
# The rectangle below fixes the axes and is used wherever those two descriptors are asserted.
RECTANGLE = np.array([[-2, -1, 0], [2, -1, 0], [2, 1, 0], [-2, 1, 0]], dtype=float)


def test_a_planar_square_has_zero_thickness_and_zero_plane_rmsd():
    d = calculate_geometry_descriptors(["C"] * 4, SQUARE)
    assert d.max_distance_A == pytest.approx(math.sqrt(8), rel=1e-12)
    assert d.thickness_A == pytest.approx(0.0, abs=1e-12)
    assert d.plane_RMSD_A == pytest.approx(0.0, abs=1e-12)


def test_descriptors_are_invariant_under_rotation_and_translation():
    """The descriptors are orientation-independent, so a rigid motion must not change them."""
    angle = 0.7
    rotation = np.array([
        [math.cos(angle), -math.sin(angle), 0.0],
        [math.sin(angle), math.cos(angle), 0.0],
        [0.0, 0.0, 1.0],
    ])
    moved = RECTANGLE @ rotation.T + np.array([12.0, -4.5, 3.25])

    original = calculate_geometry_descriptors(["C"] * 4, RECTANGLE)
    transformed = calculate_geometry_descriptors(["C"] * 4, moved)

    for field in ("max_distance_A", "pca_length_A", "pca_width_A",
                  "thickness_A", "plane_RMSD_A", "Rg_A"):
        assert getattr(transformed, field) == pytest.approx(getattr(original, field), abs=1e-9)


def test_an_out_of_plane_atom_raises_both_nonplanarity_descriptors():
    puckered = np.vstack([SQUARE, np.array([[0.0, 0.0, 0.8]])])
    flat = calculate_geometry_descriptors(["C"] * 4, SQUARE)
    bent = calculate_geometry_descriptors(["C"] * 5, puckered)

    assert bent.thickness_A > flat.thickness_A
    assert bent.plane_RMSD_A > flat.plane_RMSD_A
