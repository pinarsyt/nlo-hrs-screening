# SPDX-License-Identifier: GPL-3.0-only
"""Unit tests for the two statistical helpers that are not read off a library call."""
import math

import numpy as np
import pandas as pd
import pytest

from nlo_screening.statistics import holm_adjust, partial_spearman


def test_holm_adjust_reproduces_the_step_down_sequence_by_hand():
    """Three p values, ascending multipliers 3, 2, 1 applied in ascending p order.

    0.01 -> 3 x 0.01 = 0.03; 0.03 -> 2 x 0.03 = 0.06; 0.04 -> 1 x 0.04 = 0.04, which
    is raised to 0.06 by the running maximum that keeps the sequence monotone.
    """
    assert holm_adjust([0.01, 0.04, 0.03]) == pytest.approx([0.03, 0.06, 0.06])


def test_holm_adjust_clamps_at_one_and_stays_monotone():
    """2 x 0.5 exceeds 1, so the first value clamps and the running maximum pins the rest."""
    assert holm_adjust([0.5, 0.6]) == pytest.approx([1.0, 1.0])


def test_holm_adjust_leaves_a_single_p_value_untouched():
    assert holm_adjust([0.037]) == pytest.approx([0.037])


def test_holm_adjust_preserves_the_input_order():
    """The adjustment is applied in ascending p order but reported in input order.

    The smaller value takes the multiplier 2 and the larger takes 1, so the pair
    0.04, 0.01 adjusts to 0.04, 0.02 with the smaller one still in second position.
    """
    assert holm_adjust([0.04, 0.01]) == pytest.approx([0.04, 0.02])


# Four observations whose ranks are the values themselves, so the rank transform inside
# partial_spearman is the identity and the residuals can be worked out on paper.
HAND_X = [1.0, 2.0, 4.0, 3.0]
HAND_Y = [2.0, 1.0, 4.0, 3.0]
HAND_Z = [1.0, 2.0, 3.0, 4.0]

# Regressing the centred ranks on [1, z] leaves rx = (-0.3, -0.1, 1.1, -0.7) and
# ry = (0.4, -1.2, 1.2, -0.4); their correlation is 1.6 / sqrt(1.8 x 3.2) = 2/3.
HAND_RHO = 2.0 / 3.0


def test_partial_spearman_matches_the_hand_computed_residual_correlation():
    rho, _ = partial_spearman(
        pd.Series(HAND_X),
        pd.Series(HAND_Y),
        pd.DataFrame({"z": HAND_Z}),
    )
    assert rho == pytest.approx(HAND_RHO, rel=1e-12)


def test_partial_spearman_spends_a_degree_of_freedom_on_each_covariate():
    """Four points and one covariate leave one degree of freedom, not two.

    With dof = 1 the reference distribution is Cauchy, so the two-sided p value is
    1 - 2 arctan(t) / pi in closed form. Counting only the two fitted ranks and
    ignoring the covariate would give dof = 2 and p = 1/3 exactly, which is the
    value this test exists to exclude.
    """
    _, pvalue = partial_spearman(
        pd.Series(HAND_X),
        pd.Series(HAND_Y),
        pd.DataFrame({"z": HAND_Z}),
    )
    tval = HAND_RHO * math.sqrt(1.0 / (1.0 - HAND_RHO**2))
    expected = 1.0 - 2.0 * math.atan(tval) / math.pi

    assert pvalue == pytest.approx(expected, rel=1e-12)
    assert pvalue == pytest.approx(0.5354409, abs=1e-7)
    assert pvalue != pytest.approx(1.0 / 3.0, rel=1e-3)


def test_partial_spearman_is_unchanged_by_a_rank_preserving_transform_of_the_covariate():
    """The covariate enters through its ranks, so any increasing relabelling agrees."""
    first = partial_spearman(
        pd.Series(HAND_X),
        pd.Series(HAND_Y),
        pd.DataFrame({"z": HAND_Z}),
    )
    second = partial_spearman(
        pd.Series(HAND_X),
        pd.Series(HAND_Y),
        pd.DataFrame({"z": [10.0, 11.0, 90.0, 91.0]}),
    )
    assert second == pytest.approx(first, rel=1e-12)


def test_partial_spearman_expands_a_categorical_covariate_to_one_dummy_column():
    """A two-level label and its 0/1 indicator must regress out the same subspace.

    ``rankdata`` maps the indicator to (1.5, 1.5, 3.5, 3.5), an increasing relabelling
    of (0, 0, 1, 1), and ``get_dummies(drop_first=True)`` yields a single column, so
    both routes build the same design matrix and spend the same degree of freedom.
    """
    categorical = partial_spearman(
        pd.Series(HAND_X),
        pd.Series(HAND_Y),
        pd.DataFrame({"group": ["A", "A", "B", "B"]}),
    )
    indicator = partial_spearman(
        pd.Series(HAND_X),
        pd.Series(HAND_Y),
        pd.DataFrame({"group": [0.0, 0.0, 1.0, 1.0]}),
    )
    assert categorical == pytest.approx(indicator, rel=1e-12)


def test_partial_spearman_reports_a_perfect_residual_correlation_without_dividing_by_zero():
    """Identical ranks leave identical residuals; the guard keeps the t statistic finite."""
    rho, pvalue = partial_spearman(
        pd.Series(HAND_X),
        pd.Series(HAND_X),
        pd.DataFrame({"z": HAND_Z}),
    )
    assert rho == pytest.approx(1.0, rel=1e-12)
    assert np.isfinite(pvalue)
    assert pvalue == pytest.approx(0.0, abs=1e-6)
