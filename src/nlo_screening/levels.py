# SPDX-License-Identifier: GPL-3.0-only
"""The calculation stages archived under ``data/raw`` and their levels of theory.

One record per archived directory. Every other module addresses the archive
through these records, so adding or retiring a level is a single-file change.
"""
from __future__ import annotations

from dataclasses import dataclass

HARTREE_TO_EV = 27.211386245988
SHG_FUNDAMENTAL_NM = 1064.0
# omega (a.u.) = 45.56335252 / lambda (nm); Gaussian echoes the value to six decimals.
HARTREE_NM_PRODUCT = 45.56335252
# The perturbation frequency the SHG jobs were run at, read in by CPHF=RdFreq.
SHG_FUNDAMENTAL_AU = HARTREE_NM_PRODUCT / SHG_FUNDAMENTAL_NM


@dataclass(frozen=True)
class Level:
    """One archived stage at one level of theory."""

    stage: str
    slug: str
    functional: str
    basis_set: str
    directory: str

    @property
    def label(self) -> str:
        return f"{self.functional}/{self.basis_set}"

    @property
    def input_subdirectory(self) -> str:
        """Mirror of ``directory`` with a path-safe method slug in place of the basis set."""
        return "/".join([*self.directory.split("/")[:-1], self.slug])


OPTIMIZATION = Level(
    stage="optimization",
    slug="B3PW91_6-31Gdp",
    functional="B3PW91",
    basis_set="6-31G(d,p)",
    directory="optimization/B3PW91_6-31G(d,p)",
)

FREQUENCY = Level(
    stage="frequency",
    slug="B3PW91_6-31Gdp",
    functional="B3PW91",
    basis_set="6-31G(d,p)",
    directory="frequency/B3PW91_6-31G(d,p)",
)

STATIC_LEVELS: tuple[Level, ...] = (
    Level("static", "B3PW91_6-31Gdp", "B3PW91", "6-31G(d,p)", "static/B3PW91_6-31G(d,p)"),
    Level("static", "CAM-B3LYP_6-31Gdp", "CAM-B3LYP", "6-31G(d,p)", "static/CAM-B3LYP_6-31G(d,p)"),
    Level(
        "static",
        "CAM-B3LYP_6-31plusGdp",
        "CAM-B3LYP",
        "6-31+G(d,p)",
        "static/CAM-B3LYP_6-31+G(d,p)",
    ),
    Level("static", "M06-2X_6-31Gdp", "M06-2X", "6-31G(d,p)", "static/M06-2X_6-31G(d,p)"),
)

TD_DFT = Level(
    stage="td_dft",
    slug="CAM-B3LYP_6-31plusGdp",
    functional="CAM-B3LYP",
    basis_set="6-31+G(d,p)",
    directory="td_dft/CAM-B3LYP_6-31+G(d,p)",
)

DYNAMIC_SHG = Level(
    stage="dynamic_shg",
    slug="CAM-B3LYP_6-31plusGdp",
    functional="CAM-B3LYP",
    basis_set="6-31+G(d,p)",
    directory="dynamic_shg/1064nm/CAM-B3LYP_6-31+G(d,p)",
)

ALL_LEVELS: tuple[Level, ...] = (OPTIMIZATION, FREQUENCY, *STATIC_LEVELS, TD_DFT, DYNAMIC_SHG)

# The reference level for the ranked analysis. The dynamic SHG and TD-DFT jobs were
# run at this level, so a dispersion factor built from it compares like with like.
REFERENCE_STATIC_SLUG = "CAM-B3LYP_6-31plusGdp"

# The basis set three of the four static levels share. A comparison restricted to it
# changes the functional alone.
COMMON_BASIS_SET = "6-31G(d,p)"

# The abscissa of the cross-functional figure: the reference functional at the common
# basis set, so each panel differs from it in the functional or in the diffuse functions
# but not in both at once.
FUNCTIONAL_COMPARISON_SLUG = "CAM-B3LYP_6-31Gdp"

MOLECULES: tuple[str, ...] = tuple(f"M{index}" for index in range(1, 31))


def static_level(slug: str) -> Level:
    for level in STATIC_LEVELS:
        if level.slug == slug:
            return level
    raise KeyError(f"No archived static level has the slug {slug!r}.")


REFERENCE_STATIC = static_level(REFERENCE_STATIC_SLUG)
