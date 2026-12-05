# SPDX-License-Identifier: GPL-3.0-only
"""Measure the enhancement of both response measures at a 1064 nm fundamental.

    python case_studies/05_frequency_dispersion_at_1064_nm/run.py
"""
import sys
from pathlib import Path

from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _study_support import add_package_to_path, write_report  # noqa: E402

REPO_ROOT = add_package_to_path()

from nlo_screening.levels import (  # noqa: E402
    REFERENCE_STATIC,
    SHG_FUNDAMENTAL_AU,
    SHG_FUNDAMENTAL_NM,
)
from nlo_screening.pipeline import load_master  # noqa: E402

MASTER = "data/processed/master_molecular_descriptors.csv"
DYNAMIC = "data/processed/dynamic_SHG_1064nm_M1-M30.csv"
import pandas as pd  # noqa: E402


def _summary(label: str, series) -> list[str]:
    return [
        f"  {label:<36} median {series.median():.3f}"
        f"   min {series.min():.3f}   max {series.max():.3f}",
    ]


def main() -> None:
    master = load_master(REPO_ROOT / MASTER)
    dynamic = pd.read_csv(REPO_ROOT / DYNAMIC)

    vector_factor = master["Fdisp_1064"]
    hrs_factor = master["F_HRS_1064"]
    vector_rising = vector_factor > 1.0
    hrs_rising = hrs_factor > 1.0

    static_dynamic_vector = spearmanr(master["beta_static_au"], master["beta_SHG_1064_au"])
    static_dynamic_hrs = spearmanr(master["beta_HRS_au"], master["beta_HRS_1064_au"])
    factor_agreement = spearmanr(vector_factor, hrs_factor)

    lines = [
        f"Study 05: dispersion of both measures at the {SHG_FUNDAMENTAL_NM:g} nm fundamental",
        "",
        f"reference level of theory              {REFERENCE_STATIC.label}",
        f"perturbation frequency requested (au)  {SHG_FUNDAMENTAL_AU:.10f}",
        f"perturbation frequency echoed (au)     "
        f"{dynamic['perturbation_frequency_au'].min():.6f}"
        f" to {dynamic['perturbation_frequency_au'].max():.6f}",
        f"fundamental echoed (nm)                "
        f"{dynamic['fundamental_nm'].min():.1f} to {dynamic['fundamental_nm'].max():.1f}",
        "",
        "enhancement factor at the fundamental",
    ]
    lines += _summary("vector contraction, Fvec", vector_factor)
    lines += _summary("HRS amplitude, FHRS", hrs_factor)
    lines += [
        "",
        f"molecules with a rising vector         {int(vector_rising.sum())}/{len(master)}",
        f"molecules with a rising amplitude      {int(hrs_rising.sum())}/{len(master)}",
        f"molecules whose amplitude falls        "
        f"{', '.join(master.loc[~hrs_rising, 'Molecule'])}",
        f"molecules whose vector falls           "
        f"{', '.join(master.loc[~vector_rising, 'Molecule'])}",
        "",
        "the molecules whose two factors disagree most",
    ]
    disagreement = (hrs_factor - vector_factor).abs().sort_values()
    for index in disagreement.index[-3:][::-1]:
        row = master.loc[index]
        lines.append(
            f"  {row['Molecule']:<4} Fvec = {row['Fdisp_1064']:.3f}, "
            f"FHRS = {row['F_HRS_1064']:.3f}"
        )
    lines += [
        "",
        "static to 1064 nm rank agreement (Spearman)",
        f"  vector contraction                   rho = {static_dynamic_vector.statistic:.4f}, "
        f"p = {static_dynamic_vector.pvalue:.2e}",
        f"  HRS amplitude                        rho = {static_dynamic_hrs.statistic:.4f}, "
        f"p = {static_dynamic_hrs.pvalue:.2e}",
        f"  the two enhancement factors          rho = {factor_agreement.statistic:.4f}, "
        f"p = {factor_agreement.pvalue:.2e}",
    ]
    write_report(__file__, lines)

    # Falsification: the claim is false if the response at the fundamental is not
    # computed at the stated frequency, if the HRS amplitude does not rise for all but
    # one molecule, if the exception is a molecule other than the one named in the
    # objective, or if the two enhancement factors agree molecule by molecule.
    assert dynamic["fundamental_nm"].between(
        SHG_FUNDAMENTAL_NM - 0.2, SHG_FUNDAMENTAL_NM + 0.2
    ).all(), "a response was computed at another fundamental"
    assert int(hrs_rising.sum()) == len(master) - 1, f"{int(hrs_rising.sum())} amplitudes rise"
    assert master.loc[~hrs_rising, "Molecule"].tolist() == ["M4"], "a different exception"
    assert int(vector_rising.sum()) < len(master), "every vector rises"
    assert static_dynamic_hrs.statistic < 1.0, "the fundamental leaves the order untouched"
    assert factor_agreement.statistic < 1.0, "the two factors rank the library identically"


if __name__ == "__main__":
    main()
