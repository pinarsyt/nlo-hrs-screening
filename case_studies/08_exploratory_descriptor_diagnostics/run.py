# SPDX-License-Identifier: GPL-3.0-only
"""Recompute the exploratory descriptor diagnostics the documentation reports.

    python case_studies/08_exploratory_descriptor_diagnostics/run.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _study_support import add_package_to_path, write_report  # noqa: E402

REPO_ROOT = add_package_to_path()

from nlo_screening.pipeline import load_master  # noqa: E402
from nlo_screening.statistics import (  # noqa: E402
    FAMILY_ORDER,
    descriptor_response_spearman,
    pca_analysis,
    ridge_loocv,
)

MASTER = "data/processed/master_molecular_descriptors.csv"
RIDGE_FEATURES = ["Eg_eV", "mu_D", "alpha_iso_au", "lambda_max_nm", "fmax", "plane_RMSD_A"]
PCA_COLUMNS = ["Eg_eV", "mu_D", "lambda_max_nm", "fmax"]
POOLED_SCOPE = "M1-M30"
# A leave-one-out Q2 above this would make the model predictive rather than a diagnostic.
PREDICTIVE_THRESHOLD = 0.9
# The spread of a family-resolved coefficient that still counts as the pooled trend
# holding within every family.
UNIFORM_SPREAD = 0.2


def main() -> None:
    master = load_master(REPO_ROOT / MASTER)
    ridge = ridge_loocv(master, RIDGE_FEATURES)
    pca = pca_analysis(master, PCA_COLUMNS)
    associations = descriptor_response_spearman(master)

    scopes = list(dict.fromkeys(associations["scope"]))
    family_scopes = [scope for scope in scopes if scope != POOLED_SCOPE]

    lines = [
        "Study 08: exploratory descriptor diagnostics on the reference level",
        "",
        f"molecules                              {len(master)}",
        f"families                               {len(FAMILY_ORDER)}",
        f"scopes reported                        {len(scopes)}: {', '.join(scopes)}",
        "",
        "ridge regression of log10(beta_vec) on six standardized descriptors",
        f"  features                             {', '.join(ridge['features'])}",
        f"  penalty alpha                        {ridge['alpha']:g}",
        f"  leave-one-out MAE (log10 units)      {ridge['MAE_log10']:.5f}",
        f"  leave-one-out Q2                     {ridge['Q2']:.5f}",
        f"  predicted R2                         {ridge['predicted_R2']:.5f}",
        "",
        "principal components of gap, dipole and optical descriptors",
        f"  variance explained (per cent)        "
        f"{', '.join(f'{value:.1f}' for value in pca.explained_variance_percent)}",
        "",
        "rank association of each predictor with each response, pooled and per family",
        f"  rows in the table                    {len(associations)}",
        "  p values adjusted for multiplicity   no",
    ]

    for predictor, response in (
        ("orbital gap", "static HRS"),
        ("permanent dipole", "static vector"),
        ("permanent dipole", "static HRS"),
    ):
        block = associations.loc[
            (associations["predictor"] == predictor) & (associations["response"] == response)
        ].set_index("scope")
        pooled = float(block.loc[POOLED_SCOPE, "spearman_rho"])
        per_family = [float(block.loc[scope, "spearman_rho"]) for scope in family_scopes]
        lines += [
            "",
            f"  {predictor} against {response}",
            f"    {POOLED_SCOPE + ', pooled':<22} (n = {int(block.loc[POOLED_SCOPE, 'n'])})"
            f"   rho = {pooled:+.3f}, p = {float(block.loc[POOLED_SCOPE, 'p_unadjusted']):.2e}",
        ]
        for scope, value in zip(family_scopes, per_family):
            lines.append(
                f"    {scope:<22} (n = {int(block.loc[scope, 'n'])})"
                f"   rho = {value:+.3f}, p = {float(block.loc[scope, 'p_unadjusted']):.2e}"
            )
        lines.append(
            f"    spread across families               {max(per_family) - min(per_family):.3f}"
        )
        lines.append(
            f"    families whose sign differs from the pooled one  "
            f"{sum(1 for value in per_family if value * pooled < 0)}"
        )

    write_report(__file__, lines)

    # Falsification: the claim is that these diagnostics are exploratory, which fails in
    # either direction. If the leave-one-out Q2 were above 0.9 the ridge fit would be a
    # predictive model rather than a diagnostic; if every family-resolved coefficient sat
    # within 0.2 of the pooled one, the pooled trend would describe each family and the
    # family-resolved table would carry no information.
    assert ridge["Q2"] < PREDICTIVE_THRESHOLD, f"Q2 = {ridge['Q2']:.3f} is predictive"
    assert ridge["MAE_log10"] > 0.0
    gap_hrs = associations.loc[
        (associations["predictor"] == "orbital gap")
        & (associations["response"] == "static HRS")
    ].set_index("scope")
    pooled = float(gap_hrs.loc[POOLED_SCOPE, "spearman_rho"])
    spread = [
        abs(float(gap_hrs.loc[scope, "spearman_rho"]) - pooled) for scope in family_scopes
    ]
    assert max(spread) > UNIFORM_SPREAD, (
        f"every family stays within {UNIFORM_SPREAD} of the pooled coefficient"
    )
    dipole = associations.loc[associations["predictor"] == "permanent dipole"].set_index(
        ["scope", "response"]
    )
    signs = [
        float(dipole.loc[(scope, response), "spearman_rho"])
        for scope in family_scopes
        for response in ("static vector", "static HRS")
    ]
    assert min(signs) < 0.0 < max(signs), "the dipole association never changes sign"


if __name__ == "__main__":
    main()
