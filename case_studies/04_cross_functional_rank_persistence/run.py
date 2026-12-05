# SPDX-License-Identifier: GPL-3.0-only
"""Measure how far the level of theory moves the magnitudes and the order separately.

    python case_studies/04_cross_functional_rank_persistence/run.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _study_support import add_package_to_path, write_report  # noqa: E402

REPO_ROOT = add_package_to_path()

from nlo_screening.levels import STATIC_LEVELS  # noqa: E402
from nlo_screening.pipeline import load_master  # noqa: E402
from nlo_screening.statistics import (  # noqa: E402
    STATIC_BETA_COLUMNS,
    STATIC_HRS_COLUMNS,
    cross_method_hrs_ranks,
    cross_method_static_beta,
    cross_method_static_hrs,
)

MASTER = "data/processed/master_molecular_descriptors.csv"
SHORTLIST = 3
# Below this the ordering would no longer be usable as a screening result.
RANK_AGREEMENT_FLOOR = 0.9


def _off_diagonal(rho, columns: list[str]) -> list[float]:
    return [
        float(rho.loc[first, second])
        for first in columns
        for second in columns
        if first != second
    ]


def main() -> None:
    master = load_master(REPO_ROOT / MASTER)
    vector_rho, vector_p = cross_method_static_beta(master)
    hrs_rho, hrs_p = cross_method_static_hrs(master)
    ranks = cross_method_hrs_ranks(master).set_index("Molecule")

    per_molecule_ratio = (
        master[STATIC_BETA_COLUMNS].max(axis=1) / master[STATIC_BETA_COLUMNS].min(axis=1)
    )

    lines = [
        "Study 04: magnitude and order of the static response across levels of theory",
        "",
        f"molecules                              {len(master)}",
        f"levels of theory                       {len(STATIC_LEVELS)}",
        "",
        "vector contraction, median over the library (a.u.)",
    ]
    for level in STATIC_LEVELS:
        column = f"beta_static_au_{level.slug}"
        lines.append(
            f"  {level.label:<22} {master[column].median():>12.2f}"
            f"   min {master[column].min():>10.2f}   max {master[column].max():>12.2f}"
        )
    lines += [
        "",
        "ratio of the largest to the smallest value a molecule takes across the four levels",
        f"  median                               {per_molecule_ratio.median():.2f}",
        f"  smallest                             {per_molecule_ratio.min():.2f}",
        f"  largest                              {per_molecule_ratio.max():.2f}"
        f"  ({master.loc[per_molecule_ratio.idxmax(), 'Molecule']})",
        "",
        "pairwise rank agreement across the levels (Spearman, off-diagonal)",
        f"  vector contraction, smallest rho     {min(_off_diagonal(vector_rho, STATIC_BETA_COLUMNS)):.4f}",
        f"  vector contraction, largest p        {vector_p.to_numpy().max():.2e}",
        f"  HRS amplitude, smallest rho          {min(_off_diagonal(hrs_rho, STATIC_HRS_COLUMNS)):.4f}",
        f"  HRS amplitude, largest p             {hrs_p.to_numpy().max():.2e}",
        "",
        f"leading {SHORTLIST} molecules by static HRS amplitude at each level",
    ]
    shortlists = {}
    for level in STATIC_LEVELS:
        column = f"HRS_rank_{level.slug}"
        ordered = ranks[column].sort_values().index[:SHORTLIST].tolist()
        shortlists[level.slug] = ordered
        lines.append(f"  {level.label:<22} {', '.join(ordered)}")
    members = {frozenset(ordered) for ordered in shortlists.values()}
    lines += [
        f"distinct shortlists by membership      {len(members)}",
        f"distinct shortlists by order           {len({tuple(o) for o in shortlists.values()})}",
    ]
    write_report(__file__, lines)

    # Falsification: the claim is false if the absolute magnitudes are not
    # level-dependent (nothing to reconcile), or if the ordering does not survive the
    # change of level, which is the condition under which a single-level screening
    # ranking could not be reported at all.
    assert per_molecule_ratio.median() > 1.5, "the magnitudes barely move between levels"
    assert min(_off_diagonal(vector_rho, STATIC_BETA_COLUMNS)) > RANK_AGREEMENT_FLOOR
    assert min(_off_diagonal(hrs_rho, STATIC_HRS_COLUMNS)) > RANK_AGREEMENT_FLOOR
    assert vector_p.to_numpy().max() < 1e-10, "a pairwise rank agreement is not significant"
    assert hrs_p.to_numpy().max() < 1e-10, "a pairwise rank agreement is not significant"
    assert len(members) == 1, f"the leading {SHORTLIST} differ in membership between levels"


if __name__ == "__main__":
    main()
