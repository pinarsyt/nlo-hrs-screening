# SPDX-License-Identifier: GPL-3.0-only
"""Compare the two response measures as rankings of the same library.

    python case_studies/03_vector_versus_hrs_ranking/run.py
"""
import sys
from pathlib import Path

from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _study_support import add_package_to_path, write_report  # noqa: E402

REPO_ROOT = add_package_to_path()

from nlo_screening.pipeline import load_master, vector_versus_hrs  # noqa: E402

MASTER = "data/processed/master_molecular_descriptors.csv"
SHORTLIST = 3
# The band the depolarization ratio occupies for a tensor dominated by its octupolar
# part; 3/2 is the planar octupolar limit (see study 02).
OCTUPOLAR_BAND = (1.500, 1.512)


def _leaders(master, column: str) -> list[str]:
    return master.nlargest(SHORTLIST, column)["Molecule"].tolist()


def main() -> None:
    master = load_master(REPO_ROOT / MASTER)
    table = vector_versus_hrs(master)

    static_vector = _leaders(master, "beta_static_au")
    static_hrs = _leaders(master, "beta_HRS_au")
    dynamic_vector = _leaders(master, "beta_SHG_1064_au")
    dynamic_hrs = _leaders(master, "beta_HRS_1064_au")

    static_rho = spearmanr(master["beta_static_au"], master["beta_HRS_au"])
    dynamic_rho = spearmanr(master["beta_SHG_1064_au"], master["beta_HRS_1064_au"])

    shifted = table.reindex(table["static_rank_shift"].abs().sort_values().index)
    largest_shift = shifted.iloc[-1]
    in_band = master["depolarization_ratio"].between(*OCTUPOLAR_BAND)

    lines = [
        "Study 03: ranking of the library by vector contraction and by HRS amplitude",
        "",
        f"molecules ranked                       {len(master)}",
        "",
        f"leading {SHORTLIST} by static vector contraction    {', '.join(static_vector)}",
        f"leading {SHORTLIST} by static HRS amplitude         {', '.join(static_hrs)}",
        f"leading {SHORTLIST} by 1064 nm vector contraction   {', '.join(dynamic_vector)}",
        f"leading {SHORTLIST} by 1064 nm HRS amplitude        {', '.join(dynamic_hrs)}",
        f"molecules common to both static shortlists  "
        f"{len(set(static_vector) & set(static_hrs))}/{SHORTLIST}",
        "",
        "rank agreement between the two measures (Spearman)",
        f"  static limit                         rho = {static_rho.statistic:.4f}, "
        f"p = {static_rho.pvalue:.2e}",
        f"  1064 nm fundamental                  rho = {dynamic_rho.statistic:.4f}, "
        f"p = {dynamic_rho.pvalue:.2e}",
        "",
        "largest static rank shift between the measures",
        f"  molecule                             {largest_shift['Molecule']}",
        f"  vector rank                          {int(largest_shift['static_rank'])}",
        f"  HRS rank                             {int(largest_shift['static_HRS_rank'])}",
        f"  shift (HRS minus vector)             {int(largest_shift['static_rank_shift']):+d}",
        "",
        "depolarization ratio of the static tensor",
        f"  molecules inside {OCTUPOLAR_BAND[0]:.3f}-{OCTUPOLAR_BAND[1]:.3f}        "
        f"{int(in_band.sum())}/{len(master)}",
        f"  molecules outside the band           "
        f"{', '.join(sorted(master.loc[~in_band, 'Molecule'], key=lambda name: int(name[1:])))}",
    ]
    for molecule in sorted(master.loc[~in_band, "Molecule"], key=lambda name: int(name[1:])):
        row = master.loc[master["Molecule"] == molecule].iloc[0]
        lines.append(
            f"    {molecule:<4} DR = {row['depolarization_ratio']:.6f}, "
            f"vector rank {int(row['static_rank']):>2}, HRS rank {int(row['static_HRS_rank']):>2}"
        )
    write_report(__file__, lines)

    # Falsification: the claim is false if the two measures put the same molecule first,
    # if their static shortlists coincide, or if their rank correlation is perfect; any
    # of those would make the choice of response measure immaterial to a shortlist.
    assert static_vector[0] != static_hrs[0], "both measures lead with the same molecule"
    assert dynamic_vector[0] != dynamic_hrs[0], "both measures lead with the same molecule"
    assert set(static_vector) != set(static_hrs), "the two static shortlists coincide"
    assert static_rho.statistic < 1.0, "the two measures order the library identically"
    assert int(largest_shift["static_rank_shift"]) != 0, "no molecule changes rank"


if __name__ == "__main__":
    main()
