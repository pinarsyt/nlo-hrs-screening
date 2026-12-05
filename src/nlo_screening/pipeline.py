# SPDX-License-Identifier: GPL-3.0-only
"""End-to-end reproducibility pipeline.

Every derived artefact in the repository, from the Gaussian inputs to the figures,
is rebuilt from ``data/raw`` in one pass.
"""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from .extract import (
    static_irreducible_parts,
    validate_hrs_averaging,
    validate_raw_outputs,
    write_processed,
)
from .figures import generate_all_figures
from .inputs import regenerate_inputs, regenerate_raw_manifest
from .levels import MOLECULES, REFERENCE_STATIC, STATIC_LEVELS
from .provenance import utc_timestamp, write_dataset_fingerprint, write_evidence_pack
from .statistics import complete_statistics

REQUIRED_MASTER_COLUMNS = {
    "Molecule",
    "Family",
    "Eg_eV",
    "mu_D",
    "beta_static_au",
    "plane_RMSD_A",
    "beta_SHG_1064_au",
    "Fdisp_1064",
    "log10_beta_static",
    "beta_HRS_au",
    "depolarization_ratio",
    "beta_HRS_1064_au",
    "depolarization_ratio_1064",
    "F_HRS_1064",
    "log10_beta_HRS",
}


def load_master(path: str | Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    missing = REQUIRED_MASTER_COLUMNS.difference(df.columns)
    if missing:
        raise ValueError(f"Master table is missing required columns: {sorted(missing)}")
    if df["Molecule"].duplicated().any() or len(df) != len(MOLECULES):
        raise ValueError(
            f"The master table must contain exactly one row for each of the "
            f"{len(MOLECULES)} molecules {MOLECULES[0]}-{MOLECULES[-1]}."
        )
    return df.sort_values("Molecule", key=lambda s: s.str[1:].astype(int)).reset_index(drop=True)


def write_statistics(stats: dict, outdir: str | Path) -> None:
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    stats["spearman_rho"].to_csv(out / "spearman_rho.csv", lineterminator="\n")
    stats["spearman_p"].to_csv(out / "spearman_pvalues.csv", lineterminator="\n")
    stats["cross_method_rho"].to_csv(out / "static_beta_cross_method_rho.csv", lineterminator="\n")
    stats["cross_method_p"].to_csv(out / "static_beta_cross_method_pvalues.csv", lineterminator="\n")
    stats["cross_method_hrs_rho"].to_csv(out / "static_HRS_cross_method_rho.csv", lineterminator="\n")
    stats["cross_method_hrs_p"].to_csv(out / "static_HRS_cross_method_pvalues.csv", lineterminator="\n")
    stats["cross_method_hrs_ranks"].to_csv(out / "static_HRS_cross_method_ranks.csv", index=False, lineterminator="\n")
    stats["descriptor_response"].to_csv(out / "descriptor_response_spearman.csv", index=False, lineterminator="\n")
    stats["response_pairs"].to_csv(out / "response_pair_spearman.csv", index=False, lineterminator="\n")
    stats["bootstrap_intervals"].to_csv(out / "spearman_bootstrap_ci.csv", index=False, lineterminator="\n")
    stats["family_response_medians"].to_csv(out / "family_response_medians.csv", index=False, lineterminator="\n")
    stats["pairwise"].to_csv(out / "family_pairwise_tests.csv", index=False, lineterminator="\n")
    pca = stats["pca"]
    pca.scores.to_csv(out / "pca_scores.csv", index=False, lineterminator="\n")
    pca.loadings.to_csv(out / "pca_loadings.csv", lineterminator="\n")
    ridge = stats["ridge"].copy()
    ridge.pop("predictions", None)
    summary = {
        "reference_level_of_theory": REFERENCE_STATIC.label,
        "kruskal": stats["kruskal"],
        "mu_all": stats["mu_all"],
        "mu_without_static_beta_leaders": stats["mu_without_static_beta_leaders"],
        "plane_bivariate": stats["plane_bivariate"],
        "plane_partial": stats["plane_partial"],
        "pca_explained_variance_percent": pca.explained_variance_percent,
        "static_dynamic": stats["static_dynamic"],
        "vector_hrs": stats["vector_hrs"],
        "static_dynamic_hrs": stats["static_dynamic_hrs"],
        "dynamic_family_medians": stats["dynamic_family_medians"].to_dict(),
        "ridge": ridge,
    }
    (out / "statistics_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8", newline="\n"
    )


def vector_versus_hrs(df: pd.DataFrame) -> pd.DataFrame:
    """Side-by-side vector and HRS ranking in the static limit and at 1064 nm.

    ``rank_shift`` is the HRS rank minus the vector rank, so a positive value marks a
    molecule that the HRS amplitude places lower than the vector contraction does.
    That column is the whole point of the table: it is where the choice of response
    measure changes which candidates reach the top of a shortlist.
    """
    table = df[
        [
            "Molecule",
            "Family",
            "beta_static_au",
            "static_rank",
            "beta_HRS_au",
            "static_HRS_rank",
            "depolarization_ratio",
            "beta_SHG_1064_au",
            "dynamic_rank",
            "beta_HRS_1064_au",
            "dynamic_HRS_rank",
            "depolarization_ratio_1064",
            "Fdisp_1064",
            "F_HRS_1064",
        ]
    ].copy()
    table["static_rank_shift"] = table["static_HRS_rank"] - table["static_rank"]
    table["dynamic_rank_shift"] = table["dynamic_HRS_rank"] - table["dynamic_rank"]
    return table


def cross_method_hrs_table(df: pd.DataFrame) -> pd.DataFrame:
    """Static HRS amplitude and depolarization ratio at every archived level of theory."""
    columns = ["Molecule", "Family"]
    for level in STATIC_LEVELS:
        columns.extend([f"beta_HRS_au_{level.slug}", f"depolarization_ratio_{level.slug}"])
    return df[columns]


def write_tables(df: pd.DataFrame, validation: pd.DataFrame, outdir: str | Path) -> list[Path]:
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    tables = {
        "raw_output_validation.csv": validation,
        "static_beta_ranking.csv": df.sort_values("beta_static_au", ascending=False),
        "SHG_1064_ranking.csv": df.sort_values("beta_SHG_1064_au", ascending=False),
        "Fdisp_1064_ranking.csv": df.sort_values("Fdisp_1064", ascending=False),
        "static_HRS_ranking.csv": df.sort_values("beta_HRS_au", ascending=False),
        "HRS_1064_ranking.csv": df.sort_values("beta_HRS_1064_au", ascending=False),
        "F_HRS_1064_ranking.csv": df.sort_values("F_HRS_1064", ascending=False),
        "vector_versus_HRS_ranking.csv": vector_versus_hrs(df),
        "cross_method_static_HRS.csv": cross_method_hrs_table(df),
        "frequency_no_imag_lowest.csv": df[
            ["Molecule", "Family", "n_imaginary_frequencies", "lowest_frequency_cm1"]
        ],
    }
    written = []
    for name, frame in tables.items():
        path = out / name
        frame.to_csv(path, index=False, encoding="utf-8", lineterminator="\n")
        written.append(path)
    return written


def run_pipeline(repo_root: str | Path) -> dict:
    root = Path(repo_root)
    started = utc_timestamp()
    processed = write_processed(root)
    inputs = regenerate_inputs(root)
    raw_manifest = regenerate_raw_manifest(root)
    validation = validate_raw_outputs(root)
    averaging = validate_hrs_averaging(root)
    irreducible = static_irreducible_parts(root)

    df = load_master(root / "data/processed/master_molecular_descriptors.csv")
    write_statistics(complete_statistics(df), root / "results/statistics")
    figures = generate_all_figures(df, root / "results/figures")
    tables = write_tables(df, validation, root / "results/tables")
    averaging_path = root / "results/tables/hrs_averaging_validation.csv"
    averaging.to_csv(averaging_path, index=False, encoding="utf-8", lineterminator="\n")
    tables.append(averaging_path)
    irreducible_path = root / "results/tables/static_tensor_irreducible_parts.csv"
    irreducible.to_csv(irreducible_path, index=False, encoding="utf-8", lineterminator="\n")
    tables.append(irreducible_path)
    if not validation["pass"].all():
        failed = validation.loc[~validation["pass"]]
        raise RuntimeError(f"Raw-output validation failed for {len(failed)} file(s); see {root / 'results/tables'}")
    if not averaging["pass"].all():
        raise RuntimeError(f"HRS averaging cross-check failed; see {averaging_path}")
    if not irreducible["pass"].all():
        raise RuntimeError(f"Irreducible-part reconstruction failed; see {irreducible_path}")
    # Fingerprint and evidence pack last: the pack quotes the tables above, so it is
    # written only once they exist and have passed their own checks.
    fingerprint = write_dataset_fingerprint(root, processed)
    evidence = write_evidence_pack(root, started)
    return {
        "reference_level_of_theory": REFERENCE_STATIC.label,
        "processed_tables": sorted(processed),
        "n_gaussian_inputs": len(inputs),
        "n_archived_outputs": len(raw_manifest),
        "validation_passed": bool(validation["pass"].all()),
        "hrs_averaging_passed": bool(averaging["pass"].all()),
        "max_quadrature_relative_difference": float(
            averaging["quadrature_relative_difference"].max()
        ),
        "max_orientation_relative_difference": float(
            averaging["orientation_relative_difference"].max()
        ),
        "max_irreducible_relative_difference": float(
            irreducible["irreducible_relative_difference"].max()
        ),
        "figures": [str(path) for path in figures],
        "tables": [str(path) for path in tables],
        "dataset_fingerprint": str(fingerprint),
        "evidence_pack": str(evidence),
    }
