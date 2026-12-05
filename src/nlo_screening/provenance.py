# SPDX-License-Identifier: GPL-3.0-only
"""Dataset fingerprints and the per-run evidence pack.

Nothing here recomputes a result. The fingerprints hash files, and the evidence pack
reads its headline numbers back out of the tables the pipeline has already written, so a
value in the pack cannot drift away from the table it cites.
"""
from __future__ import annotations

import hashlib
import json
import platform
import subprocess
import sys
from collections.abc import Iterable
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

from . import __version__
from .levels import ALL_LEVELS, MOLECULES
from .statistics import BOOTSTRAP_SEED

FINGERPRINT_VERSION = 1
EVIDENCE_PACK_VERSION = 1
FINGERPRINT_PATH = "data/raw/dataset_fingerprint.json"
EVIDENCE_PACK_PATH = "results/evidence_pack.json"
LOCK_FILE = "requirements.lock.txt"
READ_CHUNK_BYTES = 1 << 20

ENVELOPE_DEFINITION = (
    'SHA-256 over the concatenation of "<digest>  <path>\\n" for every file in the same '
    "block, sorted by path; the same value as `sha256sum <those files> | sha256sum`"
)

RAW_SERIALISATION = "file bytes as deposited; the archive is read and never rewritten"

PROCESSED_SERIALISATION = (
    "file bytes as written by the pipeline: UTF-8, RFC 4180 quoting, LF line endings, "
    "columns in the order the extraction fixes and rows in molecule-number order, so the "
    "written file is itself the canonical serialisation and is hashed as it stands"
)

SEED_NOTE = (
    "The analysis draws pseudo-random numbers in one place only: the BCa bootstrap "
    "intervals in results/statistics/spearman_bootstrap_ci.csv, which resample molecules "
    "from a single NumPy generator seeded with BOOTSTRAP_SEED. Every other step is "
    "deterministic: PCA(n_components=2) resolves to an exact solver rather than the "
    "randomized one, Ridge(alpha=10) to the closed-form solver, and leave-one-out "
    "splitting is ordered. The other seeds in the repository are the NumPy generator "
    "seeds inside the tests, which build synthetic inputs and touch no deposited value."
)


def utc_timestamp() -> str:
    """The current instant as an ISO-8601 UTC string at one-second resolution."""
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256_file(path: str | Path) -> str:
    """SHA-256 of a file's bytes, read in chunks so a 17 MB output costs no more memory."""
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(READ_CHUNK_BYTES), b""):
            digest.update(chunk)
    return digest.hexdigest()


def archive_relative_paths() -> list[str]:
    """The 240 deposited outputs, enumerated from the level records rather than globbed.

    Enumerating states the shape the archive is expected to have: a missing file raises
    here instead of silently shrinking the fingerprint.
    """
    return [
        f"data/raw/{level.directory}/{molecule}.out"
        for level in ALL_LEVELS
        for molecule in MOLECULES
    ]


def file_digests(repo_root: str | Path, relative_paths: Iterable[str]) -> dict[str, str]:
    root = Path(repo_root)
    return {relative: sha256_file(root / relative) for relative in sorted(relative_paths)}


def envelope_sha256(digests: dict[str, str]) -> str:
    """One hash over the whole sorted list, per ``ENVELOPE_DEFINITION``."""
    manifest = "".join(f"{digests[path]}  {path}\n" for path in sorted(digests))
    return hashlib.sha256(manifest.encode("utf-8")).hexdigest()


def _block(repo_root: str | Path, relative_paths: Iterable[str], serialisation: str) -> dict:
    digests = file_digests(repo_root, relative_paths)
    return {
        "serialisation": serialisation,
        "n_files": len(digests),
        "envelope_sha256": envelope_sha256(digests),
        "files": digests,
    }


def dataset_fingerprint(repo_root: str | Path, processed_tables: Iterable[str]) -> dict:
    """Per-file and envelope hashes for the deposited archive and the processed tables."""
    processed = [f"data/processed/{name}" for name in processed_tables]
    return {
        "fingerprint_version": FINGERPRINT_VERSION,
        "hash_algorithm": "sha256",
        "envelope_definition": ENVELOPE_DEFINITION,
        "raw_outputs": _block(repo_root, archive_relative_paths(), RAW_SERIALISATION),
        "processed_tables": _block(repo_root, processed, PROCESSED_SERIALISATION),
    }


def _write_json(path: Path, payload: dict) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(payload, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
        newline="\n",
    )
    return path


def write_dataset_fingerprint(repo_root: str | Path, processed_tables: Iterable[str]) -> Path:
    root = Path(repo_root)
    return _write_json(root / FINGERPRINT_PATH, dataset_fingerprint(root, processed_tables))


def git_commit(repo_root: str | Path) -> str | None:
    """HEAD of the checkout, or ``None`` when git is absent or the tree is not a checkout."""
    try:
        completed = subprocess.run(
            ["git", "-C", str(Path(repo_root)), "rev-parse", "HEAD"],
            capture_output=True,
            text=True,
            check=False,
            timeout=10,
        )
    except (OSError, subprocess.SubprocessError):
        return None
    if completed.returncode != 0:
        return None
    return completed.stdout.strip() or None


def environment_summary(repo_root: str | Path) -> dict:
    root = Path(repo_root)
    lock = root / LOCK_FILE
    return {
        "package": "nlo-screening",
        "package_version": __version__,
        "lock_file": LOCK_FILE,
        "lock_file_sha256": sha256_file(lock) if lock.is_file() else None,
        "python_version": sys.version.split()[0],
        "python_implementation": platform.python_implementation(),
        "platform": platform.platform(),
        "machine": platform.machine(),
    }


def _claim(claim: str, description: str, value: object, source: str, locator: str) -> dict:
    return {
        "claim": claim,
        "description": description,
        "value": value,
        "source": source,
        "locator": locator,
    }


def _leading_molecules(repo_root: Path, relative: str, count: int = 3) -> list[str]:
    frame = pd.read_csv(repo_root / relative, usecols=["Molecule"], nrows=count)
    return frame["Molecule"].tolist()


def _min_off_diagonal(repo_root: Path, relative: str) -> float:
    matrix = pd.read_csv(repo_root / relative, index_col=0).to_numpy(dtype=float)
    off_diagonal = matrix.copy()
    np.fill_diagonal(off_diagonal, np.nan)
    return float(np.nanmin(off_diagonal))


RANKING_LEADERS = (
    (
        "static_vector_leaders",
        "Leading three molecules by the static vector contraction",
        "results/tables/static_beta_ranking.csv",
        "beta_static_au",
    ),
    (
        "static_hrs_leaders",
        "Leading three molecules by the static hyper-Rayleigh amplitude",
        "results/tables/static_HRS_ranking.csv",
        "beta_HRS_au",
    ),
    (
        "dynamic_vector_leaders",
        "Leading three molecules by the vector contraction at the 1064 nm fundamental",
        "results/tables/SHG_1064_ranking.csv",
        "beta_SHG_1064_au",
    ),
    (
        "dynamic_hrs_leaders",
        "Leading three molecules by the hyper-Rayleigh amplitude at the fundamental",
        "results/tables/HRS_1064_ranking.csv",
        "beta_HRS_1064_au",
    ),
)


def _response_measure_claims(root: Path, summary: dict) -> list[dict]:
    claims = [
        _claim(
            claim,
            description,
            _leading_molecules(root, relative),
            relative,
            f"column Molecule, first three rows; the table is ordered by {column}, descending",
        )
        for claim, description, relative, column in RANKING_LEADERS
    ]
    claims.append(
        _claim(
            "vector_versus_hrs_rank_agreement_static",
            "Rank agreement between the two response measures in the static limit",
            {"rho": summary["vector_hrs"]["rho"], "p": summary["vector_hrs"]["p"]},
            "results/statistics/statistics_summary.json",
            "key vector_hrs",
        )
    )
    claims.append(
        _claim(
            "static_to_dynamic_hrs_rank_agreement",
            "Rank agreement of the hyper-Rayleigh amplitude between the static limit "
            "and the fundamental",
            {
                "rho": summary["static_dynamic_hrs"]["rho"],
                "p": summary["static_dynamic_hrs"]["p"],
            },
            "results/statistics/statistics_summary.json",
            "key static_dynamic_hrs",
        )
    )
    return claims


def _method_sensitivity_claims(root: Path) -> list[dict]:
    matrices = (
        (
            "cross_method_static_vector_min_rho",
            "Smallest pairwise rank agreement of the static vector contraction across "
            "the four archived levels of theory",
            "results/statistics/static_beta_cross_method_rho.csv",
        ),
        (
            "cross_method_static_hrs_min_rho",
            "Smallest pairwise rank agreement of the static hyper-Rayleigh amplitude "
            "across the four archived levels of theory",
            "results/statistics/static_HRS_cross_method_rho.csv",
        ),
    )
    return [
        _claim(
            claim,
            description,
            _min_off_diagonal(root, relative),
            relative,
            "smallest off-diagonal Spearman coefficient in the matrix",
        )
        for claim, description, relative in matrices
    ]


AVERAGING_TABLE = "results/tables/hrs_averaging_validation.csv"
IRREDUCIBLE_TABLE = "results/tables/static_tensor_irreducible_parts.csv"

AVERAGING_MAXIMA = (
    (
        "hrs_quadrature_max_relative_difference",
        "Largest disagreement between the closed-form orientational average and the "
        "product quadrature over the sphere",
        "quadrature_relative_difference",
    ),
    (
        "hrs_orientation_max_relative_difference",
        "Largest disagreement between the tensor printed in the input orientation and "
        "the tensor printed in the dipole orientation",
        "orientation_relative_difference",
    ),
    (
        "hrs_printed_vector_max_relative_residual",
        "Largest residual between the vector Gaussian prints and the vector recovered "
        "from the component rows of the same block",
        "printed_vector_relative_residual",
    ),
)


def _averaging_claims(root: Path) -> list[dict]:
    averaging = pd.read_csv(root / AVERAGING_TABLE)
    dynamic = averaging.loc[averaging["response_block"] != "Beta(0;0,0)"]
    validation = pd.read_csv(root / "results/tables/raw_output_validation.csv")
    claims = [
        _claim(
            claim,
            description,
            float(averaging[column].max()),
            AVERAGING_TABLE,
            f"largest value of column {column} over all 150 blocks",
        )
        for claim, description, column in AVERAGING_MAXIMA
    ]
    claims.append(
        _claim(
            "dynamic_kleinman_max_asymmetry",
            "Largest departure of a 1064 nm tensor from full permutation (Kleinman) "
            "symmetry, relative to the tensor norm",
            float(dynamic["kleinman_asymmetry"].max()),
            AVERAGING_TABLE,
            "largest value of column kleinman_asymmetry over the rows whose "
            "response_block is not Beta(0;0,0)",
        )
    )
    irreducible = pd.read_csv(root / IRREDUCIBLE_TABLE)
    claims.append(
        _claim(
            "irreducible_max_relative_difference",
            "Largest relative difference between the HRS amplitude and ratio rebuilt from "
            "the dipolar and octupolar norms alone and the closed-form averages, over all "
            "static tensors",
            float(irreducible["irreducible_relative_difference"].max()),
            IRREDUCIBLE_TABLE,
            "largest value of column irreducible_relative_difference over all 120 rows",
        )
    )
    claims.append(
        _claim(
            "archived_outputs_passing_validation",
            "Deposited Gaussian outputs that terminate normally and carry the section "
            "the pipeline reads from them",
            {"passing": int(validation["pass"].sum()), "total": int(len(validation))},
            "results/tables/raw_output_validation.csv",
            "column pass, count of True against the row count",
        )
    )
    return claims


DESCRIPTOR_TABLE = "results/statistics/descriptor_response_spearman.csv"


def _model_claims(root: Path, summary: dict) -> list[dict]:
    ridge = summary["ridge"]
    descriptors = pd.read_csv(root / DESCRIPTOR_TABLE)
    gap_hrs = descriptors.loc[
        (descriptors["scope"] == "M1-M30")
        & (descriptors["predictor"] == "orbital gap")
        & (descriptors["response"] == "static HRS")
    ].iloc[0]
    return [
        _claim(
            "ridge_loocv_mae_log10",
            "Leave-one-out mean absolute error of the ridge model, in log10 units",
            ridge["MAE_log10"],
            "results/statistics/statistics_summary.json",
            "key ridge.MAE_log10",
        ),
        _claim(
            "ridge_loocv_q2",
            "Leave-one-out Q2 of the ridge model",
            ridge["Q2"],
            "results/statistics/statistics_summary.json",
            "key ridge.Q2",
        ),
        _claim(
            "ridge_predicted_r2",
            "Squared correlation between the observed and the leave-one-out predicted "
            "response",
            ridge["predicted_R2"],
            "results/statistics/statistics_summary.json",
            "key ridge.predicted_R2",
        ),
        _claim(
            "gap_versus_static_hrs_pooled",
            "Pooled rank association between the orbital gap and the static "
            "hyper-Rayleigh amplitude; exploratory, p unadjusted",
            {
                "rho": float(gap_hrs["spearman_rho"]),
                "p_unadjusted": float(gap_hrs["p_unadjusted"]),
                "n": int(gap_hrs["n"]),
            },
            DESCRIPTOR_TABLE,
            "row with scope M1-M30, predictor 'orbital gap' and response 'static HRS'; "
            "columns spearman_rho, p_unadjusted, n",
        ),
    ]


def headline_claims(repo_root: str | Path) -> list[dict]:
    """Every headline number this repository reports, read back out of its own tables."""
    root = Path(repo_root)
    summary = json.loads(
        (root / "results/statistics/statistics_summary.json").read_text(encoding="utf-8")
    )
    return [
        *_response_measure_claims(root, summary),
        *_method_sensitivity_claims(root),
        *_averaging_claims(root),
        *_model_claims(root, summary),
    ]


def evidence_pack(repo_root: str | Path, started_utc: str | None = None) -> dict:
    """The run's signature: environment, dataset fingerprint envelopes and the claims.

    Everything outside the ``run`` block is a function of the archive and the environment
    alone, so two runs of the same checkout in the same environment differ only there.
    """
    root = Path(repo_root)
    fingerprint = json.loads((root / FINGERPRINT_PATH).read_text(encoding="utf-8"))
    return {
        "evidence_pack_version": EVIDENCE_PACK_VERSION,
        "run": {
            "started_utc": started_utc,
            "completed_utc": utc_timestamp(),
            "git_commit": git_commit(root),
        },
        "environment": environment_summary(root),
        "dataset_fingerprint": {
            "path": FINGERPRINT_PATH,
            "hash_algorithm": fingerprint["hash_algorithm"],
            "raw_outputs_envelope_sha256": fingerprint["raw_outputs"]["envelope_sha256"],
            "processed_tables_envelope_sha256": fingerprint["processed_tables"][
                "envelope_sha256"
            ],
        },
        "seeds": {"seeds_in_play": [BOOTSTRAP_SEED], "note": SEED_NOTE},
        "decision_log": "docs/decision_log.jsonl",
        "claims": headline_claims(root),
    }


def write_evidence_pack(repo_root: str | Path, started_utc: str | None = None) -> Path:
    root = Path(repo_root)
    return _write_json(root / EVIDENCE_PACK_PATH, evidence_pack(root, started_utc))
