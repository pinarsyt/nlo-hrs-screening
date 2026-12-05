# SPDX-License-Identifier: GPL-3.0-only
"""The committed fingerprint, the decision log and the evidence pack against the tree.

The checks that need a deposited output are marked ``slow``; the rest read only the
committed fingerprint, the processed tables and the result tables.
"""
import datetime
import json
from pathlib import Path

import pytest

from nlo_screening.levels import ALL_LEVELS, MOLECULES
from nlo_screening.provenance import (
    FINGERPRINT_PATH,
    archive_relative_paths,
    envelope_sha256,
    evidence_pack,
    file_digests,
    sha256_file,
)
from nlo_screening.statistics import BOOTSTRAP_SEED

ROOT = Path(__file__).resolve().parents[1]
DECISION_LOG = ROOT / "docs/decision_log.jsonl"


@pytest.fixture(scope="module")
def fingerprint() -> dict:
    return json.loads((ROOT / FINGERPRINT_PATH).read_text(encoding="utf-8"))


def test_the_fingerprint_covers_the_whole_deposited_archive(fingerprint):
    recorded = fingerprint["raw_outputs"]
    assert recorded["n_files"] == len(ALL_LEVELS) * len(MOLECULES) == 240
    assert sorted(recorded["files"]) == sorted(archive_relative_paths())
    assert all(len(digest) == 64 for digest in recorded["files"].values())


def test_the_recorded_envelopes_follow_from_the_recorded_per_file_hashes(fingerprint):
    """The envelope is a hash of the listing, so it is checkable without reading a file."""
    for block in ("raw_outputs", "processed_tables"):
        recorded = fingerprint[block]
        assert recorded["envelope_sha256"] == envelope_sha256(recorded["files"])
        assert recorded["n_files"] == len(recorded["files"])


def test_every_processed_table_matches_its_recorded_fingerprint(fingerprint):
    recorded = fingerprint["processed_tables"]["files"]
    present = sorted(
        str(path.relative_to(ROOT)).replace("\\", "/")
        for path in (ROOT / "data/processed").glob("*.csv")
    )
    assert sorted(recorded) == present
    for relative, digest in recorded.items():
        assert sha256_file(ROOT / relative) == digest, f"{relative} differs from the fingerprint"


def test_the_decision_log_is_readable_jsonl():
    text = DECISION_LOG.read_text(encoding="utf-8")
    assert text.endswith("\n")
    entries = [json.loads(line) for line in text.splitlines()]
    assert len(entries) >= 12
    categories = [entry["category"] for entry in entries]
    assert len(set(categories)) == len(categories), "a category is logged twice"
    for entry in entries:
        logged = datetime.date.fromisoformat(entry["ts"])
        assert logged <= datetime.date.today(), "a decision is dated in the future"
        assert entry["choice"] and entry["rationale"]
        assert isinstance(entry.get("alt_considered", []), list)


def test_the_evidence_pack_quotes_the_tables_it_cites():
    pack = evidence_pack(ROOT)
    claims = {claim["claim"]: claim for claim in pack["claims"]}
    # The documentation states the count, so a claim added here without a note there fails.
    assert len(pack["claims"]) == len(claims) == 18
    summary = json.loads(
        (ROOT / "results/statistics/statistics_summary.json").read_text(encoding="utf-8")
    )
    assert claims["static_vector_leaders"]["value"] == ["M25", "M24", "M26"]
    assert claims["static_hrs_leaders"]["value"] == ["M27", "M12", "M28"]
    assert claims["ridge_loocv_mae_log10"]["value"] == summary["ridge"]["MAE_log10"]
    assert claims["ridge_loocv_q2"]["value"] == summary["ridge"]["Q2"]
    assert claims["gap_versus_static_hrs_pooled"]["value"]["rho"] == pytest.approx(
        -0.930, abs=5e-4
    )
    assert claims["archived_outputs_passing_validation"]["value"] == {
        "passing": 240,
        "total": 240,
    }
    for claim in pack["claims"]:
        assert (ROOT / claim["source"]).is_file(), f"{claim['claim']} cites a missing file"


def test_the_evidence_pack_separates_the_run_block_from_the_deterministic_content():
    """Only the run block may differ between two runs of the same checkout."""
    pack = evidence_pack(ROOT)
    assert set(pack["run"]) == {"started_utc", "completed_utc", "git_commit"}
    assert pack["environment"]["package_version"]
    assert pack["environment"]["lock_file_sha256"] == sha256_file(ROOT / "requirements.lock.txt")
    assert pack["seeds"]["seeds_in_play"] == [BOOTSTRAP_SEED]
    assert pack["dataset_fingerprint"]["path"] == FINGERPRINT_PATH


@pytest.mark.slow
def test_every_deposited_output_matches_its_recorded_fingerprint(fingerprint):
    """Re-hashes all 240 archived outputs, 211 MB, against the committed fingerprint."""
    recorded = fingerprint["raw_outputs"]
    observed = file_digests(ROOT, recorded["files"])
    differing = [
        relative
        for relative, digest in observed.items()
        if digest != recorded["files"][relative]
    ]
    assert not differing, f"{len(differing)} deposited output(s) differ: {differing[:3]}"
    assert envelope_sha256(observed) == recorded["envelope_sha256"]
