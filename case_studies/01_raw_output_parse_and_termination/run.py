# SPDX-License-Identifier: GPL-3.0-only
"""Parse every deposited Gaussian output and report what the parse found.

    python case_studies/01_raw_output_parse_and_termination/run.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _study_support import add_package_to_path, write_report  # noqa: E402

REPO_ROOT = add_package_to_path()

from nlo_screening.extract import extract_frequency_check, validate_raw_outputs  # noqa: E402
from nlo_screening.levels import ALL_LEVELS, MOLECULES  # noqa: E402

EXPECTED_OUTPUTS = len(ALL_LEVELS) * len(MOLECULES)


def main() -> None:
    validation = validate_raw_outputs(REPO_ROOT)
    frequency = extract_frequency_check(REPO_ROOT)

    archive_bytes = sum(
        path.stat().st_size for path in (REPO_ROOT / "data/raw").rglob("*.out")
    )
    lines = [
        "Study 01: parse of the deposited Gaussian archive",
        "",
        f"outputs expected                 {EXPECTED_OUTPUTS}",
        f"outputs read                     {len(validation)}",
        f"archive size (MB)                {archive_bytes / 1e6:.1f}",
        f"largest output (MB)              "
        f"{max(path.stat().st_size for path in (REPO_ROOT / 'data/raw').rglob('*.out')) / 1e6:.1f}",
        "",
        "outputs per stage and level of theory",
    ]
    for stage, group in validation.groupby("stage", sort=True):
        for method, block in group.groupby("method", sort=True):
            lines.append(f"  {stage:<12} {method:<22} {len(block)}")
    lines += [
        "",
        f"normal termination               {int(validation['normal_termination'].sum())}"
        f"/{len(validation)}",
        f"required section present         {int(validation['required_section_found'].sum())}"
        f"/{len(validation)}",
        f"outputs passing both checks      {int(validation['pass'].sum())}/{len(validation)}",
        "",
        f"molecules with an imaginary mode  {int((frequency['n_imaginary_frequencies'] > 0).sum())}"
        f"/{len(frequency)}",
        f"imaginary modes in the library    {int(frequency['n_imaginary_frequencies'].sum())}",
        f"lowest harmonic mode (cm-1)       {frequency['lowest_frequency_cm1'].min():.2f}",
        f"highest harmonic mode (cm-1)      {frequency['highest_frequency_cm1'].max():.2f}",
    ]
    write_report(__file__, lines)

    # Falsification: the claim is false if any deposited output failed to terminate, if
    # any output is missing the section the pipeline reads from it, if the archive is
    # not the full 240 files, or if any molecule sits at a saddle point.
    assert len(validation) == EXPECTED_OUTPUTS, f"read {len(validation)} outputs"
    assert validation["normal_termination"].all(), "an output did not terminate normally"
    assert validation["required_section_found"].all(), "an output is missing its section"
    assert validation["pass"].all(), "an output failed the parse check"
    assert int(frequency["n_imaginary_frequencies"].sum()) == 0, "an imaginary mode is present"
    assert (frequency["lowest_frequency_cm1"] > 0).all(), "a non-positive mode is present"


if __name__ == "__main__":
    main()
