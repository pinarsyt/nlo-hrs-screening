# SPDX-License-Identifier: GPL-3.0-only
"""Render every case study's README.tex to README.pdf beside it.

    python scripts/build_case_study_pdfs.py

Each source is compiled twice, because the second pass is what resolves the PDF
bookmarks the first pass writes out. The auxiliary files of both passes are written to a
temporary directory that is removed when the build ends, so only the PDF lands in the
repository.

The build is byte-reproducible: ``SOURCE_DATE_EPOCH`` fixes the date the engine would
otherwise take from the clock, and the shared preamble drops the creation date and the
trailer identifier from the PDF itself. Two builds of an unchanged source therefore
produce identical files, which is what lets the committed PDF be compared against a
rebuild.
"""
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CASE_STUDIES = ROOT / "case_studies"
# Any engine that implements the pdfTeX PDF-output primitives the preamble sets.
ENGINES = ("lualatex", "pdflatex")
PASSES = 2
# Fixed so that the rendered PDF depends on the source alone and not on the build date.
DEFAULT_SOURCE_DATE_EPOCH = "0"


def find_engine() -> str:
    """The first available TeX engine, or exit with the install hint."""
    for engine in ENGINES:
        if shutil.which(engine):
            return engine
    print(
        "No TeX engine found. Install MiKTeX and ensure one of "
        f"{', '.join(ENGINES)} is on PATH.",
        file=sys.stderr,
    )
    raise SystemExit(1)


def build_environment() -> dict[str, str]:
    """The engine environment that makes the output independent of the build date."""
    epoch = os.environ.get("SOURCE_DATE_EPOCH", DEFAULT_SOURCE_DATE_EPOCH)
    return {
        **os.environ,
        "SOURCE_DATE_EPOCH": epoch,
        "SOURCE_DATE_EPOCH_TEX_PRIMITIVES": "1",
        "FORCE_SOURCE_DATE": "1",
    }


def warnings_in(log: Path) -> list[str]:
    """The over- and underfull box warnings of one compilation."""
    text = log.read_text(encoding="utf-8", errors="replace")
    return [
        line.strip()
        for line in text.splitlines()
        if line.startswith(("Overfull", "Underfull"))
    ]


def compile_study(source: Path, engine: str, env: dict[str, str]) -> list[str]:
    """Compile one README.tex and move its PDF beside the source.

    Returns the box warnings of the final pass. Raises ``SystemExit`` when the engine
    fails, so a broken source stops the build rather than leaving a stale PDF in place.
    """
    with tempfile.TemporaryDirectory(prefix="case-study-tex-") as workspace:
        for _ in range(PASSES):
            completed = subprocess.run(
                [
                    engine,
                    "-interaction=nonstopmode",
                    "-halt-on-error",
                    "-file-line-error",
                    f"-output-directory={workspace}",
                    source.name,
                ],
                cwd=source.parent,
                env=env,
                capture_output=True,
                text=True,
                check=False,
            )
            if completed.returncode != 0:
                print(completed.stdout[-4000:], file=sys.stderr)
                print(f"{engine} failed on {source}", file=sys.stderr)
                raise SystemExit(1)
        produced = Path(workspace) / f"{source.stem}.pdf"
        shutil.copyfile(produced, source.with_suffix(".pdf"))
        return warnings_in(Path(workspace) / f"{source.stem}.log")


def main() -> int:
    sources = sorted(CASE_STUDIES.glob("[0-9][0-9]_*/README.tex"))
    if not sources:
        print(f"No case-study sources found under {CASE_STUDIES}", file=sys.stderr)
        return 1

    engine = find_engine()
    env = build_environment()
    print(f"engine: {engine}, SOURCE_DATE_EPOCH={env['SOURCE_DATE_EPOCH']}")

    flagged = 0
    for source in sources:
        boxes = compile_study(source, engine, env)
        pdf = source.with_suffix(".pdf")
        size_kb = pdf.stat().st_size / 1024
        print(f"{source.parent.name}/{pdf.name}  {size_kb:.1f} kB")
        for warning in boxes:
            flagged += 1
            print(f"  {warning}")

    print(f"\n{len(sources)} PDFs written, {flagged} box warnings")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
