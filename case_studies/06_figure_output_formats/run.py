# SPDX-License-Identifier: GPL-3.0-only
"""Redraw every figure into a temporary tree and inspect what was written.

    python case_studies/06_figure_output_formats/run.py

The deposited figures under ``results/figures`` are left untouched; the study writes to
a temporary directory so that it can be run without modifying the repository.
"""
import sys
import tempfile
from pathlib import Path

import matplotlib.axes
from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _study_support import add_package_to_path, write_report  # noqa: E402

REPO_ROOT = add_package_to_path()

from nlo_screening.figures import (  # noqa: E402
    CALLOUT_RING_SIZE,
    FIGURE_SIZES,
    MARKER_SIZE_SINGLE,
    MARKER_SIZE_WIDE,
    generate_all_figures,
)
from nlo_screening.pipeline import load_master  # noqa: E402

MASTER = "data/processed/master_molecular_descriptors.csv"
PUBLICATION_DPI = 600
TIFF_COMPRESSION_TAG = 259
TIFF_LZW = 5
FORMATS = (("", "png"), ("tiff_600dpi", "tiff"), ("pdf_vector", "pdf"), ("svg_vector", "svg"))


def _record_scatter_sizes(sizes: list) -> None:
    """Record the ``s`` argument of every scatter call made while drawing.

    The figures claim that point area never encodes a second variable. That is a
    statement about the argument passed at every call site, so it is measured at the
    call site rather than inferred from the rendered file.
    """
    original = matplotlib.axes.Axes.scatter

    def recording(self, *args, **kwargs):
        sizes.append(kwargs.get("s"))
        return original(self, *args, **kwargs)

    matplotlib.axes.Axes.scatter = recording


def main() -> None:
    master = load_master(REPO_ROOT / MASTER)
    sizes: list = []
    original_scatter = matplotlib.axes.Axes.scatter
    _record_scatter_sizes(sizes)
    try:
        with tempfile.TemporaryDirectory() as workdir:
            out = Path(workdir)
            written = generate_all_figures(master, out)
            stems = sorted(path.stem for path in written)
            present = {}
            for stem in stems:
                for subdirectory, extension in FORMATS:
                    path = out / subdirectory / f"{stem}.{extension}"
                    present[(stem, extension)] = path.is_file()
            tiff_compressions = set()
            png_dpis = set()
            for stem in stems:
                with Image.open(out / f"{stem}.png") as image:
                    png_dpis.add(tuple(round(value) for value in image.info.get("dpi", (0, 0))))
                with Image.open(out / "tiff_600dpi" / f"{stem}.tiff") as image:
                    tiff_compressions.add(int(image.tag_v2.get(TIFF_COMPRESSION_TAG, -1)))
    finally:
        matplotlib.axes.Axes.scatter = original_scatter

    scalar_sizes = sorted({float(value) for value in sizes if not hasattr(value, "__len__")})
    array_sizes = [value for value in sizes if hasattr(value, "__len__")]
    missing_size = [value for value in sizes if value is None]

    lines = [
        "Study 06: figure output formats and marker sizing",
        "",
        f"figure stems declared                  {len(FIGURE_SIZES)}",
        f"figure stems written                   {len(stems)}",
        f"files written per stem                 {len(FORMATS)}",
        f"files written in total                 {sum(present.values())}",
        f"stems missing one of the four formats  "
        f"{len({stem for (stem, _), found in present.items() if not found})}",
        "",
        f"PNG resolutions found (dpi)            {sorted(png_dpis)}",
        f"TIFF compression tags found            {sorted(tiff_compressions)}"
        f" ({TIFF_LZW} is LZW)",
        "",
        "marker sizing across every scatter call made while drawing",
        f"  scatter calls recorded               {len(sizes)}",
        f"  calls passing a per-point array      {len(array_sizes)}",
        f"  calls passing no size at all         {len(missing_size)}",
        f"  distinct scalar sizes used (points^2) {scalar_sizes}",
        f"  single-column marker constant        {MARKER_SIZE_SINGLE}",
        f"  wide-figure marker constant          {MARKER_SIZE_WIDE}",
        f"  call-out ring constant               {CALLOUT_RING_SIZE}",
        "",
        "figure stems",
    ]
    lines += [f"  {stem}" for stem in stems]
    write_report(__file__, lines)

    # Falsification: the claim is false if a figure is missing any of its four formats,
    # if the raster formats are not written at the publication resolution, if the TIFF
    # is not LZW compressed, or if any scatter call sizes its points from a per-point
    # array, which would let point area carry a second variable.
    assert len(stems) == len(FIGURE_SIZES), f"{len(stems)} of {len(FIGURE_SIZES)} stems written"
    assert all(present.values()), "a figure is missing one of its four formats"
    # The resolution is read back from the PNG pHYs chunk, whose pixels-per-metre
    # integer rounds to 599.9988 dpi, so the comparison is on the rounded value.
    assert png_dpis == {(PUBLICATION_DPI, PUBLICATION_DPI)}, f"PNG resolutions {png_dpis}"
    assert tiff_compressions == {TIFF_LZW}, f"TIFF compression tags {tiff_compressions}"
    assert not array_sizes, "a scatter call sizes its points from an array"
    assert not missing_size, "a scatter call leaves the marker size to the default"
    assert scalar_sizes == sorted(
        {float(MARKER_SIZE_SINGLE), float(MARKER_SIZE_WIDE), float(CALLOUT_RING_SIZE)}
    ), f"an unnamed marker size reached a scatter call: {scalar_sizes}"


if __name__ == "__main__":
    main()
