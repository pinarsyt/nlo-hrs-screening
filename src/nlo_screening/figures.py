# SPDX-License-Identifier: GPL-3.0-only
"""Figure generation for the descriptor and response analyses.

Figure widths are set to their final placement width so that type is rendered at
printed size and needs no rescaling afterwards.
"""
from __future__ import annotations

import io
from pathlib import Path
from typing import Final

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import MaxNLocator
from scipy.stats import kruskal, spearmanr
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

from .labeling import label_points
from .levels import FUNCTIONAL_COMPARISON_SLUG, STATIC_LEVELS, static_level
from .statistics import FAMILY_ORDER, STATIC_BETA_COLUMNS

COLORS: Final = {family: f"C{index}" for index, family in enumerate(FAMILY_ORDER)}
MARKERS: Final = dict(zip(FAMILY_ORDER, ("o", "s", "^")))
# The box-plot ticks drop the shared "-substituted" suffix so the labels fit the
# single-column width without rotation.
FAMILY_TICK_LABELS: Final = [family.replace("-substituted", "") for family in FAMILY_ORDER]

# Applied around the drawing itself rather than at import time, so importing this
# module neither selects a backend nor changes the caller's font settings. Matplotlib
# does not restore `backend` on leaving an rc context, so the non-interactive backend
# stays selected for the rest of the process once figures have been drawn.
FIGURE_RC: Final[dict[str, object]] = {
    "backend": "Agg",
    "font.family": "DejaVu Sans",
    "font.size": 9.0,
    "axes.unicode_minus": True,
    "savefig.transparent": False,
    # A fixed salt keeps SVG element identifiers stable between runs.
    "svg.hashsalt": "nlo-screening",
}

# The molecules the vector and HRS rankings disagree about: the three vector leaders,
# the three HRS leaders, and M22, whose rank shift is the largest in the library.
CONTRAST_MOLECULES: Final = ("M12", "M22", "M24", "M25", "M26", "M27", "M28")
GREY: Final = "0.72"

# Physical sizes (inches) of each figure at its final placement width.
# Drawing at the target size keeps the point size of all text intact.
FIGURE_SIZES: Final[dict[str, tuple[float, float]]] = {
    "main_geometry_map": (3.20, 2.32),
    "main_extension_alpha": (3.46, 2.52),
    "main_extension_gap": (3.38, 2.48),
    "dynamic_static_vs_1064": (6.45, 4.20),
    "main_correlation_heatmap": (3.46, 2.91),
    "main_family_boxplot": (3.46, 2.50),
    "main_mu_beta": (6.45, 4.03),
    "main_gap_beta": (3.28, 2.43),
    "main_static_beta_cross_method": (3.60, 3.05),
    "si_pca": (6.35, 4.61),
    "si_plane_rmsd_beta": (6.35, 4.74),
    "si_thickness_mu": (6.45, 4.00),
    "main_rank_vector_vs_hrs": (6.45, 3.35),
    "main_hrs_amplitude_vs_depolarization": (6.45, 5.45),
    "main_frequency_enhancement": (6.45, 3.00),
    "main_static_vector_functional_comparison": (6.70, 2.70),
}

SINGLE_COLUMN_WIDTH: Final = 3.6
MARKER_SIZE_SINGLE: Final = 29
MARKER_SIZE_WIDE: Final = 38


def _is_single(width: float) -> bool:
    return width <= SINGLE_COLUMN_WIDTH


def _font_profile(width: float) -> dict[str, float]:
    """Return font sizes in points for the final physical plot width."""
    if _is_single(width):
        return {
            "title": 8.3,
            "axis": 8.2,
            "tick": 7.4,
            "legend": 6.7,
            "point": 7.0,
            "heat": 7.1,
        }
    return {
        "title": 10.5,
        "axis": 9.8,
        "tick": 8.8,
        "legend": 8.1,
        "point": 7.8,
        "heat": 8.4,
    }


def _new_figure(stem: str, *, panels: int = 1, rows: int = 1, width_ratios=None):
    width, height = FIGURE_SIZES[stem]
    if panels == 1 and rows == 1:
        fig, ax = plt.subplots(figsize=(width, height))
        return fig, ax, width
    fig, axes = plt.subplots(
        rows,
        panels,
        figsize=(width, height),
        gridspec_kw={"width_ratios": width_ratios} if width_ratios else None,
    )
    return fig, axes, width


def _style(ax, fonts: dict[str, float]) -> None:
    ax.grid(True, alpha=0.18, linewidth=0.45)
    ax.tick_params(labelsize=fonts["tick"], width=0.65, length=2.8, pad=2.0)
    for spine in ax.spines.values():
        spine.set_linewidth(0.65)


def _scatter(
    ax,
    df: pd.DataFrame,
    x: str,
    y: str,
    fonts: dict[str, float],
    width: float,
    legend: bool = True,
    marker_by_family: bool = False,
) -> None:
    marker_size = MARKER_SIZE_SINGLE if _is_single(width) else MARKER_SIZE_WIDE
    for fam in FAMILY_ORDER:
        sub = df[df["Family"] == fam]
        ax.scatter(
            sub[x],
            sub[y],
            s=marker_size,
            color=COLORS[fam],
            marker=MARKERS[fam] if marker_by_family else "o",
            edgecolor="white",
            linewidth=0.42,
            alpha=0.96,
            label=fam,
            zorder=3,
        )
    if legend:
        ax.legend(
            fontsize=fonts["legend"],
            markerscale=0.78,
            frameon=True,
            borderpad=0.28,
            handletextpad=0.35,
            labelspacing=0.22,
            borderaxespad=0.35,
        )


def _set_labels(ax, xlabel: str, ylabel: str, fonts: dict[str, float]) -> None:
    ax.set_xlabel(xlabel, fontsize=fonts["axis"], labelpad=2.5)
    ax.set_ylabel(ylabel, fontsize=fonts["axis"], labelpad=2.5)


def _save(fig, out: Path, stem: str) -> Path:
    """Save a 600 dpi PNG/TIFF plus editable PDF/SVG versions."""
    out.mkdir(parents=True, exist_ok=True)
    png_path = out / f"{stem}.png"
    tiff_dir = out / "tiff_600dpi"
    pdf_dir = out / "pdf_vector"
    svg_dir = out / "svg_vector"
    for directory in (tiff_dir, pdf_dir, svg_dir):
        directory.mkdir(parents=True, exist_ok=True)

    # Do not use bbox_inches="tight" here: the exact physical dimensions set in
    # FIGURE_SIZES are intentional and must survive the write.
    common = dict(facecolor="white")
    fig.savefig(png_path, dpi=600, **common)
    fig.savefig(tiff_dir / f"{stem}.tiff", dpi=600, pil_kwargs={"compression": "tiff_lzw"}, **common)
    # Creation dates are omitted so a re-run rewrites the vector files byte for byte.
    fig.savefig(pdf_dir / f"{stem}.pdf", metadata={"CreationDate": None}, **common)
    # Matplotlib writes SVG through a text-mode handle; render to a buffer and write
    # with LF so the file matches the committed, LF-normalised copy on every platform.
    svg_buffer = io.StringIO()
    fig.savefig(svg_buffer, format="svg", metadata={"Date": None}, **common)
    (svg_dir / f"{stem}.svg").write_text(svg_buffer.getvalue(), encoding="utf-8", newline="")
    plt.close(fig)
    return png_path


def _point_labels(ax, data: pd.DataFrame, x: str, y: str, fonts: dict[str, float], width: float, **kwargs):
    max_radius = kwargs.pop("max_radius_pt", 60 if _is_single(width) else 85)
    return label_points(
        ax,
        data,
        x,
        y,
        fontsize=fonts["point"],
        max_radius_pt=max_radius,
        **kwargs,
    )


def _spearman_heatmap(
    df: pd.DataFrame,
    columns: list[str],
    labels: list[str],
    stem: str,
    title: str,
    out: Path,
    *,
    rotation: float = 38.0,
    tick_fontsize: float | None = None,
    margins: tuple[float, float, float, float] = (0.23, 0.84, 0.23, 0.86),
    value_range: tuple[float, float] = (-1.0, 1.0),
) -> Path:
    """Draw a square Spearman matrix with the coefficient printed in every cell.

    ``margins`` is the explicit left/right/bottom/top fraction reserved for the row
    and column labels, which are long enough that the automatic layout clips them.
    ``value_range`` sets the colour scale; a matrix whose coefficients all lie in a
    narrow band needs a narrowed scale, or every cell renders the same colour.
    """
    corr = df[columns].corr(method="spearman")
    fig, ax, width = _new_figure(stem)
    fonts = _font_profile(width)
    ticks = fonts["tick"] if tick_fontsize is None else tick_fontsize
    vmin, vmax = value_range
    im = ax.imshow(corr, vmin=vmin, vmax=vmax)
    alignment = "right" if rotation else "center"
    ax.set_xticks(range(len(labels)), labels, rotation=rotation, ha=alignment, fontsize=ticks)
    ax.set_yticks(range(len(labels)), labels, fontsize=ticks)
    for i in range(len(labels)):
        for j in range(len(labels)):
            value = corr.iloc[i, j]
            red, green, blue, _ = im.cmap(im.norm(value))
            luminance = 0.2126 * red + 0.7152 * green + 0.0722 * blue
            ax.text(
                j,
                i,
                f"{value:.2f}",
                ha="center",
                va="center",
                fontsize=fonts["heat"],
                color="black" if luminance > 0.45 else "white",
            )
    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.035)
    cbar.set_label("Spearman ρ", fontsize=fonts["axis"], labelpad=3)
    cbar.ax.tick_params(labelsize=fonts["tick"], width=0.6, length=2.5)
    ax.set_title(title, fontsize=fonts["title"], pad=3.0)
    fig.tight_layout(pad=0.38)
    left, right, bottom, top = margins
    fig.subplots_adjust(left=left, right=right, bottom=bottom, top=top)
    return _save(fig, out, stem)


def _contrast_mask(df: pd.DataFrame) -> pd.Series:
    return df["Molecule"].isin(CONTRAST_MOLECULES)


def _family_legend(fig, ax, fonts: dict[str, float], ncol: int) -> None:
    """Put one shared family legend under the panels.

    The rank and depolarization panels have no empty corner left once the library is
    drawn, so an in-axes legend would sit on top of data.
    """
    handles, labels = ax.get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        loc="lower center",
        ncol=ncol,
        fontsize=fonts["legend"],
        frameon=False,
        markerscale=0.85,
        handletextpad=0.3,
        columnspacing=1.0,
    )


def _highlighted_scatter(
    ax, df: pd.DataFrame, x: str, y: str, width: float, mask: pd.Series
) -> None:
    """Draw the contrast molecules by family over a grey background library."""
    marker_size = MARKER_SIZE_SINGLE if _is_single(width) else MARKER_SIZE_WIDE
    rest = df.loc[~mask]
    ax.scatter(
        rest[x],
        rest[y],
        s=marker_size,
        color=GREY,
        edgecolor="white",
        linewidth=0.42,
        zorder=2,
        label="other molecules",
    )
    for fam in FAMILY_ORDER:
        sub = df.loc[mask & (df["Family"] == fam)]
        if sub.empty:
            continue
        ax.scatter(
            sub[x],
            sub[y],
            s=marker_size,
            color=COLORS[fam],
            marker=MARKERS[fam],
            edgecolor="white",
            linewidth=0.42,
            zorder=3,
            label=fam,
        )


def _rank_comparison(df: pd.DataFrame, out: Path) -> Path:
    """Vector rank against HRS rank, in the static limit and at 1064 nm.

    Rank 1 is the largest response. A molecule on the dashed diagonal is placed the
    same way by both measures; vertical distance from it is the cost of choosing one
    contraction over the other.
    """
    stem = "main_rank_vector_vs_hrs"
    fig, axes, width = _new_figure(stem, panels=2)
    fonts = _font_profile(width)
    mask = _contrast_mask(df)
    span = (0.0, len(df) + 1.0)
    panels = (
        ("static_rank", "static_HRS_rank", "Static limit"),
        ("dynamic_rank", "dynamic_HRS_rank", "1064 nm fundamental"),
    )
    for ax, (x, y, title) in zip(axes, panels):
        ax.plot(span, span, linestyle="--", linewidth=0.6, color="0.45", zorder=1)
        _highlighted_scatter(ax, df, x, y, width, mask)
        ax.set_xlim(*span)
        ax.set_ylim(*span)
        ax.set_xticks(range(0, len(df) + 1, 5))
        ax.set_yticks(range(0, len(df) + 1, 5))
        ax.set_title(title, fontsize=fonts["title"], pad=3.0)
        _set_labels(ax, "Vector rank", "HRS rank", fonts)
        _style(ax, fonts)
        _point_labels(ax, df, x, y, fonts, width, label_mask=mask, max_radius_pt=85)
    _family_legend(fig, axes[0], fonts, ncol=4)
    fig.tight_layout(rect=(0, 0.10, 1, 1), w_pad=1.1, pad=0.42)
    return _save(fig, out, stem)


def _depolarization_cluster_limits(values: pd.Series) -> tuple[float, float]:
    """Axis limits for the densest depolarization-ratio cluster.

    The cluster is the run of sorted ratios that ends at the widest gap between
    consecutive values, padded by a ninth of its own spread. The cut therefore follows
    the distribution instead of a bound fixed for one table.
    """
    ordered = np.sort(values.to_numpy())
    cluster = ordered[: int(np.argmax(np.diff(ordered))) + 1]
    spread = float(cluster[-1] - cluster[0])
    pad = 0.09 * spread if spread > 0 else 0.001
    return float(cluster[0]) - pad, float(cluster[-1]) + pad


CALLOUT_MIN_GAP: Final = 0.075
# The open ring drawn around a called-out marker, large enough to sit outside the
# marker itself. It carries no data, so it is one fixed size like the markers.
CALLOUT_RING_SIZE: Final = 70


def _callout_labels(ax, data: pd.DataFrame, x: str, y: str, fonts: dict[str, float], column: float) -> None:
    """Label points from a single column of text placed in an empty part of the axes.

    Used where the labelled points sit inside a cluster too dense for a radial search:
    each label keeps the height of its point unless that would collide with the label
    above, and a leader line joins the two. The labelled markers are ringed so the line
    ends on an unambiguous target.
    """
    to_axes = ax.transAxes.inverted()
    heights = []
    for _, row in data.iterrows():
        display = ax.transData.transform((row[x], row[y]))
        heights.append(float(to_axes.transform(display)[1]))
    order = np.argsort(heights)[::-1]
    placed: list[float] = []
    for index in order:
        row = data.iloc[index]
        height = min(heights[index], 0.95)
        if placed:
            height = min(height, placed[-1] - CALLOUT_MIN_GAP)
        placed.append(height)
        ax.scatter(
            row[x],
            row[y],
            s=CALLOUT_RING_SIZE,
            facecolor="none",
            edgecolor="black",
            linewidth=0.7,
            zorder=5,
        )
        ax.annotate(
            str(row["Molecule"]),
            xy=(row[x], row[y]),
            xytext=(column, height),
            textcoords="axes fraction",
            ha="left",
            va="center",
            fontsize=fonts["point"],
            zorder=6,
            arrowprops=dict(arrowstyle="-", color="0.35", lw=0.4, shrinkA=1.0, shrinkB=3.5),
        )


def _amplitude_versus_depolarization(df: pd.DataFrame, out: Path) -> Path:
    """HRS amplitude against depolarization ratio, with the near-1.5 cluster expanded.

    Points are not displaced: the right-hand panels are the same calculated values on
    a narrower abscissa, which is the only honest way to resolve a cluster whose
    width is four orders of magnitude below the full range.
    """
    stem = "main_hrs_amplitude_vs_depolarization"
    fig, axes, width = _new_figure(stem, panels=2, rows=2, width_ratios=[1.0, 1.0])
    fonts = _font_profile(width)
    mask = _contrast_mask(df)
    rows = (
        ("beta_HRS_au", "depolarization_ratio", "Static limit"),
        ("beta_HRS_1064_au", "depolarization_ratio_1064", "1064 nm fundamental"),
    )
    for (amplitude, ratio, label), (full_ax, zoom_ax) in zip(rows, axes):
        low, high = _depolarization_cluster_limits(df[ratio])
        for ax, title in ((full_ax, f"{label}, full range"), (zoom_ax, f"{label}, expanded")):
            _scatter(ax, df, ratio, amplitude, fonts, width, legend=False, marker_by_family=True)
            ax.set_yscale("log")
            ax.set_title(title, fontsize=fonts["title"], pad=3.0)
            _set_labels(ax, "Depolarization ratio", "βHRS (a.u.; log)", fonts)
            _style(ax, fonts)
        zoom_ax.set_xlim(low, high)
        zoom_ax.xaxis.set_major_locator(MaxNLocator(nbins=4))
        # The same molecules are named in both panels. Naming all twenty-seven members
        # of the cluster in the expanded panel would bury the points under their labels.
        inside = mask & (df[ratio] >= low) & (df[ratio] <= high)
        _point_labels(full_ax, df, ratio, amplitude, fonts, width, label_mask=mask & ~inside, max_radius_pt=170)
        _callout_labels(full_ax, df[inside], ratio, amplitude, fonts, column=0.16)
        _callout_labels(zoom_ax, df[inside], ratio, amplitude, fonts, column=0.42)
    _family_legend(fig, axes[0][0], fonts, ncol=3)
    fig.tight_layout(rect=(0, 0.065, 1, 1), w_pad=1.2, h_pad=1.4, pad=0.42)
    return _save(fig, out, stem)


def _family_index_spans(df: pd.DataFrame) -> list[tuple[str, int, int]]:
    """The first and last molecule number of each family, in molecule-number order.

    The enhancement panel draws one family block per span of the molecule axis, which
    is only meaningful while each family occupies a contiguous run of numbers. A
    library that interleaved them would need a different panel, so the condition is
    checked here instead of being assumed by a hard-coded boundary.
    """
    numbers = df["Molecule"].str[1:].astype(int)
    spans: list[tuple[str, int, int]] = []
    for family in FAMILY_ORDER:
        members = numbers[df["Family"] == family]
        first, last = int(members.min()), int(members.max())
        if len(members) != last - first + 1:
            raise ValueError(
                f"The {family} family does not occupy a contiguous run of molecule numbers."
            )
        spans.append((family, first, last))
    return sorted(spans, key=lambda span: span[1])


def _frequency_enhancement(df: pd.DataFrame, out: Path) -> Path:
    """Enhancement factors of the vector and the HRS amplitude at a 1064 nm fundamental.

    The dashed line marks an unchanged response. A point below it is a molecule whose
    response that measure reports as weaker at the fundamental than in the static limit.
    """
    stem = "main_frequency_enhancement"
    fig, ax, width = _new_figure(stem)
    fonts = _font_profile(width)
    marker_size = MARKER_SIZE_SINGLE if _is_single(width) else MARKER_SIZE_WIDE
    index = df["Molecule"].str[1:].astype(int).to_numpy()
    spans = _family_index_spans(df)
    ax.axhline(1.0, linestyle="--", linewidth=0.6, color="0.45", zorder=1)
    for _, _, last in spans[:-1]:
        ax.axvline(last + 0.5, linestyle=":", linewidth=0.55, color="0.6", zorder=1)
    series = (
        ("Fdisp_1064", "Vector, Fvec", "C0", "o"),
        ("F_HRS_1064", "HRS, FHRS", "C3", "D"),
    )
    for column, label, color, marker in series:
        ax.scatter(
            index,
            df[column],
            s=marker_size,
            color=color,
            marker=marker,
            edgecolor="white",
            linewidth=0.42,
            zorder=3,
            label=label,
        )
    ax.set_xlim(0.2, len(df) + 0.8)
    ax.set_xticks(range(1, len(df) + 1))
    ax.set_xticklabels([str(value) for value in range(1, len(df) + 1)], fontsize=fonts["tick"] - 1.2)
    _set_labels(
        ax,
        f"Molecule number, {df['Molecule'].iloc[0]} to {df['Molecule'].iloc[-1]}",
        "Enhancement factor at 1064 nm",
        fonts,
    )
    _style(ax, fonts)
    top = float(max(df["Fdisp_1064"].max(), df["F_HRS_1064"].max()))
    for family, first, last in spans:
        ax.text(
            0.5 * (first + last),
            top * 1.04,
            family,
            ha="center",
            va="bottom",
            fontsize=fonts["legend"],
            color="0.35",
        )
    ax.set_ylim(0.0, top * 1.16)
    ax.legend(
        fontsize=fonts["legend"],
        markerscale=0.85,
        frameon=True,
        borderpad=0.28,
        handletextpad=0.35,
        labelspacing=0.22,
        loc="lower left",
    )
    fig.tight_layout(pad=0.40)
    return _save(fig, out, stem)


def _functional_comparison(df: pd.DataFrame, out: Path) -> Path:
    """Static vector magnitude at CAM-B3LYP/6-31G(d,p) against the other archived levels.

    Both axes are logarithmic and the dashed line marks equal values, so a level that
    only rescales the response falls on a line parallel to it while a level that
    reorders the library scatters around it.
    """
    stem = "main_static_vector_functional_comparison"
    reference = static_level(FUNCTIONAL_COMPARISON_SLUG)
    others = [level for level in STATIC_LEVELS if level.slug != reference.slug]
    fig, axes, width = _new_figure(stem, panels=len(others))
    fonts = _font_profile(width)
    x = f"beta_static_au_{reference.slug}"
    columns = [x] + [f"beta_static_au_{level.slug}" for level in others]
    # One pair of limits for every panel, so the panels can be read against each other
    # and the dashed line keeps the same meaning in all three.
    lower = float(min(df[column].min() for column in columns)) * 0.35
    upper = float(max(df[column].max() for column in columns)) * 3.0
    for index, (ax, level) in enumerate(zip(axes, others)):
        y = f"beta_static_au_{level.slug}"
        _scatter(ax, df, x, y, fonts, width, legend=False, marker_by_family=True)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.plot([lower, upper], [lower, upper], linestyle="--", linewidth=0.6, color="0.45", zorder=1)
        ax.set_xlim(lower, upper)
        ax.set_ylim(lower, upper)
        rho, p_value = spearmanr(df[x], df[y])
        ax.set_title(f"{level.label}\nρ = {rho:.3f}; p = {p_value:.1e}", fontsize=fonts["title"], pad=3.0)
        _style(ax, fonts)
        if index == 0:
            ax.set_ylabel("βvec, compared level (a.u.; log)", fontsize=fonts["axis"], labelpad=2.5)
        else:
            ax.tick_params(labelleft=False)
        if index == len(others) // 2:
            ax.set_xlabel(f"βvec, {reference.label} (a.u.; log)", fontsize=fonts["axis"], labelpad=2.5)
    _family_legend(fig, axes[0], fonts, ncol=3)
    fig.tight_layout(rect=(0, 0.11, 1, 1), w_pad=0.8, pad=0.42)
    return _save(fig, out, stem)


def generate_all_figures(df: pd.DataFrame, outdir: str | Path) -> list[Path]:
    """Draw every figure under the figure rc settings and return the PNG paths."""
    with matplotlib.rc_context(FIGURE_RC):
        return _draw_all_figures(df, outdir)


def _draw_all_figures(df: pd.DataFrame, outdir: str | Path) -> list[Path]:
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    paths: list[Path] = []

    # Figure 2: geometry map.
    stem = "main_geometry_map"
    fig, ax, width = _new_figure(stem)
    fonts = _font_profile(width)
    _scatter(ax, df, "max_distance_A", "plane_RMSD_A", fonts, width)
    ax.set_yscale("log")
    _set_labels(ax, "Maximum heavy-atom distance (Å)", "Global plane RMSD (Å; log)", fonts)
    _style(ax, fonts)
    _point_labels(ax, df, "max_distance_A", "plane_RMSD_A", fonts, width)
    fig.tight_layout(pad=0.35)
    paths.append(_save(fig, out, stem))

    # Single-panel correlation figures.
    specifications = [
        (
            "main_extension_alpha",
            "max_distance_A",
            "alpha_iso_au",
            "Maximum heavy-atom distance (Å)",
            "Mean polarizability, αiso (a.u.)",
            False,
        ),
        (
            "main_extension_gap",
            "max_distance_A",
            "Eg_eV",
            "Maximum heavy-atom distance (Å)",
            "HOMO–LUMO gap, Eg (eV)",
            False,
        ),
        (
            "main_gap_beta",
            "Eg_eV",
            "log10_beta_static",
            "HOMO–LUMO gap, Eg (eV)",
            "log10(βtot / a.u.)",
            False,
        ),
        (
            "si_plane_rmsd_beta",
            "plane_RMSD_A",
            "log10_beta_static",
            "Global plane RMSD (Å; log)",
            "log10(βtot / a.u.)",
            True,
        ),
    ]
    for stem, x, y, xlabel, ylabel, log_x in specifications:
        fig, ax, width = _new_figure(stem)
        fonts = _font_profile(width)
        _scatter(ax, df, x, y, fonts, width)
        if log_x:
            ax.set_xscale("log")
        rho, p_value = spearmanr(df[x], df[y])
        ax.set_title(f"ρ = {rho:.3f}; p = {p_value:.2e}", fontsize=fonts["title"], pad=3.0)
        _set_labels(ax, xlabel, ylabel, fonts)
        _style(ax, fonts)
        _point_labels(ax, df, x, y, fonts, width)
        fig.tight_layout(pad=0.38)
        paths.append(_save(fig, out, stem))

    # Figure 7: family box plot with equal-size individual points.
    stem = "main_family_boxplot"
    fig, ax, width = _new_figure(stem)
    fonts = _font_profile(width)
    groups = [
        df.loc[df["Family"] == family, "log10_beta_static"].to_numpy() for family in FAMILY_ORDER
    ]
    _, p_value = kruskal(*groups)
    ax.boxplot(
        groups,
        positions=np.arange(len(FAMILY_ORDER)),
        widths=0.53,
        showfliers=False,
        boxprops={"linewidth": 0.75},
        whiskerprops={"linewidth": 0.75},
        capprops={"linewidth": 0.75},
        medianprops={"linewidth": 0.9},
    )
    plotdf = df.copy()
    plotdf["x_family"] = (
        plotdf["Family"]
        .map({family: position for position, family in enumerate(FAMILY_ORDER)})
        .astype(float)
    )
    marker_size = MARKER_SIZE_SINGLE if _is_single(width) else MARKER_SIZE_WIDE
    for family in FAMILY_ORDER:
        idx = plotdf.index[plotdf["Family"] == family]
        plotdf.loc[idx, "x_plot"] = plotdf.loc[idx, "x_family"].to_numpy() + np.linspace(
            -0.11, 0.11, len(idx)
        )
        sub = plotdf.loc[idx]
        ax.scatter(
            sub["x_plot"],
            sub["log10_beta_static"],
            s=marker_size,
            color=COLORS[family],
            edgecolor="white",
            linewidth=0.42,
            zorder=3,
        )
    ax.set_xticks(range(len(FAMILY_ORDER)), FAMILY_TICK_LABELS, fontsize=fonts["tick"])
    ax.set_ylabel("log10(βtot / a.u.)", fontsize=fonts["axis"], labelpad=2.5)
    ax.set_title(f"Kruskal–Wallis p = {p_value:.4f}", fontsize=fonts["title"], pad=3.0)
    _style(ax, fonts)
    _point_labels(ax, plotdf, "x_plot", "log10_beta_static", fonts, width, max_radius_pt=48)
    fig.tight_layout(pad=0.35)
    paths.append(_save(fig, out, stem))

    # Figure 8: dipole-beta split panels. The second panel resolves the crowded
    # low-dipole corner; its cut is the median of the dipole, so the split follows
    # the data rather than a value fixed for one particular table.
    stem = "main_mu_beta"
    mu_cut = float(df.mu_D.median())
    fig, (ax1, ax2), width = _new_figure(stem, panels=2, width_ratios=[1.12, 1.0])
    fonts = _font_profile(width)
    _scatter(ax1, df, "mu_D", "log10_beta_static", fonts, width)
    rho, p_value = spearmanr(df.mu_D, df.log10_beta_static)
    ax1.set_title("Full range", fontsize=fonts["title"], pad=3.0)
    _set_labels(ax1, "Dipole moment, μ (D)", "log10(βtot / a.u.)", fonts)
    _style(ax1, fonts)
    _point_labels(
        ax1,
        df,
        "mu_D",
        "log10_beta_static",
        fonts,
        width,
        label_mask=df.mu_D > mu_cut,
        max_radius_pt=66,
    )
    low = df[df.mu_D <= mu_cut].copy()
    _scatter(ax2, low, "mu_D", "log10_beta_static", fonts, width, legend=False)
    ax2.set_xscale("symlog", linthresh=1e-3)
    ax2.set_title(f"Low-dipole half (μ ≤ {mu_cut:.2f} D)", fontsize=fonts["title"], pad=3.0)
    _set_labels(ax2, "Dipole moment, μ (D; symlog)", "log10(βtot / a.u.)", fonts)
    _style(ax2, fonts)
    _point_labels(ax2, low, "mu_D", "log10_beta_static", fonts, width, max_radius_pt=62)
    fig.suptitle(f"ρ = {rho:.3f}; p = {p_value:.1e}", fontsize=fonts["title"] + 0.4, y=0.995)
    fig.tight_layout(rect=(0, 0, 1, 0.965), w_pad=1.0, pad=0.45)
    paths.append(_save(fig, out, stem))

    # Figure 6: Spearman heat map over the descriptor set.
    paths.append(
        _spearman_heatmap(
            df,
            ["Eg_eV", "mu_D", "alpha_iso_au", "delta_alpha_au", "lambda_max_nm", "fmax", "log10_beta_static"],
            ["Eg", "μ", "αiso", "Δα", "λmax", "f", "log β"],
            "main_correlation_heatmap",
            "Spearman correlation matrix",
            out,
        )
    )

    # Cross-functional rank agreement of the static hyperpolarizability.
    paths.append(
        _spearman_heatmap(
            df,
            STATIC_BETA_COLUMNS,
            # 6-31G(d,p) is written in the equivalent 6-31G** shorthand so the four
            # labels fit the single-column width without rotation.
            [
                f"{level.functional}\n{level.basis_set.replace('(d,p)', '**')}"
                for level in STATIC_LEVELS
            ],
            "main_static_beta_cross_method",
            "Static βtot rank agreement across levels",
            out,
            rotation=0.0,
            tick_fontsize=6.1,
            margins=(0.21, 0.80, 0.16, 0.88),
            value_range=(0.9, 1.0),
        )
    )

    # Figure S1: PCA.
    stem = "si_pca"
    pcols = ["Eg_eV", "mu_D", "lambda_max_nm", "fmax"]
    scaled = StandardScaler().fit_transform(df[pcols])
    model = PCA(n_components=2).fit(scaled)
    scores = model.transform(scaled)
    explained = 100 * model.explained_variance_ratio_
    pcadf = df.copy()
    pcadf["PC1"] = scores[:, 0]
    pcadf["PC2"] = scores[:, 1]
    fig, ax, width = _new_figure(stem)
    fonts = _font_profile(width)
    _scatter(ax, pcadf, "PC1", "PC2", fonts, width)
    _set_labels(ax, f"PC1 ({explained[0]:.1f}%)", f"PC2 ({explained[1]:.1f}%)", fonts)
    ax.set_title("PCA of gap, dipole, and optical descriptors", fontsize=fonts["title"], pad=3.0)
    _style(ax, fonts)
    _point_labels(ax, pcadf, "PC1", "PC2", fonts, width)
    fig.tight_layout(pad=0.42)
    paths.append(_save(fig, out, stem))

    # Figure S3: thickness-mu split panels.
    stem = "si_thickness_mu"
    fig, (ax1, ax2), width = _new_figure(stem, panels=2, width_ratios=[1.12, 1.0])
    fonts = _font_profile(width)
    _scatter(ax1, df, "thickness_A", "mu_D", fonts, width)
    thickness_cut = float(df.thickness_A.median())
    compact = (df.thickness_A <= thickness_cut) & (df.mu_D <= float(df.mu_D.median()))
    ax1.set_title("Full range", fontsize=fonts["title"], pad=3.0)
    _set_labels(ax1, "Principal-axis thickness (Å)", "Permanent dipole moment, μ (D)", fonts)
    _style(ax1, fonts)
    _point_labels(ax1, df, "thickness_A", "mu_D", fonts, width, label_mask=~compact, max_radius_pt=66)
    low = df[compact].copy()
    _scatter(ax2, low, "thickness_A", "mu_D", fonts, width, legend=False)
    ax2.set_xscale("symlog", linthresh=1e-3)
    ax2.set_yscale("log")
    ax2.set_title(f"Lower-median half (t ≤ {thickness_cut:.2f} Å)", fontsize=fonts["title"], pad=3.0)
    _set_labels(ax2, "Principal-axis thickness (Å; symlog)", "Permanent dipole moment, μ (D; log)", fonts)
    _style(ax2, fonts)
    _point_labels(ax2, low, "thickness_A", "mu_D", fonts, width, max_radius_pt=62)
    rho, p_value = spearmanr(df.thickness_A, df.mu_D)
    fig.suptitle(f"ρ = {rho:.3f}; p = {p_value:.2e}", fontsize=fonts["title"] + 0.4, y=0.995)
    fig.tight_layout(rect=(0, 0, 1, 0.965), w_pad=1.0, pad=0.45)
    paths.append(_save(fig, out, stem))

    # Figure 5: static versus 1064 nm SHG.
    stem = "dynamic_static_vs_1064"
    fig, ax, width = _new_figure(stem)
    fonts = _font_profile(width)
    _scatter(ax, df, "beta_static_au", "beta_SHG_1064_au", fonts, width)
    ax.set_xscale("log")
    ax.set_yscale("log")
    rho, p_value = spearmanr(df.beta_static_au, df.beta_SHG_1064_au)
    ax.set_title(f"ρ = {rho:.3f}; p = {p_value:.1e}", fontsize=fonts["title"], pad=3.0)
    _set_labels(ax, "Static βtot (a.u.; log)", "βSHG,1064 (a.u.; log)", fonts)
    _style(ax, fonts)
    _point_labels(ax, df, "beta_static_au", "beta_SHG_1064_au", fonts, width)
    fig.tight_layout(pad=0.35)
    paths.append(_save(fig, out, stem))

    # Hyper-Rayleigh figures: ranking by response measure, tensor character, and the
    # frequency enhancement of both measures.
    paths.append(_rank_comparison(df, out))
    paths.append(_amplitude_versus_depolarization(df, out))
    paths.append(_frequency_enhancement(df, out))
    paths.append(_functional_comparison(df, out))

    return paths
