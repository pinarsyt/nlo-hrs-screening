# SPDX-License-Identifier: GPL-3.0-only
"""Point-label placement for scatter figures."""
from __future__ import annotations

import numpy as np
from matplotlib.font_manager import FontProperties


def label_points(
    ax,
    data,
    xcol: str,
    ycol: str,
    label_col: str = "Molecule",
    label_mask=None,
    fontsize: float = 7.8,
    max_radius_pt: float = 90,
    arrow: bool = True,
):
    """Place labels using a deterministic greedy search in display coordinates.

    All scatter markers can retain the same size; labels are moved rather than
    encoding a third variable by marker area. The algorithm searches multiple
    radial rings and angles, heavily penalizing overlap with existing labels,
    points, and the plot boundary.
    """
    if label_mask is not None:
        data = data.loc[label_mask].copy()
    if data.empty:
        return []
    fig = ax.figure
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    dpi = fig.dpi
    axbox = ax.get_window_extent(renderer)
    pts = ax.transData.transform(np.column_stack([data[xcol].to_numpy(), data[ycol].to_numpy()]))
    if len(pts) > 1:
        dmat = np.sqrt(((pts[:, None, :] - pts[None, :, :]) ** 2).sum(axis=2))
        np.fill_diagonal(dmat, np.inf)
        density = (1 / (np.sort(dmat, axis=1)[:, : min(7, len(pts) - 1)] + 4)).sum(axis=1)
        order = np.argsort(-density)
    else:
        order = np.arange(len(pts))
    placed = []
    chosen = {}
    radii = np.linspace(8, max_radius_pt, 12)
    angles = np.deg2rad(np.arange(0, 360, 15))
    marker_r = 6.5 * dpi / 72
    point_boxes = [(p[0] - marker_r, p[1] - marker_r, p[0] + marker_r, p[1] + marker_r) for p in pts]

    def overlap_area(a, b):
        ox = min(a[2], b[2]) - max(a[0], b[0])
        oy = min(a[3], b[3]) - max(a[1], b[1])
        return max(0, ox) * max(0, oy)

    for ii in order:
        label = str(data.iloc[ii][label_col])
        w, h, _ = renderer.get_text_width_height_descent(label, FontProperties(size=fontsize), ismath=False)
        w += 6
        h += 5
        p = pts[ii]
        best = None
        for rad in radii:
            for ang in angles:
                off_pt = np.array([rad * np.cos(ang), rad * np.sin(ang)])
                c = p + off_pt * dpi / 72
                box = (c[0] - w / 2, c[1] - h / 2, c[0] + w / 2, c[1] + h / 2)
                outside = (
                    max(0, axbox.x0 + 2 - box[0]) + max(0, box[2] - (axbox.x1 - 2))
                    + max(0, axbox.y0 + 2 - box[1]) + max(0, box[3] - (axbox.y1 - 2))
                )
                ov_lab = sum(overlap_area(box, b) for b in placed)
                ov_pts = sum(overlap_area(box, b) for k, b in enumerate(point_boxes) if k != ii)
                score = outside * 1e9 + ov_lab * 1e7 + ov_pts * 2e4 + rad
                if best is None or score < best[0]:
                    best = (score, off_pt, box)
        assert best is not None
        chosen[ii] = best[1]
        placed.append(best[2])

    annotations = []
    for ii in range(len(data)):
        row = data.iloc[ii]
        dx, dy = chosen[ii]
        ann = ax.annotate(
            str(row[label_col]),
            xy=(row[xcol], row[ycol]),
            xytext=(dx, dy),
            textcoords="offset points",
            ha="center",
            va="center",
            fontsize=fontsize,
            color="black",
            zorder=6,
            bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.84),
            arrowprops=(dict(arrowstyle="-", color="0.35", lw=0.35, alpha=0.7, shrinkA=1.5, shrinkB=2.0) if arrow else None),
        )
        annotations.append(ann)
    return annotations
