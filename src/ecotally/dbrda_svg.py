"""Publication-grade SVG triplot/biplot for distance-based RDA (db-RDA)."""

from __future__ import annotations

from html import escape
from math import hypot, isfinite

from .beta import dissimilarity_label
from .ordination_svg import _PALETTE, _SHAPES, _point


def render_dbrda_svg(report: dict[str, list[dict[str, object]]]) -> str:
    """Render an accessible, equal-scaled SVG biplot of db-RDA results."""

    summary_rows = report.get("dbrda") or []
    site_rows = report.get("dbrda_sites") or []
    if not summary_rows or len(site_rows) < 2:
        raise ValueError("db-RDA SVG requires db-RDA summary and at least two site scores")
    summary = summary_rows[0]
    axes = report.get("dbrda_axes") or []
    biplot_rows = report.get("dbrda_biplot") or []

    # Determine x and y axis column names (dbrda1 + dbrda2, or dbrda1 + mds1 for 1 predictor).
    x_key = "dbrda1"
    y_key = "dbrda2" if "dbrda2" in site_rows[0] else ("mds1" if "mds1" in site_rows[0] else "")
    x_label_base = "db-RDA 1"
    y_label_base = "db-RDA 2" if y_key == "dbrda2" else ("MDS 1 (unconstrained)" if y_key == "mds1" else "Axis 2")

    axis_props = {str(a["axis"]): float(a.get("proportion_of_total", 0.0)) for a in axes}
    x_prop = axis_props.get(x_key, 0.0)
    y_prop = axis_props.get(y_key, 0.0)

    xs = [float(r[x_key]) for r in site_rows]
    ys = [float(r[y_key]) if y_key and y_key in r else 0.0 for r in site_rows]

    group_by = str(site_rows[0].get("group_by", "") or "")
    groups = sorted({str(r.get("group", "") or "") for r in site_rows})
    if groups == [""]:
        groups = []
    styles = {
        g: (_PALETTE[i % len(_PALETTE)], _SHAPES[(i // len(_PALETTE)) % len(_SHAPES)])
        for i, g in enumerate(groups)
    }

    vectors: list[tuple[str, float, float]] = []
    for row in biplot_rows:
        vx = float(row.get(x_key, 0.0) or 0.0)
        vy = float(row.get(y_key, 0.0) or 0.0) if y_key == "dbrda2" else 0.0
        if isfinite(vx) and isfinite(vy) and hypot(vx, vy) > 1e-12:
            vectors.append((str(row["environment_field"]), vx, vy))

    width = 900
    left, right, top, bottom = 96, 220, 114, 102
    legend_rows = len(groups) + (len(vectors) + 2 if vectors else 0)
    height = max(640, top + 28 + legend_rows * 28 + 48)
    plot_width = width - left - right
    plot_height = height - top - bottom

    x_center = (min(xs) + max(xs)) / 2
    y_center = (min(ys) + max(ys)) / 2
    x_span = max(xs) - min(xs)
    y_span = max(ys) - min(ys)
    base_span = max(x_span, y_span, 1e-9)
    x_span = max(x_span, base_span * 0.16)
    y_span = max(y_span, base_span * 0.16)
    scale = min(plot_width / (x_span * 1.24), plot_height / (y_span * 1.24))
    vis_x = plot_width / scale
    vis_y = plot_height / scale
    x_min, x_max = x_center - vis_x / 2, x_center + vis_x / 2
    y_min, y_max = y_center - vis_y / 2, y_center + vis_y / 2

    def px(val: float) -> float:
        return left + (val - x_min) * scale

    def py(val: float) -> float:
        return top + plot_height - (val - y_min) * scale

    raw_metric = str(summary.get("metric", "bray_curtis"))
    try:
        metric_label = dissimilarity_label(raw_metric)
    except ValueError:
        metric_label = raw_metric
    r2 = float(summary.get("r_squared", 0.0))
    adj_r2 = float(summary.get("adjusted_r_squared", 0.0))
    pseudo_f = float(summary.get("pseudo_f", 0.0))
    p_val = float(summary.get("p_value", 1.0))

    parts = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        (
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
            f'viewBox="0 0 {width} {height}" role="img" aria-labelledby="title desc">'
        ),
        f'<title id="title">{escape(metric_label)} distance-based RDA</title>',
        (
            f'<desc id="desc">Constrained ordination biplot of {len(site_rows)} sites '
            f'with environmental predictors (R² = {r2:.3f}, adjusted R² = {adj_r2:.3f}, '
            f'pseudo-F = {pseudo_f:.3g}, p = {p_val:.4g}).</desc>'
        ),
        f'<rect width="{width}" height="{height}" fill="#FFFFFF"/>',
        (
            '<defs><marker id="dbrda-arrow" viewBox="0 0 10 10" refX="8" refY="5" '
            'markerWidth="7" markerHeight="7" orient="auto-start-reverse">'
            '<path d="M 0 1 L 10 5 L 0 9 z" fill="#8C2D19"/></marker></defs>'
        ),
        (
            f'<text x="96" y="42" fill="#1F2933" font-family="Segoe UI, sans-serif" '
            f'font-size="22" font-weight="700">{escape(metric_label)} distance-based RDA (db-RDA)</text>'
        ),
        (
            f'<text x="96" y="68" fill="#5B6670" font-family="Segoe UI, sans-serif" '
            f'font-size="13">{len(site_rows)} sites · R² = {r2 * 100:.1f}% '
            f'(adjusted R² = {adj_r2 * 100:.1f}%) · pseudo-F = {pseudo_f:.3g} · '
            f'p = {p_val:.4g}</text>'
        ),
    ]

    for i in range(6):
        xv = x_min + (x_max - x_min) * i / 5
        yv = y_min + (y_max - y_min) * i / 5
        gx, gy = px(xv), py(yv)
        parts.extend(
            (
                f'<line x1="{gx:.2f}" y1="{top}" x2="{gx:.2f}" y2="{top + plot_height}" stroke="#E5E7EB" stroke-width="1"/>',
                f'<text x="{gx:.2f}" y="{top + plot_height + 22}" text-anchor="middle" fill="#5B6670" font-family="Consolas, monospace" font-size="11">{xv:.3g}</text>',
                f'<line x1="{left}" y1="{gy:.2f}" x2="{left + plot_width}" y2="{gy:.2f}" stroke="#E5E7EB" stroke-width="1"/>',
                f'<text x="{left - 12}" y="{gy + 4:.2f}" text-anchor="end" fill="#5B6670" font-family="Consolas, monospace" font-size="11">{yv:.3g}</text>',
            )
        )

    if x_min <= 0 <= x_max:
        xz = px(0.0)
        parts.append(
            f'<line x1="{xz:.2f}" y1="{top}" x2="{xz:.2f}" y2="{top + plot_height}" stroke="#AEB6BD" stroke-width="1.1" stroke-dasharray="4,3"/>'
        )
    if y_min <= 0 <= y_max:
        yz = py(0.0)
        parts.append(
            f'<line x1="{left}" y1="{yz:.2f}" x2="{left + plot_width}" y2="{yz:.2f}" stroke="#AEB6BD" stroke-width="1.1" stroke-dasharray="4,3"/>'
        )

    parts.extend(
        (
            f'<rect x="{left}" y="{top}" width="{plot_width}" height="{plot_height}" fill="none" stroke="#263238" stroke-width="1.3"/>',
            f'<text x="{left + plot_width / 2:.2f}" y="{height - 44}" text-anchor="middle" fill="#263238" font-family="Segoe UI, sans-serif" font-size="13">{x_label_base} ({x_prop * 100:.1f}%)</text>',
            f'<text x="24" y="{top + plot_height / 2:.2f}" text-anchor="middle" transform="rotate(-90 24 {top + plot_height / 2:.2f})" fill="#263238" font-family="Segoe UI, sans-serif" font-size="13">{y_label_base} ({y_prop * 100:.1f}%)</text>',
        )
    )

    right_edge = left + plot_width - 80
    label_points = len(site_rows) <= 20
    for idx, row in enumerate(site_rows):
        g = str(row.get("group", "") or "")
        color, shape = styles.get(g, (_PALETTE[0], _SHAPES[0]))
        x = px(xs[idx])
        y = py(ys[idx])
        parts.append(_point(x=x, y=y, color=color, shape=shape))
        if label_points:
            anchor = "end" if x > right_edge else "start"
            lx = x - 8 if anchor == "end" else x + 8
            ly = y + (-9 if idx % 2 == 0 else 16)
            parts.append(
                f'<text x="{lx:.2f}" y="{ly:.2f}" text-anchor="{anchor}" '
                'fill="#263238" font-family="Segoe UI, sans-serif" font-size="11">'
                f'{escape(str(row["site"]))}</text>'
            )

    if vectors:
        if x_min < 0 < x_max and y_min < 0 < y_max:
            ox, oy = px(0.0), py(0.0)
            rad = min(x_max, -x_min, y_max, -y_min) * 0.78
        else:
            ox, oy = px(x_center), py(y_center)
            rad = min(vis_x, vis_y) * 0.36
        max_len = max(hypot(vx, vy) for _, vx, vy in vectors)
        arrow_scale = rad / max_len if max_len > 0 else 0.0
        for field, vx, vy in vectors:
            tx = ox + vx * arrow_scale * scale
            ty = oy - vy * arrow_scale * scale
            parts.append(
                f'<line x1="{ox:.2f}" y1="{oy:.2f}" x2="{tx:.2f}" y2="{ty:.2f}" '
                'stroke="#8C2D19" stroke-width="2.2" marker-end="url(#dbrda-arrow)"/>'
            )
            anchor = "end" if tx > right_edge else "start"
            lx = tx - 8 if anchor == "end" else tx + 8
            ly = ty - 6 if ty <= oy else ty + 14
            parts.append(
                f'<text x="{lx:.2f}" y="{ly:.2f}" text-anchor="{anchor}" fill="#8C2D19" '
                'font-family="Segoe UI, sans-serif" font-size="11" font-weight="600">'
                f"{escape(field)}</text>"
            )

    legend_x = left + plot_width + 28
    legend_y = top
    if groups:
        parts.append(
            f'<text x="{legend_x}" y="{legend_y}" fill="#263238" font-family="Segoe UI, sans-serif" font-size="13" font-weight="700">{escape(group_by or "Group")}</text>'
        )
        for i, g in enumerate(groups):
            y = legend_y + 26 + i * 26
            color, shape = styles[g]
            parts.append(_point(x=legend_x + 6, y=y - 4, color=color, shape=shape))
            parts.append(
                f'<text x="{legend_x + 20}" y="{y}" fill="#263238" font-family="Segoe UI, sans-serif" font-size="12">{escape(g)}</text>'
            )
        legend_y += 26 + len(groups) * 26 + 18
    if vectors:
        parts.append(
            f'<text x="{legend_x}" y="{legend_y}" fill="#8C2D19" font-family="Segoe UI, sans-serif" font-size="13" font-weight="700">Constraints</text>'
        )
        for i, (field, _vx, _vy) in enumerate(vectors):
            y = legend_y + 24 + i * 22
            parts.append(
                f'<text x="{legend_x}" y="{y}" fill="#5B6670" font-family="Segoe UI, sans-serif" font-size="11">{escape(field)}</text>'
            )

    corr_name = str(summary.get("correction", "none") or "none")
    corr_note = f" · {corr_name.capitalize()} correction" if corr_name != "none" else ""
    parts.extend(
        (
            f'<text x="96" y="{height - 12}" fill="#5B6670" font-family="Segoe UI, sans-serif" font-size="11">'
            f'Legendre &amp; Anderson (1999) db-RDA · {escape(metric_label)}{corr_note} · '
            'Generated by EcoTally</text>',
            "</svg>",
        )
    )
    return "\n".join(parts) + "\n"
