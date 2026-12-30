"""Accessible, editable SVG scatter plot for PCoA site scores."""

from __future__ import annotations

from html import escape
from math import hypot, isfinite

from .beta import dissimilarity_label

_PALETTE = ("#2F6B8A", "#A66C18", "#747D2C", "#B65C6A", "#D47A2A")
_SHAPES = ("circle", "square", "triangle", "diamond", "cross")


def _number(value: float) -> str:
    return f"{value:.4g}"


def _point(
    *,
    x: float,
    y: float,
    color: str,
    shape: str,
) -> str:
    if shape == "square":
        return (
            f'<rect x="{x - 5:.2f}" y="{y - 5:.2f}" width="10" height="10" '
            f'fill="{color}" stroke="#263238" stroke-width="1"/>'
        )
    if shape == "triangle":
        points = f"{x:.2f},{y - 6:.2f} {x - 6:.2f},{y + 5:.2f} {x + 6:.2f},{y + 5:.2f}"
        return (
            f'<polygon points="{points}" fill="{color}" '
            'stroke="#263238" stroke-width="1"/>'
        )
    if shape == "diamond":
        points = f"{x:.2f},{y - 6:.2f} {x - 6:.2f},{y:.2f} {x:.2f},{y + 6:.2f} {x + 6:.2f},{y:.2f}"
        return (
            f'<polygon points="{points}" fill="{color}" '
            'stroke="#263238" stroke-width="1"/>'
        )
    if shape == "cross":
        return (
            f'<path d="M {x - 5:.2f} {y - 5:.2f} L {x + 5:.2f} {y + 5:.2f} '
            f'M {x + 5:.2f} {y - 5:.2f} L {x - 5:.2f} {y + 5:.2f}" '
            f'stroke="{color}" stroke-width="3" stroke-linecap="round"/>'
        )
    return (
        f'<circle cx="{x:.2f}" cy="{y:.2f}" r="5" fill="{color}" '
        'stroke="#263238" stroke-width="1"/>'
    )


def render_ordination_svg(
    report: dict[str, list[dict[str, object]]],
) -> str:
    """Render a Bray-Curtis PCoA scatter plot with equal coordinate scaling."""

    rows = [
        row
        for row in report.get("ordination", [])
        if "pcoa1" in row
        and isfinite(float(row["pcoa1"]))
        and isfinite(float(row.get("pcoa2", 0.0)))
    ]
    if len(rows) < 2:
        raise ValueError("ordination SVG requires at least two site scores")

    axes = report.get("ordination_axes", [])
    first_proportion = (
        float(axes[0].get("proportion_explained", 0.0)) if axes else 0.0
    )
    second_proportion = (
        float(axes[1].get("proportion_explained", 0.0))
        if len(axes) > 1
        else 0.0
    )
    diagnostics = (report.get("ordination_diagnostics") or [{}])[0]
    metric_name = str(diagnostics.get("metric", "bray_curtis") or "bray_curtis")
    correction_name = str(diagnostics.get("correction", "none") or "none")
    try:
        metric_label = dissimilarity_label(metric_name)
    except ValueError:
        metric_label = metric_name
    negative_ratio = float(diagnostics.get("negative_eigenvalue_ratio", 0.0))
    substantial_negative = bool(
        diagnostics.get("substantial_negative_eigenvalues", False)
    )
    xs = [float(row["pcoa1"]) for row in rows]
    ys = [float(row.get("pcoa2", 0.0)) for row in rows]

    group_by = str(rows[0].get("group_by", "") or "")
    groups = sorted({str(row.get("group", "") or "") for row in rows})
    if groups == [""]:
        groups = []
    styles = {
        group: (
            _PALETTE[index % len(_PALETTE)],
            _SHAPES[(index // len(_PALETTE)) % len(_SHAPES)],
        )
        for index, group in enumerate(groups)
    }

    vectors: list[tuple[str, float, float, float, bool]] = []
    for row in report.get("envfit", []):
        if row.get("status") != "ok":
            continue
        raw_x = row.get("pcoa1_arrow", "")
        raw_y = row.get("pcoa2_arrow", "")
        raw_r2 = row.get("r_squared", "")
        if raw_x == "" or raw_y == "" or raw_r2 == "":
            continue
        ax, ay, r2 = float(raw_x), float(raw_y), float(raw_r2)
        if not (isfinite(ax) and isfinite(ay) and isfinite(r2)):
            continue
        if hypot(ax, ay) <= 1e-12:
            continue
        vectors.append(
            (
                str(row.get("environment_field", "env")),
                ax,
                ay,
                r2,
                bool(row.get("significant_adjusted", False)),
            )
        )

    width = 900
    left, right, top, bottom = 94, 218, 132 if substantial_negative else 112, 104
    legend_rows = len(groups) + (len(vectors) + 2 if vectors else 0)
    legend_bottom = top + 28 + legend_rows * 28 + 48 if legend_rows else 0
    height = max(640, legend_bottom)
    plot_width = width - left - right
    plot_height = height - top - bottom
    x_center = (min(xs) + max(xs)) / 2
    y_center = (min(ys) + max(ys)) / 2
    x_span = max(xs) - min(xs)
    y_span = max(ys) - min(ys)
    base_span = max(x_span, y_span, 1e-9)
    x_span = max(x_span, base_span * 0.12)
    y_span = max(y_span, base_span * 0.12)
    scale = min(plot_width / (x_span * 1.2), plot_height / (y_span * 1.2))
    visible_x_span = plot_width / scale
    visible_y_span = plot_height / scale
    x_min, x_max = x_center - visible_x_span / 2, x_center + visible_x_span / 2
    y_min, y_max = y_center - visible_y_span / 2, y_center + visible_y_span / 2

    def project_x(value: float) -> float:
        return left + (value - x_min) * scale

    def project_y(value: float) -> float:
        return top + plot_height - (value - y_min) * scale

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}" role="img" aria-labelledby="title description">',
        f'<title id="title">{escape(metric_label)} principal coordinates</title>',
        (
            '<desc id="description">Scatter plot of site scores on the first two '
            'principal coordinate axes. Distances between points summarize '
            f'{escape(metric_label)} dissimilarity.</desc>'
        ),
        f'<rect width="{width}" height="{height}" fill="#FFFFFF"/>',
    ]
    if vectors:
        parts.append(
            '<defs><marker id="envfit-arrow" viewBox="0 0 10 10" refX="8" refY="5" '
            'markerWidth="7" markerHeight="7" orient="auto-start-reverse">'
            '<path d="M 0 1 L 10 5 L 0 9 z" fill="#8C2D19"/></marker></defs>'
        )
    parts.extend(
        (
            (
                '<text x="94" y="42" fill="#1F2933" font-family="Segoe UI, sans-serif" '
                f'font-size="23" font-weight="700">{escape(metric_label)} principal coordinates</text>'
            ),
            (
                f'<text x="94" y="70" fill="#5B6670" font-family="Segoe UI, sans-serif" '
                f'font-size="13">{len(rows)} sites · first two axes explain '
                f'{(first_proportion + second_proportion) * 100:.1f}% of positive inertia</text>'
            ),
        )
    )
    if substantial_negative:
        parts.append(
            '<text x="94" y="96" fill="#A66C18" '
            'font-family="Segoe UI, sans-serif" font-size="12">'
            f'Caution: negative eigenvalue ratio {negative_ratio * 100:.1f}%; '
            'inspect ordination diagnostics.</text>'
        )

    for index in range(6):
        x_value = x_min + (x_max - x_min) * index / 5
        x = project_x(x_value)
        y_value = y_min + (y_max - y_min) * index / 5
        y = project_y(y_value)
        parts.extend(
            (
                f'<line x1="{x:.2f}" y1="{top}" x2="{x:.2f}" y2="{top + plot_height}" '
                'stroke="#E5E7EB" stroke-width="1"/>',
                f'<text x="{x:.2f}" y="{top + plot_height + 24}" text-anchor="middle" '
                'fill="#5B6670" font-family="Consolas, monospace" font-size="11">'
                f'{escape(_number(x_value))}</text>',
                f'<line x1="{left}" y1="{y:.2f}" x2="{left + plot_width}" y2="{y:.2f}" '
                'stroke="#E5E7EB" stroke-width="1"/>',
                f'<text x="{left - 12}" y="{y + 4:.2f}" text-anchor="end" '
                'fill="#5B6670" font-family="Consolas, monospace" font-size="11">'
                f'{escape(_number(y_value))}</text>',
            )
        )

    if x_min <= 0 <= x_max:
        x_zero = project_x(0)
        parts.append(
            f'<line x1="{x_zero:.2f}" y1="{top}" x2="{x_zero:.2f}" '
            f'y2="{top + plot_height}" stroke="#AEB6BD" stroke-width="1.2"/>'
        )
    if y_min <= 0 <= y_max:
        y_zero = project_y(0)
        parts.append(
            f'<line x1="{left}" y1="{y_zero:.2f}" x2="{left + plot_width}" '
            f'y2="{y_zero:.2f}" stroke="#AEB6BD" stroke-width="1.2"/>'
        )
    parts.extend(
        (
            f'<line x1="{left}" y1="{top + plot_height}" x2="{left + plot_width}" '
            f'y2="{top + plot_height}" stroke="#263238" stroke-width="1.4"/>',
            f'<line x1="{left}" y1="{top}" x2="{left}" y2="{top + plot_height}" '
            'stroke="#263238" stroke-width="1.4"/>',
            f'<text x="{left + plot_width / 2:.2f}" y="{height - 45}" text-anchor="middle" '
            'fill="#263238" font-family="Segoe UI, sans-serif" font-size="13">'
            f'PCoA 1 ({first_proportion * 100:.1f}%)</text>',
            f'<text x="24" y="{top + plot_height / 2:.2f}" text-anchor="middle" '
            'transform="rotate(-90 24 '
            f'{top + plot_height / 2:.2f})" fill="#263238" '
            'font-family="Segoe UI, sans-serif" font-size="13">'
            f'PCoA 2 ({second_proportion * 100:.1f}%)</text>',
        )
    )

    label_points = len(rows) <= 20
    right_edge = left + plot_width - 80
    for index, row in enumerate(rows):
        group = str(row.get("group", "") or "")
        color, shape = styles.get(group, (_PALETTE[0], _SHAPES[0]))
        x = project_x(float(row["pcoa1"]))
        y = project_y(float(row.get("pcoa2", 0.0)))
        parts.append(_point(x=x, y=y, color=color, shape=shape))
        if label_points:
            offset_y = -9 if index % 2 == 0 else 17
            if x > right_edge:
                label_x = x - 8
                anchor = "end"
            else:
                label_x = x + 8
                anchor = "start"
            parts.append(
                f'<text x="{label_x:.2f}" y="{y + offset_y:.2f}" '
                f'text-anchor="{anchor}" fill="#263238" '
                'font-family="Segoe UI, sans-serif" font-size="11">'
                f'{escape(str(row["site"]))}</text>'
            )

    if vectors:
        origin_x = project_x(0.0)
        origin_y = project_y(0.0)
        if x_min < 0 < x_max and y_min < 0 < y_max:
            data_radius = min(x_max, -x_min, y_max, -y_min) * 0.78
        else:
            origin_x = project_x(x_center)
            origin_y = project_y(y_center)
            data_radius = min(visible_x_span, visible_y_span) * 0.36
        max_arrow = max(hypot(ax, ay) for _, ax, ay, _, _ in vectors)
        arrow_scale = data_radius / max_arrow if max_arrow > 0 else 0.0
        for field, ax, ay, r2, significant in vectors:
            tip_x = origin_x + ax * arrow_scale * scale
            tip_y = origin_y - ay * arrow_scale * scale
            stroke_width = "2.4" if significant else "1.8"
            dash = "" if significant else ' stroke-dasharray="5,3"'
            parts.append(
                f'<line x1="{origin_x:.2f}" y1="{origin_y:.2f}" '
                f'x2="{tip_x:.2f}" y2="{tip_y:.2f}" stroke="#8C2D19" '
                f'stroke-width="{stroke_width}"{dash} '
                'marker-end="url(#envfit-arrow)"/>'
            )
            anchor = "end" if tip_x > right_edge else "start"
            label_x = tip_x - 8 if anchor == "end" else tip_x + 8
            label_y = tip_y - 6 if tip_y <= origin_y else tip_y + 14
            parts.append(
                f'<text x="{label_x:.2f}" y="{label_y:.2f}" '
                f'text-anchor="{anchor}" fill="#8C2D19" '
                'font-family="Segoe UI, sans-serif" font-size="11" font-weight="600">'
                f'{escape(field)} (R²={r2:.2f})</text>'
            )

    legend_y = top
    if groups:
        legend_x = left + plot_width + 30
        parts.append(
            f'<text x="{legend_x}" y="{legend_y}" fill="#263238" '
            'font-family="Segoe UI, sans-serif" font-size="13" font-weight="700">'
            f'{escape(group_by or "Group")}</text>'
        )
        for index, group in enumerate(groups):
            y = legend_y + 28 + index * 28
            color, shape = styles[group]
            parts.append(_point(x=legend_x + 6, y=y - 4, color=color, shape=shape))
            parts.append(
                f'<text x="{legend_x + 20}" y="{y}" fill="#263238" '
                'font-family="Segoe UI, sans-serif" font-size="12">'
                f'{escape(group)}</text>'
            )
        legend_y += 28 + len(groups) * 28 + 18

    if vectors:
        legend_x = left + plot_width + 30
        parts.append(
            f'<text x="{legend_x}" y="{legend_y}" fill="#8C2D19" '
            'font-family="Segoe UI, sans-serif" font-size="13" font-weight="700">'
            'Env. vectors</text>'
        )
        for index, (field, _ax, _ay, r2, significant) in enumerate(vectors):
            y = legend_y + 26 + index * 24
            marker = " *" if significant else ""
            parts.append(
                f'<text x="{legend_x}" y="{y}" fill="#5B6670" '
                'font-family="Segoe UI, sans-serif" font-size="11">'
                f'{escape(field)}: R²={r2:.2f}{marker}</text>'
            )

    vector_note = " · Vectors scaled by √R²" if vectors else ""
    correction_note = (
        f" · {correction_name.capitalize()} correction"
        if correction_name in {"lingoes", "cailliez"}
        else ""
    )
    parts.extend(
        (
            f'<text x="94" y="{height - 12}" fill="#5B6670" '
            'font-family="Segoe UI, sans-serif" font-size="11">'
            f'Metric: {escape(metric_label)} dissimilarity{correction_note} · Equal coordinate scaling{vector_note} · '
            'Generated by EcoTally</text>',
            "</svg>",
        )
    )
    return "\n".join(parts) + "\n"
