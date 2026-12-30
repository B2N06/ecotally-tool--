"""Publication-grade SVG plots for coverage-based rarefaction and extrapolation."""

from __future__ import annotations

from html import escape

_PALETTE = (
    "#2F6B8A",
    "#A66C18",
    "#747D2C",
    "#B65C6A",
    "#D47A2A",
    "#4E79A7",
    "#59A14F",
    "#9C755F",
)


def render_rarefaction_svg(
    report: dict[str, list[dict[str, object]]],
) -> str:
    """Render side-by-side size-based and coverage-based Hill q=0 R/E curves."""

    curves = report.get("coverage_curves", [])
    if not curves:
        raise ValueError(
            "rarefaction SVG requires coverage_curves rows from coverage standardization"
        )
    by_site: dict[str, list[dict[str, object]]] = {}
    for row in curves:
        by_site.setdefault(str(row["site"]), []).append(row)
    sites = sorted(by_site)
    for site in sites:
        by_site[site].sort(key=lambda item: float(item["sample_size"]))

    width = 960
    legend_rows = len(sites)
    height = max(460, 120 + legend_rows * 24 + 80)
    panel_top = 86
    panel_bottom = height - 76
    panel_height = panel_bottom - panel_top
    left_p1, right_p1 = 76, 404
    left_p2, right_p2 = 474, 782
    legend_x = 804

    max_n = max(float(row["sample_size"]) for row in curves) or 1.0
    max_s = max(float(row["hill_q0"]) for row in curves) * 1.12 or 1.0
    min_cov = min(float(row["coverage"]) for row in curves)
    cov_lo = max(0.0, min(0.85, min_cov - 0.05))
    cov_hi = 1.0

    def map_x1(val: float) -> float:
        return left_p1 + (val / max_n) * (right_p1 - left_p1)

    def map_x2(val: float) -> float:
        span = max(cov_hi - cov_lo, 1e-6)
        return left_p2 + ((val - cov_lo) / span) * (right_p2 - left_p2)

    def map_y(val: float) -> float:
        return panel_bottom - (val / max_s) * panel_height

    parts = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        (
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" '
            f'height="{height}" viewBox="0 0 {width} {height}" role="img" '
            'aria-labelledby="title desc">'
        ),
        '<title id="title">Coverage-based rarefaction and extrapolation</title>',
        (
            '<desc id="desc">Size-based and coverage-based rarefaction (solid) '
            'and extrapolation (dashed) curves for Hill diversity q=0 (species '
            'richness), with solid dots marking observed reference samples.</desc>'
        ),
        f'<rect width="{width}" height="{height}" fill="#FFFFFF"/>',
        (
            '<text x="76" y="38" fill="#1F2933" font-family="Segoe UI, sans-serif" '
            'font-size="20" font-weight="700">'
            'Rarefaction and extrapolation (Hill q = 0)</text>'
        ),
        (
            '<text x="76" y="60" fill="#5B6670" font-family="Segoe UI, sans-serif" '
            'font-size="12">Solid line: interpolation · Dashed line: '
            'extrapolation (up to 2× reference size) · Dot: observed sample</text>'
        ),
    ]

    # Panel frames, gridlines, and axis labels
    for title, x_left, x_right, x_label, ticks, mapper in (
        (
            "Sample-size-based (individuals)",
            left_p1,
            right_p1,
            "Sample size (m)",
            [max_n * i / 4 for i in range(5)],
            map_x1,
        ),
        (
            "Coverage-based (Chao–Jost)",
            left_p2,
            right_p2,
            "Sample coverage",
            [cov_lo + (cov_hi - cov_lo) * i / 4 for i in range(5)],
            map_x2,
        ),
    ):
        parts.append(
            f'<text x="{(x_left + x_right) / 2:.1f}" y="{panel_top - 10}" '
            'text-anchor="middle" fill="#263238" font-family="Segoe UI, sans-serif" '
            f'font-size="13" font-weight="600">{escape(title)}</text>'
        )
        for tick in ticks:
            tx = mapper(tick)
            parts.append(
                f'<line x1="{tx:.2f}" y1="{panel_top}" x2="{tx:.2f}" '
                f'y2="{panel_bottom}" stroke="#E5E7EB" stroke-width="1"/>'
            )
            label = f"{tick:.2f}" if x_left == left_p2 else f"{tick:.0f}"
            parts.append(
                f'<text x="{tx:.2f}" y="{panel_bottom + 18}" text-anchor="middle" '
                'fill="#5B6670" font-family="Consolas, monospace" font-size="10">'
                f"{label}</text>"
            )
        for j in range(5):
            yv = max_s * j / 4
            ty = map_y(yv)
            parts.append(
                f'<line x1="{x_left}" y1="{ty:.2f}" x2="{x_right}" y2="{ty:.2f}" '
                'stroke="#E5E7EB" stroke-width="1"/>'
            )
            if x_left == left_p1:
                parts.append(
                    f'<text x="{x_left - 10}" y="{ty + 4:.2f}" text-anchor="end" '
                    'fill="#5B6670" font-family="Consolas, monospace" font-size="10">'
                    f"{yv:.1f}</text>"
                )
        parts.append(
            f'<rect x="{x_left}" y="{panel_top}" width="{x_right - x_left}" '
            f'height="{panel_height}" fill="none" stroke="#263238" stroke-width="1.2"/>'
        )
        parts.append(
            f'<text x="{(x_left + x_right) / 2:.1f}" y="{panel_bottom + 40}" '
            'text-anchor="middle" fill="#263238" font-family="Segoe UI, sans-serif" '
            f'font-size="12">{escape(x_label)}</text>'
        )

    parts.append(
        f'<text x="22" y="{(panel_top + panel_bottom) / 2:.1f}" text-anchor="middle" '
        f'transform="rotate(-90 22 {(panel_top + panel_bottom) / 2:.1f})" '
        'fill="#263238" font-family="Segoe UI, sans-serif" font-size="12">'
        "Species richness (Hill q = 0)</text>"
    )

    # Target base-coverage vertical reference line on panel 2
    coverage_rows = report.get("coverage_hill", [])
    if coverage_rows and coverage_rows[0].get("target_coverage"):
        target_cov = float(coverage_rows[0]["target_coverage"])
        if cov_lo <= target_cov <= cov_hi:
            tx = map_x2(target_cov)
            parts.append(
                f'<line x1="{tx:.2f}" y1="{panel_top}" x2="{tx:.2f}" '
                f'y2="{panel_bottom}" stroke="#137A3D" stroke-width="1.3" '
                'stroke-dasharray="4,3"/>'
            )

    for index, site in enumerate(sites):
        color = _PALETTE[index % len(_PALETTE)]
        site_rows = by_site[site]
        interp = [
            r for r in site_rows if r.get("method") in {"interpolated", "observed"}
        ]
        extrap = [
            r for r in site_rows if r.get("method") in {"observed", "extrapolated"}
        ]
        obs = [r for r in site_rows if r.get("method") == "observed"]
        for mapper in (map_x1, map_x2):
            key = "sample_size" if mapper is map_x1 else "coverage"
            if len(interp) >= 2:
                pts = " ".join(
                    f"{mapper(float(r[key])):.2f},{map_y(float(r['hill_q0'])):.2f}"
                    for r in interp
                )
                parts.append(
                    f'<polyline points="{pts}" fill="none" stroke="{color}" '
                    'stroke-width="2.0"/>'
                )
            if len(extrap) >= 2:
                pts = " ".join(
                    f"{mapper(float(r[key])):.2f},{map_y(float(r['hill_q0'])):.2f}"
                    for r in extrap
                )
                parts.append(
                    f'<polyline points="{pts}" fill="none" stroke="{color}" '
                    'stroke-width="2.0" stroke-dasharray="5,4"/>'
                )
            for r in obs:
                parts.append(
                    f'<circle cx="{mapper(float(r[key])):.2f}" '
                    f'cy="{map_y(float(r["hill_q0"])):.2f}" r="4.2" '
                    f'fill="{color}" stroke="#FFFFFF" stroke-width="1.2"/>'
                )

    parts.append(
        f'<text x="{legend_x}" y="{panel_top + 6}" fill="#263238" '
        'font-family="Segoe UI, sans-serif" font-size="12" font-weight="700">'
        "Sites</text>"
    )
    for index, site in enumerate(sites):
        color = _PALETTE[index % len(_PALETTE)]
        ly = panel_top + 28 + index * 22
        parts.append(
            f'<line x1="{legend_x}" y1="{ly - 4}" x2="{legend_x + 18}" y2="{ly - 4}" '
            f'stroke="{color}" stroke-width="2.4"/>'
        )
        parts.append(
            f'<text x="{legend_x + 24}" y="{ly}" fill="#263238" '
            'font-family="Segoe UI, sans-serif" font-size="11">'
            f"{escape(site)}</text>"
        )

    parts.extend(
        (
            f'<text x="76" y="{height - 12}" fill="#5B6670" '
            'font-family="Segoe UI, sans-serif" font-size="10">'
            "Chao &amp; Jost (2012) / Chao et al. (2014) unified R/E · "
            "Generated by EcoTally</text>",
            "</svg>",
        )
    )
    return "\n".join(parts) + "\n"
