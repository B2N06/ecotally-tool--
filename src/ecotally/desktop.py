"""Native Windows desktop interface for EcoTally."""

from __future__ import annotations

import csv
import datetime
import math
import os
import sys
import tempfile
import threading
from pathlib import Path
from tkinter import (
    BOTH,
    END,
    LEFT,
    RIGHT,
    BooleanVar,
    Canvas,
    Frame,
    Label,
    StringVar,
    Text,
    Tk,
    X,
    Y,
    filedialog,
    messagebox,
    ttk,
)

from . import __version__
from .beta import dissimilarity_label, normalize_dissimilarity_metric
from .cli import analyze, render, render_methods, write_bundle
from .io import _detect_delimiter, read_communities_csv, read_site_metadata_csv
from .ordination import normalize_pcoa_correction

COLORS = {
    "background": "#EEF3EF",
    "sidebar": "#E7EEE8",
    "surface": "#FFFFFF",
    "surface_alt": "#F3F7F4",
    "surface_hover": "#DCE9DF",
    "surface_selected": "#DDF0E2",
    "line": "#C7D4C9",
    "line_strong": "#8EAA94",
    "muted": "#59685E",
    "text": "#1F2923",
    "green": "#137A3D",
    "green_hover": "#0F6933",
    "green_dark": "#0B5D2C",
    "green_soft": "#E6F1E9",
    "warning": "#A96216",
    "warning_soft": "#FDF4E7",
    "danger": "#B42318",
    "vector": "#8C2D19",
}

_PLOT_PALETTE = ("#2F6B8A", "#A66C18", "#747D2C", "#B65C6A", "#D47A2A")
_PLOT_SHAPES = ("circle", "square", "triangle", "diamond", "cross")

METRIC_CHOICES: tuple[tuple[str, str], ...] = (
    ("bray_curtis", "Bray–Curtis（丰度）"),
    ("jaccard", "Jaccard（出现/未出现）"),
    ("sorensen", "Sørensen（出现/未出现）"),
)

PERMDISP_CENTER_CHOICES: tuple[tuple[str, str], ...] = (
    ("centroid", "质心（默认）"),
    ("median", "空间中位数（抗离群点）"),
)

PCOA_CORRECTION_CHOICES: tuple[tuple[str, str], ...] = (
    ("none", "不校正"),
    ("lingoes", "Lingoes"),
    ("cailliez", "Cailliez"),
)


def bibtex_citation_text() -> str:
    """Return a ready-to-paste BibTeX software citation for EcoTally."""

    return (
        "@software{ecotally,\n"
        "  author       = {{EcoTally contributors}},\n"
        "  title        = {{EcoTally: Transparent, dependency-light community ecology analysis}},\n"
        f"  version      = {{{__version__}}},\n"
        "  year         = {2026},\n"
        "  license      = {MIT},\n"
        "  url          = {https://github.com/B2N06/ecotally-tool--}\n"
        "}\n"
    )

EXAMPLE_DATA = """site,species,abundance
forest-edge,Quercus mongolica,12
forest-edge,Betula platyphylla,8
forest-edge,Lespedeza bicolor,5
forest-core,Quercus mongolica,20
forest-core,Betula platyphylla,4
forest-core,Pinus tabuliformis,3
"""

RESEARCH_EXAMPLE_DATA = """site,species,abundance
wetland-1,Phragmites australis,28
wetland-1,Typha orientalis,18
wetland-1,Carex dispalata,12
wetland-1,Salix matsudana,3
meadow-1,Leymus chinensis,24
meadow-1,Carex dispalata,9
meadow-1,Artemisia sacrorum,14
meadow-1,Lespedeza bicolor,6
forest-1,Quercus mongolica,22
forest-1,Betula platyphylla,16
forest-1,Lespedeza bicolor,7
forest-1,Pinus tabuliformis,9
wetland-2,Phragmites australis,25
wetland-2,Typha orientalis,21
wetland-2,Carex dispalata,10
wetland-2,Salix matsudana,4
meadow-2,Leymus chinensis,21
meadow-2,Carex dispalata,11
meadow-2,Artemisia sacrorum,16
meadow-2,Lespedeza bicolor,8
forest-2,Quercus mongolica,26
forest-2,Betula platyphylla,14
forest-2,Lespedeza bicolor,5
forest-2,Pinus tabuliformis,11
wetland-3,Phragmites australis,31
wetland-3,Typha orientalis,16
wetland-3,Carex dispalata,13
wetland-3,Salix matsudana,2
meadow-3,Leymus chinensis,26
meadow-3,Carex dispalata,8
meadow-3,Artemisia sacrorum,13
meadow-3,Lespedeza bicolor,9
forest-3,Quercus mongolica,20
forest-3,Betula platyphylla,18
forest-3,Lespedeza bicolor,8
forest-3,Pinus tabuliformis,10
"""

RESEARCH_EXAMPLE_METADATA = """site,habitat,transect,elevation_m
wetland-1,wetland,T1,104
meadow-1,meadow,T1,132
forest-1,forest,T1,168
wetland-2,wetland,T2,101
meadow-2,meadow,T2,136
forest-2,forest,T2,172
wetland-3,wetland,T3,108
meadow-3,meadow,T3,129
forest-3,forest,T3,165
"""


def _enable_windows_dpi_awareness() -> None:
    """Request crisp text rendering on high-DPI Windows displays."""

    if sys.platform != "win32":
        return
    try:
        import ctypes

        ctypes.windll.shcore.SetProcessDpiAwareness(1)
    except Exception:
        try:
            import ctypes

            ctypes.windll.user32.SetProcessDPIAware()
        except Exception:
            pass


def preview_tabular_file(
    path: str | Path, limit: int = 10
) -> tuple[list[str], list[list[str]]]:
    """Return headers and a small text preview without interpreting the schema."""

    source = Path(path)
    with source.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.reader(handle, delimiter=_detect_delimiter(source))
        try:
            headers = next(reader)
        except StopIteration as exc:
            raise ValueError("文件是空的") from exc
        rows = [row for _, row in zip(range(limit), reader)]
    return headers, rows


def analysis_options(
    *,
    sampling: bool,
    uncertainty: bool,
    hill_profile: bool,
    traits_path: str | Path | None,
    metadata_path: str | Path | None = None,
    group_by: str | None = None,
    permutation_block: str | None = None,
    environment_field: str | None = None,
    metric: str = "bray_curtis",
    permdisp_center: str = "centroid",
    pcoa_correction: str = "none",
) -> dict[str, object]:
    """Map student-facing choices to stable analysis parameters."""

    normalized_metric = normalize_dissimilarity_metric(metric)
    normalized_center = permdisp_center.lower().strip()
    if normalized_center not in {"centroid", "median"}:
        raise ValueError("PERMDISP 中心必须为 centroid 或 median")
    normalized_correction = normalize_pcoa_correction(pcoa_correction)
    options: dict[str, object] = {
        "metric": normalized_metric,
        "bootstrap": 200 if uncertainty else 0,
        "rarefaction": 12 if sampling else 0,
        "coverage_standardization": bool(sampling),
        "hill_orders": [0.0, 0.5, 1.0, 2.0, 3.0] if hill_profile else [],
        "traits_path": Path(traits_path) if traits_path else None,
        "standardize_trait_values": bool(traits_path),
        "pcoa_axes": 2,
        "pcoa_correction": normalized_correction,
    }
    if metadata_path:
        if not group_by and not environment_field:
            raise ValueError("选择样地信息表后必须指定主要分组或环境梯度字段")
        if permutation_block and permutation_block in {group_by, environment_field}:
            raise ValueError("主要分组、环境梯度和置换区组字段必须不同")
        options["site_metadata_path"] = Path(metadata_path)
        options["permutation_block"] = permutation_block or None
        if group_by:
            options.update(
                {
                    "group_by": group_by,
                    "permanova_permutations": 999,
                    "permanova_seed": 0,
                    "permdisp_permutations": 999,
                    "permdisp_center": normalized_center,
                    "pairwise_permanova": True,
                    "pairwise_permdisp": True,
                    "indval_permutations": 999,
                    "indval_seed": 0,
                }
            )
        if environment_field:
            options.update(
                {
                    "mantel_fields": [environment_field],
                    "mantel_method": "spearman",
                    "mantel_alternative": "two_sided",
                    "mantel_permutations": 999,
                    "mantel_seed": 0,
                    "envfit_fields": [environment_field],
                    "envfit_permutations": 999,
                    "envfit_seed": 0,
                    "dbrda_fields": [environment_field],
                    "dbrda_permutations": 999,
                    "dbrda_seed": 0,
                }
            )
    return options


def analysis_plan_summary(
    *,
    sampling: bool,
    uncertainty: bool,
    hill_profile: bool,
    has_traits: bool,
    has_metadata: bool,
    group_by: str,
    permutation_block: str,
    environment_field: str,
    metric: str = "bray_curtis",
    permdisp_center: str = "centroid",
    pcoa_correction: str = "none",
) -> tuple[str, bool]:
    """Return a concise live plan preview and whether the selection has a conflict."""

    selected = [field for field in (group_by, permutation_block, environment_field) if field]
    if has_metadata and not group_by and not environment_field:
        return "提示：已选择样地信息表，请至少指定一个主要分组或环境梯度字段。", True
    if len(selected) != len(set(selected)):
        return "提示：主要分组、配对/区组和环境梯度字段不能重复，请先调整。", True

    metric_name = dissimilarity_label(metric)
    center_name = "空间中位数" if permdisp_center == "median" else "质心"
    corr_suffix = (
        f"({pcoa_correction.capitalize()})"
        if pcoa_correction in {"lingoes", "cailliez"}
        else ""
    )
    items = ["α/β 多样性"]
    if sampling:
        items.append("覆盖率 Hill(q=0,1,2)")
    if uncertainty:
        items.append("Bootstrap 区间")
    if hill_profile:
        items.append("Hill 谱")
    if has_traits:
        items.append("功能性状")
    items.append(f"{metric_name} PCoA{corr_suffix}")
    if has_metadata and group_by:
        block_suffix = f"（区组 {permutation_block}）" if permutation_block else ""
        items.append(
            f"PERMANOVA & {center_name} PERMDISP + IndVal{block_suffix}"
        )
    if has_metadata and environment_field:
        items.append(f"db-RDA & Mantel & envfit（{environment_field}）")
    return "将运行：" + " · ".join(items), False


def suggest_metadata_fields(fields: list[str]) -> tuple[str, str]:
    """Suggest a grouping field and an optional exchangeability block."""

    group_preferences = ("habitat", "treatment", "group", "condition")
    block_preferences = ("transect", "pair", "block", "subject", "plot")
    group = next((field for field in group_preferences if field in fields), "")
    if not group and fields:
        group = fields[0]
    block = next(
        (field for field in block_preferences if field in fields and field != group),
        "",
    )
    return group, block


def suggest_environment_field(
    fields: list[str],
    *,
    excluded: tuple[str, ...] = (),
) -> str:
    """Suggest one common continuous ecological gradient when clearly named."""

    preferences = (
        "elevation",
        "elevation_m",
        "temperature",
        "temperature_c",
        "moisture",
        "soil_moisture",
        "ph",
        "salinity",
        "precipitation",
        "canopy_cover",
    )
    by_lower = {field.lower(): field for field in fields if field not in excluded}
    return next(
        (by_lower[preference] for preference in preferences if preference in by_lower),
        "",
    )


def group_inference_summary_text(
    report: dict[str, list[dict[str, object]]],
) -> str:
    """Explain PERMANOVA/PERMDISP without treating p-values as causal proof."""

    summaries = []
    permanova = (report.get("permanova") or [{}])[0]
    if permanova:
        p_value = float(permanova["p_value"])
        threshold_text = (
            "达到常用的 0.05 显著性阈值"
            if p_value < 0.05
            else "未达到常用的 0.05 显著性阈值"
        )
        block_text = (
            f"；标签只在 {permanova['permutation_block']} 的各区组内置换"
            if permanova.get("permutation_scheme") == "within_blocks"
            else "；标签在全部纳入样方间置换"
        )
        dispersion = (report.get("permdisp") or [{}])[0]
        center_text = "空间中位数" if dispersion.get("center") == "median" else "质心"
        if dispersion.get("status") == "not_computable":
            dispersion_text = f"；{center_text} PERMDISP 因数据离散信息不足而无法计算"
        elif dispersion:
            dispersion_p = float(dispersion["p_value"])
            dispersion_text = (
                f"；{center_text} PERMDISP 提示组内离散程度可能不相等，需谨慎解释"
                if dispersion_p < 0.05
                else f"；{center_text} PERMDISP 未提示明显的组内离散差异"
            )
        else:
            dispersion_text = ""
        summaries.append(
            f"组间组成：PERMANOVA pseudo-F={float(permanova['pseudo_f']):.3g}，"
            f"R²={float(permanova['r_squared']):.3g}，p={p_value:.3g}，"
            f"{threshold_text}{block_text}{dispersion_text}。"
            "这不是因果效应证明。"
        )
        pairwise = report.get("pairwise_permanova") or []
        if pairwise:
            computable = [row for row in pairwise if row.get("status") == "ok"]
            significant = [
                str(row["comparison"])
                for row in computable
                if bool(row.get("significant_adjusted"))
            ]
            failed = len(pairwise) - len(computable)
            if significant:
                pairwise_text = (
                    "Holm 校正后达到 0.05 阈值的组对为 " + "、".join(significant) + "。"
                )
            else:
                pairwise_text = "Holm 校正后没有组对达到 0.05 阈值。"
            if failed:
                pairwise_text += f"另有 {failed} 个组对因设计或数据不足无法计算。"
            summaries.append(pairwise_text)
        pairwise_dispersion = report.get("pairwise_permdisp") or []
        if pairwise_dispersion:
            computable_dispersion = [
                row for row in pairwise_dispersion if row.get("status") == "ok"
            ]
            significant_dispersion = [
                str(row["comparison"])
                for row in computable_dispersion
                if bool(row.get("significant_adjusted"))
            ]
            failed_dispersion = len(pairwise_dispersion) - len(computable_dispersion)
            if significant_dispersion:
                dispersion_text = (
                    "两两 PERMDISP 经 Holm 校正后提示这些组对离散度不等："
                    + "、".join(significant_dispersion)
                    + "；相应 PERMANOVA 需谨慎解释。"
                )
            else:
                dispersion_text = (
                    "两两 PERMDISP 经 Holm 校正后未提示具体组对离散度不等。"
                )
            if failed_dispersion:
                dispersion_text += f"另有 {failed_dispersion} 个离散度组对无法计算。"
            summaries.append(dispersion_text)

    mantel = (report.get("mantel") or [{}])[0]
    if mantel:
        p_value = float(mantel["p_value"])
        threshold_text = "达到 0.05 阈值" if p_value < 0.05 else "未达到 0.05 阈值"
        block_text = (
            f"，并只在 {mantel['permutation_block']} 区组内置换样方"
            if mantel.get("permutation_scheme") == "within_blocks"
            else ""
        )
        summaries.append(
            f"环境距离：{mantel['environment_field']} 差异的 "
            f"Mantel r={float(mantel['mantel_r']):.3g}，p={p_value:.3g}，"
            f"{threshold_text}{block_text}。这表示距离矩阵关联，不是响应斜率或"
            "因果机制。"
        )
    envfit_rows = report.get("envfit") or []
    if envfit_rows:
        vector = envfit_rows[0]
        if vector.get("status") == "ok":
            adjusted_p = float(vector["p_value_adjusted"])
            threshold_text = (
                "达到 0.05 阈值" if adjusted_p <= 0.05 else "未达到 0.05 阈值"
            )
            summaries.append(
                f"排序向量：{vector['environment_field']} 在 PCoA 平面上的拟合 "
                f"R²={float(vector['r_squared']):.3g}，Holm 校正 p={adjusted_p:.3g}，"
                f"{threshold_text}；箭头已叠加在 PCoA 图中，仅反映线性趋势。"
            )
        else:
            summaries.append(
                f"排序向量：{vector.get('environment_field', '环境变量')} "
                f"无法拟合环境向量（{vector.get('message', '数据或设计不足')}）。"
            )
    return "\n".join(summaries)


def plain_language_summary(report: dict[str, list[dict[str, object]]]) -> str:
    """Explain the strongest basic result without overstating inference."""

    sites = [row for row in report.get("sites", []) if "shannon" in row]
    if not sites:
        return "没有可计算多样性的非空样方。请先检查数据质量提示。"
    if len(sites) == 1:
        site = sites[0]
        return (
            f"{site['site']} 记录到 {site['richness']} 个物种。"
            "只有一个样方，因此暂时不能比较样方之间的差异。"
        )
    richest_value = max(int(row["richness"]) for row in sites)
    richest_sites = [
        str(row["site"]) for row in sites if int(row["richness"]) == richest_value
    ]
    if len(richest_sites) == len(sites):
        richness_text = f"各样方物种丰富度相同（均为 {richest_value} 种）"
    elif len(richest_sites) > 1:
        richness_text = (
            f"{'、'.join(richest_sites)} 的物种丰富度并列最高（{richest_value} 种）"
        )
    else:
        richness_text = f"{richest_sites[0]} 的物种丰富度最高（{richest_value} 种）"

    most_even_value = max(float(row["pielou_evenness"]) for row in sites)
    most_even_sites = [
        str(row["site"])
        for row in sites
        if math.isclose(
            float(row["pielou_evenness"]),
            most_even_value,
            rel_tol=1e-9,
            abs_tol=1e-12,
        )
    ]
    if len(most_even_sites) == len(sites):
        evenness_text = "各样方的个体分布均匀度相同"
    elif len(most_even_sites) > 1:
        evenness_text = f"{'、'.join(most_even_sites)} 的个体分布并列最均匀"
    else:
        evenness_text = f"{most_even_sites[0]} 的个体分布最均匀"

    return f"{richness_text}；{evenness_text}。这些结果描述当前样本，不等同于因果结论。"


def metric_guide_text() -> str:
    """Return a compact, scientifically accurate guide for student readers."""

    return (
        "怎么读：丰富度是物种数；Shannon 同时考虑物种数和丰度分布；"
        "Simpson（1 − Σp²）越高表示多样性越高；"
        "均匀度越接近 1，个体分布越均匀。"
    )


def ordination_summary_text(
    report: dict[str, list[dict[str, object]]],
) -> str:
    """Explain the exported PCoA result without implying significance."""

    axes = report.get("ordination_axes", [])
    if not axes:
        return ""
    explained = sum(float(row.get("proportion_explained", 0.0)) for row in axes[:2])
    diagnostics = (report.get("ordination_diagnostics") or [{}])[0]
    raw_metric = str(diagnostics.get("metric", "bray_curtis") or "bray_curtis")
    try:
        metric_name = dissimilarity_label(raw_metric)
    except ValueError:
        metric_name = raw_metric
    warning = (
        "；存在较大的负特征值，解释图形前请查看诊断"
        if diagnostics.get("substantial_negative_eigenvalues")
        else ""
    )
    return (
        f"群落组成：{metric_name} PCoA 前两轴解释了 "
        f"{explained * 100:.1f}% 的正特征值总量{warning}。"
        "完整报告含坐标表、轴信息和可编辑 SVG 图。"
    )


def build_inference_table_rows(
    report: dict[str, list[dict[str, object]]],
) -> list[tuple[str, str, str, str, str, str, str]]:
    """Build structured Chinese summary rows for the inference tab."""

    rows: list[tuple[str, str, str, str, str, str, str]] = []
    for item in report.get("permanova") or []:
        p_val = float(item["p_value"])
        scheme = (
            f"区组({item['permutation_block']})"
            if item.get("permutation_scheme") == "within_blocks"
            else "全样方"
        )
        rows.append(
            (
                "总体 PERMANOVA",
                str(item.get("group_by", "")),
                f"F={float(item['pseudo_f']):.3g}, R²={float(item['r_squared']):.3g}",
                f"{p_val:.4g}",
                "—",
                f"{scheme} · {item['permutations_evaluated']}次({item['permutation_mode']})",
                "p<0.05（需结合离散度判断）" if p_val < 0.05 else "未达 0.05",
            )
        )
    for item in report.get("permdisp") or []:
        center_label = "空间中位数" if item.get("center") == "median" else "质心"
        if item.get("status") == "not_computable":
            rows.append(
                (
                    f"总体 PERMDISP（{center_label}）",
                    str(item.get("group_by", "")),
                    "—",
                    "—",
                    "—",
                    "—",
                    f"不可计算：{item.get('message', '')}",
                )
            )
        else:
            p_val = float(item["p_value"])
            scheme = (
                f"区组({item['permutation_block']})"
                if item.get("permutation_scheme") == "within_blocks"
                else "全样方"
            )
            rows.append(
                (
                    f"总体 PERMDISP（{center_label}）",
                    str(item.get("group_by", "")),
                    f"F={float(item['f_value']):.3g}",
                    f"{p_val:.4g}",
                    "—",
                    f"{scheme} · {item['permutations_evaluated']}次({item['permutation_mode']})",
                    "离散度可能不等（警告）" if p_val < 0.05 else "离散度无明显差异",
                )
            )
    for item in report.get("pairwise_permanova") or []:
        if item.get("status") != "ok":
            rows.append(
                (
                    "两两 PERMANOVA",
                    str(item.get("comparison", "")),
                    "—",
                    "—",
                    "—",
                    "—",
                    f"不可计算：{item.get('message', '')}",
                )
            )
        else:
            sig = bool(item.get("significant_adjusted"))
            rows.append(
                (
                    "两两 PERMANOVA",
                    str(item.get("comparison", "")),
                    f"F={float(item['pseudo_f']):.3g}, R²={float(item['r_squared']):.3g}",
                    f"{float(item['p_value_raw']):.4g}",
                    f"{float(item['p_value_adjusted']):.4g}",
                    f"{item['permutations_evaluated']}次({item['permutation_mode']})",
                    "Holm 校正显著" if sig else "Holm 校正未达 0.05",
                )
            )
    for item in report.get("pairwise_permdisp") or []:
        center_label = "中位数" if item.get("center") == "median" else "质心"
        if item.get("status") != "ok":
            rows.append(
                (
                    f"两两 PERMDISP（{center_label}）",
                    str(item.get("comparison", "")),
                    "—",
                    "—",
                    "—",
                    "—",
                    f"不可计算：{item.get('message', '')}",
                )
            )
        else:
            sig = bool(item.get("significant_adjusted"))
            rows.append(
                (
                    f"两两 PERMDISP（{center_label}）",
                    str(item.get("comparison", "")),
                    f"F={float(item['f_value']):.3g}",
                    f"{float(item['p_value_raw']):.4g}",
                    f"{float(item['p_value_adjusted']):.4g}",
                    f"{item['permutations_evaluated']}次({item['permutation_mode']})",
                    "离散度不等（谨慎解释）" if sig else "离散度无明显差异",
                )
            )
    for item in report.get("mantel") or []:
        p_val = float(item["p_value"])
        rows.append(
            (
                f"Mantel（{item.get('method', '')}）",
                str(item.get("environment_field", "")),
                f"r={float(item['mantel_r']):.3g}",
                f"{p_val:.4g}",
                "—",
                f"{item['permutations_evaluated']}次({item['permutation_mode']})",
                "距离矩阵存在关联" if p_val < 0.05 else "未达 0.05",
            )
        )
    for item in report.get("envfit") or []:
        if item.get("status") != "ok":
            rows.append(
                (
                    "环境向量 (envfit)",
                    str(item.get("environment_field", "")),
                    "—",
                    "—",
                    "—",
                    "—",
                    f"不可计算：{item.get('message', '')}",
                )
            )
        else:
            sig = bool(item.get("significant_adjusted"))
            rows.append(
                (
                    "环境向量 (envfit)",
                    str(item.get("environment_field", "")),
                    f"R²={float(item['r_squared']):.3g}",
                    f"{float(item['p_value_raw']):.4g}",
                    f"{float(item['p_value_adjusted']):.4g}",
                    f"{item['permutations_evaluated']}次({item['permutation_mode']})",
                    "Holm 校正显著" if sig else "Holm 校正未达 0.05",
                )
            )
    for item in report.get("dbrda") or []:
        p_val = float(item["p_value"])
        rows.append(
            (
                "受约束排序 (db-RDA)",
                str(item.get("environment_fields", "")),
                f"R²={float(item['r_squared']):.3g}, 调R²={float(item['adjusted_r_squared']):.3g}, F={float(item['pseudo_f']):.3g}",
                f"{p_val:.4g}",
                "—",
                f"{item['permutations_evaluated']}次({item['permutation_mode']})",
                "全局约束模型显著" if p_val < 0.05 else "未达 0.05",
            )
        )
    return rows


def compute_pcoa_canvas_geometry(
    report: dict[str, list[dict[str, object]]],
    width: int,
    height: int,
) -> dict[str, object] | None:
    """Compute equal-aspect PCoA coordinates, arrows, and metadata for Canvas."""

    rows = [
        row
        for row in report.get("ordination", [])
        if "pcoa1" in row
        and math.isfinite(float(row["pcoa1"]))
        and math.isfinite(float(row.get("pcoa2", 0.0)))
    ]
    if len(rows) < 2:
        return None
    width = max(width, 360)
    height = max(height, 200)
    left, right, top, bottom = 124, 198, 34, 46
    plot_width = max(100, width - left - right)
    plot_height = max(90, height - top - bottom)

    xs = [float(row["pcoa1"]) for row in rows]
    ys = [float(row.get("pcoa2", 0.0)) for row in rows]
    x_center = (min(xs) + max(xs)) / 2
    y_center = (min(ys) + max(ys)) / 2
    x_span = max(xs) - min(xs)
    y_span = max(ys) - min(ys)
    base_span = max(x_span, y_span, 1e-9)
    x_span = max(x_span, base_span * 0.14)
    y_span = max(y_span, base_span * 0.14)
    scale = min(plot_width / (x_span * 1.24), plot_height / (y_span * 1.24))
    visible_x_span = plot_width / scale
    visible_y_span = plot_height / scale
    x_min, x_max = x_center - visible_x_span / 2, x_center + visible_x_span / 2
    y_min, y_max = y_center - visible_y_span / 2, y_center + visible_y_span / 2

    def project_x(value: float) -> float:
        return left + (value - x_min) * scale

    def project_y(value: float) -> float:
        return top + plot_height - (value - y_min) * scale

    group_by = str(rows[0].get("group_by", "") or "")
    groups = sorted({str(row.get("group", "") or "") for row in rows})
    if groups == [""]:
        groups = []
    styles = {
        group: (
            _PLOT_PALETTE[index % len(_PLOT_PALETTE)],
            _PLOT_SHAPES[(index // len(_PLOT_PALETTE)) % len(_PLOT_SHAPES)],
        )
        for index, group in enumerate(groups)
    }
    site_metrics = {
        str(row.get("site", "")): row for row in report.get("sites", [])
    }
    points = []
    for row in rows:
        site = str(row["site"])
        group = str(row.get("group", "") or "")
        color, shape = styles.get(group, (_PLOT_PALETTE[0], _PLOT_SHAPES[0]))
        p1 = float(row["pcoa1"])
        p2 = float(row.get("pcoa2", 0.0))
        metrics = site_metrics.get(site, {})
        points.append(
            {
                "site": site,
                "group": group,
                "color": color,
                "shape": shape,
                "pcoa1": p1,
                "pcoa2": p2,
                "x": project_x(p1),
                "y": project_y(p2),
                "richness": metrics.get("richness", "—"),
                "shannon": metrics.get("shannon"),
            }
        )

    raw_vectors = []
    for row in report.get("envfit", []):
        if row.get("status") != "ok":
            continue
        rx, ry, rr2 = (
            row.get("pcoa1_arrow", ""),
            row.get("pcoa2_arrow", ""),
            row.get("r_squared", ""),
        )
        if rx == "" or ry == "" or rr2 == "":
            continue
        ax, ay, r2 = float(rx), float(ry), float(rr2)
        if math.hypot(ax, ay) <= 1e-12:
            continue
        raw_vectors.append(
            (
                str(row.get("environment_field", "env")),
                ax,
                ay,
                r2,
                bool(row.get("significant_adjusted", False)),
            )
        )

    vectors = []
    if raw_vectors:
        if x_min < 0 < x_max and y_min < 0 < y_max:
            ox, oy = project_x(0.0), project_y(0.0)
            data_radius = min(x_max, -x_min, y_max, -y_min) * 0.76
        else:
            ox, oy = project_x(x_center), project_y(y_center)
            data_radius = min(visible_x_span, visible_y_span) * 0.35
        max_len = max(math.hypot(ax, ay) for _, ax, ay, _, _ in raw_vectors)
        arrow_scale = data_radius / max_len if max_len > 0 else 0.0
        for field, ax, ay, r2, significant in raw_vectors:
            vectors.append(
                {
                    "field": field,
                    "r_squared": r2,
                    "significant": significant,
                    "x0": ox,
                    "y0": oy,
                    "x1": ox + ax * arrow_scale * scale,
                    "y1": oy - ay * arrow_scale * scale,
                }
            )

    axes = report.get("ordination_axes", [])
    diagnostics = (report.get("ordination_diagnostics") or [{}])[0]
    raw_metric = str(diagnostics.get("metric", "bray_curtis") or "bray_curtis")
    try:
        metric_label = dissimilarity_label(raw_metric)
    except ValueError:
        metric_label = raw_metric

    return {
        "bounds": (left, top, left + plot_width, top + plot_height),
        "x_range": (x_min, x_max),
        "y_range": (y_min, y_max),
        "zero_x": project_x(0.0) if x_min <= 0 <= x_max else None,
        "zero_y": project_y(0.0) if y_min <= 0 <= y_max else None,
        "axis1_prop": float(axes[0].get("proportion_explained", 0.0)) if axes else 0.0,
        "axis2_prop": (
            float(axes[1].get("proportion_explained", 0.0)) if len(axes) > 1 else 0.0
        ),
        "metric_label": metric_label,
        "negative_ratio": float(diagnostics.get("negative_eigenvalue_ratio", 0.0)),
        "substantial_negative": bool(
            diagnostics.get("substantial_negative_eigenvalues", False)
        ),
        "group_by": group_by,
        "groups": groups,
        "styles": styles,
        "points": points,
        "vectors": vectors,
    }


class EcoTallyDesktop:
    """Three-step desktop workflow for students and community ecologists."""

    def __init__(self, root: Tk) -> None:
        self.root = root
        self.root.title(f"EcoTally {__version__} · 群落生态分析")
        self.root.geometry("1240x820")
        self.root.minsize(980, 680)
        self.root.configure(bg=COLORS["background"])

        self.source_path: Path | None = None
        self.traits_path: Path | None = None
        self.metadata_path: Path | None = None
        self.metadata_fields: tuple[str, ...] = ()
        self.report: dict[str, list[dict[str, object]]] | None = None
        self.history: list[dict[str, object]] = []
        self.step = 1
        self.analysis_running = False
        self._analysis_run_id = 0
        self._pcoa_points: list[dict[str, object]] = []
        self._pcoa_tooltip_items: list[int] = []
        self._sort_state: dict[str, bool] = {}

        self.include_sampling = BooleanVar(value=True)
        self.include_uncertainty = BooleanVar(value=False)
        self.include_hill = BooleanVar(value=True)
        self.include_functional = BooleanVar(value=False)
        self.status_text = StringVar(value="就绪")
        self.file_text = StringVar(value="尚未选择数据文件")
        self.data_summary_text = StringVar(value="")
        self.metadata_text = StringVar(value="可选：尚未选择样地信息表")
        self.group_field = StringVar(value="")
        self.block_field = StringVar(value="")
        self.environment_field = StringVar(value="")
        self.metric_label_var = StringVar(value=METRIC_CHOICES[0][1])
        self.permdisp_center_label_var = StringVar(value=PERMDISP_CENTER_CHOICES[0][1])
        self.pcoa_correction_label_var = StringVar(value=PCOA_CORRECTION_CHOICES[0][1])
        self.plan_summary_var = StringVar(value="")

        self._configure_styles()
        self._build_shell()
        self.show_import()

    def _selected_metric_code(self) -> str:
        label = self.metric_label_var.get()
        for code, text in METRIC_CHOICES:
            if text == label:
                return code
        return "bray_curtis"

    def _selected_permdisp_center_code(self) -> str:
        label = self.permdisp_center_label_var.get()
        for code, text in PERMDISP_CENTER_CHOICES:
            if text == label:
                return code
        return "centroid"

    def _selected_pcoa_correction_code(self) -> str:
        label = self.pcoa_correction_label_var.get()
        for code, text in PCOA_CORRECTION_CHOICES:
            if text == label:
                return code
        return "none"

    def _configure_styles(self) -> None:
        style = ttk.Style()
        style.theme_use("clam")
        style.configure(
            "Treeview",
            background=COLORS["surface"],
            fieldbackground=COLORS["surface"],
            foreground=COLORS["text"],
            rowheight=28,
            borderwidth=1,
            relief="solid",
            font=("Microsoft YaHei UI", 10),
        )
        style.configure(
            "Treeview.Heading",
            background=COLORS["surface_alt"],
            foreground=COLORS["text"],
            font=("Microsoft YaHei UI", 10, "bold"),
            relief="flat",
            padding=(6, 6),
        )
        style.map(
            "Treeview",
            background=[("selected", COLORS["surface_selected"])],
            foreground=[("selected", COLORS["green_dark"])],
        )
        style.configure(
            "Student.TCheckbutton",
            background=COLORS["background"],
            foreground=COLORS["text"],
            font=("Microsoft YaHei UI", 11, "bold"),
        )
        style.configure(
            "Card.TCheckbutton",
            background=COLORS["surface"],
            foreground=COLORS["text"],
            font=("Microsoft YaHei UI", 10, "bold"),
        )
        style.map(
            "Card.TCheckbutton",
            background=[("active", COLORS["surface"])],
        )
        style.configure(
            "Results.TNotebook",
            background=COLORS["background"],
            borderwidth=0,
        )
        style.configure(
            "Results.TNotebook.Tab",
            background=COLORS["sidebar"],
            foreground=COLORS["muted"],
            font=("Microsoft YaHei UI", 10, "bold"),
            padding=(14, 7),
        )
        style.map(
            "Results.TNotebook.Tab",
            background=[
                ("selected", COLORS["surface"]),
                ("active", COLORS["surface_hover"]),
            ],
            foreground=[
                ("selected", COLORS["green_dark"]),
                ("active", COLORS["text"]),
            ],
        )

    def _set_status(self, message: str, *, state: str = "ready") -> None:
        self.status_text.set(message)
        color_map = {
            "ready": COLORS["green"],
            "running": COLORS["warning"],
            "error": COLORS["danger"],
        }
        dot = getattr(self, "_status_dot_canvas", None)
        dot_id = getattr(self, "_status_dot_id", None)
        if dot is not None and dot_id is not None and dot.winfo_exists():
            dot.itemconfigure(dot_id, fill=color_map.get(state, COLORS["green"]))

    def _build_shell(self) -> None:
        self.sidebar = Frame(
            self.root,
            bg=COLORS["sidebar"],
            width=216,
            highlightthickness=0,
        )
        self.sidebar.pack(side=LEFT, fill=Y)
        self.sidebar.pack_propagate(False)

        brand = Frame(self.sidebar, bg=COLORS["sidebar"])
        brand.pack(fill=X, padx=20, pady=(24, 24))
        logo_row = Frame(brand, bg=COLORS["sidebar"])
        logo_row.pack(fill=X)
        logo = Canvas(
            logo_row,
            width=30,
            height=30,
            bg=COLORS["sidebar"],
            highlightthickness=0,
        )
        logo.pack(side=LEFT, padx=(0, 8))
        # Crisp vector leaf mark matching EcoTally's botanical identity.
        logo.create_oval(7, 3, 23, 22, fill=COLORS["green"], outline="")
        logo.create_polygon(4, 15, 14, 11, 14, 22, fill=COLORS["green_dark"], outline="")
        logo.create_polygon(26, 15, 16, 11, 16, 22, fill=COLORS["green_dark"], outline="")
        logo.create_line(15, 9, 15, 28, fill="#FFFFFF", width=2)
        title_col = Frame(logo_row, bg=COLORS["sidebar"])
        title_col.pack(side=LEFT, fill=X)
        Label(
            title_col,
            text="EcoTally",
            bg=COLORS["sidebar"],
            fg=COLORS["green_dark"],
            font=("Segoe UI", 18, "bold"),
            anchor="w",
        ).pack(fill=X)
        Label(
            title_col,
            text=f"群落分析 · v{__version__}",
            bg=COLORS["sidebar"],
            fg=COLORS["muted"],
            font=("Microsoft YaHei UI", 8),
            anchor="w",
        ).pack(fill=X)

        self.nav_buttons: dict[str, Label] = {}
        self._active_nav = "start"
        for key, text, action in (
            ("start", "  开始分析", self.reset),
            ("history", "  历史分析", self.show_history),
            ("example", "  载入研究示例", self.load_research_example),
            ("help", "  帮助与教程", self.show_help),
            ("about", "  关于 EcoTally", self.show_about),
        ):
            label = Label(
                self.sidebar,
                text=text,
                bg=COLORS["sidebar"],
                fg=COLORS["text"],
                font=("Microsoft YaHei UI", 10, "bold" if key == "start" else "normal"),
                anchor="w",
                padx=18,
                pady=11,
                cursor="hand2",
            )
            label.pack(fill=X, padx=10, pady=2)
            label.bind("<Button-1>", lambda _event, callback=action: callback())
            label.bind(
                "<Enter>",
                lambda _event, item=key, widget=label: self._on_nav_hover(
                    item, widget, True
                ),
            )
            label.bind(
                "<Leave>",
                lambda _event, item=key, widget=label: self._on_nav_hover(
                    item, widget, False
                ),
            )
            self.nav_buttons[key] = label
        self._activate_nav("start")

        status = Frame(self.sidebar, bg=COLORS["sidebar"])
        status.pack(side="bottom", fill=X, padx=20, pady=18)
        self._status_dot_canvas = Canvas(
            status,
            width=12,
            height=12,
            bg=COLORS["sidebar"],
            highlightthickness=0,
        )
        self._status_dot_canvas.pack(side=LEFT, padx=(0, 7))
        self._status_dot_id = self._status_dot_canvas.create_oval(
            2, 2, 10, 10, fill=COLORS["green"], outline=""
        )
        Label(
            status,
            textvariable=self.status_text,
            bg=COLORS["sidebar"],
            fg=COLORS["muted"],
            font=("Microsoft YaHei UI", 9),
            anchor="w",
            justify=LEFT,
            wraplength=156,
        ).pack(side=LEFT, fill=X, expand=True)

        # Subtle vertical divider separating sidebar from workspace.
        Frame(self.root, bg=COLORS["line"], width=1).pack(side=LEFT, fill=Y)

        self.main = Frame(self.root, bg=COLORS["background"])
        self.main.pack(side=RIGHT, fill=BOTH, expand=True)

    def _on_nav_hover(self, key: str, widget: Label, entering: bool) -> None:
        if key == self._active_nav:
            return
        widget.configure(
            bg=COLORS["surface_hover"] if entering else COLORS["sidebar"]
        )

    def _activate_nav(self, active: str) -> None:
        self._active_nav = active
        for key, label in self.nav_buttons.items():
            is_active = key == active
            label.configure(
                bg=COLORS["green_soft"] if is_active else COLORS["sidebar"],
                fg=COLORS["green_dark"] if is_active else COLORS["text"],
                font=("Microsoft YaHei UI", 10, "bold" if is_active else "normal"),
            )

    def _clear_main(self) -> None:
        for child in self.main.winfo_children():
            child.destroy()

    def _header(self, title: str, subtitle: str, step: int | None = None) -> Frame:
        header = Frame(self.main, bg=COLORS["background"])
        header.pack(fill=X, padx=40, pady=(18, 6))
        Label(
            header,
            text=title,
            bg=COLORS["background"],
            fg=COLORS["text"],
            font=("Microsoft YaHei UI", 20, "bold"),
            anchor="w",
        ).pack(fill=X)
        Label(
            header,
            text=subtitle,
            bg=COLORS["background"],
            fg=COLORS["muted"],
            font=("Microsoft YaHei UI", 9),
            anchor="w",
            wraplength=920,
            justify=LEFT,
        ).pack(fill=X, pady=(4, 0))
        if step:
            self._stepper(header, step)
        return header

    def _stepper(self, parent: Frame, active: int) -> None:
        row = Frame(parent, bg=COLORS["background"])
        row.pack(fill=X, pady=(12, 2))
        targets = {1: self.show_import, 2: self.show_analysis}
        for index, text in enumerate(("数据", "分析", "结果"), start=1):
            is_done = index < active
            is_current = index == active
            badge_bg = COLORS["green"] if (is_done or is_current) else "#C2CBC4"
            text_fg = COLORS["text"] if is_current else (
                COLORS["green_dark"] if is_done else COLORS["muted"]
            )
            step_item = Frame(row, bg=COLORS["background"])
            step_item.pack(side=LEFT)
            badge = Canvas(
                step_item,
                width=24,
                height=24,
                bg=COLORS["background"],
                highlightthickness=0,
                cursor="hand2" if is_done else "",
            )
            badge.pack(side=LEFT, padx=(0, 7))
            badge.create_oval(2, 2, 22, 22, fill=badge_bg, outline="")
            badge.create_text(
                12,
                12,
                text="✓" if is_done else str(index),
                fill="#FFFFFF",
                font=("Segoe UI", 9, "bold"),
            )
            step_label = Label(
                step_item,
                text=text,
                bg=COLORS["background"],
                fg=text_fg,
                font=(
                    "Microsoft YaHei UI",
                    10,
                    "bold" if is_current else "normal",
                ),
                cursor="hand2" if is_done else "",
            )
            step_label.pack(side=LEFT)
            if is_done and index in targets:
                callback = targets[index]
                badge.bind("<Button-1>", lambda _event, fn=callback: fn())
                step_label.bind("<Button-1>", lambda _event, fn=callback: fn())
            if index < 3:
                Canvas(
                    row,
                    height=2,
                    width=130,
                    bg=COLORS["green"] if index < active else COLORS["line"],
                    highlightthickness=0,
                ).pack(side=LEFT, padx=14)

    def _button(
        self,
        parent: Frame,
        text: str,
        command,
        *,
        primary: bool = False,
        subtle: bool = False,
        width: int | None = None,
    ) -> Label:
        if primary:
            background = COLORS["green"]
            hover_bg = COLORS["green_hover"]
            foreground = "#FFFFFF"
            border = COLORS["green"]
        elif subtle:
            background = COLORS["surface_alt"]
            hover_bg = COLORS["surface_hover"]
            foreground = COLORS["muted"]
            border = COLORS["line"]
        else:
            background = COLORS["surface"]
            hover_bg = COLORS["green_soft"]
            foreground = COLORS["green_dark"]
            border = COLORS["green"]
        kwargs: dict[str, object] = {
            "text": text,
            "bg": background,
            "fg": foreground,
            "font": ("Microsoft YaHei UI", 9, "bold" if not subtle else "normal"),
            "padx": 16,
            "pady": 8,
            "cursor": "hand2",
            "highlightthickness": 1,
            "highlightbackground": border,
        }
        if width is not None:
            kwargs["width"] = width
        label = Label(parent, **kwargs)
        label.bind("<Button-1>", lambda _event: command())
        label.bind("<Enter>", lambda _event, w=label, h=hover_bg: w.configure(bg=h))
        label.bind("<Leave>", lambda _event, w=label, b=background: w.configure(bg=b))
        return label

    def show_import(self) -> None:
        self.step = 1
        self._clear_main()
        self._activate_nav("start")
        self._header(
            "开始一次群落分析",
            "选择物种丰度表，EcoTally 会帮你计算多样性、排序与统计检验并生成可复现报告。",
            1,
        )
        content = Frame(self.main, bg=COLORS["background"])
        content.pack(fill=BOTH, expand=True, padx=48, pady=(4, 24))

        Label(
            content,
            text="导入物种丰度表",
            bg=COLORS["background"],
            fg=COLORS["text"],
            font=("Microsoft YaHei UI", 11, "bold"),
            anchor="w",
        ).pack(fill=X, pady=(0, 8))

        drop = Canvas(
            content,
            bg=COLORS["surface"],
            height=104,
            highlightthickness=0,
            cursor="hand2",
        )
        drop.pack(fill=X)

        def draw_drop(_event=None) -> None:
            drop.delete("all")
            w = max(drop.winfo_width(), 300)
            h = max(drop.winfo_height(), 100)
            drop.create_rectangle(
                2,
                2,
                w - 2,
                h - 2,
                outline=COLORS["line_strong"],
                dash=(6, 4),
                width=1.5,
                fill=COLORS["surface"],
            )
            cx = w / 2
            # Minimal document glyph
            drop.create_rectangle(
                cx - 10, 16, cx + 10, 40, outline=COLORS["green"], width=1.6
            )
            drop.create_line(cx - 5, 25, cx + 5, 25, fill=COLORS["green"], width=1.3)
            drop.create_line(cx - 5, 31, cx + 5, 31, fill=COLORS["green"], width=1.3)
            drop.create_text(
                cx,
                58,
                text="点击此处选择 CSV、TSV 或分号分隔文件",
                fill=COLORS["text"],
                font=("Microsoft YaHei UI", 11, "bold"),
            )
            drop.create_text(
                cx,
                80,
                text="自动识别长表（site, species, abundance）和宽表（样方 × 物种矩阵）",
                fill=COLORS["muted"],
                font=("Microsoft YaHei UI", 9),
            )

        drop.bind("<Configure>", draw_drop)
        drop.bind("<Button-1>", lambda _event: self.choose_file())
        draw_drop()

        is_selected = self.source_path is not None
        self.file_row = Frame(
            content,
            bg=COLORS["surface_selected"] if is_selected else COLORS["surface_alt"],
            highlightbackground=COLORS["green"] if is_selected else COLORS["line_strong"],
            highlightthickness=2 if is_selected else 1,
        )
        self.file_row.pack(fill=X, pady=(10, 14))
        self.file_label = Label(
            self.file_row,
            textvariable=self.file_text,
            bg=COLORS["surface_selected"] if is_selected else COLORS["surface_alt"],
            fg=COLORS["green_dark"] if is_selected else COLORS["muted"],
            font=("Microsoft YaHei UI", 10, "bold" if is_selected else "normal"),
            anchor="w",
            padx=16,
            pady=10,
        )
        self.file_label.pack(fill=X)

        preview_header = Frame(content, bg=COLORS["background"])
        preview_header.pack(fill=X, pady=(0, 6))
        Label(
            preview_header,
            text="数据预览（前 10 行）",
            bg=COLORS["background"],
            fg=COLORS["text"],
            font=("Microsoft YaHei UI", 11, "bold"),
        ).pack(side=LEFT)
        Label(
            preview_header,
            textvariable=self.data_summary_text,
            bg=COLORS["background"],
            fg=COLORS["muted"],
            font=("Microsoft YaHei UI", 9),
        ).pack(side=RIGHT)

        # Reserve the bottom action bar before the expandable preview table so
        # the primary action remains visible at the 980x680 minimum height.
        self.import_footer = Frame(content, bg=COLORS["background"])
        self.import_footer.pack(side="bottom", fill=X, pady=(14, 0))
        self._button(
            self.import_footer,
            "载入研究示例",
            self.load_research_example,
            subtle=True,
        ).pack(side=LEFT)
        self.continue_button = self._button(
            self.import_footer,
            "检查数据并继续 →",
            self.validate_and_continue,
            primary=True,
        )
        self.continue_button.pack(side=RIGHT)

        table_frame = Frame(
            content,
            bg=COLORS["surface"],
            highlightbackground=COLORS["line_strong"],
            highlightthickness=1,
        )
        table_frame.pack(fill=BOTH, expand=True)
        self.preview_table = ttk.Treeview(table_frame, show="headings")
        y_scroll = ttk.Scrollbar(
            table_frame, orient="vertical", command=self.preview_table.yview
        )
        x_scroll = ttk.Scrollbar(
            table_frame, orient="horizontal", command=self.preview_table.xview
        )
        self.preview_table.configure(
            yscrollcommand=y_scroll.set, xscrollcommand=x_scroll.set
        )
        x_scroll.pack(side="bottom", fill=X)
        self.preview_table.pack(side=LEFT, fill=BOTH, expand=True)
        y_scroll.pack(side=RIGHT, fill=Y)

        if self.source_path and self.source_path.is_file():
            self._populate_preview(self.source_path)

    def choose_file(self) -> None:
        filename = filedialog.askopenfilename(
            title="选择群落数据",
            filetypes=[
                ("表格文件", "*.csv *.tsv *.txt"),
                ("所有文件", "*.*"),
            ],
        )
        if filename:
            self.load_file(Path(filename))

    def _populate_preview(self, path: Path) -> bool:
        try:
            headers, rows = preview_tabular_file(path)
        except (OSError, ValueError) as exc:
            messagebox.showerror("无法读取文件", str(exc))
            return False
        self.preview_table.delete(*self.preview_table.get_children())
        self.preview_table["columns"] = headers
        for header in headers:
            self.preview_table.heading(header, text=header)
            self.preview_table.column(header, width=140, minwidth=85, anchor="w")
        self.preview_table.tag_configure("even", background=COLORS["surface"])
        self.preview_table.tag_configure("odd", background=COLORS["surface_alt"])
        for index, row in enumerate(rows):
            padded = row + [""] * (len(headers) - len(row))
            self.preview_table.insert(
                "",
                END,
                values=padded[: len(headers)],
                tags=("even" if index % 2 == 0 else "odd",),
            )
        self.data_summary_text.set(f"{len(headers)} 列 · 已显示 {len(rows)} 行")
        return True

    def load_file(self, path: Path) -> None:
        if not self._populate_preview(path):
            return
        self.source_path = path
        self.report = None
        self.file_text.set(
            f"{path.name}  ·  {path.stat().st_size / 1024:.1f} KB  ·  ✓ 已选择"
        )
        self.file_row.configure(
            bg=COLORS["surface_selected"],
            highlightbackground=COLORS["green"],
            highlightthickness=2,
        )
        self.file_label.configure(
            bg=COLORS["surface_selected"],
            fg=COLORS["green_dark"],
            font=("Microsoft YaHei UI", 10, "bold"),
        )
        self._set_status("数据文件已载入", state="ready")

    def load_example(self) -> None:
        example = Path(tempfile.gettempdir()) / "ecotally-example.csv"
        example.write_text(EXAMPLE_DATA, encoding="utf-8")
        self.show_import()
        self.load_file(example)

    def load_research_example(self) -> None:
        """Load the full 3-habitat, 3-transect, elevation example with metadata."""

        temp_dir = Path(tempfile.gettempdir())
        obs_path = temp_dir / "ecotally-three-habitats.csv"
        meta_path = temp_dir / "ecotally-three-habitats-metadata.csv"
        obs_path.write_text(RESEARCH_EXAMPLE_DATA, encoding="utf-8")
        meta_path.write_text(RESEARCH_EXAMPLE_METADATA, encoding="utf-8")
        self.show_import()
        self.load_file(obs_path)
        self._apply_metadata_file(meta_path)
        self._set_status("已载入研究示例", state="ready")

    def _apply_metadata_file(self, path: Path) -> bool:
        try:
            metadata = read_site_metadata_csv(path)
        except (OSError, ValueError) as exc:
            messagebox.showerror("样地信息表需要修改", str(exc))
            return False
        fields = sorted({field for values in metadata.values() for field in values})
        if not fields:
            messagebox.showerror("样地信息表需要修改", "没有可用的分组字段")
            return False
        self.metadata_path = path
        self.metadata_fields = tuple(fields)
        group, block = suggest_metadata_fields(fields)
        environment = suggest_environment_field(fields, excluded=(group, block))
        self.group_field.set(group)
        self.block_field.set(block)
        self.environment_field.set(environment)
        self.metadata_text.set(
            f"样地信息表：{self.metadata_path.name} · {len(metadata)} 个样方"
        )
        for combo_name, values in (
            ("group_combo", ("", *self.metadata_fields)),
            ("block_combo", ("", *self.metadata_fields)),
            ("environment_combo", ("", *self.metadata_fields)),
        ):
            combo = getattr(self, combo_name, None)
            if combo is not None and combo.winfo_exists():
                combo.configure(values=values, state="readonly")
        self._refresh_plan_preview()
        return True

    def validate_and_continue(self) -> None:
        if not self.source_path:
            messagebox.showinfo("请选择文件", "请先选择群落数据文件。")
            return
        try:
            communities = read_communities_csv(self.source_path)
        except (OSError, ValueError) as exc:
            messagebox.showerror("数据需要修改", str(exc))
            return
        species = {
            name
            for community in communities.values()
            for name, abundance in community.items()
            if abundance > 0
        }
        total = sum(sum(community.values()) for community in communities.values())
        self.data_summary_text.set(
            f"{len(communities)} 个样方 · {len(species)} 个物种 · 总丰度 {total:g}"
        )
        self.show_analysis()

    def _refresh_plan_preview(self, *_args) -> None:
        text, is_warning = analysis_plan_summary(
            sampling=self.include_sampling.get(),
            uncertainty=self.include_uncertainty.get(),
            hill_profile=self.include_hill.get(),
            has_traits=bool(self.include_functional.get() and self.traits_path),
            has_metadata=self.metadata_path is not None,
            group_by=self.group_field.get(),
            permutation_block=self.block_field.get(),
            environment_field=self.environment_field.get(),
            metric=self._selected_metric_code(),
            permdisp_center=self._selected_permdisp_center_code(),
            pcoa_correction=self._selected_pcoa_correction_code(),
        )
        self.plan_summary_var.set(text)
        banner = getattr(self, "_plan_banner", None)
        if banner is not None and banner.winfo_exists():
            banner.configure(
                bg=COLORS["warning_soft"] if is_warning else COLORS["green_soft"],
                fg=COLORS["warning"] if is_warning else COLORS["green_dark"],
            )

    def show_analysis(self) -> None:
        self.step = 2
        self._clear_main()
        self._header(
            "你想了解群落的哪些方面？",
            "保留默认选项就能得到一份完整、容易阅读的报告；可按需配置距离度量与多元检验。",
            2,
        )
        outer = Frame(self.main, bg=COLORS["background"])
        outer.pack(fill=BOTH, expand=True, padx=40, pady=(2, 18))

        # Fixed bottom action bar so small windows never clip Start/Back buttons.
        footer = Frame(outer, bg=COLORS["background"])
        footer.pack(side="bottom", fill=X, pady=(10, 0))
        self._button(footer, "← 返回", self.show_import).pack(side=LEFT)
        self.start_button = self._button(
            footer, "开始分析 →", self.start_analysis, primary=True
        )
        self.start_button.pack(side=RIGHT)

        # Live plan preview bar pinned just above the footer.
        self._plan_banner = Label(
            outer,
            textvariable=self.plan_summary_var,
            bg=COLORS["green_soft"],
            fg=COLORS["green_dark"],
            font=("Microsoft YaHei UI", 9),
            anchor="w",
            justify=LEFT,
            wraplength=920,
            padx=12,
            pady=6,
        )
        self._plan_banner.pack(side="bottom", fill=X, pady=(8, 0))

        # Scrollable options canvas for comfortable spacing at any window height.
        scroll_host = Frame(outer, bg=COLORS["background"])
        scroll_host.pack(fill=BOTH, expand=True)
        canvas = Canvas(
            scroll_host,
            bg=COLORS["background"],
            highlightthickness=0,
        )
        scrollbar = ttk.Scrollbar(
            scroll_host, orient="vertical", command=canvas.yview
        )
        canvas.configure(yscrollcommand=scrollbar.set)
        scrollbar.pack(side=RIGHT, fill=Y)
        canvas.pack(side=LEFT, fill=BOTH, expand=True)

        content = Frame(canvas, bg=COLORS["background"])
        window_id = canvas.create_window((0, 0), window=content, anchor="nw")
        content.bind(
            "<Configure>",
            lambda _e: canvas.configure(scrollregion=canvas.bbox("all")),
        )
        canvas.bind(
            "<Configure>",
            lambda event: canvas.itemconfigure(window_id, width=event.width),
        )
        canvas.bind(
            "<MouseWheel>",
            lambda event: canvas.yview_scroll(int(-1 * (event.delta / 120)), "units"),
        )

        Label(
            content,
            textvariable=self.data_summary_text,
            bg=COLORS["green_soft"],
            fg=COLORS["green_dark"],
            font=("Microsoft YaHei UI", 9, "bold"),
            anchor="w",
            padx=12,
            pady=6,
        ).pack(fill=X, pady=(0, 10))

        # Compact 2x2 grid for basic questions so metadata controls remain visible
        # immediately without requiring scrolling on standard viewports.
        options_grid = Frame(content, bg=COLORS["background"])
        options_grid.pack(fill=X, pady=(0, 8))
        options_grid.columnconfigure(0, weight=1, uniform="opt")
        options_grid.columnconfigure(1, weight=1, uniform="opt")
        options = (
            (
                self.include_sampling,
                "采样够不够",
                "计算覆盖率、Chao1 和稀释曲线，评估是否漏掉物种。",
            ),
            (
                self.include_uncertainty,
                "结果有多稳定",
                "用可复现 Bootstrap 为核心指标加上 95% 区间。",
            ),
            (
                self.include_hill,
                "稀有种和优势种的影响",
                "生成 Hill 多样性谱（q = 0, 0.5, 1, 2, 3）。",
            ),
            (
                self.include_functional,
                "物种性状有什么差异",
                "选择性状表后计算功能离散度（FDis）和 Rao’s Q。",
            ),
        )
        for index, (variable, title, description) in enumerate(options):
            card = Frame(
                options_grid,
                bg=COLORS["surface"],
                highlightbackground=COLORS["line"],
                highlightthickness=1,
                padx=12,
                pady=8,
            )
            card.grid(
                row=index // 2,
                column=index % 2,
                sticky="nsew",
                padx=(0, 8) if index % 2 == 0 else (0, 0),
                pady=(0, 8),
            )
            ttk.Checkbutton(
                card,
                text=title,
                variable=variable,
                style="Card.TCheckbutton",
                command=self._refresh_plan_preview,
            ).pack(anchor="w")
            Label(
                card,
                text=description,
                bg=COLORS["surface"],
                fg=COLORS["muted"],
                font=("Microsoft YaHei UI", 8),
                anchor="w",
                justify=LEFT,
                wraplength=390,
            ).pack(fill=X, padx=(20, 0), pady=(2, 0))

        trait_row = Frame(
            content,
            bg=COLORS["surface"],
            highlightbackground=COLORS["line"],
            highlightthickness=1,
        )
        trait_row.pack(fill=X, pady=(8, 0))
        self.trait_text = StringVar(
            value=(
                f"性状表：{self.traits_path.name}"
                if self.traits_path
                else "可选：尚未选择物种性状表"
            )
        )
        Label(
            trait_row,
            textvariable=self.trait_text,
            bg=COLORS["surface"],
            fg=COLORS["green_dark"] if self.traits_path else COLORS["muted"],
            font=("Microsoft YaHei UI", 9),
            anchor="w",
            padx=14,
            pady=9,
        ).pack(side=LEFT, fill=X, expand=True)
        self._button(
            trait_row,
            "清除",
            self.clear_traits,
            subtle=True,
        ).pack(side=RIGHT, padx=(0, 8), pady=6)
        self._button(
            trait_row,
            "选择性状表",
            self.choose_traits,
        ).pack(side=RIGHT, padx=6, pady=6)

        metadata_panel = Frame(
            content,
            bg=COLORS["surface"],
            highlightbackground=COLORS["line"],
            highlightthickness=1,
        )
        metadata_panel.pack(fill=X, pady=(8, 4))
        metadata_top = Frame(metadata_panel, bg=COLORS["surface"])
        metadata_top.pack(fill=X)
        Label(
            metadata_top,
            textvariable=self.metadata_text,
            bg=COLORS["surface"],
            fg=COLORS["green_dark"] if self.metadata_path else COLORS["muted"],
            font=("Microsoft YaHei UI", 9, "bold" if self.metadata_path else "normal"),
            anchor="w",
            padx=14,
            pady=8,
        ).pack(side=LEFT, fill=X, expand=True)
        self._button(
            metadata_top,
            "清除",
            self.clear_metadata,
            subtle=True,
        ).pack(side=RIGHT, padx=(0, 8), pady=5)
        self._button(
            metadata_top,
            "选择样地信息表",
            self.choose_metadata,
        ).pack(side=RIGHT, padx=6, pady=5)

        selectors_row1 = Frame(metadata_panel, bg=COLORS["surface"])
        selectors_row1.pack(fill=X, padx=14, pady=(2, 8))
        field_values = ("", *self.metadata_fields)
        combo_state = "readonly" if self.metadata_fields else "disabled"

        Label(
            selectors_row1,
            text="主要分组",
            bg=COLORS["surface"],
            fg=COLORS["text"],
            font=("Microsoft YaHei UI", 9),
        ).pack(side=LEFT)
        self.group_combo = ttk.Combobox(
            selectors_row1,
            textvariable=self.group_field,
            values=field_values,
            state=combo_state,
            width=13,
        )
        self.group_combo.pack(side=LEFT, padx=(6, 14))
        self.group_combo.bind("<<ComboboxSelected>>", self._refresh_plan_preview)

        Label(
            selectors_row1,
            text="配对/区组（可选）",
            bg=COLORS["surface"],
            fg=COLORS["text"],
            font=("Microsoft YaHei UI", 9),
        ).pack(side=LEFT)
        self.block_combo = ttk.Combobox(
            selectors_row1,
            textvariable=self.block_field,
            values=field_values,
            state=combo_state,
            width=13,
        )
        self.block_combo.pack(side=LEFT, padx=(6, 14))
        self.block_combo.bind("<<ComboboxSelected>>", self._refresh_plan_preview)

        Label(
            selectors_row1,
            text="环境梯度（可选）",
            bg=COLORS["surface"],
            fg=COLORS["text"],
            font=("Microsoft YaHei UI", 9),
        ).pack(side=LEFT)
        self.environment_combo = ttk.Combobox(
            selectors_row1,
            textvariable=self.environment_field,
            values=field_values,
            state=combo_state,
            width=13,
        )
        self.environment_combo.pack(side=LEFT, padx=(6, 0))
        self.environment_combo.bind("<<ComboboxSelected>>", self._refresh_plan_preview)

        selectors_row2 = Frame(metadata_panel, bg=COLORS["surface"])
        selectors_row2.pack(fill=X, padx=14, pady=(0, 10))
        Label(
            selectors_row2,
            text="群落距离",
            bg=COLORS["surface"],
            fg=COLORS["text"],
            font=("Microsoft YaHei UI", 9),
        ).pack(side=LEFT)
        self.metric_combo = ttk.Combobox(
            selectors_row2,
            textvariable=self.metric_label_var,
            values=tuple(label for _, label in METRIC_CHOICES),
            state="readonly",
            width=18,
        )
        self.metric_combo.pack(side=LEFT, padx=(6, 10))
        self.metric_combo.bind("<<ComboboxSelected>>", self._refresh_plan_preview)

        Label(
            selectors_row2,
            text="PERMDISP 中心",
            bg=COLORS["surface"],
            fg=COLORS["text"],
            font=("Microsoft YaHei UI", 9),
        ).pack(side=LEFT)
        self.center_combo = ttk.Combobox(
            selectors_row2,
            textvariable=self.permdisp_center_label_var,
            values=tuple(label for _, label in PERMDISP_CENTER_CHOICES),
            state="readonly",
            width=16,
        )
        self.center_combo.pack(side=LEFT, padx=(6, 10))
        self.center_combo.bind("<<ComboboxSelected>>", self._refresh_plan_preview)

        Label(
            selectors_row2,
            text="负特征值校正",
            bg=COLORS["surface"],
            fg=COLORS["text"],
            font=("Microsoft YaHei UI", 9),
        ).pack(side=LEFT)
        self.correction_combo = ttk.Combobox(
            selectors_row2,
            textvariable=self.pcoa_correction_label_var,
            values=tuple(label for _, label in PCOA_CORRECTION_CHOICES),
            state="readonly",
            width=10,
        )
        self.correction_combo.pack(side=LEFT, padx=(6, 0))
        self.correction_combo.bind("<<ComboboxSelected>>", self._refresh_plan_preview)

        self._refresh_plan_preview()

    def choose_traits(self) -> None:
        filename = filedialog.askopenfilename(
            title="选择物种性状表",
            filetypes=[("表格文件", "*.csv *.tsv *.txt"), ("所有文件", "*.*")],
        )
        if filename:
            self.traits_path = Path(filename)
            self.trait_text.set(f"性状表：{self.traits_path.name}")
            self.include_functional.set(True)
            self._refresh_plan_preview()

    def clear_traits(self) -> None:
        self.traits_path = None
        self.include_functional.set(False)
        if hasattr(self, "trait_text"):
            self.trait_text.set("可选：尚未选择物种性状表")
        self._refresh_plan_preview()

    def clear_metadata(self) -> None:
        self.metadata_path = None
        self.metadata_fields = ()
        self.group_field.set("")
        self.block_field.set("")
        self.environment_field.set("")
        self.metadata_text.set("可选：尚未选择样地信息表")
        for combo_name in ("group_combo", "block_combo", "environment_combo"):
            combo = getattr(self, combo_name, None)
            if combo is not None and combo.winfo_exists():
                combo.configure(values=(), state="disabled")
        self._refresh_plan_preview()

    def choose_metadata(self) -> None:
        filename = filedialog.askopenfilename(
            title="选择样地信息表",
            filetypes=[("表格文件", "*.csv *.tsv *.txt"), ("所有文件", "*.*")],
        )
        if filename:
            self._apply_metadata_file(Path(filename))

    def start_analysis(self) -> None:
        if self.analysis_running:
            return
        if not self.source_path:
            self.show_import()
            return
        if self.include_functional.get() and not self.traits_path:
            messagebox.showinfo("需要性状表", "请先选择物种性状表，或取消性状分析。")
            return
        if (
            self.metadata_path
            and not self.group_field.get()
            and not self.environment_field.get()
        ):
            messagebox.showinfo(
                "需要分析字段",
                "请选择主要分组或环境梯度字段。",
            )
            return
        selected_fields = [
            value
            for value in (
                self.group_field.get(),
                self.block_field.get(),
                self.environment_field.get(),
            )
            if value
        ]
        if len(selected_fields) != len(set(selected_fields)):
            messagebox.showinfo(
                "字段不能相同",
                "主要分组、配对/区组和环境梯度字段必须不同。",
            )
            return
        self.analysis_running = True
        self._analysis_run_id = getattr(self, "_analysis_run_id", 0) + 1
        run_id = self._analysis_run_id
        source_path = self.source_path
        self._set_status("正在分析…", state="running")
        self.root.configure(cursor="watch")
        self.start_button.configure(
            text="正在分析，请稍候…",
            bg=COLORS["green_dark"],
            cursor="watch",
        )
        self.root.update_idletasks()
        options = analysis_options(
            sampling=self.include_sampling.get(),
            uncertainty=self.include_uncertainty.get(),
            hill_profile=self.include_hill.get(),
            traits_path=self.traits_path if self.include_functional.get() else None,
            metadata_path=self.metadata_path,
            group_by=self.group_field.get() or None,
            permutation_block=self.block_field.get() or None,
            environment_field=self.environment_field.get() or None,
            metric=self._selected_metric_code(),
            permdisp_center=self._selected_permdisp_center_code(),
            pcoa_correction=self._selected_pcoa_correction_code(),
        )

        def worker() -> None:
            try:
                report = analyze(source_path, **options)
            except (OSError, ValueError) as exc:
                self._schedule_analysis_failure(str(exc), run_id=run_id)
                return
            self.root.after(
                0,
                lambda frozen_report=report, frozen_run=run_id: self._analysis_complete(
                    frozen_report, run_id=frozen_run
                ),
            )

        threading.Thread(target=worker, daemon=True).start()

    def _schedule_analysis_failure(
        self, message: str, *, run_id: int | None = None
    ) -> None:
        if run_id is None:
            self.root.after(
                0,
                lambda frozen_message=message: self._analysis_failed(frozen_message),
            )
            return
        self.root.after(
            0,
            lambda frozen_message=message, frozen_run=run_id: self._analysis_failed(
                frozen_message, run_id=frozen_run
            ),
        )

    def _analysis_failed(
        self, message: str, *, run_id: int | None = None
    ) -> None:
        if run_id is not None and run_id != getattr(self, "_analysis_run_id", 0):
            return
        self.analysis_running = False
        self.root.configure(cursor="")
        self._set_status("分析失败", state="error")
        if hasattr(self, "start_button") and self.start_button.winfo_exists():
            self.start_button.configure(
                text="重新开始分析 →",
                bg=COLORS["green"],
                cursor="hand2",
            )
        messagebox.showerror("分析未完成", message)

    def _analysis_complete(
        self,
        report: dict[str, list[dict[str, object]]],
        *,
        run_id: int | None = None,
    ) -> None:
        if run_id is not None and run_id != getattr(self, "_analysis_run_id", 0):
            return
        self.analysis_running = False
        self.root.configure(cursor="")
        self.report = report
        self._record_history(report)
        self._set_status("分析完成", state="ready")
        self.show_results()

    def _record_history(self, report: dict[str, list[dict[str, object]]]) -> None:
        meta = (report.get("metadata") or [{}])[0]
        dataset = (report.get("dataset") or [{}])[0]
        entry = {
            "timestamp": datetime.datetime.now().strftime("%H:%M:%S"),
            "source_file": str(meta.get("source_file", "未命名")),
            "metric": str(meta.get("multivariate_metric", "bray_curtis")),
            "permdisp_center": str(meta.get("permdisp_center", "")),
            "site_count": dataset.get("site_count", 0),
            "gamma_richness": dataset.get("gamma_richness", 0),
            "report": report,
        }
        self.history.insert(0, entry)
        if len(self.history) > 20:
            del self.history[20:]

    def show_results(self) -> None:
        self.step = 3
        self._clear_main()
        self._activate_nav("start")
        report = self.report or {}
        self._header(
            "分析完成",
            plain_language_summary(report),
            3,
        )
        content = Frame(self.main, bg=COLORS["background"])
        content.pack(fill=BOTH, expand=True, padx=40, pady=(2, 16))

        dataset = (report.get("dataset") or [{}])[0]
        quality = report.get("quality") or []
        metadata_issues = report.get("metadata_issues") or []
        total_issues = len(quality) + len(metadata_issues)

        summary = Frame(
            content,
            bg=COLORS["surface"],
            highlightbackground=COLORS["line"],
            highlightthickness=1,
        )
        summary.pack(fill=X, pady=(0, 8))
        for label, value, color in (
            ("样方", dataset.get("site_count", 0), COLORS["green_dark"]),
            ("物种（γ）", dataset.get("gamma_richness", 0), COLORS["green_dark"]),
            (
                "总丰度",
                f"{float(dataset.get('total_abundance', 0)):g}",
                COLORS["green_dark"],
            ),
            (
                "数据质量",
                f"{total_issues} 条提示" if total_issues else "良好",
                COLORS["warning"] if total_issues else COLORS["green"],
            ),
        ):
            cell = Frame(summary, bg=COLORS["surface"])
            cell.pack(side=LEFT, expand=True, fill=X, padx=12, pady=6)
            Label(
                cell,
                text=str(value),
                bg=COLORS["surface"],
                fg=color,
                font=("Segoe UI", 14, "bold"),
            ).pack()
            Label(
                cell,
                text=label,
                bg=COLORS["surface"],
                fg=COLORS["muted"],
                font=("Microsoft YaHei UI", 8),
            ).pack()

        # Reserve the bottom export bar before the tabbed results notebook.
        self.result_footer = Frame(content, bg=COLORS["background"])
        self.result_footer.pack(side="bottom", fill=X, pady=(10, 0))
        self._button(self.result_footer, "← 返回调整", self.show_analysis).pack(
            side=LEFT
        )
        self.export_bundle_button = self._button(
            self.result_footer,
            "导出完整报告 →",
            self.export_bundle,
            primary=True,
        )
        self.export_bundle_button.pack(side=RIGHT)
        self._button(
            self.result_footer,
            "导出 JSON",
            lambda: self.export_file("json"),
        ).pack(side=RIGHT, padx=(0, 8))
        self._button(
            self.result_footer,
            "导出 Markdown",
            lambda: self.export_file("markdown"),
        ).pack(side=RIGHT, padx=(0, 8))

        self.results_notebook = ttk.Notebook(content, style="Results.TNotebook")
        self.results_notebook.pack(fill=BOTH, expand=True)

        self._build_overview_tab(report)
        self._build_ordination_tab(report)
        self._build_inference_tab(report)
        self._build_indicators_and_coverage_tab(report)
        self._build_quality_tab(report)
        self._build_methods_tab(report)

    def _build_overview_tab(
        self, report: dict[str, list[dict[str, object]]]
    ) -> None:
        tab = Frame(self.results_notebook, bg=COLORS["surface"])
        self.results_notebook.add(tab, text="概览与样方")

        notes = Frame(tab, bg=COLORS["surface"])
        notes.pack(fill=X, padx=12, pady=(8, 6))
        Label(
            notes,
            text=metric_guide_text() + "（点击列头可排序；多元检验与图形请切换上方标签页）",
            bg=COLORS["green_soft"],
            fg=COLORS["green_dark"],
            font=("Microsoft YaHei UI", 8),
            justify=LEFT,
            anchor="w",
            wraplength=900,
            padx=10,
            pady=6,
        ).pack(fill=X)

        columns = (
            "site",
            "total_abundance",
            "richness",
            "shannon",
            "simpson",
            "pielou_evenness",
            "chao1_richness",
            "sample_coverage",
        )
        labels = {
            "site": "样方",
            "total_abundance": "总丰度",
            "richness": "丰富度",
            "shannon": "Shannon",
            "simpson": "Simpson",
            "pielou_evenness": "均匀度",
            "chao1_richness": "Chao1",
            "sample_coverage": "覆盖率",
        }
        widths = {
            "site": 130,
            "total_abundance": 82,
            "richness": 74,
            "shannon": 90,
            "simpson": 90,
            "pielou_evenness": 84,
            "chao1_richness": 84,
            "sample_coverage": 84,
        }
        table_frame = Frame(
            tab,
            bg=COLORS["surface"],
            highlightbackground=COLORS["line"],
            highlightthickness=1,
        )
        table_frame.pack(fill=BOTH, expand=True, padx=14, pady=(4, 12))
        table = ttk.Treeview(table_frame, columns=columns, show="headings", height=5)
        y_scroll = ttk.Scrollbar(table_frame, orient="vertical", command=table.yview)
        x_scroll = ttk.Scrollbar(table_frame, orient="horizontal", command=table.xview)
        table.configure(yscrollcommand=y_scroll.set, xscrollcommand=x_scroll.set)

        for column in columns:
            table.heading(
                column,
                text=labels[column],
                command=lambda col=column, tree=table: self._sort_treeview(tree, col),
            )
            table.column(column, anchor="w", width=widths[column], minwidth=68)
        table.tag_configure("even", background=COLORS["surface"])
        table.tag_configure("odd", background=COLORS["surface_alt"])
        for index, row in enumerate(report.get("sites", [])):
            table.insert(
                "",
                END,
                values=[
                    row.get("site", ""),
                    self._compact_number(row.get("total_abundance")),
                    row.get("richness", "—"),
                    self._number(row.get("shannon")),
                    self._number(row.get("simpson")),
                    self._number(row.get("pielou_evenness")),
                    self._number(row.get("chao1_richness")),
                    self._number(row.get("sample_coverage")),
                ],
                tags=("even" if index % 2 == 0 else "odd",),
            )
        x_scroll.pack(side="bottom", fill=X)
        table.pack(side=LEFT, fill=BOTH, expand=True)
        y_scroll.pack(side=RIGHT, fill=Y)

    def _sort_treeview(self, tree: ttk.Treeview, column: str) -> None:
        descending = not self._sort_state.get(column, False)
        self._sort_state[column] = descending
        items = [(tree.set(item, column), item) for item in tree.get_children("")]

        def sort_key(pair: tuple[str, str]) -> tuple[int, float | str]:
            raw = pair[0]
            if raw in {"", "—"}:
                return (1, "")
            try:
                return (0, float(raw))
            except ValueError:
                return (0, raw.lower())

        items.sort(key=sort_key, reverse=descending)
        for index, (_, item) in enumerate(items):
            tree.move(item, "", index)
            tree.item(item, tags=("even" if index % 2 == 0 else "odd",))

    def _build_ordination_tab(
        self, report: dict[str, list[dict[str, object]]]
    ) -> None:
        tab = Frame(self.results_notebook, bg=COLORS["surface"])
        self.results_notebook.add(tab, text="PCoA 排序图")

        diagnostics = (report.get("ordination_diagnostics") or [{}])[0]
        if diagnostics.get("substantial_negative_eigenvalues"):
            ratio = float(diagnostics.get("negative_eigenvalue_ratio", 0.0)) * 100
            Label(
                tab,
                text=(
                    f"注意：负特征值比例为 {ratio:.1f}%（>1%），二维 PCoA "
                    "并非原始距离的精确欧氏投影，解释时请结合诊断表。"
                ),
                bg=COLORS["warning_soft"],
                fg=COLORS["warning"],
                font=("Microsoft YaHei UI", 8),
                anchor="w",
                justify=LEFT,
                wraplength=900,
                padx=12,
                pady=5,
            ).pack(fill=X)

        if len(report.get("ordination", [])) < 2:
            Label(
                tab,
                text="至少需要 2 个非空样方才能绘制 PCoA 排序图。",
                bg=COLORS["surface"],
                fg=COLORS["muted"],
                font=("Microsoft YaHei UI", 11),
            ).pack(expand=True)
            return

        self._pcoa_canvas = Canvas(
            tab,
            bg=COLORS["surface"],
            highlightthickness=0,
        )
        self._pcoa_canvas.pack(fill=BOTH, expand=True, padx=8, pady=6)
        self._pcoa_canvas.bind(
            "<Configure>",
            lambda _event, rep=report: self._render_pcoa_canvas(rep),
        )
        self._pcoa_canvas.bind("<Motion>", self._on_pcoa_hover)
        self._pcoa_canvas.bind("<Leave>", lambda _e: self._clear_pcoa_tooltip())
        self._render_pcoa_canvas(report)

    def _draw_canvas_point(
        self,
        canvas: Canvas,
        *,
        x: float,
        y: float,
        color: str,
        shape: str,
        radius: float = 5.5,
    ) -> None:
        if shape == "square":
            canvas.create_rectangle(
                x - radius,
                y - radius,
                x + radius,
                y + radius,
                fill=color,
                outline="#263238",
                width=1,
            )
        elif shape == "triangle":
            canvas.create_polygon(
                x,
                y - radius - 1,
                x - radius - 1,
                y + radius,
                x + radius + 1,
                y + radius,
                fill=color,
                outline="#263238",
                width=1,
            )
        elif shape == "diamond":
            canvas.create_polygon(
                x,
                y - radius - 1,
                x - radius - 1,
                y,
                x,
                y + radius + 1,
                x + radius + 1,
                y,
                fill=color,
                outline="#263238",
                width=1,
            )
        elif shape == "cross":
            canvas.create_line(
                x - radius, y - radius, x + radius, y + radius, fill=color, width=2.8
            )
            canvas.create_line(
                x + radius, y - radius, x - radius, y + radius, fill=color, width=2.8
            )
        else:
            canvas.create_oval(
                x - radius,
                y - radius,
                x + radius,
                y + radius,
                fill=color,
                outline="#263238",
                width=1,
            )

    def _render_pcoa_canvas(
        self, report: dict[str, list[dict[str, object]]]
    ) -> None:
        canvas = getattr(self, "_pcoa_canvas", None)
        if canvas is None or not canvas.winfo_exists():
            return
        canvas.delete("all")
        self._pcoa_tooltip_items = []
        raw_w = canvas.winfo_width()
        raw_h = canvas.winfo_height()
        width = raw_w if raw_w >= 200 else 760
        height = raw_h if raw_h >= 160 else 340
        geom = compute_pcoa_canvas_geometry(report, width, height)
        if geom is None:
            return
        left, top, right, bottom = geom["bounds"]
        x_min, x_max = geom["x_range"]
        y_min, y_max = geom["y_range"]

        canvas.create_text(
            left,
            15,
            text=(
                f"{geom['metric_label']} PCoA · 前两轴解释 "
                f"{(geom['axis1_prop'] + geom['axis2_prop']) * 100:.1f}% 正特征值"
                "（悬停样方查看详情）"
            ),
            anchor="w",
            fill=COLORS["text"],
            font=("Microsoft YaHei UI", 9, "bold"),
        )

        # Gridlines and ticks
        for index in range(5):
            frac = index / 4
            gx = left + (right - left) * frac
            xv = x_min + (x_max - x_min) * frac
            gy = bottom - (bottom - top) * frac
            yv = y_min + (y_max - y_min) * frac
            canvas.create_line(gx, top, gx, bottom, fill="#E8ECE9", width=1)
            canvas.create_text(
                gx,
                bottom + 12,
                text=f"{xv:.3g}",
                fill=COLORS["muted"],
                font=("Consolas", 8),
            )
            canvas.create_line(left, gy, right, gy, fill="#E8ECE9", width=1)
            canvas.create_text(
                left - 8,
                gy,
                text=f"{yv:.3g}",
                anchor="e",
                fill=COLORS["muted"],
                font=("Consolas", 8),
            )

        if geom["zero_x"] is not None:
            canvas.create_line(
                geom["zero_x"], top, geom["zero_x"], bottom, fill="#B5C0B8", dash=(4, 3)
            )
        if geom["zero_y"] is not None:
            canvas.create_line(
                left, geom["zero_y"], right, geom["zero_y"], fill="#B5C0B8", dash=(4, 3)
            )

        canvas.create_rectangle(left, top, right, bottom, outline="#263238", width=1.2)
        canvas.create_text(
            (left + right) / 2,
            bottom + 30,
            text=f"PCoA 1 ({geom['axis1_prop'] * 100:.1f}%)",
            fill=COLORS["text"],
            font=("Microsoft YaHei UI", 8, "bold"),
        )
        canvas.create_text(
            38,
            (top + bottom) / 2,
            text=f"PCoA 2\n({geom['axis2_prop'] * 100:.1f}%)",
            fill=COLORS["text"],
            font=("Microsoft YaHei UI", 8, "bold"),
        )

        # Site points and direct labels (when <= 20 sites)
        points = geom["points"]
        self._pcoa_points = points
        label_points = len(points) <= 20
        for index, point in enumerate(points):
            self._draw_canvas_point(
                canvas,
                x=point["x"],
                y=point["y"],
                color=point["color"],
                shape=point["shape"],
            )
            if label_points:
                anchor = "e" if point["x"] > right - 72 else "w"
                lx = point["x"] - 8 if anchor == "e" else point["x"] + 8
                ly = point["y"] - 8 if index % 2 == 0 else point["y"] + 12
                canvas.create_text(
                    lx,
                    ly,
                    text=point["site"],
                    anchor=anchor,
                    fill=COLORS["text"],
                    font=("Microsoft YaHei UI", 8),
                )

        # Envfit vector arrows
        for vector in geom["vectors"]:
            dash = () if vector["significant"] else (5, 3)
            canvas.create_line(
                vector["x0"],
                vector["y0"],
                vector["x1"],
                vector["y1"],
                fill=COLORS["vector"],
                width=2.2 if vector["significant"] else 1.7,
                dash=dash,
                arrow="last",
                arrowshape=(9, 11, 4),
            )
            anchor = "e" if vector["x1"] > right - 80 else "w"
            lx = vector["x1"] - 6 if anchor == "e" else vector["x1"] + 6
            ly = vector["y1"] - 8 if vector["y1"] <= vector["y0"] else vector["y1"] + 12
            canvas.create_text(
                lx,
                ly,
                text=f"{vector['field']} (R²={vector['r_squared']:.2f})",
                anchor=anchor,
                fill=COLORS["vector"],
                font=("Microsoft YaHei UI", 9, "bold"),
            )

        # Right-side legend
        legend_x = right + 18
        legend_y = top + 6
        if geom["groups"]:
            canvas.create_text(
                legend_x,
                legend_y,
                text=geom["group_by"] or "分组",
                anchor="w",
                fill=COLORS["text"],
                font=("Microsoft YaHei UI", 9, "bold"),
            )
            legend_y += 22
            for group in geom["groups"]:
                color, shape = geom["styles"][group]
                self._draw_canvas_point(
                    canvas,
                    x=legend_x + 6,
                    y=legend_y,
                    color=color,
                    shape=shape,
                    radius=4.5,
                )
                canvas.create_text(
                    legend_x + 18,
                    legend_y,
                    text=group,
                    anchor="w",
                    fill=COLORS["text"],
                    font=("Microsoft YaHei UI", 9),
                )
                legend_y += 22
            legend_y += 10

        if geom["vectors"]:
            canvas.create_text(
                legend_x,
                legend_y,
                text="环境向量 (√R²)",
                anchor="w",
                fill=COLORS["vector"],
                font=("Microsoft YaHei UI", 9, "bold"),
            )
            legend_y += 20
            for vector in geom["vectors"]:
                star = " *" if vector["significant"] else ""
                canvas.create_text(
                    legend_x,
                    legend_y,
                    text=f"{vector['field']}: {vector['r_squared']:.2f}{star}",
                    anchor="w",
                    fill=COLORS["muted"],
                    font=("Microsoft YaHei UI", 8),
                )
                legend_y += 18

    def _clear_pcoa_tooltip(self) -> None:
        canvas = getattr(self, "_pcoa_canvas", None)
        if canvas is None or not canvas.winfo_exists():
            return
        for item in self._pcoa_tooltip_items:
            canvas.delete(item)
        self._pcoa_tooltip_items = []

    def _on_pcoa_hover(self, event) -> None:
        canvas = getattr(self, "_pcoa_canvas", None)
        if canvas is None or not canvas.winfo_exists():
            return
        self._clear_pcoa_tooltip()
        nearest = None
        best_dist = 14.0
        for point in self._pcoa_points:
            dist = math.hypot(event.x - point["x"], event.y - point["y"])
            if dist < best_dist:
                best_dist = dist
                nearest = point
        if nearest is None:
            return
        ring = canvas.create_oval(
            nearest["x"] - 9,
            nearest["y"] - 9,
            nearest["x"] + 9,
            nearest["y"] + 9,
            outline=COLORS["green_dark"],
            width=2,
        )
        lines = [f"样方：{nearest['site']}"]
        if nearest["group"]:
            lines.append(f"分组：{nearest['group']}")
        lines.append(f"PCoA：({nearest['pcoa1']:.3f}, {nearest['pcoa2']:.3f})")
        shannon_text = self._number(nearest["shannon"])
        lines.append(f"丰富度：{nearest['richness']} · Shannon：{shannon_text}")
        tip_text = "\n".join(lines)

        width = canvas.winfo_width()
        height = canvas.winfo_height()
        tx = nearest["x"] - 210 if nearest["x"] > width * 0.58 else nearest["x"] + 14
        tx = min(max(tx, 12), max(12, width - 220))
        ty = nearest["y"] - 72 if nearest["y"] > height * 0.6 else nearest["y"] + 12
        ty = min(max(ty, 10), max(10, height - 86))
        text_item = canvas.create_text(
            tx + 8,
            ty + 6,
            text=tip_text,
            anchor="nw",
            fill=COLORS["text"],
            font=("Microsoft YaHei UI", 8),
        )
        bbox = canvas.bbox(text_item)
        box = canvas.create_rectangle(
            bbox[0] - 8,
            bbox[1] - 6,
            bbox[2] + 8,
            bbox[3] + 6,
            fill="#FFFFFF",
            outline=COLORS["green"],
            width=1.2,
        )
        canvas.tag_raise(text_item, box)
        self._pcoa_tooltip_items = [ring, box, text_item]

    def _build_inference_tab(
        self, report: dict[str, list[dict[str, object]]]
    ) -> None:
        tab = Frame(self.results_notebook, bg=COLORS["surface"])
        self.results_notebook.add(tab, text="组间与环境检验")

        rows = build_inference_table_rows(report)
        if not rows:
            Label(
                tab,
                text=(
                    "本次分析未启用样地信息表，因此未运行 PERMANOVA / PERMDISP / Mantel / envfit。\n"
                    "可点击“返回调整”导入样地信息表，或从左侧载入“研究示例”体验完整多元检验。"
                ),
                bg=COLORS["surface"],
                fg=COLORS["muted"],
                font=("Microsoft YaHei UI", 10),
                justify=LEFT,
            ).pack(expand=True, padx=24)
            return

        inference_summary = group_inference_summary_text(report)
        if inference_summary:
            Label(
                tab,
                text=inference_summary,
                bg=COLORS["green_soft"],
                fg=COLORS["green_dark"],
                font=("Microsoft YaHei UI", 8),
                justify=LEFT,
                anchor="w",
                wraplength=900,
                padx=12,
                pady=6,
            ).pack(fill=X, padx=12, pady=(8, 4))

        columns = ("test", "target", "stat", "p_raw", "p_adj", "perm", "note")
        headings = {
            "test": "分析项",
            "target": "对象 / 组对",
            "stat": "核心统计量",
            "p_raw": "原始 p",
            "p_adj": "Holm p",
            "perm": "置换设计",
            "note": "解读与提醒",
        }
        widths = {
            "test": 175,
            "target": 155,
            "stat": 168,
            "p_raw": 82,
            "p_adj": 82,
            "perm": 165,
            "note": 210,
        }
        frame = Frame(
            tab,
            bg=COLORS["surface"],
            highlightbackground=COLORS["line"],
            highlightthickness=1,
        )
        frame.pack(fill=BOTH, expand=True, padx=12, pady=(4, 10))
        tree = ttk.Treeview(frame, columns=columns, show="headings", height=8)
        y_scroll = ttk.Scrollbar(frame, orient="vertical", command=tree.yview)
        x_scroll = ttk.Scrollbar(frame, orient="horizontal", command=tree.xview)
        tree.configure(yscrollcommand=y_scroll.set, xscrollcommand=x_scroll.set)
        for col in columns:
            tree.heading(col, text=headings[col])
            tree.column(col, width=widths[col], minwidth=64, anchor="w")
        tree.tag_configure("even", background=COLORS["surface"])
        tree.tag_configure("odd", background=COLORS["surface_alt"])
        for index, values in enumerate(rows):
            tree.insert("", END, values=values, tags=("even" if index % 2 == 0 else "odd",))
        x_scroll.pack(side="bottom", fill=X)
        tree.pack(side=LEFT, fill=BOTH, expand=True)
        y_scroll.pack(side=RIGHT, fill=Y)

    def _build_indicators_and_coverage_tab(
        self, report: dict[str, list[dict[str, object]]]
    ) -> None:
        tab = Frame(self.results_notebook, bg=COLORS["surface"])
        self.results_notebook.add(tab, text="指示物种与覆盖率")

        indval_rows = report.get("indicator_species") or []
        cov_rows = report.get("coverage_hill") or []
        if not indval_rows and not cov_rows:
            Label(
                tab,
                text="启用“采样够不够”或导入分组信息后，将在此展示等覆盖率 Hill (q=0,1,2) 标准化表与 IndVal 指示物种表。",
                bg=COLORS["surface"],
                fg=COLORS["muted"],
                font=("Microsoft YaHei UI", 10),
            ).pack(expand=True, padx=24)
            return

        if indval_rows:
            Label(
                tab,
                text="IndVal 指示物种分析（Dufrêne & Legendre 1997 · 按 IndVal 降序）",
                bg=COLORS["surface"],
                fg=COLORS["text"],
                font=("Microsoft YaHei UI", 9, "bold"),
                anchor="w",
            ).pack(fill=X, padx=12, pady=(8, 3))
            ind_frame = Frame(
                tab,
                bg=COLORS["surface"],
                highlightbackground=COLORS["line"],
                highlightthickness=1,
            )
            ind_frame.pack(fill=BOTH, expand=True, padx=12, pady=(0, 8))
            cols = ("species", "group", "a", "b", "indval", "p_raw", "p_bh")
            tree = ttk.Treeview(ind_frame, columns=cols, show="headings", height=5)
            scroll = ttk.Scrollbar(ind_frame, orient="vertical", command=tree.yview)
            tree.configure(yscrollcommand=scroll.set)
            for col, title, width in (
                ("species", "物种", 170),
                ("group", "关联组", 100),
                ("a", "特异性 A", 82),
                ("b", "忠实度 B", 82),
                ("indval", "IndVal", 82),
                ("p_raw", "原始 p", 82),
                ("p_bh", "BH-FDR p", 90),
            ):
                tree.heading(col, text=title)
                tree.column(col, width=width, minwidth=64, anchor="w")
            tree.tag_configure("even", background=COLORS["surface"])
            tree.tag_configure("odd", background=COLORS["surface_alt"])
            for idx, r in enumerate(indval_rows):
                tree.insert(
                    "",
                    END,
                    values=(
                        r.get("species", ""),
                        r.get("associated_group", ""),
                        f"{float(r['specificity_A']):.3f}",
                        f"{float(r['fidelity_B']):.3f}",
                        f"{float(r['indval']):.3f}",
                        f"{float(r['p_value_raw']):.4g}",
                        f"{float(r['p_value_bh']):.4g}",
                    ),
                    tags=("even" if idx % 2 == 0 else "odd",),
                )
            tree.pack(side=LEFT, fill=BOTH, expand=True)
            scroll.pack(side=RIGHT, fill=Y)

        if cov_rows:
            target_c = cov_rows[0].get("target_coverage", "")
            c_text = f"（目标覆盖率 C* = {float(target_c):.4f}）" if target_c != "" else ""
            Label(
                tab,
                text=f"等覆盖率 Hill 多样性标准化（Chao & Jost 2012 / Chao et al. 2014）{c_text}",
                bg=COLORS["surface"],
                fg=COLORS["text"],
                font=("Microsoft YaHei UI", 9, "bold"),
                anchor="w",
            ).pack(fill=X, padx=12, pady=(4, 3))
            cov_frame = Frame(
                tab,
                bg=COLORS["surface"],
                highlightbackground=COLORS["line"],
                highlightthickness=1,
            )
            cov_frame.pack(fill=BOTH, expand=True, padx=12, pady=(0, 10))
            cols = ("site", "obs_cov", "method", "m_eff", "q0", "q1", "q2")
            tree = ttk.Treeview(cov_frame, columns=cols, show="headings", height=5)
            scroll = ttk.Scrollbar(cov_frame, orient="vertical", command=tree.yview)
            tree.configure(yscrollcommand=scroll.set)
            for col, title, width in (
                ("site", "样方", 120),
                ("obs_cov", "观测覆盖率", 92),
                ("method", "类型", 92),
                ("m_eff", "等效个体数", 92),
                ("q0", "Hill q=0", 88),
                ("q1", "Hill q=1", 88),
                ("q2", "Hill q=2", 88),
            ):
                tree.heading(col, text=title)
                tree.column(col, width=width, minwidth=64, anchor="w")
            tree.tag_configure("even", background=COLORS["surface"])
            tree.tag_configure("odd", background=COLORS["surface_alt"])
            method_zh = {
                "interpolated": "插值稀释",
                "observed": "观测值",
                "extrapolated": "外推 (≤2×)",
            }
            for idx, r in enumerate(cov_rows):
                if r.get("status") != "ok":
                    vals = (r.get("site", ""), "—", str(r.get("message", "不可计算")), "—", "—", "—", "—")
                else:
                    vals = (
                        r.get("site", ""),
                        f"{float(r['observed_coverage']):.4f}",
                        method_zh.get(str(r.get("method", "")), str(r.get("method", ""))),
                        f"{float(r['effective_sample_size']):.1f}",
                        f"{float(r['hill_q0']):.3f}",
                        f"{float(r['hill_q1']):.3f}",
                        f"{float(r['hill_q2']):.3f}",
                    )
                tree.insert("", END, values=vals, tags=("even" if idx % 2 == 0 else "odd",))
            tree.pack(side=LEFT, fill=BOTH, expand=True)
            scroll.pack(side=RIGHT, fill=Y)

    def _build_quality_tab(
        self, report: dict[str, list[dict[str, object]]]
    ) -> None:
        tab = Frame(self.results_notebook, bg=COLORS["surface"])
        self.results_notebook.add(tab, text="数据质量")

        issues = [
            (
                str(row.get("severity", "info")),
                str(row.get("code", "")),
                str(row.get("subject", "—") or "—"),
                str(row.get("message", "")),
            )
            for row in report.get("quality") or []
        ]
        issues.extend(
            (
                str(row.get("severity", "info")),
                str(row.get("code", "")),
                str(row.get("site", "—") or "—"),
                str(row.get("message", "")),
            )
            for row in report.get("metadata_issues") or []
        )
        if not issues:
            Label(
                tab,
                text="✓ 数据质量检查全部通过：未发现空样方、全零物种、严重采样不平衡或元数据失配。",
                bg=COLORS["green_soft"],
                fg=COLORS["green_dark"],
                font=("Microsoft YaHei UI", 10, "bold"),
                padx=18,
                pady=14,
            ).pack(fill=X, padx=18, pady=18)
            return

        severity_zh = {"error": "错误", "warning": "警告", "info": "提示"}
        frame = Frame(
            tab,
            bg=COLORS["surface"],
            highlightbackground=COLORS["line"],
            highlightthickness=1,
        )
        frame.pack(fill=BOTH, expand=True, padx=14, pady=12)
        columns = ("severity", "code", "subject", "message")
        tree = ttk.Treeview(frame, columns=columns, show="headings", height=8)
        y_scroll = ttk.Scrollbar(frame, orient="vertical", command=tree.yview)
        tree.configure(yscrollcommand=y_scroll.set)
        for col, title, width in (
            ("severity", "级别", 70),
            ("code", "检查项", 160),
            ("subject", "涉及对象", 120),
            ("message", "说明与建议", 460),
        ):
            tree.heading(col, text=title)
            tree.column(col, width=width, minwidth=64, anchor="w")
        tree.tag_configure("even", background=COLORS["surface"])
        tree.tag_configure("odd", background=COLORS["surface_alt"])
        for index, (sev, code, subj, msg) in enumerate(issues):
            tree.insert(
                "",
                END,
                values=(severity_zh.get(sev, sev), code, subj, msg),
                tags=("even" if index % 2 == 0 else "odd",),
            )
        tree.pack(side=LEFT, fill=BOTH, expand=True)
        y_scroll.pack(side=RIGHT, fill=Y)

    def _build_methods_tab(
        self, report: dict[str, list[dict[str, object]]]
    ) -> None:
        tab = Frame(self.results_notebook, bg=COLORS["surface"])
        self.results_notebook.add(tab, text="论文 Methods")

        methods_text = render_methods(report)
        toolbar = Frame(tab, bg=COLORS["surface"])
        toolbar.pack(fill=X, padx=14, pady=(10, 6))
        copy_feedback = StringVar(value="")

        def copy_methods() -> None:
            self.root.clipboard_clear()
            self.root.clipboard_append(methods_text)
            copy_feedback.set("已复制 Methods ✓")
            self._set_status("Methods 文本已复制到剪贴板", state="ready")

        def copy_bibtex() -> None:
            self.root.clipboard_clear()
            self.root.clipboard_append(bibtex_citation_text())
            copy_feedback.set("已复制 BibTeX ✓")
            self._set_status("BibTeX 引用已复制到剪贴板", state="ready")

        # Pack right-side action buttons first so left-side caption never clips them.
        self._button(toolbar, "复制 Methods 文本", copy_methods).pack(side=RIGHT)
        self._button(toolbar, "复制 BibTeX", copy_bibtex, subtle=True).pack(
            side=RIGHT, padx=(0, 8)
        )
        Label(
            toolbar,
            textvariable=copy_feedback,
            bg=COLORS["surface"],
            fg=COLORS["green"],
            font=("Microsoft YaHei UI", 9, "bold"),
        ).pack(side=RIGHT, padx=(0, 10))
        Label(
            toolbar,
            text="可直接复制到论文 Methods 或补充材料",
            bg=COLORS["surface"],
            fg=COLORS["muted"],
            font=("Microsoft YaHei UI", 9),
            anchor="w",
        ).pack(side=LEFT, fill=X, expand=True)

        text_frame = Frame(
            tab,
            bg=COLORS["surface"],
            highlightbackground=COLORS["line"],
            highlightthickness=1,
        )
        text_frame.pack(fill=BOTH, expand=True, padx=14, pady=(0, 12))
        text_widget = Text(
            text_frame,
            wrap="word",
            bg=COLORS["surface_alt"],
            fg=COLORS["text"],
            font=("Consolas", 9),
            relief="flat",
            padx=12,
            pady=10,
        )
        scroll = ttk.Scrollbar(
            text_frame, orient="vertical", command=text_widget.yview
        )
        text_widget.configure(yscrollcommand=scroll.set)
        text_widget.insert("1.0", methods_text)
        text_widget.configure(state="disabled")
        text_widget.pack(side=LEFT, fill=BOTH, expand=True)
        scroll.pack(side=RIGHT, fill=Y)

    def show_history(self) -> None:
        self._clear_main()
        self._activate_nav("history")
        self._header(
            "历史分析",
            "回看本次运行软件期间已完成的分析，方便对比不同距离度量或离散度中心。",
        )
        content = Frame(self.main, bg=COLORS["background"])
        content.pack(fill=BOTH, expand=True, padx=48, pady=(8, 24))

        if not self.history:
            Label(
                content,
                text="本次会话还没有完成的分析记录。请先从“开始分析”或“载入研究示例”运行一次分析。",
                bg=COLORS["surface"],
                fg=COLORS["muted"],
                font=("Microsoft YaHei UI", 10),
                padx=20,
                pady=20,
            ).pack(fill=X)
            return

        columns = ("time", "file", "metric", "center", "sites", "species")
        frame = Frame(
            content,
            bg=COLORS["surface"],
            highlightbackground=COLORS["line_strong"],
            highlightthickness=1,
        )
        frame.pack(fill=BOTH, expand=True)
        tree = ttk.Treeview(frame, columns=columns, show="headings")
        for col, title, width in (
            ("time", "时间", 90),
            ("file", "数据文件", 220),
            ("metric", "群落距离", 130),
            ("center", "PERMDISP 中心", 130),
            ("sites", "样方数", 80),
            ("species", "物种数", 80),
        ):
            tree.heading(col, text=title)
            tree.column(col, width=width, anchor="w")
        for index, item in enumerate(self.history):
            center = item["permdisp_center"]
            center_zh = (
                "空间中位数" if center == "median" else ("质心" if center else "—")
            )
            try:
                metric_zh = dissimilarity_label(str(item["metric"]))
            except ValueError:
                metric_zh = str(item["metric"])
            tree.insert(
                "",
                END,
                iid=str(index),
                values=(
                    item["timestamp"],
                    item["source_file"],
                    metric_zh,
                    center_zh,
                    item["site_count"],
                    item["gamma_richness"],
                ),
            )
        tree.pack(fill=BOTH, expand=True)

        def open_selected(_event=None) -> None:
            selection = tree.selection()
            if not selection:
                return
            entry = self.history[int(selection[0])]
            self.report = entry["report"]
            self.show_results()

        tree.bind("<Double-1>", open_selected)
        footer = Frame(content, bg=COLORS["background"])
        footer.pack(fill=X, pady=(12, 0))
        self._button(
            footer, "查看选中结果 →", open_selected, primary=True
        ).pack(side=RIGHT)

    @staticmethod
    def _number(value: object) -> str:
        return "—" if value is None else f"{float(value):.4f}"

    @staticmethod
    def _compact_number(value: object) -> str:
        return "—" if value is None else f"{float(value):g}"

    def export_file(self, output_format: str) -> None:
        if not self.report:
            return
        extension = {"json": ".json", "markdown": ".md", "svg": ".svg"}[output_format]
        filename = filedialog.asksaveasfilename(
            title="保存分析结果",
            defaultextension=extension,
            filetypes=[(output_format.upper(), f"*{extension}")],
        )
        if not filename:
            return
        try:
            Path(filename).write_text(
                render(self.report, output_format), encoding="utf-8"
            )
        except (OSError, ValueError) as exc:
            messagebox.showerror("导出失败", str(exc))
            return
        self._set_status(f"已保存 {Path(filename).name}", state="ready")
        messagebox.showinfo("导出完成", f"结果已保存到：\n{filename}")

    def export_bundle(self) -> None:
        if not self.report:
            return
        directory = filedialog.askdirectory(title="选择完整报告保存文件夹")
        if not directory:
            return
        output = Path(directory) / "EcoTally-analysis"
        try:
            files = write_bundle(self.report, output)
        except (OSError, ValueError) as exc:
            messagebox.showerror("导出失败", str(exc))
            return
        self._set_status("完整报告已导出", state="ready")
        if messagebox.askyesno(
            "导出完成",
            f"已生成 {len(files)} 个文件（含校验清单与矢量图）：\n{output}\n\n是否现在打开文件夹？",
        ):
            if hasattr(os, "startfile"):
                try:
                    os.startfile(str(output))
                except OSError:
                    pass

    def show_help(self) -> None:
        self._clear_main()
        self._activate_nav("help")
        self._header("帮助与教程", "三步完成一次透明、可复现的群落生态分析。")
        text = (
            "1. 准备数据\n"
            "长表至少包含 site、species、abundance 三列；也支持每列一个物种的宽表，自动识别逗号、制表符与分号分隔。\n\n"
            "2. 选择问题与距离度量\n"
            "默认采用 Bray–Curtis 丰度相异度；若只关注物种出现/未出现，可在“分析”步骤切换为 Jaccard 或 Sørensen。\n"
            "导入样地信息表后，可指定主要分组、配对/区组、环境梯度以及 PERMDISP 中心（质心或抗离群点的空间中位数）；"
            "分组分析会自动生成 Holm 校正的两两 PERMANOVA 与两两 PERMDISP，环境梯度会同步运行 Mantel 与 envfit 向量拟合。\n\n"
            "3. 阅读与导出结果\n"
            "结果页分为 5 个标签页：概览与样方（支持点击列头排序）、交互式 PCoA 排序图（悬停查看样方详情并叠加 envfit 箭头）、"
            "组间与环境检验汇总、数据质量明细、以及可一键复制的论文 Methods 文本。\n"
            f"{metric_guide_text()}\n\n"
            "遇到问题时，可点击左侧“载入研究示例”立即体验完整的三生境研究流程。"
        )
        Label(
            self.main,
            text=text,
            justify=LEFT,
            wraplength=780,
            bg=COLORS["background"],
            fg=COLORS["text"],
            font=("Microsoft YaHei UI", 10),
            anchor="nw",
        ).pack(fill=BOTH, expand=True, padx=48, pady=18)

    def show_about(self) -> None:
        self._clear_main()
        self._activate_nav("about")
        self._header("关于 EcoTally", "透明、轻量、完全离线，服务群落生态学习与可复现研究。")
        Label(
            self.main,
            text=(
                f"EcoTally {__version__}\n\n"
                "核心功能仅依赖 Python 标准库，无联网、无后台服务、无数据上传。"
                "支持 α/β/γ 多样性、采样完整度、功能性状、Bray–Curtis/Jaccard/Sørensen PCoA、"
                "PERMANOVA、质心与空间中位数 PERMDISP、Holm 校正两两检验、"
                "Mantel 关联、envfit 环境向量拟合、区组内置换与论文辅助导出。\n\n"
                "开源许可证：MIT\n"
                "项目主页：https://github.com/B2N06/ecotally-tool--"
            ),
            justify=LEFT,
            wraplength=780,
            bg=COLORS["background"],
            fg=COLORS["text"],
            font=("Microsoft YaHei UI", 10),
            anchor="nw",
        ).pack(fill=BOTH, expand=True, padx=48, pady=18)

    def reset(self) -> None:
        self._analysis_run_id = getattr(self, "_analysis_run_id", 0) + 1
        self.analysis_running = False
        self.root.configure(cursor="")
        self.source_path = None
        self.traits_path = None
        self.metadata_path = None
        self.metadata_fields = ()
        self.report = None
        self.file_text.set("尚未选择数据文件")
        self.data_summary_text.set("")
        self.metadata_text.set("可选：尚未选择样地信息表")
        self.group_field.set("")
        self.block_field.set("")
        self.environment_field.set("")
        self.metric_label_var.set(METRIC_CHOICES[0][1])
        self.permdisp_center_label_var.set(PERMDISP_CENTER_CHOICES[0][1])
        self.pcoa_correction_label_var.set(PCOA_CORRECTION_CHOICES[0][1])
        self._set_status("就绪", state="ready")
        self.show_import()


def main() -> None:
    _enable_windows_dpi_awareness()
    root = Tk()
    EcoTallyDesktop(root)
    root.mainloop()


if __name__ == "__main__":
    main()
