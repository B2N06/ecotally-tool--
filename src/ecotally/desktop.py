"""Native Windows desktop interface for EcoTally."""

from __future__ import annotations

import csv
import math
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
    Tk,
    X,
    Y,
    filedialog,
    messagebox,
    ttk,
)

from . import __version__
from .cli import analyze, render, write_bundle
from .io import _detect_delimiter, read_communities_csv, read_site_metadata_csv

COLORS = {
    "background": "#EEF3EF",
    "sidebar": "#E7EEE8",
    "surface": "#FFFFFF",
    "surface_alt": "#F3F7F4",
    "surface_selected": "#DDF0E2",
    "line": "#C7D4C9",
    "line_strong": "#8EAA94",
    "muted": "#59685E",
    "text": "#1F2923",
    "green": "#137A3D",
    "green_dark": "#0B5D2C",
    "green_soft": "#E6F1E9",
    "warning": "#A96216",
}


EXAMPLE_DATA = """site,species,abundance
forest-edge,Quercus mongolica,12
forest-edge,Betula platyphylla,8
forest-edge,Lespedeza bicolor,5
forest-core,Quercus mongolica,20
forest-core,Betula platyphylla,4
forest-core,Pinus tabuliformis,3
"""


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
) -> dict[str, object]:
    """Map student-facing choices to stable analysis parameters."""

    options: dict[str, object] = {
        "bootstrap": 200 if uncertainty else 0,
        "rarefaction": 12 if sampling else 0,
        "hill_orders": [0.0, 0.5, 1.0, 2.0, 3.0] if hill_profile else [],
        "traits_path": Path(traits_path) if traits_path else None,
        "standardize_trait_values": bool(traits_path),
        "pcoa_axes": 2,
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
                    "pairwise_permanova": True,
                    "pairwise_permdisp": True,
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
                }
            )
    return options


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
        if dispersion.get("status") == "not_computable":
            dispersion_text = "；PERMDISP 因数据离散信息不足而无法计算"
        elif dispersion:
            dispersion_p = float(dispersion["p_value"])
            dispersion_text = (
                "；PERMDISP 提示组内离散程度可能不相等，需谨慎解释"
                if dispersion_p < 0.05
                else "；PERMDISP 未提示明显的组内离散差异"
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
            f"环境距离：Bray–Curtis 与 {mantel['environment_field']} 差异的 "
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
                f"{threshold_text}；箭头已叠加在 PCoA SVG 图中，仅反映线性趋势。"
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
    warning = (
        "；存在较大的负特征值，解释图形前请查看诊断"
        if diagnostics.get("substantial_negative_eigenvalues")
        else ""
    )
    return (
        f"群落组成：Bray–Curtis PCoA 前两轴解释了 "
        f"{explained * 100:.1f}% 的正特征值总量{warning}。"
        "完整报告含坐标表、轴信息和可编辑 SVG 图。"
    )


class EcoTallyDesktop:
    """Three-step desktop workflow for students."""

    def __init__(self, root: Tk) -> None:
        self.root = root
        self.root.title(f"EcoTally {__version__} · 群落生态分析")
        self.root.geometry("1180x780")
        self.root.minsize(980, 680)
        self.root.configure(bg=COLORS["background"])

        self.source_path: Path | None = None
        self.traits_path: Path | None = None
        self.metadata_path: Path | None = None
        self.metadata_fields: tuple[str, ...] = ()
        self.report: dict[str, list[dict[str, object]]] | None = None
        self.step = 1
        self.analysis_running = False
        self._analysis_run_id = 0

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

        self._configure_styles()
        self._build_shell()
        self.show_import()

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
            font=("Microsoft YaHei UI", 12, "bold"),
        )

    def _build_shell(self) -> None:
        self.sidebar = Frame(self.root, bg=COLORS["sidebar"], width=210)
        self.sidebar.pack(side=LEFT, fill=Y)
        self.sidebar.pack_propagate(False)

        brand = Frame(self.sidebar, bg=COLORS["sidebar"])
        brand.pack(fill=X, padx=24, pady=(28, 30))
        Label(
            brand,
            text="EcoTally",
            bg=COLORS["sidebar"],
            fg=COLORS["green_dark"],
            font=("Segoe UI", 20, "bold"),
            anchor="w",
        ).pack(fill=X)
        Label(
            brand,
            text="群落分析 · 无代码",
            bg=COLORS["sidebar"],
            fg=COLORS["muted"],
            font=("Microsoft YaHei UI", 9),
            anchor="w",
        ).pack(fill=X, pady=(2, 0))

        self.nav_buttons: dict[str, Label] = {}
        for key, text, action in (
            ("start", "开始分析", self.reset),
            ("example", "载入示例数据", self.load_example),
            ("help", "帮助与教程", self.show_help),
            ("about", "关于 EcoTally", self.show_about),
        ):
            label = Label(
                self.sidebar,
                text=text,
                bg=COLORS["sidebar"],
                fg=COLORS["text"],
                font=("Microsoft YaHei UI", 11),
                anchor="w",
                padx=24,
                pady=13,
                cursor="hand2",
            )
            label.pack(fill=X, padx=8, pady=2)
            label.bind("<Button-1>", lambda _event, callback=action: callback())
            self.nav_buttons[key] = label
        self._activate_nav("start")

        status = Frame(self.sidebar, bg=COLORS["sidebar"])
        status.pack(side="bottom", fill=X, padx=24, pady=20)
        Label(
            status,
            textvariable=self.status_text,
            bg=COLORS["sidebar"],
            fg=COLORS["muted"],
            font=("Microsoft YaHei UI", 9),
            anchor="w",
        ).pack(fill=X)

        self.main = Frame(self.root, bg=COLORS["background"])
        self.main.pack(side=RIGHT, fill=BOTH, expand=True)

    def _activate_nav(self, active: str) -> None:
        for key, label in self.nav_buttons.items():
            label.configure(
                bg=COLORS["green_soft"] if key == active else COLORS["sidebar"],
                fg=COLORS["green_dark"] if key == active else COLORS["text"],
            )

    def _clear_main(self) -> None:
        for child in self.main.winfo_children():
            child.destroy()

    def _header(self, title: str, subtitle: str, step: int | None = None) -> Frame:
        header = Frame(self.main, bg=COLORS["background"])
        header.pack(fill=X, padx=58, pady=(34, 12))
        Label(
            header,
            text=title,
            bg=COLORS["background"],
            fg=COLORS["text"],
            font=("Microsoft YaHei UI", 24, "bold"),
            anchor="w",
        ).pack(fill=X)
        Label(
            header,
            text=subtitle,
            bg=COLORS["background"],
            fg=COLORS["muted"],
            font=("Microsoft YaHei UI", 11),
            anchor="w",
        ).pack(fill=X, pady=(8, 0))
        if step:
            self._stepper(header, step)
        return header

    def _stepper(self, parent: Frame, active: int) -> None:
        row = Frame(parent, bg=COLORS["background"])
        row.pack(fill=X, pady=(28, 4))
        for index, text in enumerate(("数据", "分析", "结果"), start=1):
            color = COLORS["green"] if index <= active else "#A9B0AB"
            Label(
                row,
                text=f"{index}  {text}",
                bg=COLORS["background"],
                fg=color,
                font=(
                    "Microsoft YaHei UI",
                    10,
                    "bold" if index == active else "normal",
                ),
            ).pack(side=LEFT)
            if index < 3:
                Canvas(
                    row,
                    height=2,
                    width=135,
                    bg=color if index < active else COLORS["line"],
                    highlightthickness=0,
                ).pack(side=LEFT, padx=14)

    def _button(
        self,
        parent: Frame,
        text: str,
        command,
        *,
        primary: bool = False,
        width: int = 16,
    ) -> Label:
        background = COLORS["green"] if primary else COLORS["surface"]
        foreground = "#FFFFFF" if primary else COLORS["green_dark"]
        label = Label(
            parent,
            text=text,
            bg=background,
            fg=foreground,
            font=("Microsoft YaHei UI", 10, "bold"),
            padx=18,
            pady=10,
            width=width,
            cursor="hand2",
            highlightthickness=1,
            highlightbackground=COLORS["green"] if not primary else background,
        )
        label.bind("<Button-1>", lambda _event: command())
        return label

    def show_import(self) -> None:
        self.step = 1
        self._clear_main()
        self._activate_nav("start")
        self._header(
            "开始一次群落分析",
            "选择物种丰度表，EcoTally 会帮你计算多样性并生成报告。",
            1,
        )
        content = Frame(self.main, bg=COLORS["background"])
        content.pack(fill=BOTH, expand=True, padx=58, pady=(4, 28))

        Label(
            content,
            text="导入物种丰度表",
            bg=COLORS["background"],
            fg=COLORS["text"],
            font=("Microsoft YaHei UI", 11, "bold"),
            anchor="w",
        ).pack(fill=X, pady=(0, 10))
        drop = Frame(
            content,
            bg=COLORS["surface"],
            height=112,
            highlightbackground="#92AF99",
            highlightthickness=1,
            cursor="hand2",
        )
        drop.pack(fill=X)
        drop.pack_propagate(False)
        drop.bind("<Button-1>", lambda _event: self.choose_file())
        instruction = Label(
            drop,
            text="点击这里选择 CSV、TSV 或分号分隔文件",
            bg=COLORS["surface"],
            fg=COLORS["text"],
            font=("Microsoft YaHei UI", 12, "bold"),
            cursor="hand2",
        )
        instruction.pack(pady=(30, 4))
        instruction.bind("<Button-1>", lambda _event: self.choose_file())
        Label(
            drop,
            text="支持长表和宽表；推荐列名 site、species、abundance",
            bg=COLORS["surface"],
            fg=COLORS["muted"],
            font=("Microsoft YaHei UI", 9),
        ).pack()

        self.file_row = Frame(
            content,
            bg=COLORS["surface_alt"],
            highlightbackground=COLORS["line_strong"],
            highlightthickness=1,
        )
        self.file_row.pack(fill=X, pady=(12, 16))
        self.file_label = Label(
            self.file_row,
            textvariable=self.file_text,
            bg=COLORS["surface_alt"],
            fg=COLORS["muted"],
            font=("Microsoft YaHei UI", 10),
            anchor="w",
            padx=16,
            pady=10,
        )
        self.file_label.pack(fill=X)

        preview_header = Frame(content, bg=COLORS["background"])
        preview_header.pack(fill=X, pady=(0, 8))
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

        # Reserve the action bar before the expandable preview so the primary
        # action remains visible at the minimum supported window height.
        self.import_footer = Frame(content, bg=COLORS["background"])
        self.import_footer.pack(side="bottom", fill=X, pady=(16, 0))
        self.continue_button = self._button(
            self.import_footer,
            "检查数据并继续",
            self.validate_and_continue,
            primary=True,
            width=18,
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
        scroll = ttk.Scrollbar(
            table_frame, orient="vertical", command=self.preview_table.yview
        )
        self.preview_table.configure(yscrollcommand=scroll.set)
        self.preview_table.pack(side=LEFT, fill=BOTH, expand=True)
        scroll.pack(side=RIGHT, fill=Y)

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

    def load_file(self, path: Path) -> None:
        try:
            headers, rows = preview_tabular_file(path)
        except (OSError, ValueError) as exc:
            messagebox.showerror("无法读取文件", str(exc))
            return
        self.source_path = path
        self.report = None
        self.file_text.set(
            f"{path.name}  ·  {path.stat().st_size / 1024:.1f} KB  ·  已选择"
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
        self.preview_table.delete(*self.preview_table.get_children())
        self.preview_table["columns"] = headers
        for header in headers:
            self.preview_table.heading(header, text=header)
            self.preview_table.column(header, width=160, minwidth=90, anchor="w")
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
        self.status_text.set("数据文件已载入")

    def load_example(self) -> None:
        example = Path(tempfile.gettempdir()) / "ecotally-example.csv"
        example.write_text(EXAMPLE_DATA, encoding="utf-8")
        self.show_import()
        self.load_file(example)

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

    def show_analysis(self) -> None:
        self.step = 2
        self._clear_main()
        self._header(
            "你想了解群落的哪些方面？",
            "保留默认选项就能得到一份完整、容易阅读的报告。",
            2,
        )
        content = Frame(self.main, bg=COLORS["background"])
        content.pack(fill=BOTH, expand=True, padx=58, pady=(4, 28))
        Label(
            content,
            textvariable=self.data_summary_text,
            bg=COLORS["green_soft"],
            fg=COLORS["green_dark"],
            font=("Microsoft YaHei UI", 10, "bold"),
            anchor="w",
            padx=14,
            pady=9,
        ).pack(fill=X, pady=(0, 14))

        options = (
            (
                self.include_sampling,
                "采样够不够",
                "计算覆盖率、Chao1 和稀释曲线，判断是否可能漏掉较多物种。",
            ),
            (
                self.include_uncertainty,
                "结果有多稳定",
                "用可复现的 Bootstrap 给核心指标加上区间。",
            ),
            (
                self.include_hill,
                "稀有种和优势种的影响",
                "生成 Hill 多样性谱，观察不同权重下的群落变化。",
            ),
            (
                self.include_functional,
                "物种性状有什么差异",
                "选择额外性状表后，计算功能离散度和 Rao’s Q。",
            ),
        )
        for variable, title, description in options:
            row = Frame(content, bg=COLORS["background"])
            row.pack(fill=X, pady=3)
            ttk.Checkbutton(
                row,
                text=title,
                variable=variable,
                style="Student.TCheckbutton",
            ).pack(anchor="w")
            Label(
                row,
                text=description,
                bg=COLORS["background"],
                fg=COLORS["muted"],
                font=("Microsoft YaHei UI", 9),
                anchor="w",
            ).pack(fill=X, padx=(28, 0), pady=(2, 8))

        trait_row = Frame(content, bg=COLORS["surface_alt"])
        trait_row.pack(fill=X, pady=(10, 0))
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
            bg=COLORS["surface_alt"],
            fg=COLORS["muted"],
            font=("Microsoft YaHei UI", 9),
            anchor="w",
            padx=14,
            pady=10,
        ).pack(side=LEFT, fill=X, expand=True)
        self._button(
            trait_row,
            "清除",
            self.clear_traits,
            width=6,
        ).pack(side=RIGHT, padx=(0, 8), pady=7)
        self._button(
            trait_row,
            "选择性状表",
            self.choose_traits,
            width=12,
        ).pack(side=RIGHT, padx=8, pady=7)

        metadata_panel = Frame(content, bg=COLORS["surface_alt"])
        metadata_panel.pack(fill=X, pady=(8, 0))
        metadata_top = Frame(metadata_panel, bg=COLORS["surface_alt"])
        metadata_top.pack(fill=X)
        Label(
            metadata_top,
            textvariable=self.metadata_text,
            bg=COLORS["surface_alt"],
            fg=COLORS["muted"],
            font=("Microsoft YaHei UI", 9),
            anchor="w",
            padx=14,
            pady=8,
        ).pack(side=LEFT, fill=X, expand=True)
        self._button(
            metadata_top,
            "清除",
            self.clear_metadata,
            width=6,
        ).pack(side=RIGHT, padx=(0, 8), pady=5)
        self._button(
            metadata_top,
            "选择样地信息表",
            self.choose_metadata,
            width=14,
        ).pack(side=RIGHT, padx=8, pady=5)
        selectors = Frame(metadata_panel, bg=COLORS["surface_alt"])
        selectors.pack(fill=X, padx=14, pady=(0, 9))
        Label(
            selectors,
            text="主要分组",
            bg=COLORS["surface_alt"],
            fg=COLORS["text"],
            font=("Microsoft YaHei UI", 9),
        ).pack(side=LEFT)
        self.group_combo = ttk.Combobox(
            selectors,
            textvariable=self.group_field,
            values=self.metadata_fields,
            state="readonly" if self.metadata_fields else "disabled",
            width=12,
        )
        self.group_combo.pack(side=LEFT, padx=(7, 12))
        Label(
            selectors,
            text="配对/区组（可选）",
            bg=COLORS["surface_alt"],
            fg=COLORS["text"],
            font=("Microsoft YaHei UI", 9),
        ).pack(side=LEFT)
        self.block_combo = ttk.Combobox(
            selectors,
            textvariable=self.block_field,
            values=("", *self.metadata_fields),
            state="readonly" if self.metadata_fields else "disabled",
            width=12,
        )
        self.block_combo.pack(side=LEFT, padx=(7, 12))
        Label(
            selectors,
            text="环境梯度（可选）",
            bg=COLORS["surface_alt"],
            fg=COLORS["text"],
            font=("Microsoft YaHei UI", 9),
        ).pack(side=LEFT)
        self.environment_combo = ttk.Combobox(
            selectors,
            textvariable=self.environment_field,
            values=("", *self.metadata_fields),
            state="readonly" if self.metadata_fields else "disabled",
            width=12,
        )
        self.environment_combo.pack(side=LEFT, padx=(7, 0))

        footer = Frame(content, bg=COLORS["background"])
        footer.pack(side="bottom", fill=X)
        self._button(footer, "返回", self.show_import, width=10).pack(side=LEFT)
        self.start_button = self._button(
            footer, "开始分析", self.start_analysis, primary=True, width=16
        )
        self.start_button.pack(side=RIGHT)

    def choose_traits(self) -> None:
        filename = filedialog.askopenfilename(
            title="选择物种性状表",
            filetypes=[("表格文件", "*.csv *.tsv *.txt"), ("所有文件", "*.*")],
        )
        if filename:
            self.traits_path = Path(filename)
            self.trait_text.set(f"性状表：{self.traits_path.name}")
            self.include_functional.set(True)

    def clear_traits(self) -> None:
        self.traits_path = None
        self.include_functional.set(False)
        if hasattr(self, "trait_text"):
            self.trait_text.set("可选：尚未选择物种性状表")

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

    def choose_metadata(self) -> None:
        filename = filedialog.askopenfilename(
            title="选择样地信息表",
            filetypes=[("表格文件", "*.csv *.tsv *.txt"), ("所有文件", "*.*")],
        )
        if not filename:
            return
        try:
            metadata = read_site_metadata_csv(Path(filename))
        except (OSError, ValueError) as exc:
            messagebox.showerror("样地信息表需要修改", str(exc))
            return
        fields = sorted({field for values in metadata.values() for field in values})
        if not fields:
            messagebox.showerror("样地信息表需要修改", "没有可用的分组字段")
            return
        self.metadata_path = Path(filename)
        self.metadata_fields = tuple(fields)
        group, block = suggest_metadata_fields(fields)
        environment = suggest_environment_field(
            fields,
            excluded=(group, block),
        )
        self.group_field.set(group)
        self.block_field.set(block)
        self.environment_field.set(environment)
        self.metadata_text.set(
            f"样地信息表：{self.metadata_path.name} · {len(metadata)} 个样方"
        )
        self.group_combo.configure(values=self.metadata_fields, state="readonly")
        self.block_combo.configure(
            values=("", *self.metadata_fields),
            state="readonly",
        )
        self.environment_combo.configure(
            values=("", *self.metadata_fields),
            state="readonly",
        )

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
        self.status_text.set("正在分析…")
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
        self.status_text.set("分析失败")
        if self.start_button.winfo_exists():
            self.start_button.configure(
                text="重新开始分析",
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
        self.status_text.set("分析完成")
        self.show_results()

    def show_results(self) -> None:
        self.step = 3
        self._clear_main()
        self._header(
            "分析完成",
            plain_language_summary(self.report or {}),
            3,
        )
        content = Frame(self.main, bg=COLORS["background"])
        content.pack(fill=BOTH, expand=True, padx=58, pady=(4, 28))

        report = self.report or {}
        dataset = (report.get("dataset") or [{}])[0]
        quality = report.get("quality") or []
        summary = Frame(content, bg=COLORS["surface_alt"])
        summary.pack(fill=X, pady=(0, 16))
        for label, value in (
            ("样方", dataset.get("site_count", 0)),
            ("物种", dataset.get("gamma_richness", 0)),
            ("总丰度", f"{float(dataset.get('total_abundance', 0)):g}"),
            ("数据质量", "需留意" if quality else "良好"),
        ):
            cell = Frame(summary, bg=COLORS["surface_alt"])
            cell.pack(side=LEFT, expand=True, fill=X, padx=18, pady=12)
            Label(
                cell,
                text=str(value),
                bg=COLORS["surface_alt"],
                fg=COLORS["green_dark"],
                font=("Segoe UI", 18, "bold"),
            ).pack()
            Label(
                cell,
                text=label,
                bg=COLORS["surface_alt"],
                fg=COLORS["muted"],
                font=("Microsoft YaHei UI", 9),
            ).pack()

        Label(
            content,
            text=metric_guide_text(),
            bg=COLORS["green_soft"],
            fg=COLORS["green_dark"],
            font=("Microsoft YaHei UI", 9),
            justify=LEFT,
            anchor="w",
            wraplength=940,
            padx=14,
            pady=9,
        ).pack(fill=X, pady=(0, 12))
        ordination_text = ordination_summary_text(report)
        if ordination_text:
            Label(
                content,
                text=ordination_text,
                bg=COLORS["surface_alt"],
                fg=COLORS["text"],
                font=("Microsoft YaHei UI", 9),
                justify=LEFT,
                anchor="w",
                wraplength=940,
                padx=14,
                pady=8,
            ).pack(fill=X, pady=(0, 12))
        inference_text = group_inference_summary_text(report)
        if inference_text:
            Label(
                content,
                text=inference_text,
                bg=COLORS["green_soft"],
                fg=COLORS["green_dark"],
                font=("Microsoft YaHei UI", 9),
                justify=LEFT,
                anchor="w",
                wraplength=940,
                padx=14,
                pady=8,
            ).pack(fill=X, pady=(0, 12))

        columns = (
            "site",
            "richness",
            "shannon",
            "simpson",
            "pielou_evenness",
        )
        self.result_footer = Frame(content, bg=COLORS["background"])
        self.result_footer.pack(side="bottom", fill=X, pady=(16, 0))
        self._button(self.result_footer, "返回调整", self.show_analysis, width=11).pack(
            side=LEFT
        )
        self._button(
            self.result_footer,
            "导出 JSON",
            lambda: self.export_file("json"),
            width=11,
        ).pack(side=RIGHT, padx=(8, 0))
        self.export_bundle_button = self._button(
            self.result_footer,
            "导出完整报告",
            self.export_bundle,
            primary=True,
            width=15,
        )
        self.export_bundle_button.pack(side=RIGHT)

        quality_text = (
            "数据质量检查未发现明显问题。"
            if not quality
            else f"发现 {len(quality)} 条数据质量提示；完整报告中有详细说明。"
        )
        Label(
            content,
            text=quality_text,
            bg=COLORS["background"],
            fg=COLORS["warning"] if quality else COLORS["muted"],
            font=("Microsoft YaHei UI", 9),
            anchor="w",
        ).pack(side="bottom", fill=X, pady=(10, 0))

        table_frame = Frame(
            content,
            bg=COLORS["surface"],
            highlightbackground=COLORS["line_strong"],
            highlightthickness=1,
        )
        table_frame.pack(fill=BOTH, expand=True)
        table = ttk.Treeview(table_frame, columns=columns, show="headings", height=3)
        scroll = ttk.Scrollbar(table_frame, orient="vertical", command=table.yview)
        table.configure(yscrollcommand=scroll.set)
        labels = {
            "site": "样方",
            "richness": "丰富度",
            "shannon": "Shannon",
            "simpson": "Simpson",
            "pielou_evenness": "均匀度",
        }
        for column in columns:
            table.heading(column, text=labels[column])
            table.column(column, anchor="w", width=150)
        table.tag_configure("even", background=COLORS["surface"])
        table.tag_configure("odd", background=COLORS["surface_alt"])
        for index, row in enumerate(report.get("sites", [])):
            table.insert(
                "",
                END,
                values=[
                    row.get("site", ""),
                    row.get("richness", "—"),
                    self._number(row.get("shannon")),
                    self._number(row.get("simpson")),
                    self._number(row.get("pielou_evenness")),
                ],
                tags=("even" if index % 2 == 0 else "odd",),
            )
        table.pack(side=LEFT, fill=BOTH, expand=True)
        scroll.pack(side=RIGHT, fill=Y)

    @staticmethod
    def _number(value: object) -> str:
        return "—" if value is None else f"{float(value):.4f}"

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
        self.status_text.set(f"已保存 {Path(filename).name}")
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
        self.status_text.set("完整报告已导出")
        messagebox.showinfo(
            "导出完成",
            f"已生成 {len(files)} 个文件：\n{output}",
        )

    def show_help(self) -> None:
        self._clear_main()
        self._activate_nav("help")
        self._header("帮助与教程", "三步完成一次可复现的群落分析。")
        text = (
            "1. 准备数据\n"
            "长表至少包含 site、species、abundance 三列；也支持每列一个物种的宽表。\n\n"
            "2. 选择问题\n"
            "默认选项适合课程作业和初步探索。性状分析需要额外的物种性状表；"
            "比较生境、处理组或环境梯度时可导入样地信息表，并选择主要分组、"
            "配对/区组及环境梯度字段；分组分析会自动生成 Holm 校正的两两 "
            "PERMANOVA 与两两 PERMDISP。\n\n"
            "3. 阅读结果\n"
            "先看数据质量，再比较丰富度、Shannon 和均匀度。\n"
            f"{metric_guide_text()}\n"
            "PCoA 图展示样方组成的相对距离，不直接代表统计显著性。\n"
            "不要把描述性差异直接当作因果结论。\n\n"
            "遇到问题时，可先用左侧“载入示例数据”检查软件是否正常。"
        )
        Label(
            self.main,
            text=text,
            justify=LEFT,
            wraplength=760,
            bg=COLORS["background"],
            fg=COLORS["text"],
            font=("Microsoft YaHei UI", 11),
            anchor="nw",
        ).pack(fill=BOTH, expand=True, padx=58, pady=20)

    def show_about(self) -> None:
        self._clear_main()
        self._activate_nav("about")
        self._header("关于 EcoTally", "透明、轻量，服务群落生态学习与可复现研究。")
        Label(
            self.main,
            text=(
                f"EcoTally {__version__}\n\n"
                "它把物种丰度表转换成容易阅读的多样性报告，"
                "支持 PCoA、PERMANOVA、Holm 校正两两 PERMANOVA/PERMDISP、"
                "Mantel 环境关联、区组内置换和论文辅助导出；"
                "计算过程可追溯，并记录输入文件哈希与分析参数。\n\n"
                "开源许可证：MIT\n"
                "项目主页：https://github.com/B2N06/ecotally-tool--"
            ),
            justify=LEFT,
            wraplength=760,
            bg=COLORS["background"],
            fg=COLORS["text"],
            font=("Microsoft YaHei UI", 11),
            anchor="nw",
        ).pack(fill=BOTH, expand=True, padx=58, pady=20)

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
        self.status_text.set("就绪")
        self.show_import()


def main() -> None:
    root = Tk()
    EcoTallyDesktop(root)
    root.mainloop()


if __name__ == "__main__":
    main()
