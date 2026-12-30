# EcoTally

[English](README.md) · [方法与公式](METHODOLOGY.md) ·
[数值验证](VALIDATION.md) ·
[相似工具对照](ECOSYSTEM_COMPARISON.md) ·
[参与贡献](CONTRIBUTING.md) · [发行说明](RELEASE_NOTES.md) ·
[路线图](ROADMAP.md)

## 给生物学学生的简单说明

如果你手里有一张记录了“样方、物种、数量”的表格，EcoTally 可以把它变成
容易阅读的生物多样性报告。它能帮你看出：每个样方有多少种生物、群落是否
被少数优势种控制、不同样方差别有多大，以及本次采样是否可能漏掉了一些物种。
如果再提供一张样方信息表，它还能检验多个重复样方所属的生境或处理组在整体
物种组成上是否存在差异。

**Windows 用户直接下载 `EcoTally.exe` 就能使用，不需要安装 Python，也不用
写代码。** 选择 CSV/TSV 表格、勾选想回答的问题，然后查看或导出结果。软件会
用简单语言说明主要发现，同时保留课程作业和可复现研究需要的完整计算结果。
完整导出包还包含可直接修改的论文 Methods 文本、分析表、输入文件哈希以及
可编辑的 PCoA（`ordination.svg`）、db-RDA（`dbrda.svg`）与稀释/外推曲线
（`rarefaction.svg`）矢量图，方便整理 SCI 论文与补充材料。新版 `0.40.0`
桌面端内置 6 标签页科研结果工作台（含可排序样方表、支持悬停提示与环境箭头的
交互式 PCoA 图、组间检验与 db-RDA 汇总、指示物种 IndVal 与等覆盖率 Hill 数表、
数据质量明细、一键复制 BibTeX 与论文 Methods 文本及会话历史回看），并支持在
Bray–Curtis、Jaccard 与 Sørensen 距离、质心/空间中位数 PERMDISP 以及
Lingoes/Cailliez 负特征值校正之间自由切换。

![EcoTally Windows 桌面界面](design-reference-desktop.png)

EcoTally 是一个轻量、透明、可复现的开源群落生态学工具。它读取物种丰度
数据，生成 α、β、γ 多样性、采样完整度与 Chao–Jost 覆盖率标准化 Hill 数
（`q = 0, 1, 2` 稀释与 2× 外推曲线）、功能多样性、带 Lingoes/Cailliez 负特征值
校正的 PCoA、约束排序 db-RDA（Peres-Neto 校正 R² 与 Type III 边际检验）、
PERMANOVA、centroid/空间中位数 PERMDISP、Holm 校正的两两检验、Dufrêne–Legendre
指示物种分析（IndVal + BH-FDR / Holm）、两样本 95% Bootstrap 效应量置信区间、
环境向量拟合（`envfit`）、Mantel 与距离衰减（distance-decay OLS）以及数据质量报告。
核心运行零第三方依赖、仅依赖 Python 标准库，便于审稿人审计计算过程和长期保存工作流。

## Windows 桌面版

请从 [GitHub Releases](https://github.com/B2N06/ecotally-tool--/releases/latest)
下载最新版 `EcoTally.exe`。桌面版按“导入数据 → 选择分析 → 查看与导出结果”
三步操作；需要批量处理或编程调用时，仍可使用命令行和 Python 接口。

EcoTally 完全离线运行，不联网、不监听端口，也不需要 Windows 防火墙例外。
下载时请同时取得 `EcoTally.exe.sha256` 并核对文件哈希。Windows 的“未知
发布者”提示属于 SmartScreen 应用信誉检查，不是软件请求联网；详情见
[Windows 安全与可信发布说明](WINDOWS_SECURITY.md)。

## 快速开始

长表数据包含 `site,species,abundance` 三列：

```csv
site,species,abundance
forest,oak,12
forest,fern,7
marsh,reed,20
```

运行分析：

```shell
python -m pip install -e .
python -m ecotally examples/observations.csv
python -m ecotally examples/observations.csv --format markdown -o report.md
```

EcoTally 会自动识别长表和“每行一个样方、每列一个物种”的宽表。
群落、性状和样方元数据均会自动识别逗号、制表符或分号分隔格式。

## 常用分析

```shell
# Bootstrap 置信区间
python -m ecotally examples/observations.csv --bootstrap 999 --format json

# 稀释曲线
python -m ecotally examples/observations.csv --rarefaction 20 --format json

# Hill 多样性谱
python -m ecotally examples/observations.csv --hill-orders 0,0.5,1,2,3 \
  --format markdown

# 功能性状分析；不同单位的性状先标准化
python -m ecotally examples/observations.csv --traits examples/traits.csv \
  --standardize-traits --format markdown

# 输出可用于 R、GIS 或聚类的距离矩阵
python -m ecotally examples/observations.csv --format matrix \
  --metric bray_curtis

# 计算 Bray–Curtis PCoA；完整包内含坐标、特征值、诊断与 SVG 图
python -m ecotally examples/observations.csv --pcoa-axes 2 \
  --format bundle -o pcoa-analysis

# 生成无额外绘图库依赖的矢量图
python -m ecotally examples/observations.csv --format svg -o diversity.svg

# 导出完整 JSON、Markdown、Methods、带校验哈希的清单和各报告分区 CSV
python -m ecotally examples/observations.csv --format bundle -o analysis

# 联接处理组、年份、栖息地、坐标等样方元数据
python -m ecotally examples/observations.csv \
  --site-metadata examples/site-metadata.csv --format json

# 按栖息地汇总各组 α、β、γ 多样性
python -m ecotally examples/observations.csv \
  --site-metadata examples/site-metadata.csv --group-by habitat \
  --format markdown

# 对两个组的平均 Shannon 差进行标签置换检验
python -m ecotally examples/observations.csv \
  --site-metadata examples/site-metadata.csv --group-by habitat \
  --group-metric shannon --group-permutations 999 --format markdown

# 检验有重复样方的不同生境是否存在整体群落组成差异（含 0.40.0 SCI 全套分析与三张 SVG）
python -m ecotally examples/three-habitats.csv \
  --site-metadata examples/three-habitats-metadata.csv --group-by habitat \
  --coverage-standardization \
  --pcoa-axes 2 --pcoa-correction lingoes \
  --permanova-permutations 999 --permanova-seed 0 \
  --permdisp-center median \
  --pairwise-permanova --pairwise-permdisp \
  --permutation-block transect \
  --envfit-field elevation_m \
  --dbrda-field elevation_m --dbrda-permutations 999 \
  --indval-permutations 999 \
  --mantel-field elevation_m --mantel-method spearman \
  --format bundle -o paper-analysis
```

## 结果解释

- 丰富度只计算丰度大于零的物种。
- Shannon 指数使用自然对数。
- Simpson 多样性为 `1 - Σp²`，逆 Simpson 为 `1 / Σp²`。
- Jaccard 和 Sørensen 使用出现/未出现数据；Bray–Curtis 使用丰度。
- Chao1、稀释和 Bootstrap 要求非负整数个体数。
- 功能距离使用欧氏距离；性状单位不同时建议启用标准化。
- 报告会标注空样方、全零物种和严重采样不平衡。
- 报告包含 Berger–Parker 优势度以及可直接绘图的等级–丰度数据。
- LCBD 与 SCBD 分解会指出组成最独特的样方和推动整体差异的物种。
- Sørensen 差异会分解为物种替代与丰富度嵌套两部分。
- PCoA 支持 Bray–Curtis、Jaccard 和 Sørensen 距离；报告列出全部特征值，
  可通过 `--pcoa-correction lingoes` 或 `--pcoa-correction cailliez` 消除
  非欧氏距离引起的负特征值，并同步用于 PERMDISP 离散度计算。
- `--coverage-standardization` 按 Chao & Jost (2012) 与 Chao et al. (2014)
  框架计算各样方采样覆盖率与等覆盖率 Hill 数（`q = 0, 1, 2`），默认将外推
  限制在观测样本量的 2 倍以内，并导出 `coverage_hill.csv`、`coverage_curves.csv`
  与双面板矢量图 `rarefaction.svg`。
- `--dbrda-field` 运行 Legendre & Anderson (1999) 距离基冗余分析（db-RDA），
  报告原始 R²、Peres-Neto et al. (2006) 校正 R²、全局与 Type III 边际
  Holm 校正置换检验，以及双标图 `dbrda.svg`。
- `--indval-permutations` 运行 Dufrêne & Legendre (1997) 指示物种分析，输出
  特异度 A、忠实度 B、IndVal、`sqrt_indval` 以及 BH-FDR 与 Holm 校正 p 值。
- PERMANOVA 报告平方和、pseudo-F、R²、p 值、组大小、置换方式和随机种子；
  每组至少需要两个非空样方。
- `--pairwise-permanova` 会对所有组对运行同样的检验，并把同一检验族中的原始
  p 值用 Holm 方法校正；论文判断应优先使用校正后的 p 值。
- `--pairwise-permdisp` 会为每个两两 PERMANOVA 组对配套检查离散度，并同样输出
  Holm 校正 p 值；显著表示组内离散程度不同，不表示组中心不同。
- 运行 PERMANOVA 时会自动配套运行 centroid PERMDISP，报告各组和各样方到
  组中心的距离，用来判断组内离散程度是否不同。

使用 `--lcbd-permutations 999` 可对 LCBD 运行可复现的物种列置换检验。

PERMANOVA 既可能反映组中心差异，也可能受组内离散程度影响。若 PERMDISP
显著，说明各组内部的离散程度不同，PERMANOVA 需要谨慎解释。对配对样方、区组
或同一采样单元的重复观测，可用 `--permutation-block 字段名` 把标签置换限制在
同一区组内；结果包中的 `permutation_blocks.csv` 会逐区组记录样方数和组别构成。
这个选项只约束随机化方式，并不会把区组作为模型解释项，因此必须确认处理标签在
每个区组内确实可交换。当前模型仍只有一个主要分组因子。

多组研究启用 `--pairwise-permanova` 后，`pairwise_permanova.csv` 会列出每个组对
的样本量、pseudo-F、R²、原始 p 值、Holm 校正 p 值和显著性判断；
`pairwise_permutation_blocks.csv` 会为每个组对单独记录区组可交换性。若某个组对
没有足够重复、没有组成变异，或在指定区组内无法交换标签，软件会保留
`not_computable` 行及原因，而不是静默删除。Holm 检验族仍包含所有事先请求的
组对，不可计算组对按“不拒绝”计入多重性，但导出的 p 值保持空白。两两检验应
服务于事先提出的总体 PERMANOVA 问题，不应只挑选看起来显著的组对。

同时启用 `--pairwise-permdisp` 后，`pairwise_permdisp.csv` 会逐组对报告离散度
F、原始和 Holm 校正 p 值；配套的 groups、sites 和 blocks 表会保留组距离摘要、
每个样方到组中心的距离和区组审计。不可计算组对也保留在完整 Holm 检验族中，
按“不拒绝”参与校正但导出 p 值留空。若某个组对的两两 PERMDISP 经校正后显著，
应谨慎解释同一组对的 PERMANOVA，因为差异可能同时包含组内离散程度不等。

示例还会检验“海拔差越大的样方，Bray–Curtis 群落差异是否也越大”。Mantel
检验使用完整样方的行列置换，而不会把每个成对距离误当成独立样本；可选择
Pearson 或 Spearman，并可继续限制在 `transect` 内置换。`mantel.csv`、
`mantel_sites.csv` 和 `mantel_distances.csv` 会保存统计量、纳入/排除样方及全部
配对距离。Mantel r 只是两个距离矩阵的关联，不是响应斜率或因果效应；共同的
空间、时间梯度也可能形成关联，多字段检验的 p 值目前不会自动校正。

完整定义、公式和边界条件见 [METHODOLOGY.md](METHODOLOGY.md)。

## 可复现性

JSON、Markdown 和 `methods.md` 包含 EcoTally 版本、运行参数、输入文件名和
SHA-256 哈希。相同数据与参数会产生相同的 Bootstrap、PCoA、db-RDA、IndVal
和置换结果。审稿人可直接运行 `PYTHONPATH=src python scripts/verify_numerical_accuracy.py`
独立核验与 NumPy / 精确有理数参考解的机器精度一致性，详见 [VALIDATION.md](VALIDATION.md)。

## 开源与引用

项目采用 MIT 许可证。研究中使用时请引用仓库中的 `CITATION.cff`。
贡献流程见 [CONTRIBUTING.md](CONTRIBUTING.md)。
