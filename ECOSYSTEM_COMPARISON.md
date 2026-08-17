# Similar-tool review and EcoTally direction

Review date: 2026-08-17.

EcoTally is not intended to replace the mature ecology ecosystems below. Its
role is a transparent first analysis that biology students can run offline,
then inspect, cite, or carry into R and Python. This comparison records which
ideas were adopted and which gaps remain, so development decisions are
traceable.

| Tool | Mature strengths relevant to EcoTally | Direction adopted or retained |
| --- | --- | --- |
| [vegan](https://github.com/vegandevs/vegan) | Broad R ordination and diversity methods, ecological null models, restricted permutations, and `betadisper` | Keep exported matrices interoperable with R; prioritize PERMDISP, then restricted permutations and environmental fitting |
| [scikit-bio](https://github.com/scikit-bio/scikit-bio) | Reusable Python alpha/beta diversity APIs, PCoA, PERMANOVA, PERMDISP, ANOSIM, Mantel, and bioenv | Validate centroid PERMDISP against its documented example; keep method parameters explicit in machine-readable output |
| [QIIME 2 diversity](https://library.qiime2.org/plugins/qiime2/q2-diversity/overview) | Metadata-driven pipelines, many ecological and phylogenetic distances, rarefaction, PCoA, Mantel, PERMANOVA, PERMDISP, and pairwise group tests | Retain metadata-first group analysis and self-describing artifacts; plan adjusted pairwise tests and more distances without copying a plugin-heavy workflow |
| [iNEXT](https://github.com/JohnsonHsieh/iNEXT) | Sample-size- and coverage-based rarefaction/extrapolation for Hill numbers q = 0, 1, and 2 with bootstrap intervals | Preserve exact observed-sample rarefaction; add coverage-based standardization and clearly labeled extrapolation in a later validated release |

## Improvement delivered in 0.29.0

PERMANOVA and PERMDISP now run as a paired diagnostic when PERMANOVA is
requested. PERMANOVA asks whether group locations in community-composition
space differ. PERMDISP asks whether groups have different within-group spread.
Reporting both reduces the risk of interpreting unequal dispersion as a clean
location effect.

EcoTally 0.29.0 uses group centroids on positive-eigenvalue PCoA axes. This
choice is recorded as `positive_pcoa_axes` in every result and reproduces the
centroid statistic in the scikit-bio documentation. Negative eigenvalues are
still reported because Bray-Curtis is not always Euclidean. Future support for
spatial medians or an alternative negative-axis correction must use a new,
explicit method label rather than silently changing old results.

## EcoTally's deliberate strengths

- A single Windows executable and a guided, no-code desktop workflow.
- Offline analysis with no server, account, or field-data upload.
- A dependency-light calculation core that can be audited from source.
- JSON, CSV, Markdown, SVG, methods text, input hashes, and a checksum manifest
  in one reproducible bundle.
- Plain-language explanations beside research-oriented tables and diagnostics.

## Prioritized gaps

1. Restricted permutations for blocks, pairs, repeated measures, and temporal
   or spatial constraints.
2. Spatial-median PERMDISP and an explicitly named negative-axis correction.
3. Pairwise multigroup comparisons with multiplicity-adjusted p-values.
4. Mantel tests, environmental fitting, and constrained ordination support.
5. Coverage-based rarefaction/extrapolation for Hill q = 0, 1, and 2.
6. Additional ecological and phylogenetic distance measures.

Every addition should preserve reproducible seeds, exact enumeration where
feasible, visible exclusions, numerical cross-checks, and stable export names.
