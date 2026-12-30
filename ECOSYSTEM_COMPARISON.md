# Similar-tool review and EcoTally direction

Review date: 2026-08-17.

EcoTally is not intended to replace the mature ecology ecosystems below. Its
role is a transparent first analysis that biology students can run offline,
then inspect, cite, or carry into R and Python. This comparison records which
ideas were adopted and which gaps remain, so development decisions are
traceable.

| Tool | Mature strengths relevant to EcoTally | Direction adopted or retained |
| --- | --- | --- |
| [vegan](https://github.com/vegandevs/vegan) | Broad R ordination and diversity methods, ecological null models, restricted permutations, Mantel tests, and `betadisper` | Keep exported matrices interoperable with R; retain auditable strata for label and matrix permutations and prioritize environmental fitting |
| [scikit-bio](https://github.com/scikit-bio/scikit-bio) | Reusable Python alpha/beta diversity APIs, PCoA, PERMANOVA, PERMDISP, ANOSIM, Mantel, and bioenv | Cross-check Mantel and centroid PERMDISP against documented examples; keep method parameters explicit in machine-readable output |
| [phyloseq](https://github.com/joey711/phyloseq) | Integrated abundance, taxonomy, sample-metadata, phylogenetic, ordination, and reproducible visualization objects for microbiome studies | Keep community data and site metadata joined by stable site identifiers; preserve analysis provenance without limiting EcoTally to sequencing data |
| [ecopy](https://github.com/Auerilas/ecopy) | Python diversity, ordination, regression, and matrix-comparison methods for ecological data | Keep a dependency-light Python API, but pair calculations with a guided desktop workflow and publication audit bundle |
| [QIIME 2 diversity](https://library.qiime2.org/plugins/qiime2/q2-diversity/overview) | Metadata-driven pipelines, many ecological and phylogenetic distances, rarefaction, PCoA, Mantel, PERMANOVA, PERMDISP, and pairwise group tests | Retain metadata-first group analysis and self-describing artifacts; plan adjusted pairwise tests and more distances without copying a plugin-heavy workflow |
| [iNEXT](https://github.com/JohnsonHsieh/iNEXT) | Sample-size- and coverage-based rarefaction/extrapolation for Hill numbers q = 0, 1, and 2 with bootstrap intervals | Preserve exact observed-sample rarefaction; add coverage-based standardization and clearly labeled extrapolation in a later validated release |

## Improvement delivered in 0.40.0

EcoTally now integrates the core methodological stack expected in top-tier
community ecology publications while preserving a zero-dependency standard-
library core and full SHA-256 audit provenance:

- **Coverage-based Hill rarefaction & extrapolation (`q = 0, 1, 2`)** aligned
  with Chao & Jost (2012), Chao et al. (2014), and `iNEXT`, including
  equal-coverage standardization, 2× extrapolation guards, and `rarefaction.svg`.
- **Lingoes & Cailliez negative-eigenvalue corrections** aligned with
  `ape::pcoa` and `vegan::wcmdscale`, propagating cleanly into PCoA,
  omnibus/pairwise PERMDISP, and db-RDA with explicit method labels.
- **Distance-based RDA (`db-RDA`)** aligned with Legendre & Anderson (1999)
  and `vegan::capscale` / `dbrda`, reporting Peres-Neto adjusted `R²`, Type III
  marginal term tests with Holm adjustment, and `dbrda.svg` biplots.
- **Indicator species analysis (`IndVal`)** aligned with Dufrêne & Legendre
  (1997) and `indicspecies`, with Benjamini–Hochberg FDR and Holm corrections,
  plus 95% bootstrap effect-size CIs for two-group tests and Nekola–White
  distance-decay OLS slopes on Mantel tests.
- **Reviewer verification suite (`scripts/verify_numerical_accuracy.py`)**
  providing one-command NumPy cross-checks and 60×120 timing benchmarks.

## Improvement delivered in 0.35.0

Multivariate analyses (`community_pcoa`, one-way and pairwise PERMANOVA,
centroid and spatial-median PERMDISP, Mantel, and `envfit`) now accept
`jaccard` and `sorensen` dissimilarities in addition to `bray_curtis` via
`--metric`, allowing abundance-weighted and incidence-based comparisons within
the same reproducible workflow. The offline Windows desktop app now provides a
5-tab results workspace with an interactive equal-aspect PCoA + `envfit` canvas
(with site hover tooltips), sortable site tables, structured inference and data
quality views, one-click clipboard copy of manuscript Methods text, metric and
PERMDISP-center controls, a full 3-habitat built-in research example, and
in-session analysis history.

## Improvement delivered in 0.34.0

EcoTally now closes two high-priority gaps identified from `vegan`:

- **Ordination environmental vector fitting (`envfit`)**: fits continuous
  environmental metadata linearly onto Bray-Curtis PCoA scores with exact or
  fixed-seed Monte Carlo site permutations, optional within-block restrictions,
  a complete conservative Holm adjustment family, explicit `not_computable`
  rows, site/block audits, and `sqrt(R²)`-scaled arrow overlays in
  `ordination.svg`.
- **Spatial-median PERMDISP (`center="median"`)**: complements centroid
  PERMDISP for both omnibus and pairwise dispersion diagnostics using a
  scale-invariant Vardi–Zhang Weiszfeld solver, recording `center="median"` and
  median-distance columns explicitly so centroid results remain untouched.

## Improvement delivered in 0.33.0

Every post-hoc pairwise PERMANOVA can now be accompanied by a pairwise
centroid PERMDISP diagnostic. Following the transparent diagnostics exposed by
vegan's `betadisper` and scikit-bio's `permdisp`, EcoTally rebuilds the
Bray-Curtis subset, positive-axis PCoA space, centroids, and restricted
permutation design for each pair. It adds group and site distance tables,
pair-specific block audits, raw and Holm-adjusted p-values, and explicit
`not_computable` reasons. Pairwise PERMDISP uses its own complete conservative
Holm family, separate from pairwise PERMANOVA. This localizes dispersion
warnings without treating unequal spread as evidence of different centroids.

## Improvement delivered in 0.32.0

EcoTally now performs post-hoc Bray-Curtis PERMANOVA for every group pair when
requested. It follows the metadata-driven pairwise workflow exposed by QIIME 2
while adding details needed for audit and manuscript supplements: raw and
Holm-adjusted p-values, pair-specific sample sizes and effect summaries,
pair-specific exact or Monte Carlo counts, within-block audits, and explicit
`not_computable` rows. Every requested pair remains in the conservative Holm
family, with unavailable hypotheses treated as non-rejected. The desktop
workflow enables this automatically for group analysis;
the CLI keeps it explicit with `--pairwise-permanova` because the number of
comparisons grows quadratically with group count.

## Improvement delivered in 0.31.0

EcoTally now tests whether Bray-Curtis community dissimilarity is associated
with absolute differences in a numeric environmental field. The implementation
follows scikit-bio's explicit Pearson/Spearman and alternative-hypothesis
interface while retaining vegan-style within-stratum row/column permutations.
It adds exact enumeration, fixed-seed Monte Carlo sampling, complete site and
pair-distance audits, and conservative manuscript cautions. Partial Mantel is
deliberately excluded rather than presented as a general control for spatial
structure. The major-version review also verifies that the exported pair audit
uses the same validated symmetric matrices as the reported statistic.

## Improvement delivered in 0.30.0

PERMANOVA and PERMDISP can now use the same metadata-defined, within-block
permutation design for pairs, randomized blocks, or repeated sampling units.
EcoTally enumerates the exact Cartesian product of unique within-block
labelings when feasible and otherwise shuffles only inside each block with a
fixed seed. The report records the block field, total and exchangeable block
counts, total allowed labelings, and a block-by-block group-count audit. This
closes the highest-priority reproducibility gap identified from vegan while
keeping the implementation explicit and dependency-light.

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

1. Multi-factor / interaction PERMANOVA and partial db-RDA variance
   partitioning (`varpart`).
2. Phylogenetic diversity and phylogenetic beta-diversity (Faith's PD, UniFrac)
   from Newick trees.
3. Richer longitudinal / repeated-measures mixed-design inference.
4. Stable 1.0 schemas after public community feedback and journal peer review.

Every addition should preserve reproducible seeds, exact enumeration where
feasible, visible exclusions, numerical cross-checks, and stable export names.
