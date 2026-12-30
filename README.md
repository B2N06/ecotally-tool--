# EcoTally

[简体中文](README.zh-CN.md) · [Methods and formulas](METHODOLOGY.md) ·
[Numerical validation](VALIDATION.md) ·
[Similar-tool review](ECOSYSTEM_COMPARISON.md) ·
[Contributing](CONTRIBUTING.md) · [Release notes](RELEASE_NOTES.md) ·
[Roadmap](ROADMAP.md)

## For biology students

Have a spreadsheet with sampling sites, species names, and counts? EcoTally
turns it into an easy-to-read biodiversity report. It helps you see how many
species were found, whether a community is dominated by a few species, how
different sites are, and whether sampling may have missed species. With a
site-information table, it can also test whether replicated habitats or
treatments differ in overall species composition.

**Windows users can download `EcoTally.exe` and start without installing
Python or writing code.** Choose a CSV/TSV file, select the questions you want
to answer, and export the results. The app explains the main findings in plain
language while keeping the full calculation details for coursework and
reproducible research. Complete exports include copy-ready methods text,
analysis tables, input hashes, and an editable vector ordination figure for
use while preparing a paper.

![EcoTally Windows desktop interface](design-reference-desktop.png)

EcoTally is a small, auditable open-source toolkit for community ecology.
It turns species-abundance observations into reproducible biodiversity
summaries without hiding calculations behind a large software stack.

EcoTally provides Shannon diversity, Simpson diversity, inverse Simpson,
Pielou evenness, Hill numbers (q = 0, 1, 2), Jaccard and Sørensen
dissimilarity, and Bray-Curtis dissimilarity. Pairwise results also identify
shared and site-unique species. Integer count data receives sample coverage,
bias-corrected Chao1 richness, and individual-based rarefaction support.
Dataset reports partition alpha, beta, and gamma richness and summarize species
occupancy across sites.
Built-in quality checks flag empty sites, all-zero species, single-site inputs,
and severe sampling imbalance before results are interpreted.
Reports also include Berger-Parker dominance and tidy rank-abundance data for
inspecting dominant and rare species.
Hellinger-based LCBD and SCBD partitions identify unusually composed sites and
the species contributing most to overall beta diversity.
Pairwise Sørensen dissimilarity is partitioned into turnover and nestedness,
distinguishing species replacement from richness differences.
Bray-Curtis PCoA summarizes compositional separation among sites and exports
all eigenvalue diagnostics needed to judge the two-dimensional view.
One-way PERMANOVA tests two or more replicated groups with exact enumeration
when the permutation space is small and fixed-seed Monte Carlo permutations
otherwise. A paired centroid-based PERMDISP test checks whether apparent group
separation may instead be accompanied by unequal within-group spread. For
paired plots, blocks, or repeated sampling units, both tests can restrict label
permutations within a site-metadata field and export a block-by-block audit.
For multi-group studies, optional post-hoc pairwise PERMANOVA retests every
group pair under the same exchangeability rule and controls family-wise error
with Holm-adjusted p-values; matching pairwise PERMDISP diagnostics localize
unequal spread, and untestable pairs remain visible with a reason.
Mantel tests relate Bray-Curtis community dissimilarity to absolute differences
in numeric environmental metadata using Pearson or Spearman correlation,
whole-site row/column permutations, explicit exclusions, and the same optional
within-block restriction. Environmental vector fitting (`envfit`) projects
continuous numeric metadata linearly onto Bray-Curtis PCoA scores with
Holm-adjusted permutation p-values and `sqrt(R²)`-scaled arrows overlaid on
`ordination.svg`. PERMDISP supports both centroid (default) and spatial-median
(`--permdisp-center median`) group centers for omnibus and pairwise dispersion
diagnostics, with optional Lingoes or Cailliez negative-eigenvalue correction
(`--pcoa-correction`). PCoA, PERMANOVA, PERMDISP, db-RDA, Mantel, and `envfit`
all support `--metric {bray_curtis,jaccard,sorensen}` (default: `bray_curtis`).
For publication-ready community ecology analyses, EcoTally also provides
Chao–Jost coverage-based rarefaction and extrapolation for Hill numbers
`q = 0, 1, 2` (`--coverage-standardization`, `rarefaction.svg`), distance-based
redundancy analysis (`--dbrda-field`, Peres-Neto adjusted `R²`, Type III
marginal tests, `dbrda.svg`), Dufrêne–Legendre indicator species analysis
(`--indval-permutations`, BH-FDR & Holm adjusted), bootstrap effect-size CIs,
and distance-decay slopes. The native Windows desktop app provides a six-tab
results workspace with an interactive PCoA + `envfit` canvas, sortable site
metrics, indicator species & coverage tables, one-click Methods and BibTeX
citation copy, and in-session analysis history.

## Windows desktop app

Download the newest `EcoTally.exe` from
[GitHub Releases](https://github.com/B2N06/ecotally-tool--/releases/latest).
The desktop app follows three steps: import data, choose analyses, and review
or export results. The command-line and Python interfaces remain available for
automated or advanced workflows.

EcoTally runs fully offline, opens no listening port, and needs no Windows
Firewall exception. Download `EcoTally.exe.sha256` with the executable and
verify its hash. An “unknown publisher” prompt is a SmartScreen reputation
check rather than a network request; see
[Windows security and trust](WINDOWS_SECURITY.md).

Test LCBD against independently permuted species columns:

```shell
python -m ecotally examples/observations.csv --lcbd-permutations 999 \
  --format markdown
```

Permutation tests use a fixed seed by default and report the corrected
`(exceedances + 1) / (permutations + 1)` p-value.

```python
from ecotally import calculate_diversity

result = calculate_diversity([12, 7, 3, 1])
print(result.to_dict())
```

Analyze a long-form CSV with the columns `site,species,abundance`:

```shell
python -m ecotally examples/observations.csv
python -m ecotally examples/observations.csv --format json -o report.json
python -m ecotally examples/observations.csv --format markdown -o report.md
```

Matrix-style CSV files are detected automatically:

```shell
python -m ecotally examples/community-matrix.csv
```

Repeated observations of a species at the same site are summed. UTF-8 files
with or without a BOM are accepted. JSON reports contain both per-site
diversity and every pairwise site comparison. CSV output contains per-site
metrics for convenient spreadsheet use.
Markdown reports are ready to attach to fieldwork notes or repository issues.
Input delimiters are detected automatically for comma-separated, tab-separated,
and semicolon-separated community, trait, and site metadata tables.

Add deterministic percentile bootstrap intervals for integer count data:

```shell
python -m ecotally examples/observations.csv --format markdown --bootstrap 999
```

The default random seed is fixed, so identical inputs and settings produce
identical intervals.

Generate rarefaction curves with a chosen number of points:

```shell
python -m ecotally examples/observations.csv --format json --rarefaction 20
```

For integer count datasets, EcoTally also reports mean richness standardized
to the smallest non-empty site total.

Export a square distance matrix for clustering, ordination, R, or GIS:

```shell
python -m ecotally examples/observations.csv --format matrix
python -m ecotally examples/observations.csv --format matrix --metric jaccard
```

Create Bray-Curtis PCoA scores and a vector ordination figure:

```shell
python -m ecotally examples/observations.csv --pcoa-axes 2 \
  --format bundle -o pcoa-analysis
```

The bundle contains `ordination.csv`, the full eigenvalue table,
negative-eigenvalue diagnostics, and `ordination.svg`. Axis proportions use
the sum of positive eigenvalues. A large negative eigenvalue is flagged because
Bray-Curtis is not always exactly Euclidean.

Analyze numeric functional traits:

```shell
python -m ecotally examples/observations.csv --traits examples/traits.csv \
  --standardize-traits --format markdown -o functional-report.md
```

Functional reports include trait coverage, abundance-weighted trait means,
functional dispersion, and Rao's quadratic entropy. Trait distances are
Euclidean; standardize columns first when units or scales differ strongly.
The `--standardize-traits` option performs a population z-score across species;
constant traits become zero and therefore do not affect distances.

## Reproducibility

JSON and Markdown reports record the EcoTally version, analysis options,
source filenames, and SHA-256 hashes of observation and trait files. The hash
lets collaborators verify that two reports used byte-identical input without
embedding private field data in the report.

Generate a Hill diversity profile to inspect sensitivity to rare versus
dominant species:

```shell
python -m ecotally examples/observations.csv --format markdown \
  --hill-orders 0,0.5,1,2,3
```

Order 0 is richness, order 1 is the exponential of Shannon entropy, and order
2 is inverse Simpson. Higher orders increasingly emphasize dominant species.

Create an accessible, publication-friendly vector summary with no plotting
dependencies:

```shell
python -m ecotally examples/observations.csv --format svg -o diversity.svg
```

Export a self-describing analysis bundle with full JSON, Markdown, manuscript
methods text, a SHA-256 manifest, one CSV per non-empty report section, and the
PCoA figure when ordination is enabled:

```shell
python -m ecotally examples/observations.csv --format bundle -o analysis
```

Join arbitrary site-level fields such as treatment, habitat, year, or
coordinates:

```shell
python -m ecotally examples/observations.csv \
  --site-metadata examples/site-metadata.csv --format json
```

Joined fields use a `meta_` prefix. Reports flag observation sites without
metadata and metadata rows without observations.

Summarize communities by a metadata field:

```shell
python -m ecotally examples/observations.csv \
  --site-metadata examples/site-metadata.csv --group-by habitat \
  --format markdown
```

Each group receives site count, gamma richness, mean alpha richness, Whittaker
beta, and total abundance.

For exactly two groups, test the mean difference in a site-level metric:

```shell
python -m ecotally examples/observations.csv \
  --site-metadata examples/site-metadata.csv --group-by habitat \
  --group-metric shannon --group-permutations 999 --format markdown
```

The report defines the effect as `mean(group_b) - mean(group_a)`, with group
names sorted for deterministic direction, and reports a corrected two-sided
permutation p-value.

Test whether replicated habitats differ in their full community composition:

```shell
python -m ecotally examples/three-habitats.csv \
  --site-metadata examples/three-habitats-metadata.csv --group-by habitat \
  --pcoa-axes 2 --permanova-permutations 999 --permanova-seed 0 \
  --permdisp-center median \
  --pairwise-permanova --pairwise-permdisp \
  --permutation-block transect \
  --envfit-field elevation_m \
  --mantel-field elevation_m --mantel-method spearman \
  --format bundle -o paper-analysis
```

PERMANOVA reports sums of squares, pseudo-F, R², p-value, group sizes,
permutation mode, and seed. The same command automatically runs centroid-based
PERMDISP and exports the F statistic, p-value, group mean/median/SD distances,
and every site's distance to its group centroid. Each group must contain at
least two non-empty sites. A significant PERMDISP result indicates unequal
spread, so interpret the corresponding PERMANOVA cautiously. Without
`--permutation-block`, labels are permuted across all included sites. With a
field such as `transect`, labels are permuted only among sites in the same
block; `permutation_blocks.csv` records every block and its group counts. This
restriction changes the randomization scheme but does not fit block as a model
term, so use it only when treatment labels are exchangeable within blocks.

With `--pairwise-permanova`, `pairwise_permanova.csv` reports every group pair,
pair-specific sample sizes, pseudo-F, R², raw p-value, Holm-adjusted p-value,
and whether the adjusted 0.05 threshold was met. The Holm adjustment family
contains every requested pair, and its adjusted p-value is the primary
inferential result. A non-computable pair is conservatively counted as a
non-rejected hypothesis while its exported p-value stays blank.
`pairwise_permutation_blocks.csv` records the
exchangeability audit separately for every pair. A pair that lacks replication,
variation, or a valid within-block label exchange is retained as
`not_computable`; it is not silently removed from the Holm family.
Pairwise tests should follow a pre-specified omnibus question rather than be
selected after inspecting the results.

With `--pairwise-permdisp`, `pairwise_permdisp.csv` gives each PERMANOVA pair a
matching centroid-dispersion diagnostic, with raw and Holm-adjusted p-values.
Its companion group, site, and block tables expose the underlying distances
and exchangeability design. The adjustment family again contains every
requested pair; a non-computable pair stays visible and is conservatively
non-rejected. A Holm-significant PERMDISP pair indicates unequal within-group
spread, not different group centroids, so interpret the corresponding
pairwise PERMANOVA cautiously.

The same example also tests whether sites with larger elevation differences
have larger Bray-Curtis dissimilarities. `mantel.csv` reports Mantel r, the
two-sided permutation p-value, mode, seed, and exclusions;
`mantel_distances.csv` exposes every paired community and environmental
distance. Mantel r is a distance-matrix association, not a response slope or
causal effect. Shared spatial or temporal gradients can produce an association,
and p-values from multiple `--mantel-field` options are not adjusted.

## Development

```shell
python -m pip install -e .
python -m unittest discover -s tests
```

Release-level numerical cross-checks are recorded in
[VALIDATION.md](VALIDATION.md).

## Data conventions

- Each row is an observation; duplicate site/species rows are summed.
- Wide tables use `site` as the first column and species names as other columns.
- Abundance may be an integer count or a non-negative continuous quantity.
- Zero-abundance records do not contribute to richness or incidence.
- Shannon uses natural logarithms. Simpson is reported as `1 - sum(p²)`.
- Jaccard uses presence/absence; Bray-Curtis uses abundance.
- Sørensen uses presence/absence and gives shared species twice the weight.

EcoTally is released under the MIT License.
