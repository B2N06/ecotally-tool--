# EcoTally 0.40.0

EcoTally 0.40.0 brings the core statistical toolkit expected in top-tier
community ecology publications into a zero-dependency, auditable Python and
offline Windows desktop suite:

- **Coverage-based Hill rarefaction & extrapolation (`q = 0, 1, 2`)**
  (Chao & Jost 2012; Chao et al. 2014) with equal-coverage site standardization
  and `rarefaction.svg`.
- **Lingoes & Cailliez negative-eigenvalue corrections** across PCoA, omnibus/
  pairwise PERMDISP, and db-RDA (`--pcoa-correction`).
- **Distance-based RDA (`db-RDA`)** (Legendre & Anderson 1999) with Peres-Neto
  adjusted `R²`, Type III marginal term tests (Holm), and `dbrda.svg` biplots.
- **Indicator species analysis (`IndVal`)** (Dufrêne & Legendre 1997) with
  Benjamini–Hochberg FDR and Holm adjustments, plus 95% bootstrap CIs for
  two-group differences and Nekola–White distance-decay OLS slopes.
- **6-tab Windows desktop workspace** with interactive PCoA + `envfit` canvas,
  IndVal & equal-coverage Hill tables, one-click Methods & BibTeX citation copy,
  and an independent NumPy verification suite (`scripts/verify_numerical_accuracy.py`).

## Windows download

Download `EcoTally.exe` for the single-file desktop app, or
`EcoTally-Windows-x64-v0.40.0.zip` for the app together with Chinese and
English instructions, methods, validation notes, citation metadata, and
example data. The files are not Authenticode-signed, so Windows SmartScreen may
show “unknown publisher.” Verify the matching `.sha256` asset instead of
disabling Windows security.

## Desktop workflow

- Import CSV or TSV community data and preview it before analysis.
- Choose ecological questions using plain-language options.
- Review student-friendly conclusions alongside the underlying metrics.
- Explore results across five tabs: sortable site metrics, interactive PCoA +
  `envfit` canvas with hover tooltips, structured group/environment inference
  table, detailed data-quality issues, and one-click copyable `methods.md`.
- Compare multiple runs inside the session via Analysis History and switch
  between Bray-Curtis, Jaccard, and Sørensen metrics or centroid/spatial-median
  PERMDISP.
- Export Markdown, JSON, or complete reproducible analysis bundles containing
  `methods.md`, exact analysis tables, checksum manifest, and an ordination SVG.
- Load a built-in 3-habitat research example with metadata in one click.

## Included analyses

- Alpha diversity: richness, Shannon, Simpson, inverse Simpson, Pielou
  evenness, Berger-Parker dominance, and generalized Hill numbers.
- Sampling completeness: Good coverage, bias-corrected Chao1, exact
  individual-based rarefaction, and deterministic bootstrap intervals.
- Beta diversity: Jaccard, Sørensen, Bray-Curtis, turnover/nestedness
  partitioning, LCBD, SCBD, and LCBD permutation tests.
- Multivariate composition: Bray-Curtis PCoA and one-way PERMANOVA with exact
  small-sample or fixed-seed Monte Carlo label permutations, paired with
  centroid or spatial-median PERMDISP and detailed dispersion tables. Label
  permutations may be unrestricted or constrained within metadata-defined
  blocks. Optional pairwise PERMANOVA and pairwise PERMDISP each use a separate
  complete Holm family and export exchangeability audits for every pair.
- Community-environment association: Pearson or Spearman Mantel tests with
  two-sided, greater, or less alternatives; Holm-adjusted PCoA environmental
  vector fitting (`envfit`) with `sqrt(R²)`-scaled SVG arrow overlays; exact or
  fixed-seed permutations; value, exclusion, pair-distance, and block audits.
- Dataset summaries: alpha-beta-gamma partitioning, occupancy,
  rank-abundance data, standardized richness, and metadata-driven groups.
- Functional diversity: trait coverage, community-weighted means, functional
  dispersion, Rao's Q, and optional trait z-score standardization.
- Inference: deterministic two-group permutation tests for richness, Shannon,
  or Simpson means, plus multi-group compositional inference.

## Interoperability

- Long and wide community tables.
- Automatic comma, tab, and semicolon delimiter detection.
- Site metadata and numeric trait tables.
- CSV, JSON, Markdown, square distance matrices, accessible SVG figures,
  manuscript methods text, and self-describing multi-file bundles.
- SHA-256 provenance for every supplied source file.

## Validation

Project CI is configured for Python 3.10, 3.12, and 3.13. This local release
was validated on Python 3.12 before packaging; no GitHub upload is required for
the local verification described here.
The permanent suite compares pairwise PERMDISP against direct two-group calls,
independently checks its Holm adjustment, and covers complete block audits and
explicit unavailable pairs. Existing pairwise PERMANOVA exact enumeration,
Holm ordering, incomplete restricted designs, and CLI output remain tested. Earlier
scikit-bio Mantel (`r = 0.755928946`) and PERMDISP (`F = 3.670816`) examples,
NumPy PCoA/PERMANOVA/PERMDISP cross-checks, and restricted-label references
remain part of the suite and are documented in `VALIDATION.md`.

## Known boundaries

EcoTally does not infer detectability, causal effects, taxonomic correctness,
or sampling-design validity. Functional Euclidean distances require
appropriate trait scaling. Restricted permutations control label exchange but
do not fit a block effect, remove autocorrelation, or replace a multilevel
repeated-measures model. PERMDISP supports both centroid (default) and spatial-median centers on
positive PCoA axes. Fitted environmental vectors (`envfit`) assume linear
trends in the selected PCoA axes and are exploratory summaries rather than
causal proof. Mantel association is not a regression
slope, causal effect, or correction for spatial/temporal autocorrelation;
multiple requested fields are not multiplicity-adjusted. Partial Mantel is not
implemented. Pairwise PERMANOVA remains sensitive to dispersion and should
follow a pre-specified omnibus question; use its Holm-adjusted p-value rather
than selecting raw p-values. Pairwise PERMDISP diagnoses spread and cannot
establish centroid separation. See [METHODOLOGY.md](METHODOLOGY.md) before
interpreting results.
