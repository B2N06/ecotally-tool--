# EcoTally 0.32.0

EcoTally 0.32.0 adds publication-oriented post-hoc localization for multi-group
community studies. After an omnibus one-way PERMANOVA, it can test every group
pair with the same Bray-Curtis and exchangeability rules, then adjust the full
requested hypothesis family with Holm's procedure; unavailable pairs are
conservatively non-rejected. Pair-specific sample
sizes, pseudo-F, R², raw and adjusted p-values, exact or Monte Carlo counts,
block audits, and non-computable reasons remain available for review.

## Windows download

Download `EcoTally.exe` for the single-file desktop app, or
`EcoTally-Windows-x64-v0.32.0.zip` for the app together with Chinese and
English instructions, methods, validation notes, citation metadata, and
example data. The files are not Authenticode-signed, so Windows SmartScreen may
show “unknown publisher.” Verify the matching `.sha256` asset instead of
disabling Windows security.

## Desktop workflow

- Import CSV or TSV community data and preview it before analysis.
- Choose ecological questions using plain-language options.
- Review student-friendly conclusions alongside the underlying metrics.
- Review a plain-language PCoA summary on the results page.
- Review Holm-adjusted pairwise group conclusions after the omnibus test.
- Select an environmental-gradient field and review a cautious Mantel summary.
- Export JSON reports or complete reproducible analysis bundles containing
  `methods.md`, exact analysis tables, and an ordination SVG.
- Load a built-in example to learn the workflow safely.

## Included analyses

- Alpha diversity: richness, Shannon, Simpson, inverse Simpson, Pielou
  evenness, Berger-Parker dominance, and generalized Hill numbers.
- Sampling completeness: Good coverage, bias-corrected Chao1, exact
  individual-based rarefaction, and deterministic bootstrap intervals.
- Beta diversity: Jaccard, Sørensen, Bray-Curtis, turnover/nestedness
  partitioning, LCBD, SCBD, and LCBD permutation tests.
- Multivariate composition: Bray-Curtis PCoA and one-way PERMANOVA with exact
  small-sample or fixed-seed Monte Carlo label permutations, paired with
  centroid PERMDISP and detailed dispersion tables. Label permutations may be
  unrestricted or constrained within metadata-defined blocks. Optional
  pairwise PERMANOVA applies Holm adjustment and exports a separate
  exchangeability audit for every pair.
- Community-environment association: Pearson or Spearman Mantel tests with
  two-sided, greater, or less alternatives; exact or fixed-seed row/column
  permutations; value, exclusion, pair-distance, and block audits.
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
The permanent suite independently enumerates all six labelings for every
two-versus-two group pair and reproduces the raw pairwise p-values. Holm's
ordering and monotonicity, complete and incomplete restricted block designs,
explicit untestable pairs, and CLI output are regression-tested. Earlier
scikit-bio Mantel (`r = 0.755928946`) and PERMDISP (`F = 3.670816`) examples,
NumPy PCoA/PERMANOVA/PERMDISP cross-checks, and restricted-label references
remain part of the suite and are documented in `VALIDATION.md`.

## Known boundaries

EcoTally does not infer detectability, causal effects, taxonomic correctness,
or sampling-design validity. Functional Euclidean distances require
appropriate trait scaling. Restricted permutations control label exchange but
do not fit a block effect, remove autocorrelation, or replace a multilevel
repeated-measures model. PERMDISP currently uses centroids on positive PCoA
axes rather than a spatial median. Mantel association is not a regression
slope, causal effect, or correction for spatial/temporal autocorrelation;
multiple requested fields are not multiplicity-adjusted. Partial Mantel is not
implemented. Pairwise PERMANOVA remains sensitive to dispersion and should
follow a pre-specified omnibus question; use its Holm-adjusted p-value rather
than selecting raw p-values. See [METHODOLOGY.md](METHODOLOGY.md) before
interpreting results.
