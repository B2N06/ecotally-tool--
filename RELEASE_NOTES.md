# EcoTally 0.30.0

EcoTally 0.30.0 adds an auditable randomization design for paired plots and
randomized blocks. One-way PERMANOVA and its paired centroid PERMDISP can now
restrict treatment-label permutations within any site-metadata field. Small
permutation spaces are enumerated exactly; larger spaces use fixed-seed Monte
Carlo shuffling within each block. The bundle records every block and its group
counts so the analysis design can be checked before publication.

## Windows download

Download `EcoTally.exe` for the single-file desktop app, or
`EcoTally-Windows-x64-v0.30.0.zip` for the app together with Chinese and
English instructions, methods, validation notes, citation metadata, and
example data. The files are not Authenticode-signed, so Windows SmartScreen may
show “unknown publisher.” Verify the matching `.sha256` asset instead of
disabling Windows security.

## Desktop workflow

- Import CSV or TSV community data and preview it before analysis.
- Choose ecological questions using plain-language options.
- Review student-friendly conclusions alongside the underlying metrics.
- Review a plain-language PCoA summary on the results page.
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
  unrestricted or constrained within metadata-defined blocks.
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

The release is validated on Python 3.10, 3.12, and 3.13 in GitHub Actions.
The permanent unit suite reproduces scikit-bio's documented centroid PERMDISP
example (`F = 3.670816`). PCoA, PERMANOVA, and PERMDISP also receive
independent NumPy cross-checks documented in `VALIDATION.md`. The restricted
exact test is cross-checked against an independently written enumeration of all
16 labelings from four paired blocks.

## Known boundaries

EcoTally does not infer detectability, causal effects, taxonomic correctness,
or sampling-design validity. Functional Euclidean distances require
appropriate trait scaling. Restricted permutations control label exchange but
do not fit a block effect, remove autocorrelation, or replace a multilevel
repeated-measures model. PERMDISP currently uses centroids on positive PCoA
axes rather than a spatial median. See [METHODOLOGY.md](METHODOLOGY.md) before
interpreting results.
