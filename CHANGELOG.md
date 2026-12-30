# Changelog

## 0.40.0 - 2026-12-30

- Add Chao & Jost (2012) / Chao et al. (2014) unified coverage-based
  rarefaction and extrapolation for Hill numbers `q = 0, 1, 2`
  (`coverage.py`, `--coverage-standardization`, `--target-coverage`), equal-
  coverage site standardization with explicit 2× extrapolation guards, and
  publication-grade `rarefaction.svg` output.
- Add explicit Lingoes (`c₁ = -λ_min`) and Cailliez (`c₂`) negative-eigenvalue
  corrections (`--pcoa-correction {none,lingoes,cailliez}`) across PCoA,
  omnibus/pairwise PERMDISP, and db-RDA, recording explicit coordinate-space
  labels and correction constants.
- Add distance-based redundancy analysis (`constrained.py`, `community_dbrda`,
  `--dbrda-field`) with Peres-Neto et al. (2006) adjusted `R²`, global and
  Type III marginal permutation tests with Holm adjustment, unconstrained
  residual axis fallback for single-predictor plots, and `dbrda.svg` biplot
  export.
- Add Dufrêne & Legendre (1997) indicator species analysis (`indicator.py`,
  `indicator_species_analysis`, `--indval-permutations`) with specificity `A`,
  fidelity `B`, `IndVal`, `sqrt(IndVal)`, exact/Monte Carlo restricted
  permutations, and Benjamini–Hochberg FDR (`bh_adjust`) plus Holm adjustments.
- Add deterministic 95% bootstrap effect-size confidence intervals to
  `permutation_group_difference` and Nekola–White distance-decay OLS regression
  (`decay_slope`, `decay_intercept`, `decay_r_squared`) to `MantelResult`.
- Upgrade the native Windows desktop UI to a 6-tab research workspace adding
  `Negative-eigenvalue correction`, an `Indicator species & coverage` tab,
  db-RDA rows in the inference tab, and one-click BibTeX software citation copy.
- Add an independent reviewer verification and benchmark script
  (`scripts/verify_numerical_accuracy.py`) cross-checking all core algorithms
  against NumPy and exact rational arithmetic plus 60×120 timing benchmarks.

## 0.35.0 - 2026-12-30

- Extend PCoA (`community_pcoa`), one-way & pairwise PERMANOVA, centroid &
  spatial-median PERMDISP, Mantel, and `envfit` to support `jaccard` and
  `sorensen` dissimilarities in addition to `bray_curtis` via `--metric` and
  Python API `metric=` parameters; update SVG titles and manuscript Methods
  text dynamically.
- Upgrade the native Windows desktop UI (`desktop.py`) for daily use:
  - Add a 5-tab results workspace: Overview & sortable site metrics table,
    interactive equal-aspect PCoA Canvas with `envfit` arrows and hover site
    tooltips, structured Multivariate & Environmental Inference table, detailed
    Data Quality & Metadata Issues table, and copy-ready Manuscript Methods
    preview with one-click clipboard copy.
  - Add in-session Analysis History view for comparing runs across metrics or
    PERMDISP centers, a one-click 3-habitat Research Example with bundled
    metadata, and clickable completed step badges.
  - Redesign Step 2 with a 2x2 white-card option grid, community distance
    selector (`Bray-Curtis`, `Jaccard`, `Sørensen`), PERMDISP center selector
    (`centroid`, `median`), live analysis plan preview bar, and scrollable
    layout with fixed bottom action bar verified at 980x680 minimum size.
  - Add Windows high-DPI awareness, vector leaf brand mark, colored status
    indicator dot, dual horizontal/vertical scrollbars on wide tables, and
    button hover feedback.

## 0.34.0 - 2026-12-30

- Add Holm-adjusted ordination environmental vector fitting (`envfit`) onto
  Bray-Curtis PCoA site scores (`fit_environment_vector`,
  `bray_curtis_pcoa_envfit`, CLI `--envfit-field`), supporting exact
  enumeration, fixed-seed Monte Carlo, optional within-block permutations,
  rank-deficient axes, explicit `not_computable` rows, and site/block audits.
- Overlay fitted environmental vectors scaled by `sqrt(R²)` onto PCoA SVG
  plots (`ordination.svg`), with dynamic legend sizing and edge-safe labels.
- Add spatial-median PERMDISP (`center="median"`, CLI
  `--permdisp-center median`) alongside centroid PERMDISP for omnibus and
  pairwise dispersion diagnostics using a scale-invariant Vardi–Zhang
  Weiszfeld solver.
- Fix large-sample `OverflowError` in `expected_richness` via log-gamma /
  `expm1` evaluation when total abundance exceeds 1,000 individuals.
- Fix Markdown table column loss when the first row omits fields (such as an
  empty leading site or trait coverage rows) and escape cell delimiters.
- Fix continuous abundances whose site totals happen to be integers from
  triggering integer-only rarefaction crashes in `analyze()`.
- Fix missing negative/non-finite abundance validation in
  `lcbd_significance` and `calculate_functional_diversity`, reject duplicate
  CSV headers and non-finite trait values in `io.py`, and skip blank CSV rows.
- Speed up PERMANOVA, PERMDISP, and LCBD permutation loops by precomputing
  permutation-invariant quantities outside the randomization loop, and reduce
  bootstrap memory footprint using cumulative weights.
- Harden the desktop workflow against stale background-thread callbacks after
  reset, add a vertical scrollbar on the results table, add clear buttons for
  optional trait/metadata tables, and surface friendly export errors.

## 0.33.0 - 2026-08-24

- Add optional post-hoc centroid PERMDISP for every unordered group pair so
  each pairwise PERMANOVA has a matching dispersion diagnostic.
- Apply Holm family-wise adjustment to pairwise dispersion p-values and keep
  every requested pair in the family, including explicit non-computable rows.
- Rebuild and export pair-specific restricted-permutation designs, group
  distance summaries, site-to-centroid distances, and block audits.
- Add publication-oriented Methods wording and cautions that significant
  dispersion concerns spread rather than evidence for different centroids.
- Expose the diagnostic through the Python API, CLI, desktop workflow,
  Markdown report, reproducible bundle, and packaged executable self-test.
- Cross-check every wrapper result against direct two-group PERMDISP calls and
  cover Holm adjustment, unavailable comparisons, and end-to-end export.
- Keep the Windows release packager compatible with Windows PowerShell 5 while
  retaining an explicit staging-directory containment check for checksum paths.

## 0.32.0 - 2026-08-24

- Add optional post-hoc Bray-Curtis PERMANOVA for every unordered group pair.
- Apply Holm's step-down family-wise p-value adjustment across the complete
  requested pair family and export raw/adjusted significance separately.
- Rebuild the restricted permutation design after each pairwise subset, with
  pair-specific exact or Monte Carlo counts and block-by-block audits.
- Retain pairs that lack replication, variation, or exchangeable block labels
  as explicit `not_computable` rows instead of silently dropping them.
- Keep every requested pair in the conservative Holm family, treating an
  unavailable hypothesis as non-rejected while leaving its exported p blank.
- Add pairwise group interpretation to the desktop UI, CLI, Markdown report,
  manuscript methods text, analysis bundle, and packaged self-test.
- Add a complete three-habitat, three-transect example for omnibus, pairwise,
  dispersion, and environmental-association workflows.
- Cross-check raw pairwise p-values against an independent exact enumeration
  and cover Holm ordering, incomplete blocks, and end-to-end JSON output.

## 0.31.0 - 2026-08-17

- Add Pearson and Spearman Mantel tests between Bray-Curtis community
  dissimilarity and absolute differences in numeric site metadata.
- Permute whole environmental-distance rows and columns, with exact enumeration
  for small spaces, fixed-seed Monte Carlo sampling otherwise, and optional
  within-block restrictions shared with the field design.
- Export `mantel.csv`, site/value exclusions, every paired community and
  environmental distance, and block-by-block matrix-permutation audits.
- Add Mantel controls and plain-language interpretation to the desktop UI,
  manuscript-ready methods text, an elevation example, and conservative
  cautions about causality, autocorrelation, and multiple field scans.
- Reproduce scikit-bio's documented `r = 0.755928946` example, independently
  enumerate its exact p-value, and cover ties, numerical scale, blocks,
  exclusions, and deterministic Monte Carlo behavior.
- Ensure Mantel pair-distance audit rows use the same tolerance-symmetrized
  matrices as the reported statistic.
- Keep the expanded PCoA, group, dispersion, and Mantel explanations visible
  at the desktop app's default height by reducing only the scrollable table's
  initial row count.

## 0.30.0 - 2026-08-17

- Add metadata-defined within-block label permutations for one-way PERMANOVA
  and centroid PERMDISP, suitable for exchangeable pairs and randomized blocks.
- Enumerate the exact Cartesian product of unique within-block labelings when
  feasible; otherwise shuffle labels only within blocks using the recorded seed
  and finite-randomization correction.
- Export the permutation scheme, block field, total and exchangeable block
  counts, number of allowed labelings, and `permutation_blocks.csv` audit table.
- Add a paired-transect example, manuscript methods wording, English and Chinese
  user guidance, and an independent 16-labeling reference regression test.
- Stop treating invalid PERMDISP inputs as valid but degenerate results: only
  mathematically non-computable dispersion cases now receive the explicit
  `not_computable` report status.
- Fix desktop result-page clipping when PCoA and group-inference explanations
  are both present, while keeping the site table expandable.
- Add a repeatable Windows release packager and store its per-file checksum
  manifest as UTF-8 so Chinese filenames remain verifiable after extraction.

## 0.29.0 - 2026-08-17

- Add centroid-based Bray-Curtis PERMDISP with exact small-sample enumeration,
  fixed-seed Monte Carlo permutations, ANOVA components, and site distances.
- Run PERMDISP automatically beside PERMANOVA and export dedicated result,
  group-summary, and site-distance tables in analysis bundles.
- Record the positive-PCoA-axis coordinate convention and negative-eigenvalue
  ratio so the dispersion method is reproducible and its limitations visible.
- Reproduce the scikit-bio documented centroid example (`F = 3.670816`) and
  independently cross-check randomized statistics against NumPy.
- Add a durable comparison of vegan, scikit-bio, QIIME 2, and iNEXT to guide
  future compatibility and research features.

## 0.28.0 - 2026-07-18

- Add dependency-light Bray-Curtis PCoA with exported site scores,
  eigenvalues, explained proportions, and negative-eigenvalue diagnostics.
- Add one-way, multi-group PERMANOVA with exact small-sample enumeration,
  reproducible Monte Carlo permutations, pseudo-F, R², and group-size tables.
- Export an accessible, editable ordination SVG with equal coordinate scaling.
- Add manuscript-ready `methods.md`, a Markdown report, and the ordination
  figure to version 2 analysis bundles, with SHA-256 for every listed output.
- Expand the example dataset to replicated edge and interior sites.
- Validate the eigensolver against NumPy and PERMANOVA against an independent
  projection-matrix calculation.
- Preserve delayed desktop analysis errors so invalid input remains actionable.

## 0.27.6 - 2026-07-17

- Exclude unused socket, TLS, HTTP, and browser-launch modules from the
  packaged desktop executable while retaining the standard-library parsing
  code required by PyInstaller.
- Add a packaged analysis self-test to catch executable-only startup failures.
- Add Windows product/version metadata and reproducible SHA-256 sidecars.
- Add optional Authenticode and Microsoft Artifact Signing release paths.
- Add GitHub build provenance attestations for Windows artifacts.
- Document the difference between Firewall and SmartScreen warnings.

## 0.27.5 - 2026-07-02

- Add a compact student guide for richness, Shannon, Simpson, and evenness.
- State the Simpson convention used by EcoTally directly on the results page.
- Reuse the same metric guidance in the built-in help page.

## 0.27.4 - 2026-07-02

- Report equal richness across all sites instead of selecting an arbitrary
  “highest” site.
- Report tied leaders for richness and evenness explicitly.
- Add regression coverage for equal and tied site summaries.

## 0.27.3 - 2026-07-02

- Show a clear in-progress state while an analysis is running.
- Ignore duplicate clicks on the analysis action.
- Keep result export actions visible when the results table expands.
- Add bordered, alternating rows to the site-results table.

## 0.27.2 - 2026-07-02

- Keep the primary import action visible when the app is resized to its
  minimum supported height.
- Reserve the bottom action bar before allowing the data preview to expand.

## 0.27.1 - 2026-07-02

- Increase contrast between the application background and white content surfaces.
- Give the selected-data card a green tint, stronger border, and bold filename.
- Add a visible preview-table boundary and alternating row backgrounds.

## 0.27.0 - 2026-07-02

- Add a native three-step Windows desktop interface for biology students.
- Add file preview, student-facing analysis choices, result summaries, and exports.
- Add a reproducible PyInstaller build script for a single-file GUI executable.

## 0.26.0 - 2026-07-01

- Detect comma, tab, and semicolon delimiters automatically.
- Apply delimiter detection consistently to communities, traits, and metadata.
- Add TSV and semicolon-separated input regression coverage.

## 0.25.0 - 2026-07-01

- Add reproducible two-group permutation tests for site metrics.
- Compare richness, Shannon, or Simpson means with deterministic effect direction.
- Record metric and permutation settings in report provenance.

## 0.24.0 - 2026-07-01

- Add metadata-driven group summaries with `--group-by`.
- Report group site count, gamma richness, mean alpha, Whittaker beta, and abundance.
- Validate missing metadata files, unknown fields, and empty group values.

## 0.23.0 - 2026-07-01

- Add site-level metadata ingestion and safe `meta_` field joins.
- Hash metadata files in reproducibility provenance.
- Flag missing observation metadata and unused metadata rows.

## 0.22.0 - 2026-07-01

- Partition Sørensen dissimilarity into turnover and nestedness.
- Distinguish species replacement from richness-driven subset patterns.
- Add decomposition identity and pure-nestedness regression tests.

## 0.21.0 - 2026-07-01

- Add reproducible column-permutation significance tests for LCBD.
- Report finite-randomization corrected p-values and permutation counts.
- Store LCBD permutation settings in report provenance.

## 0.20.0 - 2026-07-01

- Add Hellinger-based local contributions to beta diversity (LCBD).
- Add species contributions to beta diversity (SCBD).
- Expose which sites and taxa drive whole-dataset compositional variation.

## 0.19.0 - 2026-07-01

- Add self-describing multi-file analysis bundles.
- Export full JSON plus one CSV for every non-empty report section.
- Add a deterministic manifest with format and EcoTally versions.

## 0.18.0 - 2026-07-01

- Add Berger-Parker dominance to every non-empty site summary.
- Add deterministic rank-abundance rows with species and relative abundance.
- Expose data needed for dominance inspection and rank-abundance curves.

## 0.17.0 - 2026-07-01

- Add dependency-free SVG richness and Shannon charts.
- Include accessible titles, descriptions, site labels, and exact values.
- Add vector output suitable for documents, repository pages, and presentations.

## 0.16.1 - 2026-07-01

- Add a complete Simplified Chinese guide.
- Add auditable formulas, assumptions, and interpretation boundaries.
- Add tests that keep package, citation, and documentation metadata aligned.

## 0.16.0 - 2026-07-01

- Add generalized Hill numbers for any finite non-negative order.
- Add `--hill-orders` for reproducible diversity profiles.
- Document how diversity order changes sensitivity to rare and dominant taxa.

## 0.15.0 - 2026-07-01

- Add reproducibility metadata to JSON and Markdown reports.
- Record software version, analysis settings, input filenames, and SHA-256.
- Hash trait files separately when functional analysis is requested.

## 0.14.0 - 2026-07-01

- Add deterministic z-score standardization for numeric trait tables.
- Map constant traits to zero so they cannot create false distances.
- Add `--standardize-traits` for safer mixed-unit functional analyses.

## 0.13.0 - 2026-07-01

- Add numeric species-trait table ingestion.
- Add community-weighted trait means, functional dispersion, and Rao's Q.
- Report abundance-weighted trait coverage to expose missing trait data.

## 0.12.0 - 2026-07-01

- Add square symmetric dissimilarity matrix output.
- Support Bray-Curtis, Jaccard, and Sørensen matrices.
- Produce plain CSV matrices for ordination, clustering, R, and GIS workflows.

## 0.11.0 - 2026-07-01

- Add Sørensen pairwise dissimilarity.
- Report species unique to each member of every site pair.
- Document incidence-based metric interpretation.

## 0.10.0 - 2026-07-01

- Expose individual-based rarefaction curves through `--rarefaction POINTS`.
- Add richness standardized to the smallest non-empty site total.
- Include tidy rarefaction rows in JSON and Markdown reports.

## 0.9.0 - 2026-07-01

- Add reproducible percentile bootstrap intervals for core diversity metrics.
- Add the `--bootstrap N` CLI option and report uncertainty as tidy rows.
- Preserve deterministic results with a documented fixed random seed.

## 0.8.0 - 2026-07-01

- Add structured ecological data-quality audits.
- Report empty sites without crashing an otherwise usable analysis.
- Flag all-zero species columns and severe sampling imbalance.
- Make CSV rendering robust to site rows with different available metrics.

## 0.7.0 - 2026-07-01

- Add dataset-scale gamma richness, mean alpha richness, and Whittaker beta.
- Add species occupancy and total-abundance summaries.
- Include dataset and species sections in JSON and Markdown reports.

## 0.6.0 - 2026-07-01

- Add self-contained Markdown biodiversity reports.
- Format numeric results consistently for human review.
- Document report generation for fieldwork and collaboration.

## 0.5.0 - 2026-07-01

- Add matrix-style wide CSV input.
- Detect long versus wide community tables automatically.
- Add explicit `--layout` override and a wide-table example.

## 0.4.0 - 2026-07-01

- Add Good sample coverage and bias-corrected Chao1 richness estimation.
- Add exact, individual-based rarefaction curves for count data.
- Include sampling-completeness estimates in CLI reports when applicable.

## 0.3.0 - 2026-07-01

- Add Jaccard and Bray-Curtis pairwise community comparisons.
- Return structured site and pairwise sections in JSON reports.
- Add contributor guidance and continuous integration.

## 0.2.0 - 2026-07-01

- Add long-form CSV ingestion and command-line CSV/JSON reports.
- Validate malformed and non-finite observations with useful errors.

## 0.1.0 - 2026-07-01

- Add alpha-diversity metrics and Hill numbers.
