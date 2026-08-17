# Numerical validation

EcoTally keeps the production runtime dependency-light, but release validation
uses independent numerical implementations when available.

## EcoTally 0.29.0

Validation date: 2026-08-17.

### Homogeneity of multivariate dispersion

The permanent unit suite reproduces the six-site distance matrix published in
the scikit-bio PERMDISP documentation. With three sites in each of two groups,
the centroid test on positive PCoA axes gives `F = 3.670816`, matching the
documented statistic to six decimal places.

Forty random nine-site abundance matrices were then generated independently
with NumPy. Bray-Curtis distances, Gower centering, `numpy.linalg.eigh`,
positive-axis scores, distances to three group centroids, and the one-way
ANOVA components were calculated without calling EcoTally's implementations.

- maximum absolute F error: `4.888978111239339e-12`;
- maximum absolute between-group sum-of-squares error:
  `2.4060614611798314e-14`;
- maximum absolute within-group sum-of-squares error:
  `1.9463597400459776e-14`.

Exact enumeration, fixed-seed Monte Carlo reproducibility, exclusions, group
summaries, and site-distance exports are covered by permanent regression
tests. The 0.28.0 PCoA and PERMANOVA validation below remains applicable to
the unchanged calculations in this release.

## EcoTally 0.28.0

Validation date: 2026-07-18.

### Principal coordinates analysis

Fifty Euclidean distance matrices were generated from random points with
3–12 sites and four coordinates per site. EcoTally's pure-Python cyclic Jacobi
eigendecomposition was compared with `numpy.linalg.eigvalsh` applied to the
independently double-centered squared-distance matrix.

- maximum absolute eigenvalue error: `8.881784197001252e-14`;
- maximum absolute reconstructed-distance error: `4.671818487622659e-13`.

The permanent unit suite also checks an analytic four-point line whose single
positive eigenvalue is exactly 17 and whose centered coordinates are
`2.5, 1.5, -1.5, -2.5`.

### One-way PERMANOVA

Twenty random abundance matrices with six or eight sites and three groups were
tested. Bray-Curtis distances were independently calculated with NumPy.
Between-group and residual sums of squares were then obtained with a one-hot
design matrix and its projection matrix, rather than EcoTally's
within-distance formula.

- maximum absolute pseudo-F error: `6.661338147750939e-16`;
- maximum absolute R² error: `1.6653345369377348e-16`.

The permanent unit suite additionally checks a four-site analytic example:
`SS_total = 0.82`, `SS_within = 0.01`, `SS_between = 0.81`,
`pseudo-F = 162`, `R² = 81/82`, and an exact two-group p-value of `1/3`
across all six unique labelings.

## Scope

These checks validate numerical implementation, not field design. PERMANOVA
still requires exchangeable sampling units and can be affected by
within-group dispersion. See [METHODOLOGY.md](METHODOLOGY.md) for formulas and
boundaries.
