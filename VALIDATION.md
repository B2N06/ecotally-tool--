# Numerical validation

EcoTally keeps the production runtime dependency-light, but release validation
uses independent numerical implementations when available. Reviewers can
reproduce the full cross-check and timing suite locally with:

```shell
PYTHONPATH=src python scripts/verify_numerical_accuracy.py
```

## EcoTally 0.40.0

Validation date: 2026-12-30.

### Independent cross-check summary (`scripts/verify_numerical_accuracy.py`)

| Method | Reference implementation | Trials / Design | Measured max absolute error |
| --- | --- | --- | --- |
| Large-N rarefaction (`N=2000, m=1000`) | Exact Python `Fraction` | 6-species count vector | `8.686e-13` |
| Lingoes PCoA correction (`c₁`) | `numpy.linalg.eigvalsh` | 30 non-Euclidean semimetrics (`n=4–10`) | `1.332e-15` |
| Cailliez PCoA correction (`c₂`) | Exact `2n × 2n` Cailliez block `eigvals` | 30 non-Euclidean semimetrics (`n=4–10`) | `5.892e-12` |
| `envfit` `R²` / unit direction | `numpy.linalg.lstsq` | 50 random & rank-deficient matrices | `1.876e-14` / `2.617e-14` |
| Spatial-median PERMDISP | KKT subgradient / `10⁻⁸` scale invariance | 50 random 2D–5D clouds + scikit-bio matrix | `1.359e-11` / `2.665e-15` |
| db-RDA `R²` / `pseudo-F` / marginal SS | Independent NumPy QR projection | 30 multi-predictor models (`p=1–3`) | `8.993e-15` / `5.307e-14` / `2.842e-13` |
| Chao–Jost coverage & BH-FDR | Analytic Chao–Jost & R `p.adjust("BH")` | Exact formulas + hypergeometric `q=1` | `< 1e-12` (exact) |

### Pure-Python runtime benchmark (60 sites × 120 species, Python 3.12)

- Bray–Curtis PCoA: `0.409 s`
- One-way PERMANOVA (999 permutations): `0.227 s`
- Centroid PERMDISP (999 permutations): `0.688 s`
- IndVal indicator species (120 species × 999 permutations): `0.689 s`

## EcoTally 0.34.0

Validation date: 2026-12-30.

### Ordination environmental vector fitting (`envfit`)

Sixty randomized ordination matrices spanning 1–4 axes and 3–14 sites, including
zero-axis and collinear rank-deficient cases, were cross-checked against
`numpy.linalg.lstsq`:

- maximum absolute `R²` error: `1.796e-14`;
- maximum absolute direction-cosine error: `2.938e-13`;
- maximum absolute arrow-coordinate error: `1.056e-13`.

Permanent unit tests independently enumerate all `5! = 120` permutations for an
exact 2D linear gradient (`y = 3x₁ + 4x₂`, direction `(0.6, 0.8)`, `R² = 1`),
check rank-deficient and orthogonal zero-correlation cases, verify Holm family
bookkeeping with `not_computable` constant fields, and verify the packaged
three-habitat example (`elevation_m` with `transect` blocks: `R² = 0.9877`,
exact `216` permutations, `p = 3/216 = 0.01389`).

### Spatial-median PERMDISP

Fifty randomized 2D–5D point clouds (3–12 points, including duplicate points)
were verified against the subgradient KKT optimality condition
`||Σ (xᵢ - m) / ||xᵢ - m||||₂ ≤ η(m)` and point-ordering invariance:

- maximum KKT optimality residual: `1.359e-11`;
- maximum point-order difference: `2.665e-15`;
- scale-invariance difference on the 6-site scikit-bio distance matrix scaled
  by `10⁻⁸` (`F = 1.03295802`): `2.665e-15`.

Permanent regression tests additionally verify exact 1D odd medians, symmetric
1D even medians, obtuse Fermat–Torricelli vertex medians, pairwise
spatial-median PERMDISP agreement with direct two-group calls, and large-count
rarefaction (`N = 2000, m = 1000`, maximum error vs exact rational `Fraction`:
`8.686e-13`).

## EcoTally 0.33.0

Validation date: 2026-08-24.

### Pairwise PERMDISP and Holm adjustment

A permanent three-group, three-block regression test runs every unordered
two-group dispersion comparison through the new wrapper and also runs the
existing two-group `bray_curtis_permdisp` function directly on each subset.
For all three pairs, F statistics and raw exact p-values agree. Each restricted
pair contains six sites, three block-audit rows, and `2³ = 8` unique labelings;
the group and site companion tables contain two and six rows respectively.
An independent call to the generic Holm reference reproduces all three
adjusted p-values.

A second deliberately degenerate three-group dataset makes one requested
dispersion comparison mathematically unavailable while the other two remain
computable. All three hypotheses remain in the exported family. The unavailable
pair has `status = not_computable`, a reason, and blank p-value cells; entering
it as `p = 1` in adjustment bookkeeping exactly reproduces the adjusted values
for the two computable pairs. End-to-end CLI tests also cover a dataset where
all three pairwise dispersion tests are unavailable, confirming that explicit
rows and the full family size survive JSON and Methods rendering.

On the packaged three-habitat example, every pairwise PERMDISP test uses the
same three complete transect blocks and exactly enumerates eight labelings.
Each raw p-value is `0.25` and each Holm-adjusted p-value is `0.75`. These
results are diagnostics of within-group spread and are not interpreted as
tests of group-centroid separation.

## EcoTally 0.32.0

Validation date: 2026-08-24.

### Pairwise PERMANOVA and Holm adjustment

A permanent three-group test independently calculates Bray-Curtis distances,
PERMANOVA pseudo-F, and every unique `4!/(2!2!) = 6` labeling for each of the
three two-group subsets. EcoTally matches all three independently enumerated
raw exact p-values. A separate Holm reference checks `[0.01, 0.03, 0.04]`
against `[0.03, 0.06, 0.06]` and covers invalid p-values and empty families.

A complete two-block, three-group design produces three pairwise spaces of
`2² = 4` labelings and six pair/block audit rows. An incomplete design confirms
that the exchangeable pair remains computable while two non-exchangeable pairs
remain visible as `not_computable`. The conservative Holm family still records
all three requested pairs, internally treating each unavailable hypothesis as
non-rejected (`p = 1`) while leaving its exported p-value blank.

The packaged example uses three habitats crossed with three transects. The
omnibus restricted test enumerates `(3!)³ = 216` labelings and gives
`p = 0.0277778`. Each of the three pairwise tests enumerates `2³ = 8`
labelings; raw `p = 0.25` and Holm-adjusted `p = 0.75` correctly show that three
blocks provide insufficient pairwise resolution despite the omnibus result.
This is retained as an important small-sample interpretation case rather than
altered to manufacture significant contrasts.

## EcoTally 0.31.0

Validation date: 2026-08-17.

### Mantel distance association

The permanent suite reproduces the three-site matrix example published in the
scikit-bio Mantel documentation. EcoTally gives
`r = 0.7559289460184544`, matching the documented value. A separate reference
implementation calculates Pearson correlation directly and independently
enumerates all `3! = 6` simultaneous row/column permutations; EcoTally matches
the resulting exact two-sided p-value.

Additional permanent checks verify average ranks for tied Spearman distances,
invariance when one distance matrix is scaled by `10⁻¹²`, a paired three-block
exact space of `2³ = 8`, fixed-seed Monte Carlo reproducibility over `9!`
possible site permutations, numeric metadata validation, explicit exclusions,
complete site/pair/block audit tables, and agreement between the statistic and
the exported pair audit after tolerance-level matrix symmetrization.

The 0.30.0 restricted-label validation remains applicable. Mantel uses a
separate index-permutation design because it must move complete matrix rows and
columns rather than independently shuffling group labels or pairwise entries.

## EcoTally 0.30.0

Validation date: 2026-08-17.

### Restricted exact permutations

A permanent reference test uses four paired blocks, with one site from each of
two groups in every block. A separate test implementation calculates
Bray-Curtis dissimilarities directly, recomputes the PERMANOVA pseudo-F from
the distance sums, and independently enumerates all `2⁴ = 16` combinations of
within-pair label swaps. EcoTally matches the resulting exact p-value and
reports 16 evaluated labelings, four blocks, and four exchangeable blocks.

An eight-pair regression test confirms that the `2⁸ = 256` allowed-labeling
space switches to fixed-seed Monte Carlo mode when 99 permutations are
requested and that repeated runs are identical. Further tests cover shared
PERMANOVA/PERMDISP block metadata, non-exchangeable designs, missing block
values, and the exported block-by-block group-count audit.

The 0.29.0 numerical validation below remains applicable because the distance,
PCoA, pseudo-F, and centroid-dispersion calculations are unchanged; 0.30.0
changes only which labelings are allowed by the randomization design.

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
within-group dispersion. Restricted permutations do not fit a block effect and
still require exchangeability within blocks. See
[METHODOLOGY.md](METHODOLOGY.md) for formulas and boundaries.
