# Methods and formulas

EcoTally favors explicit, auditable definitions. Let `nᵢ` be the abundance of
species `i`, `N = Σnᵢ`, and `pᵢ = nᵢ/N`. Species with zero abundance are
excluded from diversity calculations.

## Alpha diversity

- Richness: `S = number of species with nᵢ > 0`.
- Shannon entropy: `H′ = -Σ pᵢ ln(pᵢ)`.
- Simpson diversity: `1 - Σpᵢ²`.
- Inverse Simpson: `1 / Σpᵢ²`.
- Pielou evenness: `J′ = H′ / ln(S)`; defined as 1 for one-species samples.
- Berger-Parker dominance: `max(pᵢ)`.
- Hill number: `Dq = (Σpᵢ^q)^(1/(1-q))`; its limit at `q=1` is `exp(H′)`.

## Sampling completeness

For integer counts, Good sample coverage is `1 - f₁/N`, where `f₁` is the
number of singleton species. Bias-corrected Chao1 is
`S + f₁(f₁-1) / (2(f₂+1))`, where `f₂` is the number of doubletons.

Expected richness in an individual-based rarefied sample of size `m` is:

`Σ[1 - C(N-nᵢ,m) / C(N,m)]`.

Bootstrap intervals resample `N` observed individuals with replacement and
use equal-tailed percentile bounds. The CLI uses a fixed seed for reproducible
reports; these intervals describe resampling uncertainty, not every source of
ecological or sampling uncertainty.

## Coverage-based rarefaction and extrapolation (Hill q = 0, 1, 2)

For integer count data, EcoTally implements the unified sample-completeness
framework of Chao & Jost (2012) and Chao et al. (2014):

- Chao–Jost sample coverage: `Ĉ(n) = 1 - (f₁/n) · A`, where
  `A = n f̂₀ / (n f̂₀ + f₁)` and `f̂₀` is the Chao1 unseen-richness estimate.
- Interpolated coverage (`m < n`) and extrapolated coverage (`n + m*`) are
  evaluated in log-gamma space (`lgamma`) so large counts never overflow.
- Hill numbers `q = 0` (richness), `q = 1` (exponential Shannon via exact
  hypergeometric interpolation and Chao–Wang–Jost 2013 asymptotic entropy
  extrapolation), and `q = 2` (exact unbiased inverse Simpson) are evaluated
  along the curve and standardized across sites to a common base coverage `C*`
  (defaulting to the minimum safe 2× extrapolated coverage across usable sites).
  Extrapolation beyond 2× reference size is explicitly flagged rather than
  silently reported.

## Beta and gamma diversity

- Jaccard dissimilarity: `1 - c/(a+b-c)`.
- Sørensen dissimilarity: `1 - 2c/(a+b)`.
- Bray–Curtis dissimilarity: `Σ|xᵢ-yᵢ| / Σ(xᵢ+yᵢ)`.
- Whittaker beta: gamma richness divided by mean alpha richness.

Here `a` and `b` are site richnesses and `c` is shared richness. Gamma
richness is the union of observed species across sites.

For Sørensen partitioning, let `b` and `c` instead denote species unique to
each site and `a` shared species. Simpson turnover is
`min(b,c)/(a+min(b,c))`; nestedness is Sørensen dissimilarity minus turnover.

LCBD and SCBD are calculated by Hellinger-transforming each non-empty site's
relative abundances (`sqrt(pᵢ)`), centering every species column, and
partitioning the total squared deviation among site rows (LCBD) and species
columns (SCBD). Each set sums to one when there is compositional variation.
Optional LCBD significance independently permutes every Hellinger-transformed
species column among sites. Reported p-values use the finite-randomization
correction `(b+1)/(B+1)` and a fixed default seed.

The two-group test compares arithmetic means of a selected site-level metric.
Group labels are permuted while group sizes remain fixed. The effect is the
lexicographically second group mean minus the first; the two-sided p-value
uses `(b+1)/(B+1)`. Sites missing a group or the metric are excluded.

## Principal coordinates analysis

PCoA starts from the Bray–Curtis dissimilarity matrix `D`. With
`J = I - 11ᵀ/n`, EcoTally forms the Gower-centered matrix:

`B = -0.5 J D² J`.

The symmetric matrix `B` is decomposed with a cyclic Jacobi eigensolver.
Site scores on axis `k` equal the corresponding eigenvector multiplied by
`sqrt(λₖ)` for positive eigenvalue `λₖ`. Axis proportions are calculated as
`λₖ / Σλ⁺`, using only positive eigenvalues. Eigenvector signs are oriented
deterministically for byte-stable exports; sign and axis direction have no
biological meaning.

Bray–Curtis is semimetric and can produce negative eigenvalues. EcoTally
exports every eigenvalue and reports the magnitude of the largest negative
eigenvalue relative to the largest positive eigenvalue. A ratio above 0.01 is
flagged so the two-dimensional plot is not treated as an exact Euclidean
representation. Two explicit negative-eigenvalue corrections are supported via
`--pcoa-correction`:

- **Lingoes correction (`lingoes`)**: sets `c₁ = -λ_min` and transforms
  off-diagonal distances as `d'ᵢⱼ = sqrt(dᵢⱼ² + 2c₁)`, guaranteeing zero
  negative eigenvalues while preserving the ordering of positive axes.
- **Cailliez correction (`cailliez`)**: finds the smallest additive constant
  `c₂ > 0` such that `d'ᵢⱼ = dᵢⱼ + c₂` yields a positive semi-definite
  Gower-centered matrix (`λ_min ≥ 0`).

Both corrections record their explicit method name and constant in diagnostics,
PERMDISP coordinate-space metadata, and manuscript methods output.

## Distance-based redundancy analysis (db-RDA)

Following Legendre & Anderson (1999), EcoTally projects the positive-eigenvalue
(or Lingoes/Cailliez-corrected) community coordinate matrix `Y` onto the
orthonormal basis `Q` of centered, z-score-standardized continuous environmental
predictors `Z` (rank `r`):

- `SS_constrained = ||Qᵀ Y||_F²`, `SS_unconstrained = SS_total - SS_constrained`;
- `pseudo-F = [SS_constrained / r] / [SS_unconstrained / (n - r - 1)]`;
- `R² = SS_constrained / SS_total`;
- Peres-Neto et al. (2006) adjusted `R²_adj = 1 - [(n - 1)/(n - r - 1)](1 - R²)`.

Global significance and Type III marginal per-predictor effects (`by="margin"`,
Holm-adjusted) are tested with exact enumeration or fixed-seed Monte Carlo
permutations (supporting `--permutation-block`). Collinear predictors with
zero marginal degrees of freedom are explicitly marked `not_computable`.

## Indicator species analysis (IndVal)

Following Dufrêne & Legendre (1997), for species `i` and group `j`:

- Specificity `Aᵢⱼ = mean(nᵢⱼ) / Σₖ mean(nᵢₖ)` (group-size equalized);
- Fidelity `Bᵢⱼ = (occupied sites of species i in group j) / nⱼ`;
- `IndValᵢⱼ = Aᵢⱼ · Bᵢⱼ`, plus `sqrt(IndValᵢⱼ)` (De Cáceres & Legendre 2009).

Each species is assigned to the group maximizing `IndValᵢⱼ`; permutation
p-values recompute `maxⱼ IndValᵢⱼ` under each unrestricted or within-block
relabeling and are adjusted across all species with both Benjamini–Hochberg
FDR (1995) and Holm (1979).

## One-way PERMANOVA

For `n` sites in `g` groups, EcoTally calculates Bray–Curtis distances and:

- `SS_total = Σᵢ<ⱼ dᵢⱼ² / n`;
- `SS_within = Σgroups [Σᵢ<ⱼ in group dᵢⱼ² / n_group]`;
- `SS_between = SS_total - SS_within`;
- `pseudo-F = [SS_between/(g-1)] / [SS_within/(n-g)]`;
- `R² = SS_between / SS_total`.

Group labels are permuted while group sizes remain fixed. Without
`--permutation-block`, labels can move among every included site. With
`--permutation-block FIELD`, labels can move only among sites sharing the same
non-empty value of `FIELD`; the label multiset within every block is preserved.
For blocks `h`, the number of allowed labelings is
`Πₕ[nₕ! / Πgroups nₕ,group!]`. At least one block must contain more than one
group so that a label can move. Blocks containing one group are retained in
the audit table but contribute one possible labeling.

When the complete allowed set contains at most the requested number plus the
observed labeling (and no more than 100,000 labelings), EcoTally enumerates it
exactly, including the observed labeling. Otherwise it uses reproducible
Monte Carlo permutations and the finite-randomization correction
`(b+1)/(B+1)`. Monte Carlo shuffling also occurs independently within each
block. At least two non-empty sites per group are required.

PERMANOVA can respond to differences in multivariate dispersion as well as
group location. EcoTally therefore runs PERMDISP automatically when PERMANOVA
is requested. The current implementation is one-factor. Restricted
permutations control the randomization scheme but do not add the block as an
explanatory term, estimate a block effect, or remove temporal/spatial
autocorrelation. They are appropriate only when labels are exchangeable within
the stated blocks under the sampling design.

## Pairwise post-hoc PERMANOVA and multiplicity control

When pairwise PERMANOVA is requested, EcoTally forms every unordered pair of
observed groups. Each pair is analyzed on its own site subset with the same
Bray–Curtis pseudo-F definition, requested permutation count, seed, and block
field as the omnibus test. Replication and residual degrees of freedom are
rechecked for the pair. In a restricted design, each pair also receives a new
within-block permutation design after subsetting; a pair with no block that
permits its two labels to exchange is not testable.

Let the `m` requested pairwise hypotheses have p-values sorted as
`p(1) ≤ ... ≤ p(m)`. Holm's step-down family-wise adjustment is:

`p_adjusted(i) = min[1, max_{j≤i} {(m-j+1) p(j)}]`.

Adjusted values are then returned to their original group pairs. This controls
the family-wise error rate without requiring independent tests. EcoTally
reports raw and adjusted p-values but uses the adjusted value for the exported
`significant_adjusted` indicator. The default alpha is 0.05.

Pairs that cannot be calculated remain in `pairwise_permanova.csv` with
`status = not_computable` and an explicit reason. The Holm family always
contains every requested pair. A non-computable pair is conservatively entered
as `p = 1` for adjustment bookkeeping (it cannot be rejected), while its
exported raw and adjusted p-value cells remain blank. The full planned family
size is exported on every row. `pairwise_permutation_blocks.csv` records the
block composition and exchangeability of every computable pair. Pairwise tests
are post-hoc localization of a pre-specified group question, not a license to
select only favorable contrasts. They inherit the same dispersion, causality,
and exchangeability limitations as the omnibus PERMANOVA.

## Homogeneity of multivariate dispersion (PERMDISP)

Centroid-based (`center = "centroid"`, default) and spatial-median
(`center = "median"`) PERMDISP are calculated from the same Bray-Curtis matrix
and group labels as PERMANOVA. EcoTally retains every positive PCoA axis and
calculates each site's Euclidean distance `zᵢ` to its group center. For
`center = "centroid"`, the group center is the arithmetic mean coordinate; for
`center = "median"`, the group center is the Euclidean spatial ($L_1$) median
minimizing `Σᵢ ||xᵢ - m||₂`, computed with the scale-invariant modified
Weiszfeld iteration of Vardi & Zhang (2000). A one-way ANOVA on those distances
gives:

- `SS_between = Σgroups n_group (mean(z_group) - mean(z))²`;
- `SS_within = Σgroups Σi in group (zᵢ - mean(z_group))²`;
- `F = [SS_between/(g-1)] / [SS_within/(n-g)]`.

The positive-axis convention is recorded as `positive_pcoa_axes` and matches
the centroid example documented by scikit-bio. The result also records the
largest-negative to largest-positive eigenvalue ratio. A large ratio warns
that excluding negative axes can materially affect the Euclidean coordinate
representation; EcoTally does not silently apply a correction.

Group labels are permuted with fixed group sizes. The unrestricted or
within-block exact-enumeration and Monte Carlo rules are the same as
PERMANOVA. Outputs include group mean,
median, and sample standard deviation of distances and every site's distance
to its group centroid. A significant result supports unequal dispersion, not
a difference between group centroids. With too little within-group variation,
the report marks PERMDISP as not computable rather than suppressing the paired
PERMANOVA result.

PERMANOVA and PERMDISP share one permutation design and therefore report the
same scheme, block field, number of blocks, exchangeable-block count, total
allowed labelings, and block-by-block group counts.

When pairwise PERMDISP is requested, EcoTally subsets the same unordered group
pairs used by pairwise PERMANOVA and reruns centroid PERMDISP independently in
each subset. Distances, centroids, positive PCoA coordinates, and any
within-block permutation space are therefore rebuilt for that pair rather than
copied from the omnibus result. Each computable pair exports its group distance
summary, every site-to-centroid distance, F statistic, raw p-value, and
pair-specific permutation audit.

Pairwise dispersion p-values form their own Holm family, separate from the
pairwise PERMANOVA family. Every requested pair is included in the family;
non-computable dispersion hypotheses enter adjustment bookkeeping as `p = 1`
and remain non-rejected, while their exported raw and adjusted p-value cells
stay blank with an explicit reason. The adjusted value is used for
`significant_adjusted`. A significant pairwise PERMDISP result concerns
unequal spread only. It is a caution for the corresponding location test, not
evidence that the two group centroids differ.

## Ordination environmental vector fitting (envfit)

For each requested numeric site-metadata field, EcoTally subsets non-empty
sites with finite metadata values and fits the environmental gradient onto the
selected Bray–Curtis PCoA axes via ordinary least squares with an intercept
(minimum-norm pseudoinverse via eigendecomposition of the centered Gram matrix
when axes are rank-deficient). The squared multiple correlation `R²` equals the
proportion of centered environmental variance captured by the ordination
subspace. Unit direction cosines point along the normalized regression gradient,
and exported arrow coordinates scale that direction by `sqrt(R²)`.

Significance is assessed by permuting site environmental values (unrestricted
or within `--permutation-block` levels) while holding the ordination
coordinates fixed, using exact enumeration when feasible (`≤ permutations + 1`
and `≤ 100,000`) and fixed-seed Monte Carlo `(b+1)/(B+1)` otherwise. All
requested fields form one conservative Holm adjustment family; fields with too
few sites (`n ≤ axis_rank + 1`), zero environmental variance, degenerate axes,
or non-exchangeable block subsets remain visible as `not_computable` rows with
blank p-values and count as non-rejected in the Holm family. Fitted vectors
summarize linear trends in the chosen ordination projection and do not imply
causality or capture unimodal/nonlinear responses.

## Community-environment Mantel association

For each requested numeric site-metadata field, EcoTally includes non-empty
communities with finite numeric values and requires at least three sites. The
community matrix contains Bray-Curtis dissimilarities. The environmental
matrix contains the absolute difference in the field between every pair of
sites. Missing metadata, missing field values, and empty communities are
excluded with explicit reason codes; non-numeric or non-finite values are
errors rather than silent exclusions.

The Mantel statistic is the Pearson correlation between the upper triangles of
the two distance matrices. With `--mantel-method spearman`, EcoTally assigns
average ranks to tied distances in each complete triangle before calculating
the same Pearson formula. The default `two_sided` alternative counts permuted
statistics whose absolute magnitude is at least the observed magnitude;
`greater` and `less` alternatives are also available.

Significance is assessed by applying the same site-index permutation to all
rows and columns of the environmental distance matrix. Pairwise distances are
never permuted independently. Without a block field, the exact space contains
`n!` site permutations. With `--permutation-block FIELD`, indices move only
within blocks and the space contains `Πₕ nₕ!` permutations. EcoTally enumerates
the complete space, including the identity, when it contains at most the
requested count plus one and no more than 100,000 permutations. Otherwise it
uses fixed-seed Monte Carlo permutations and `(b+1)/(B+1)`.

Outputs include Mantel r and p, method, alternative, seed, permutation design,
environmental summary statistics, every site value and exclusion, every paired
distance, and a block audit. Mantel r is not a regression slope or causal
effect. Spatial or temporal autocorrelation and shared gradients can generate
matrix association, and separate field tests are not multiplicity-adjusted.
EcoTally does not implement partial Mantel tests because their validity can be
poor for spatially structured ecological data.

## Functional diversity

Community-weighted means use abundance renormalized over species with trait
data. Trait coverage is the proportion of total abundance represented by
those species. Functional dispersion is the weighted mean Euclidean distance
to the abundance-weighted trait centroid. Rao's Q is:

`ΣᵢΣⱼ pᵢpⱼdᵢⱼ`.

Because Euclidean distance is scale-sensitive, `--standardize-traits`
population-z-scores each trait across supplied species. Constant traits map to
zero. Missing-trait species are excluded from functional calculations and
their loss is exposed by trait coverage.

## Important boundaries

EcoTally does not infer detectability, sampling design, taxonomy, causality, or
statistical independence. Compare sites only when field methods and effort are
commensurable, or use rarefaction and clearly document remaining limitations.

Method references:

- Anderson, M. J. (2001). *Austral Ecology*, 26, 32–46.
  https://doi.org/10.1111/j.1442-9993.2001.01070.pp.x
- Anderson, M. J. (2006). *Biometrics*, 62, 245–253.
  https://doi.org/10.1111/j.1541-0420.2005.00440.x
- Gower, J. C. (1966). *Biometrika*, 53, 325–338.
- Legendre, P. & Anderson, M. J. (1999). *Ecological Monographs*, 69, 1–24.
  https://doi.org/10.1890/0012-9615%281999%29069%5B0001%3ADBRATM%5D2.0.CO%3B2
- Mantel, N. (1967). *Cancer Research*, 27, 209–220.
- Holm, S. (1979). *Scandinavian Journal of Statistics*, 6, 65–70.
- Borcard, D. & Legendre, P. (2012). *Ecology*, 93, 1473–1481.
- Vardi, Y. & Zhang, C.-H. (2000). The multivariate L1-median and associated
  data depth. *PNAS*, 97(4), 1423–1426.
  https://doi.org/10.1073/pnas.97.4.1423
- Chao, A. & Jost, L. (2012). Coverage-based rarefaction and extrapolation:
  standardizing samples by completeness rather than size. *Ecology*, 93(12),
  2533–2547. https://doi.org/10.1890/11-1952.1
- Chao, A., Gotelli, N. J., Hsieh, T. C., Sander, E. L., Ma, K. H., Colwell,
  R. K. & Ellison, A. M. (2014). Rarefaction and extrapolation with Hill
  numbers. *Ecological Monographs*, 84(1), 45–67.
  https://doi.org/10.1890/13-0133.1
- Cailliez, F. (1983). The analytical solution of the additive constant
  problem. *Psychometrika*, 48, 305–308. https://doi.org/10.1007/BF02294026
- Lingoes, J. C. (1971). Some boundary conditions for a monotone analysis of
  symmetric matrices. *Psychometrika*, 36, 195–203.
- Peres-Neto, P. R., Legendre, P., Dray, S. & Borcard, D. (2006). Variation
  partitioning of species data matrices. *Ecology*, 87(10), 2614–2625.
  https://doi.org/10.1890/0012-9658(2006)87[2614:VPOSDM]2.0.CO;2
- Dufrêne, M. & Legendre, P. (1997). Species assemblages and indicator species.
  *Ecological Monographs*, 67(3), 345–366.
  https://doi.org/10.1890/0012-9615(1997)067[0345:SAAIST]2.0.CO;2
- Benjamini, Y. & Hochberg, Y. (1995). Controlling the false discovery rate.
  *Journal of the Royal Statistical Society B*, 57(1), 289–300.
- Nekola, J. C. & White, P. S. (1999). The distance decay of similarity in
  biogeography and ecology. *Journal of Biogeography*, 26, 867–878.
