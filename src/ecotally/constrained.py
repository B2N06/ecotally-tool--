"""Distance-based redundancy analysis (db-RDA) for community ecology.

Implements Legendre & Anderson (1999, Ecological Monographs 69:1-24) with
Peres-Neto et al. (2006, Ecology 87:2614-2625) adjusted R², optional Lingoes or
Cailliez negative-eigenvalue corrections, marginal (Type III) term tests with
Holm adjustment, and reproducible unrestricted or within-block permutations.
"""

from __future__ import annotations

import random
from dataclasses import dataclass, replace
from math import isfinite, sqrt
from typing import Mapping, Sequence

from .association import (
    MatrixPermutationDesign,
    _matrix_permutation_design,
    _orthonormal_axis_basis,
    _permitted_index_orders,
    _shuffled_index_order,
)
from .beta import community_dissimilarity, normalize_dissimilarity_metric
from .inference import holm_adjust
from .ordination import (
    _distance_eigensystem_with_correction,
    _jacobi_eigh,
    normalize_pcoa_correction,
)


@dataclass(frozen=True)
class DbRDAMarginalTerm:
    """Marginal (Type III) unique contribution of one constraining predictor."""

    environment_field: str
    degrees_of_freedom: int
    sum_squares: float
    proportion_of_total: float
    pseudo_f: float | None
    p_value_raw: float | None
    p_value_adjusted: float | None
    p_adjust_method: str
    adjustment_family_size: int
    alpha: float
    status: str
    message: str

    def to_dict(self) -> dict[str, object]:
        return {
            "environment_field": self.environment_field,
            "degrees_of_freedom": self.degrees_of_freedom,
            "sum_squares": self.sum_squares,
            "proportion_of_total": self.proportion_of_total,
            "pseudo_f": "" if self.pseudo_f is None else self.pseudo_f,
            "p_value_raw": "" if self.p_value_raw is None else self.p_value_raw,
            "p_value_adjusted": (
                "" if self.p_value_adjusted is None else self.p_value_adjusted
            ),
            "p_adjust_method": self.p_adjust_method,
            "adjustment_family_size": self.adjustment_family_size,
            "alpha": self.alpha,
            "significant_raw": (
                "" if self.p_value_raw is None else self.p_value_raw <= self.alpha
            ),
            "significant_adjusted": (
                ""
                if self.p_value_adjusted is None
                else self.p_value_adjusted <= self.alpha
            ),
            "status": self.status,
            "message": self.message,
        }


@dataclass(frozen=True)
class DbRDAResult:
    """Complete auditable distance-based redundancy analysis result."""

    metric: str
    correction: str
    correction_constant: float
    environment_fields: tuple[str, ...]
    site_count: int
    predictor_rank: int
    degrees_of_freedom_constrained: int
    degrees_of_freedom_unconstrained: int
    total_inertia: float
    constrained_inertia: float
    unconstrained_inertia: float
    r_squared: float
    adjusted_r_squared: float
    pseudo_f: float
    p_value: float
    requested_permutations: int
    permutations_evaluated: int
    permutation_mode: str
    seed: int | None
    sites: tuple[str, ...]
    constrained_axis_labels: tuple[str, ...]
    constrained_eigenvalues: tuple[float, ...]
    unconstrained_axis_labels: tuple[str, ...]
    unconstrained_eigenvalues: tuple[float, ...]
    site_scores: tuple[tuple[float, ...], ...]
    score_axis_labels: tuple[str, ...]
    biplot_scores: tuple[tuple[str, tuple[float, ...]], ...]
    marginal_terms: tuple[DbRDAMarginalTerm, ...]
    excluded_sites: tuple[tuple[str, str], ...]
    permutation_design: MatrixPermutationDesign

    def to_dict(self) -> dict[str, object]:
        return {
            "metric": self.metric,
            "correction": self.correction,
            "correction_constant": self.correction_constant,
            "environment_fields": ";".join(self.environment_fields),
            "site_count": self.site_count,
            "predictor_rank": self.predictor_rank,
            "df_constrained": self.degrees_of_freedom_constrained,
            "df_unconstrained": self.degrees_of_freedom_unconstrained,
            "total_inertia": self.total_inertia,
            "constrained_inertia": self.constrained_inertia,
            "unconstrained_inertia": self.unconstrained_inertia,
            "r_squared": self.r_squared,
            "adjusted_r_squared": self.adjusted_r_squared,
            "pseudo_f": self.pseudo_f,
            "p_value": self.p_value,
            "requested_permutations": self.requested_permutations,
            "permutations_evaluated": self.permutations_evaluated,
            "permutation_mode": self.permutation_mode,
            "seed": self.seed,
            "excluded_site_count": len(self.excluded_sites),
            **self.permutation_design.summary_dict(),
        }

    def axis_rows(self) -> list[dict[str, object]]:
        rows: list[dict[str, object]] = []
        cum_total = 0.0
        cum_constrained = 0.0
        for label, eig in zip(
            self.constrained_axis_labels, self.constrained_eigenvalues
        ):
            prop_total = eig / self.total_inertia if self.total_inertia > 0 else 0.0
            prop_const = (
                eig / self.constrained_inertia if self.constrained_inertia > 0 else 0.0
            )
            cum_total += prop_total
            cum_constrained += prop_const
            rows.append(
                {
                    "axis": label,
                    "kind": "constrained",
                    "eigenvalue": eig,
                    "proportion_of_total": prop_total,
                    "proportion_of_constrained": prop_const,
                    "cumulative_of_total": cum_total,
                    "cumulative_of_constrained": cum_constrained,
                }
            )
        for label, eig in zip(
            self.unconstrained_axis_labels, self.unconstrained_eigenvalues
        ):
            prop_total = eig / self.total_inertia if self.total_inertia > 0 else 0.0
            cum_total += prop_total
            rows.append(
                {
                    "axis": label,
                    "kind": "unconstrained",
                    "eigenvalue": eig,
                    "proportion_of_total": prop_total,
                    "proportion_of_constrained": "",
                    "cumulative_of_total": cum_total,
                    "cumulative_of_constrained": "",
                }
            )
        return rows

    def site_rows(self) -> list[dict[str, object]]:
        rows: list[dict[str, object]] = []
        for site, coords in zip(self.sites, self.site_scores):
            row: dict[str, object] = {"site": site}
            for label, val in zip(self.score_axis_labels, coords):
                row[label] = val
            rows.append(row)
        return rows

    def biplot_rows(self) -> list[dict[str, object]]:
        rows: list[dict[str, object]] = []
        for field, coords in self.biplot_scores:
            row: dict[str, object] = {"environment_field": field}
            for label, val in zip(self.constrained_axis_labels, coords):
                row[label] = val
            rows.append(row)
        return rows

    def term_rows(self) -> list[dict[str, object]]:
        return [term.to_dict() for term in self.marginal_terms]

    def permutation_block_rows(self) -> list[dict[str, object]]:
        return self.permutation_design.block_rows(
            environment_field=";".join(self.environment_fields)
        )


def _standardize_columns(
    matrix: Sequence[Sequence[float]],
) -> list[list[float]]:
    n = len(matrix)
    p = len(matrix[0])
    standardized = [[0.0] * p for _ in range(n)]
    for col in range(p):
        mean = sum(matrix[row][col] for row in range(n)) / n
        centered = [matrix[row][col] - mean for row in range(n)]
        variance = sum(val * val for val in centered) / n
        sd = sqrt(variance)
        if sd > 0.0:
            for row in range(n):
                standardized[row][col] = centered[row] / sd
    return standardized


def _projected_inertia(
    basis_columns: Sequence[Sequence[float]],
    response_scores: Sequence[Sequence[float]],
    order: Sequence[int] | None = None,
) -> float:
    """Compute ||Q^T Y_order||_F^2 where Q has orthonormal columns."""

    n = len(response_scores)
    m = len(response_scores[0]) if response_scores else 0
    total = 0.0
    if order is None:
        for q_col in basis_columns:
            for axis in range(m):
                dot = 0.0
                for i in range(n):
                    dot += q_col[i] * response_scores[i][axis]
                total += dot * dot
        return total
    for q_col in basis_columns:
        for axis in range(m):
            dot = 0.0
            for i, src in enumerate(order):
                dot += q_col[i] * response_scores[src][axis]
            total += dot * dot
    return total


def _orient_column(values: list[float]) -> list[float]:
    largest = max((abs(v) for v in values), default=0.0)
    if largest == 0.0:
        return values
    pivot = next(i for i, v in enumerate(values) if abs(v) >= largest * (1.0 - 1e-12))
    if values[pivot] < 0.0:
        return [-v for v in values]
    return values


def _pearson_pair(a: Sequence[float], b: Sequence[float]) -> float:
    n = len(a)
    ma = sum(a) / n
    mb = sum(b) / n
    ca = [x - ma for x in a]
    cb = [y - mb for y in b]
    denom = sqrt(sum(x * x for x in ca) * sum(y * y for y in cb))
    if denom <= 1e-15:
        return 0.0
    return sum(x * y for x, y in zip(ca, cb)) / denom


def _evaluate_permutation_p(
    statistic_fn,
    n: int,
    block_values: Sequence[str] | None,
    *,
    observed: float,
    permutations: int,
    seed: int | None,
    design: MatrixPermutationDesign,
) -> tuple[float, int, str]:
    if (
        design.unique_permutations <= permutations + 1
        and design.unique_permutations <= 100_000
    ):
        exceedances = sum(
            statistic_fn(order) + 1e-12 >= observed
            for order in _permitted_index_orders(n, block_values)
        )
        return exceedances / design.unique_permutations, design.unique_permutations, "exact"

    rng = random.Random(seed)
    exceedances = sum(
        statistic_fn(_shuffled_index_order(n, block_values, rng)) + 1e-12 >= observed
        for _ in range(permutations)
    )
    return (exceedances + 1) / (permutations + 1), permutations, "monte_carlo"


def distance_based_rda(
    distances: Sequence[Sequence[float]],
    predictors: Sequence[Sequence[float]],
    *,
    environment_fields: Sequence[str],
    sites: Sequence[str] | None = None,
    metric: str = "bray_curtis",
    correction: str = "none",
    permutations: int = 999,
    seed: int | None = 0,
    blocks: Sequence[str] | None = None,
    permutation_block: str | None = None,
    alpha: float = 0.05,
    excluded_sites: Sequence[tuple[str, str]] = (),
) -> DbRDAResult:
    """Perform distance-based redundancy analysis (Legendre & Anderson 1999)."""

    if permutations < 99:
        raise ValueError("db-RDA permutations must be at least 99")
    if not 0 < alpha <= 1:
        raise ValueError("db-RDA alpha must be in (0, 1]")
    fields = tuple(str(f).strip() for f in environment_fields)
    if not fields or any(not f for f in fields) or len(set(fields)) != len(fields):
        raise ValueError("db-RDA environment fields must be non-empty and unique")

    matrix, eigenvalues, eigenvectors, normalized_corr, corr_const = (
        _distance_eigensystem_with_correction(distances, correction=correction)
    )
    n = len(matrix)
    pred_rows = [[float(v) for v in row] for row in predictors]
    if len(pred_rows) != n or any(len(row) != len(fields) for row in pred_rows):
        raise ValueError("predictor matrix shape must match site count and field count")
    if any(not isfinite(v) for row in pred_rows for v in row):
        raise ValueError("predictor values must be finite")
    names = (
        tuple(str(s) for s in sites)
        if sites is not None
        else tuple(str(i + 1) for i in range(n))
    )
    if len(names) != n or len(set(names)) != n or any(not s for s in names):
        raise ValueError("db-RDA site names must be unique and match the matrix")

    positive_axes = [idx for idx, eig in enumerate(eigenvalues) if eig > 0.0]
    if not positive_axes:
        raise ValueError("db-RDA requires positive variation in the distance matrix")
    response_scores = [
        [eigenvectors[i][axis] * sqrt(eigenvalues[axis]) for axis in positive_axes]
        for i in range(n)
    ]
    total_inertia = sum(eigenvalues[axis] for axis in positive_axes)

    z_matrix = _standardize_columns(pred_rows)
    basis_columns, _, _ = _orthonormal_axis_basis(z_matrix)
    rank = len(basis_columns)
    if rank == 0:
        raise ValueError("db-RDA requires variation in at least one predictor")
    df_unconstrained = n - rank - 1
    if df_unconstrained < 1:
        raise ValueError(
            f"db-RDA with {rank} effective predictor(s) requires at least {rank + 2} sites"
        )

    block_values = None if blocks is None else [str(b) for b in blocks]
    design = _matrix_permutation_design(
        n,
        block_values,
        block_field=permutation_block,
        analysis_name="db-RDA",
    )

    # Projected matrix M = Q^T Y (rank x m+) and constrained inertia
    m_cols = len(positive_axes)
    m_mat = [
        [
            sum(basis_columns[a][i] * response_scores[i][b] for i in range(n))
            for b in range(m_cols)
        ]
        for a in range(rank)
    ]
    constrained_inertia = sum(val * val for row in m_mat for val in row)
    constrained_inertia = min(total_inertia, max(0.0, constrained_inertia))
    unconstrained_inertia = max(0.0, total_inertia - constrained_inertia)
    r_squared = constrained_inertia / total_inertia if total_inertia > 0.0 else 0.0
    adjusted_r_squared = 1.0 - ((n - 1) / df_unconstrained) * (1.0 - r_squared)
    tol = max(total_inertia, 1e-300) * 1e-12
    if unconstrained_inertia <= tol:
        observed_f = float("inf") if constrained_inertia > tol else 0.0
    else:
        observed_f = (constrained_inertia / rank) / (
            unconstrained_inertia / df_unconstrained
        )

    def global_f(order: Sequence[int]) -> float:
        c_ss = min(
            total_inertia, _projected_inertia(basis_columns, response_scores, order)
        )
        u_ss = max(0.0, total_inertia - c_ss)
        if u_ss <= tol:
            return float("inf") if c_ss > tol else 0.0
        return (c_ss / rank) / (u_ss / df_unconstrained)

    p_value, evaluated, mode = _evaluate_permutation_p(
        global_f,
        n,
        block_values,
        observed=observed_f,
        permutations=permutations,
        seed=seed,
        design=design,
    )

    # Constrained axis eigendecomposition on C = M M^T (rank x rank)
    c_mat = [
        [
            sum(m_mat[a][b] * m_mat[c][b] for b in range(m_cols))
            for c in range(rank)
        ]
        for a in range(rank)
    ]
    if rank == 1:
        cap_eigs = [max(0.0, c_mat[0][0])]
        cap_vecs = [[1.0]]
    else:
        raw_cap_eigs, cap_vecs = _jacobi_eigh(c_mat)
        cap_eigs = [max(0.0, v) if abs(v) > tol else 0.0 for v in raw_cap_eigs]

    constrained_labels = tuple(f"dbrda{i}" for i in range(1, rank + 1))
    lc_columns: list[list[float]] = []
    for k in range(rank):
        scale = sqrt(cap_eigs[k])
        col = [
            sum(basis_columns[a][i] * cap_vecs[a][k] for a in range(rank)) * scale
            for i in range(n)
        ]
        lc_columns.append(_orient_column(col))

    # Compute first unconstrained residual axis (MDS1) so 1-predictor db-RDA has a 2D plot.
    residual_scores = [
        [
            response_scores[i][b]
            - sum(basis_columns[a][i] * m_mat[a][b] for a in range(rank))
            for b in range(m_cols)
        ]
        for i in range(n)
    ]
    unconstrained_labels: list[str] = []
    unconstrained_eigs: list[float] = []
    mds_columns: list[list[float]] = []
    if unconstrained_inertia > tol and m_cols > 0:
        res_gram = [
            [
                sum(residual_scores[i][a] * residual_scores[i][b] for i in range(n))
                for b in range(m_cols)
            ]
            for a in range(m_cols)
        ]
        res_eigs, res_vecs = (
            ([res_gram[0][0]], [[1.0]]) if m_cols == 1 else _jacobi_eigh(res_gram)
        )
        for idx, eig in enumerate(res_eigs):
            if eig > tol:
                unconstrained_labels.append(f"mds{len(unconstrained_labels) + 1}")
                unconstrained_eigs.append(eig)
                if len(mds_columns) < max(1, 2 - rank):
                    vec = [res_vecs[b][idx] for b in range(m_cols)]
                    col = [
                        sum(residual_scores[i][b] * vec[b] for b in range(m_cols))
                        for i in range(n)
                    ]
                    mds_columns.append(_orient_column(col))

    # Combine exported site scores: all constrained axes, plus MDS1 if only 1 constrained axis.
    export_labels = list(constrained_labels)
    export_cols = list(lc_columns)
    if rank == 1 and mds_columns:
        export_labels.append("mds1")
        export_cols.append(mds_columns[0])
    site_scores = tuple(
        tuple(export_cols[axis][i] for axis in range(len(export_cols)))
        for i in range(n)
    )

    # Biplot correlation scores for each predictor against each constrained axis
    biplot_scores = []
    for j, field in enumerate(fields):
        z_col = [z_matrix[i][j] for i in range(n)]
        corrs = tuple(_pearson_pair(z_col, lc_columns[k]) for k in range(rank))
        biplot_scores.append((field, corrs))

    # Marginal (Type III) tests for each predictor
    marginal_terms: list[DbRDAMarginalTerm] = []
    if len(fields) == 1:
        marginal_terms.append(
            DbRDAMarginalTerm(
                environment_field=fields[0],
                degrees_of_freedom=rank,
                sum_squares=constrained_inertia,
                proportion_of_total=r_squared,
                pseudo_f=observed_f,
                p_value_raw=p_value,
                p_value_adjusted=p_value,
                p_adjust_method="holm",
                adjustment_family_size=1,
                alpha=alpha,
                status="ok",
                message="",
            )
        )
    else:
        raw_terms: list[DbRDAMarginalTerm] = []
        for j, field in enumerate(fields):
            other_z = [
                [z_matrix[i][col] for col in range(len(fields)) if col != j]
                for i in range(n)
            ]
            reduced_basis, _, _ = _orthonormal_axis_basis(other_z)
            reduced_rank = len(reduced_basis)
            df_term = rank - reduced_rank
            if df_term <= 0:
                raw_terms.append(
                    DbRDAMarginalTerm(
                        environment_field=field,
                        degrees_of_freedom=0,
                        sum_squares=0.0,
                        proportion_of_total=0.0,
                        pseudo_f=None,
                        p_value_raw=None,
                        p_value_adjusted=None,
                        p_adjust_method="holm",
                        adjustment_family_size=len(fields),
                        alpha=alpha,
                        status="not_computable",
                        message="collinear with other constraining predictors",
                    )
                )
                continue
            # Component of predictor j orthogonal to all other predictors
            z_j = [z_matrix[i][j] for i in range(n)]
            for q_col in reduced_basis:
                proj = sum(q_col[i] * z_j[i] for i in range(n))
                z_j = [z_j[i] - proj * q_col[i] for i in range(n)]
            z_norm = sqrt(sum(v * v for v in z_j))
            q_perp = [v / z_norm for v in z_j]
            term_ss = min(
                constrained_inertia,
                _projected_inertia([q_perp], response_scores),
            )
            if unconstrained_inertia <= tol:
                term_f = float("inf") if term_ss > tol else 0.0
            else:
                term_f = (term_ss / df_term) / (
                    unconstrained_inertia / df_unconstrained
                )

            def term_f_perm(
                order: Sequence[int],
                _q_perp=q_perp,
                _df_term=df_term,
            ) -> float:
                t_ss = _projected_inertia([_q_perp], response_scores, order)
                f_ss = min(
                    total_inertia,
                    _projected_inertia(basis_columns, response_scores, order),
                )
                u_ss = max(0.0, total_inertia - f_ss)
                if u_ss <= tol:
                    return float("inf") if t_ss > tol else 0.0
                return (t_ss / _df_term) / (u_ss / df_unconstrained)

            term_p, _, _ = _evaluate_permutation_p(
                term_f_perm,
                n,
                block_values,
                observed=term_f,
                permutations=permutations,
                seed=seed,
                design=design,
            )
            raw_terms.append(
                DbRDAMarginalTerm(
                    environment_field=field,
                    degrees_of_freedom=df_term,
                    sum_squares=term_ss,
                    proportion_of_total=(
                        term_ss / total_inertia if total_inertia > 0 else 0.0
                    ),
                    pseudo_f=term_f,
                    p_value_raw=term_p,
                    p_value_adjusted=None,
                    p_adjust_method="holm",
                    adjustment_family_size=len(fields),
                    alpha=alpha,
                    status="ok",
                    message="",
                )
            )
        adjusted = holm_adjust(
            [t.p_value_raw if t.p_value_raw is not None else 1.0 for t in raw_terms]
        )
        marginal_terms = [
            replace(
                term,
                p_value_adjusted=(adj if term.p_value_raw is not None else None),
            )
            for term, adj in zip(raw_terms, adjusted)
        ]

    return DbRDAResult(
        metric=metric,
        correction=normalized_corr,
        correction_constant=corr_const,
        environment_fields=fields,
        site_count=n,
        predictor_rank=rank,
        degrees_of_freedom_constrained=rank,
        degrees_of_freedom_unconstrained=df_unconstrained,
        total_inertia=total_inertia,
        constrained_inertia=constrained_inertia,
        unconstrained_inertia=unconstrained_inertia,
        r_squared=r_squared,
        adjusted_r_squared=adjusted_r_squared,
        pseudo_f=observed_f,
        p_value=p_value,
        requested_permutations=permutations,
        permutations_evaluated=evaluated,
        permutation_mode=mode,
        seed=seed,
        sites=names,
        constrained_axis_labels=constrained_labels,
        constrained_eigenvalues=tuple(cap_eigs),
        unconstrained_axis_labels=tuple(unconstrained_labels),
        unconstrained_eigenvalues=tuple(unconstrained_eigs),
        site_scores=site_scores,
        score_axis_labels=tuple(export_labels),
        biplot_scores=tuple(biplot_scores),
        marginal_terms=tuple(marginal_terms),
        excluded_sites=tuple((str(s), str(r)) for s, r in excluded_sites),
        permutation_design=design,
    )


def community_dbrda(
    communities: Mapping[str, Mapping[str, float]],
    site_metadata: Mapping[str, Mapping[str, str]],
    *,
    environment_fields: Sequence[str],
    metric: str = "bray_curtis",
    correction: str = "none",
    permutations: int = 999,
    seed: int | None = 0,
    permutation_blocks_by_site: Mapping[str, str] | None = None,
    permutation_block: str | None = None,
    alpha: float = 0.05,
) -> DbRDAResult:
    """Run db-RDA on community dissimilarities constrained by metadata fields."""

    normalized_metric = normalize_dissimilarity_metric(metric)
    normalized_correction = normalize_pcoa_correction(correction)
    fields = [str(f).strip() for f in environment_fields]
    if not fields or any(not f for f in fields) or len(set(fields)) != len(fields):
        raise ValueError("db-RDA environment fields must be non-empty and unique")

    included_sites: list[str] = []
    predictor_rows: list[list[float]] = []
    excluded: list[tuple[str, str]] = []
    for site in sorted(communities):
        if sum(float(v) for v in communities[site].values()) <= 0.0:
            excluded.append((site, "empty_community"))
            continue
        if site not in site_metadata:
            excluded.append((site, "missing_site_metadata"))
            continue
        row_values: list[float] = []
        missing_field = ""
        for field in fields:
            raw = site_metadata[site].get(field, "")
            if not raw:
                missing_field = field
                break
            try:
                value = float(raw)
            except (TypeError, ValueError) as exc:
                raise ValueError(
                    f"site '{site}' has a non-numeric value for '{field}'"
                ) from exc
            if not isfinite(value):
                raise ValueError(
                    f"site '{site}' has a non-finite value for '{field}'"
                )
            row_values.append(value)
        if missing_field:
            excluded.append((site, f"missing_environment_value:{missing_field}"))
            continue
        included_sites.append(site)
        predictor_rows.append(row_values)

    if len(included_sites) < 3:
        raise ValueError(
            "db-RDA requires at least three non-empty sites with complete numeric predictors"
        )

    blocks: list[str] | None = None
    if permutation_blocks_by_site is None:
        if permutation_block is not None:
            raise ValueError(
                "permutation block metadata are required when a block field is set"
            )
    else:
        if not permutation_block:
            raise ValueError(
                "a non-empty permutation block field is required with block metadata"
            )
        missing = [
            site
            for site in included_sites
            if site not in permutation_blocks_by_site
            or not str(permutation_blocks_by_site[site])
        ]
        if missing:
            raise ValueError(
                "missing permutation block value for included site(s): "
                + ", ".join(missing)
            )
        blocks = [str(permutation_blocks_by_site[site]) for site in included_sites]

    n = len(included_sites)
    distances = [[0.0] * n for _ in range(n)]
    for i in range(n - 1):
        for j in range(i + 1, n):
            d = community_dissimilarity(
                communities[included_sites[i]],
                communities[included_sites[j]],
                metric=normalized_metric,
            )
            distances[i][j] = distances[j][i] = d

    return distance_based_rda(
        distances,
        predictor_rows,
        environment_fields=fields,
        sites=included_sites,
        metric=normalized_metric,
        correction=normalized_correction,
        permutations=permutations,
        seed=seed,
        blocks=blocks,
        permutation_block=permutation_block,
        alpha=alpha,
        excluded_sites=excluded,
    )
