"""Auditable distance-matrix and ordination-vector associations for ecology."""

from __future__ import annotations

import random
from dataclasses import dataclass, replace
from itertools import permutations as ordered_permutations
from math import factorial, isfinite, sqrt
from typing import Iterator, Mapping, Sequence

from .beta import community_dissimilarity, normalize_dissimilarity_metric
from .inference import holm_adjust
from .ordination import PCoAResult, _jacobi_eigh, _validate_distances, community_pcoa


class EnvironmentVectorNotComputableError(ValueError):
    """Raised when valid environmental data cannot define a fitted vector."""

    def __init__(
        self,
        message: str,
        *,
        axis_labels: tuple[str, ...],
        environment_values: tuple[tuple[str, float], ...] = (),
        excluded_sites: tuple[tuple[str, str], ...] = (),
        permutation_design: MatrixPermutationDesign | None = None,
    ) -> None:
        super().__init__(message)
        self.axis_labels = axis_labels
        self.environment_values = environment_values
        self.excluded_sites = excluded_sites
        self.permutation_design = permutation_design


@dataclass(frozen=True)
class MatrixPermutationDesign:
    """Row/column permutation design for a distance-matrix or site-vector test."""

    scheme: str
    block_field: str
    block_sizes: tuple[tuple[str, int], ...]
    exchangeable_block_count: int
    unique_permutations: int

    @property
    def block_count(self) -> int:
        return len(self.block_sizes)

    def summary_dict(self) -> dict[str, object]:
        return {
            "permutation_scheme": self.scheme,
            "permutation_block": self.block_field,
            "permutation_block_count": self.block_count,
            "exchangeable_block_count": self.exchangeable_block_count,
            "unique_permutations": self.unique_permutations,
        }

    def block_rows(self, *, environment_field: str) -> list[dict[str, object]]:
        if self.scheme != "within_blocks":
            return []
        return [
            {
                "environment_field": environment_field,
                "permutation_block": self.block_field,
                "block": block,
                "site_count": size,
                "exchangeable": size > 1,
            }
            for block, size in self.block_sizes
        ]


@dataclass(frozen=True)
class MantelResult:
    """Mantel correlation with reproducible row/column permutations."""

    matrix_a: str
    matrix_b: str
    method: str
    alternative: str
    site_count: int
    statistic: float
    p_value: float
    requested_permutations: int
    permutations_evaluated: int
    permutation_mode: str
    seed: int | None
    sites: tuple[str, ...]
    pair_distances: tuple[tuple[str, str, float, float], ...]
    permutation_design: MatrixPermutationDesign
    environment_field: str = ""
    environment_metric: str = ""
    environment_values: tuple[tuple[str, float], ...] = ()
    excluded_sites: tuple[tuple[str, str], ...] = ()

    def to_dict(self) -> dict[str, object]:
        values = [value for _, value in self.environment_values]
        mean_value = sum(values) / len(values) if values else ""
        standard_deviation: float | str = ""
        if len(values) > 1:
            standard_deviation = sqrt(
                sum((value - float(mean_value)) ** 2 for value in values)
                / (len(values) - 1)
            )
        # Distance-decay OLS summary (community dissimilarity ~ environment distance)
        decay_slope: float | str = ""
        decay_intercept: float | str = ""
        decay_r_squared: float | str = ""
        if self.pair_distances:
            xs = [pair[3] for pair in self.pair_distances]
            ys = [pair[2] for pair in self.pair_distances]
            mx = sum(xs) / len(xs)
            my = sum(ys) / len(ys)
            sxx = sum((x - mx) ** 2 for x in xs)
            syy = sum((y - my) ** 2 for y in ys)
            sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
            if sxx > 0.0:
                slope = sxy / sxx
                decay_slope = slope
                decay_intercept = my - slope * mx
                decay_r_squared = (sxy * sxy) / (sxx * syy) if syy > 0.0 else 0.0
        return {
            "matrix_a": self.matrix_a,
            "matrix_b": self.matrix_b,
            "environment_field": self.environment_field,
            "environment_metric": self.environment_metric,
            "method": self.method,
            "alternative": self.alternative,
            "site_count": self.site_count,
            "mantel_r": self.statistic,
            "p_value": self.p_value,
            "decay_slope": decay_slope,
            "decay_intercept": decay_intercept,
            "decay_r_squared": decay_r_squared,
            "requested_permutations": self.requested_permutations,
            "permutations_evaluated": self.permutations_evaluated,
            "permutation_mode": self.permutation_mode,
            "seed": self.seed,
            "excluded_site_count": len(self.excluded_sites),
            "environment_min": min(values) if values else "",
            "environment_max": max(values) if values else "",
            "environment_mean": mean_value,
            "environment_sd": standard_deviation,
            **self.permutation_design.summary_dict(),
        }

    def site_rows(self) -> list[dict[str, object]]:
        rows = [
            {
                "site": site,
                "environment_field": self.environment_field,
                "environment_value": value,
                "status": "included",
                "reason": "",
            }
            for site, value in self.environment_values
        ]
        rows.extend(
            {
                "site": site,
                "environment_field": self.environment_field,
                "environment_value": "",
                "status": "excluded",
                "reason": reason,
            }
            for site, reason in self.excluded_sites
        )
        return rows

    def distance_rows(self) -> list[dict[str, object]]:
        return [
            {
                "environment_field": self.environment_field,
                "site_a": first,
                "site_b": second,
                "community_distance": community_distance,
                "environment_distance": environment_distance,
            }
            for first, second, community_distance, environment_distance in (
                self.pair_distances
            )
        ]

    def permutation_block_rows(self) -> list[dict[str, object]]:
        return self.permutation_design.block_rows(
            environment_field=self.environment_field
        )


@dataclass(frozen=True)
class EnvironmentVectorResult:
    """One continuous environmental vector fitted to ordination site scores."""

    environment_field: str
    ordination: str
    axis_labels: tuple[str, ...]
    axis_rank: int
    site_count: int
    r_squared: float
    direction_coordinates: tuple[float, ...]
    arrow_coordinates: tuple[float, ...]
    p_value: float
    requested_permutations: int
    permutations_evaluated: int
    permutation_mode: str
    seed: int | None
    environment_values: tuple[tuple[str, float], ...]
    excluded_sites: tuple[tuple[str, str], ...]
    permutation_design: MatrixPermutationDesign

    def site_rows(self) -> list[dict[str, object]]:
        rows = [
            {
                "site": site,
                "environment_field": self.environment_field,
                "environment_value": value,
                "status": "included",
                "reason": "",
            }
            for site, value in self.environment_values
        ]
        rows.extend(
            {
                "site": site,
                "environment_field": self.environment_field,
                "environment_value": "",
                "status": "excluded",
                "reason": reason,
            }
            for site, reason in self.excluded_sites
        )
        return rows

    def permutation_block_rows(self) -> list[dict[str, object]]:
        return self.permutation_design.block_rows(
            environment_field=self.environment_field
        )


@dataclass(frozen=True)
class EnvironmentVectorComparison:
    """A fitted environmental vector with family-wise error correction."""

    environment_field: str
    axis_labels: tuple[str, ...]
    result: EnvironmentVectorResult | None
    permutation_design: MatrixPermutationDesign | None
    environment_values: tuple[tuple[str, float], ...]
    excluded_sites: tuple[tuple[str, str], ...]
    message: str
    p_value_adjusted: float | None
    p_adjust_method: str
    adjustment_family_size: int
    alpha: float
    ordination: str = "bray_curtis_pcoa"

    @property
    def status(self) -> str:
        return "ok" if self.result is not None else "not_computable"

    def to_dict(self) -> dict[str, object]:
        values = [value for _, value in self.environment_values]
        row: dict[str, object] = {
            "environment_field": self.environment_field,
            "ordination": self.ordination,
            "axes": ";".join(self.axis_labels),
            "axis_count": len(self.axis_labels),
            "axis_rank": "",
            "site_count": len(self.environment_values),
            "r_squared": "",
            "correlation": "",
            "p_value_raw": "",
            "p_value_adjusted": "",
            "p_adjust_method": self.p_adjust_method,
            "adjustment_family_size": self.adjustment_family_size,
            "alpha": self.alpha,
            "significant_raw": "",
            "significant_adjusted": "",
            "requested_permutations": "",
            "permutations_evaluated": "",
            "permutation_mode": "",
            "seed": "",
            "excluded_site_count": len(self.excluded_sites),
            "environment_min": min(values) if values else "",
            "environment_max": max(values) if values else "",
            "permutation_scheme": "",
            "permutation_block": "",
            "permutation_block_count": "",
            "exchangeable_block_count": "",
            "unique_permutations": "",
            "status": self.status,
            "message": self.message,
        }
        for axis in self.axis_labels:
            row[f"{axis}_direction"] = ""
            row[f"{axis}_arrow"] = ""
        if self.permutation_design is not None:
            row.update(self.permutation_design.summary_dict())
        if self.result is None:
            return row
        if self.p_value_adjusted is None:
            raise RuntimeError("environment-vector Holm adjustment is not finalized")
        result = self.result
        adjusted = float(self.p_value_adjusted)
        row.update(
            {
                "ordination": result.ordination,
                "axis_rank": result.axis_rank,
                "site_count": result.site_count,
                "r_squared": result.r_squared,
                "correlation": sqrt(result.r_squared),
                "p_value_raw": result.p_value,
                "p_value_adjusted": adjusted,
                "significant_raw": result.p_value <= self.alpha,
                "significant_adjusted": adjusted <= self.alpha,
                "requested_permutations": result.requested_permutations,
                "permutations_evaluated": result.permutations_evaluated,
                "permutation_mode": result.permutation_mode,
                "seed": result.seed,
            }
        )
        for axis, direction, arrow in zip(
            result.axis_labels,
            result.direction_coordinates,
            result.arrow_coordinates,
        ):
            row[f"{axis}_direction"] = direction
            row[f"{axis}_arrow"] = arrow
        return row

    def site_rows(self) -> list[dict[str, object]]:
        if self.result is not None:
            return self.result.site_rows()
        rows = [
            {
                "site": site,
                "environment_field": self.environment_field,
                "environment_value": value,
                "status": "included",
                "reason": "",
            }
            for site, value in self.environment_values
        ]
        rows.extend(
            {
                "site": site,
                "environment_field": self.environment_field,
                "environment_value": "",
                "status": "excluded",
                "reason": reason,
            }
            for site, reason in self.excluded_sites
        )
        return rows

    def permutation_block_rows(self) -> list[dict[str, object]]:
        if self.permutation_design is None:
            return []
        return self.permutation_design.block_rows(
            environment_field=self.environment_field
        )


def _average_ranks(values: Sequence[float]) -> list[float]:
    order = sorted(range(len(values)), key=lambda index: (values[index], index))
    ranks = [0.0] * len(values)
    start = 0
    while start < len(order):
        end = start + 1
        while end < len(order) and values[order[end]] == values[order[start]]:
            end += 1
        average = (start + 1 + end) / 2
        for position in range(start, end):
            ranks[order[position]] = average
        start = end
    return ranks


def _rank_distance_matrix(matrix: Sequence[Sequence[float]]) -> list[list[float]]:
    size = len(matrix)
    pairs = [
        (first, second)
        for first in range(size - 1)
        for second in range(first + 1, size)
    ]
    ranks = _average_ranks([matrix[first][second] for first, second in pairs])
    ranked = [[0.0 for _ in range(size)] for _ in range(size)]
    for (first, second), rank in zip(pairs, ranks):
        ranked[first][second] = ranked[second][first] = rank
    return ranked


def _upper_triangle(
    matrix: Sequence[Sequence[float]],
    order: Sequence[int] | None = None,
) -> list[float]:
    indices = list(range(len(matrix))) if order is None else list(order)
    return [
        matrix[indices[first]][indices[second]]
        for first in range(len(indices) - 1)
        for second in range(first + 1, len(indices))
    ]


def _pearson_correlation(first: Sequence[float], second: Sequence[float]) -> float:
    if len(first) != len(second) or len(first) < 2:
        raise ValueError("correlation vectors must have the same usable length")
    first_mean = sum(first) / len(first)
    second_mean = sum(second) / len(second)
    first_centered = [value - first_mean for value in first]
    second_centered = [value - second_mean for value in second]
    denominator = sqrt(
        sum(value * value for value in first_centered)
        * sum(value * value for value in second_centered)
    )
    if denominator == 0.0:
        raise ValueError("Mantel correlation requires variation in both matrices")
    return (
        sum(
            first_value * second_value
            for first_value, second_value in zip(first_centered, second_centered)
        )
        / denominator
    )


def _block_indices(blocks: Sequence[str]) -> tuple[tuple[str, tuple[int, ...]], ...]:
    grouped: dict[str, list[int]] = {}
    for index, block in enumerate(blocks):
        grouped.setdefault(block, []).append(index)
    return tuple((block, tuple(grouped[block])) for block in sorted(grouped))


def _matrix_permutation_design(
    size: int,
    blocks: Sequence[str] | None,
    *,
    block_field: str | None,
    analysis_name: str = "Mantel",
) -> MatrixPermutationDesign:
    if blocks is None:
        if block_field is not None:
            raise ValueError(
                "permutation block values are required when a block field is set"
            )
        return MatrixPermutationDesign(
            scheme="unrestricted",
            block_field="",
            block_sizes=(("all_sites", size),),
            exchangeable_block_count=1 if size > 1 else 0,
            unique_permutations=factorial(size),
        )
    if not block_field:
        raise ValueError(
            "a non-empty permutation block field is required with block values"
        )
    values = [str(block) for block in blocks]
    if len(values) != size or any(not block for block in values):
        raise ValueError(
            "permutation block values must be non-empty and match the included sites"
        )
    partitions = _block_indices(values)
    unique_count = 1
    exchangeable_count = 0
    block_sizes = []
    for block, indices in partitions:
        block_sizes.append((block, len(indices)))
        unique_count *= factorial(len(indices))
        if len(indices) > 1:
            exchangeable_count += 1
    if exchangeable_count == 0:
        raise ValueError(
            f"restricted {analysis_name} permutations require at least one block with "
            "more than one site"
        )
    return MatrixPermutationDesign(
        scheme="within_blocks",
        block_field=block_field,
        block_sizes=tuple(block_sizes),
        exchangeable_block_count=exchangeable_count,
        unique_permutations=unique_count,
    )


def _permitted_index_orders(
    size: int,
    blocks: Sequence[str] | None,
) -> Iterator[tuple[int, ...]]:
    if blocks is None:
        yield from ordered_permutations(range(size))
        return
    partitions = _block_indices(blocks)
    result = list(range(size))

    def visit(partition: int) -> Iterator[tuple[int, ...]]:
        if partition == len(partitions):
            yield tuple(result)
            return
        _, indices = partitions[partition]
        for ordering in ordered_permutations(indices):
            for target, source in zip(indices, ordering):
                result[target] = source
            yield from visit(partition + 1)

    yield from visit(0)


def _shuffled_index_order(
    size: int,
    blocks: Sequence[str] | None,
    rng: random.Random,
) -> list[int]:
    order = list(range(size))
    if blocks is None:
        rng.shuffle(order)
        return order
    for _, indices in _block_indices(blocks):
        shuffled = list(indices)
        rng.shuffle(shuffled)
        for target, source in zip(indices, shuffled):
            order[target] = source
    return order


def _is_extreme(statistic: float, observed: float, alternative: str) -> bool:
    if alternative == "two_sided":
        return abs(statistic) + 1e-12 >= abs(observed)
    if alternative == "greater":
        return statistic + 1e-12 >= observed
    return statistic - 1e-12 <= observed


def _orthonormal_axis_basis(
    coordinates: Sequence[Sequence[float]],
) -> tuple[list[list[float]], list[float], list[list[float]]]:
    """Return orthonormal basis columns Q, positive singular values, and V."""

    site_count = len(coordinates)
    axis_count = len(coordinates[0])
    means = [
        sum(row[axis] for row in coordinates) / site_count
        for axis in range(axis_count)
    ]
    centered = [
        [row[axis] - means[axis] for axis in range(axis_count)]
        for row in coordinates
    ]
    gram = [
        [
            sum(centered[site][first] * centered[site][second] for site in range(site_count))
            for second in range(axis_count)
        ]
        for first in range(axis_count)
    ]
    if axis_count == 1:
        eigenvalues = [gram[0][0]]
        eigenvectors = [[1.0]]
    else:
        eigenvalues, eigenvectors = _jacobi_eigh(gram)
    max_eigenvalue = max((value for value in eigenvalues if value > 0), default=0.0)
    if max_eigenvalue <= 0.0:
        return [], [], []
    tolerance = max_eigenvalue * 1e-11
    basis_columns: list[list[float]] = []
    singular_values: list[float] = []
    right_vectors: list[list[float]] = []
    for index, eigenvalue in enumerate(eigenvalues):
        if eigenvalue <= tolerance:
            continue
        sigma = sqrt(eigenvalue)
        right = [eigenvectors[axis][index] for axis in range(axis_count)]
        column = [
            sum(centered[site][axis] * right[axis] for axis in range(axis_count))
            / sigma
            for site in range(site_count)
        ]
        basis_columns.append(column)
        singular_values.append(sigma)
        right_vectors.append(right)
    return basis_columns, singular_values, right_vectors


def fit_environment_vector(
    coordinates: Sequence[Sequence[float]],
    values: Sequence[float],
    *,
    environment_field: str,
    sites: Sequence[str] | None = None,
    axis_labels: Sequence[str] | None = None,
    ordination: str = "bray_curtis_pcoa",
    permutations: int = 999,
    seed: int | None = 0,
    blocks: Sequence[str] | None = None,
    permutation_block: str | None = None,
    excluded_sites: Sequence[tuple[str, str]] = (),
) -> EnvironmentVectorResult:
    """Fit one continuous environmental vector onto ordination site scores."""

    if not environment_field:
        raise ValueError("environment_field must be non-empty")
    if permutations < 99:
        raise ValueError("envfit permutations must be at least 99")
    rows = [[float(value) for value in row] for row in coordinates]
    if not rows or not rows[0] or any(len(row) != len(rows[0]) for row in rows):
        raise ValueError("ordination coordinates must be a non-empty rectangular table")
    if any(not isfinite(value) for row in rows for value in row):
        raise ValueError("ordination coordinates must be finite")
    axis_count = len(rows[0])
    labels = (
        tuple(str(axis) for axis in axis_labels)
        if axis_labels is not None
        else tuple(f"pcoa{index}" for index in range(1, axis_count + 1))
    )
    if len(labels) != axis_count or len(set(labels)) != axis_count or any(
        not label for label in labels
    ):
        raise ValueError("axis labels must be unique, non-empty, and match coordinates")
    numeric_values = [float(value) for value in values]
    if len(numeric_values) != len(rows):
        raise ValueError("environmental values must match ordination site count")
    if any(not isfinite(value) for value in numeric_values):
        raise ValueError("environmental values must be finite")
    names = (
        tuple(str(site) for site in sites)
        if sites is not None
        else tuple(str(index + 1) for index in range(len(rows)))
    )
    if len(names) != len(rows) or len(set(names)) != len(names) or any(
        not name for name in names
    ):
        raise ValueError("site names must be unique, non-empty, and match coordinates")

    environment_pairs = tuple(zip(names, numeric_values))
    excluded_pairs = tuple((str(site), str(reason)) for site, reason in excluded_sites)
    block_values = None if blocks is None else [str(block) for block in blocks]
    try:
        design = _matrix_permutation_design(
            len(rows),
            block_values,
            block_field=permutation_block,
            analysis_name="envfit",
        )
    except ValueError as exc:
        if blocks is not None and block_values is not None and len(block_values) == len(rows) and all(block_values) and permutation_block:
            raise EnvironmentVectorNotComputableError(
                str(exc),
                axis_labels=labels,
                environment_values=environment_pairs,
                excluded_sites=excluded_pairs,
            ) from exc
        raise

    basis_columns, singular_values, right_vectors = _orthonormal_axis_basis(rows)
    axis_rank = len(basis_columns)
    if axis_rank == 0:
        raise EnvironmentVectorNotComputableError(
            "environmental vector fitting requires variation in ordination scores",
            axis_labels=labels,
            environment_values=environment_pairs,
            excluded_sites=excluded_pairs,
            permutation_design=design,
        )
    if len(rows) <= axis_rank + 1:
        raise EnvironmentVectorNotComputableError(
            f"environmental vector fitting on {axis_rank} effective axis/axes "
            f"requires at least {axis_rank + 2} included sites",
            axis_labels=labels,
            environment_values=environment_pairs,
            excluded_sites=excluded_pairs,
            permutation_design=design,
        )

    mean_value = sum(numeric_values) / len(numeric_values)
    centered_values = [value - mean_value for value in numeric_values]
    total_ss = sum(value * value for value in centered_values)
    if total_ss <= 0.0:
        raise EnvironmentVectorNotComputableError(
            f"environmental field '{environment_field}' has no variation across included sites",
            axis_labels=labels,
            environment_values=environment_pairs,
            excluded_sites=excluded_pairs,
            permutation_design=design,
        )

    projections = [
        sum(column[index] * centered_values[index] for index in range(len(rows)))
        for column in basis_columns
    ]
    observed_r2 = min(
        1.0,
        max(0.0, sum(value * value for value in projections) / total_ss),
    )

    coefficients = [0.0] * axis_count
    for projection, sigma, right in zip(projections, singular_values, right_vectors):
        weight = projection / sigma
        for axis in range(axis_count):
            coefficients[axis] += weight * right[axis]
    norm = sqrt(sum(value * value for value in coefficients))
    if norm <= 1e-15 or observed_r2 <= 1e-15:
        observed_r2 = 0.0
        direction = tuple(0.0 for _ in range(axis_count))
        arrow = tuple(0.0 for _ in range(axis_count))
    else:
        scale = sqrt(observed_r2)
        direction = tuple(value / norm for value in coefficients)
        arrow = tuple(value * scale for value in direction)

    def statistic(order: Sequence[int]) -> float:
        permuted_ss = 0.0
        for column in basis_columns:
            dot = 0.0
            for index, source in enumerate(order):
                dot += column[index] * centered_values[source]
            permuted_ss += dot * dot
        return min(1.0, permuted_ss / total_ss)

    if (
        design.unique_permutations <= permutations + 1
        and design.unique_permutations <= 100_000
    ):
        exceedances = sum(
            statistic(order) + 1e-12 >= observed_r2
            for order in _permitted_index_orders(len(rows), block_values)
        )
        evaluated = design.unique_permutations
        p_value = exceedances / evaluated
        mode = "exact"
    else:
        rng = random.Random(seed)
        exceedances = sum(
            statistic(_shuffled_index_order(len(rows), block_values, rng))
            + 1e-12
            >= observed_r2
            for _ in range(permutations)
        )
        evaluated = permutations
        p_value = (exceedances + 1) / (permutations + 1)
        mode = "monte_carlo"

    return EnvironmentVectorResult(
        environment_field=environment_field,
        ordination=ordination,
        axis_labels=labels,
        axis_rank=axis_rank,
        site_count=len(rows),
        r_squared=observed_r2,
        direction_coordinates=direction,
        arrow_coordinates=arrow,
        p_value=p_value,
        requested_permutations=permutations,
        permutations_evaluated=evaluated,
        permutation_mode=mode,
        seed=seed,
        environment_values=environment_pairs,
        excluded_sites=excluded_pairs,
        permutation_design=design,
    )


def bray_curtis_pcoa_envfit(
    communities: Mapping[str, Mapping[str, float]],
    site_metadata: Mapping[str, Mapping[str, str]],
    *,
    environment_fields: Sequence[str],
    pcoa: PCoAResult | None = None,
    metric: str = "bray_curtis",
    dimensions: int = 2,
    permutations: int = 999,
    seed: int | None = 0,
    permutation_blocks_by_site: Mapping[str, str] | None = None,
    permutation_block: str | None = None,
    alpha: float = 0.05,
) -> tuple[EnvironmentVectorComparison, ...]:
    """Fit environmental vectors to community PCoA scores with Holm correction."""

    if permutations < 99:
        raise ValueError("envfit permutations must be at least 99")
    if not 0 < alpha <= 1:
        raise ValueError("envfit alpha must be greater than 0 and at most 1")
    normalized_metric = normalize_dissimilarity_metric(metric)
    ordination_name = f"{normalized_metric}_pcoa"
    fields = [str(field).strip() for field in environment_fields]
    if not fields or any(not field for field in fields) or len(set(fields)) != len(fields):
        raise ValueError("envfit environment fields must be non-empty and unique")
    if permutation_blocks_by_site is None:
        if permutation_block is not None:
            raise ValueError(
                "permutation block metadata are required when a block field is set"
            )
    elif not permutation_block:
        raise ValueError(
            "a non-empty permutation block field is required with block metadata"
        )

    ordination = (
        pcoa
        if pcoa is not None
        else community_pcoa(
            communities, metric=normalized_metric, dimensions=dimensions
        )
    )
    axis_count = len(ordination.coordinates[0]) if ordination.coordinates else 0
    if axis_count < 1:
        raise ValueError("PCoA result must contain at least one axis")
    axis_labels = tuple(f"pcoa{index}" for index in range(1, axis_count + 1))
    scores_by_site = dict(zip(ordination.labels, ordination.coordinates))

    comparisons: list[EnvironmentVectorComparison] = []
    for field in fields:
        included_sites: list[str] = []
        included_coords: list[tuple[float, ...]] = []
        included_values: list[float] = []
        excluded: list[tuple[str, str]] = []
        for site in sorted(communities):
            if sum(float(value) for value in communities[site].values()) <= 0:
                excluded.append((site, "empty_community"))
                continue
            if site not in scores_by_site:
                excluded.append((site, "missing_ordination_score"))
                continue
            if site not in site_metadata:
                excluded.append((site, "missing_site_metadata"))
                continue
            raw_value = site_metadata[site].get(field, "")
            if not raw_value:
                excluded.append((site, "missing_environment_value"))
                continue
            try:
                value = float(raw_value)
            except (TypeError, ValueError) as exc:
                raise ValueError(
                    f"site '{site}' has a non-numeric value for '{field}'"
                ) from exc
            if not isfinite(value):
                raise ValueError(
                    f"site '{site}' has a non-finite value for '{field}'"
                )
            included_sites.append(site)
            included_coords.append(scores_by_site[site])
            included_values.append(value)

        blocks: list[str] | None = None
        if permutation_blocks_by_site is not None and included_sites:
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

        environment_pairs = tuple(zip(included_sites, included_values))
        if len(included_sites) < 3:
            comparisons.append(
                EnvironmentVectorComparison(
                    environment_field=field,
                    axis_labels=axis_labels,
                    result=None,
                    permutation_design=None,
                    environment_values=environment_pairs,
                    excluded_sites=tuple(excluded),
                    message=(
                        f"environmental field '{field}' requires at least three "
                        "included sites with finite numeric values"
                    ),
                    p_value_adjusted=None,
                    p_adjust_method="holm",
                    adjustment_family_size=0,
                    alpha=alpha,
                    ordination=ordination_name,
                )
            )
            continue

        try:
            result = fit_environment_vector(
                included_coords,
                included_values,
                environment_field=field,
                sites=included_sites,
                axis_labels=axis_labels,
                ordination=ordination_name,
                permutations=permutations,
                seed=seed,
                blocks=blocks,
                permutation_block=permutation_block,
                excluded_sites=excluded,
            )
        except EnvironmentVectorNotComputableError as exc:
            comparisons.append(
                EnvironmentVectorComparison(
                    environment_field=field,
                    axis_labels=exc.axis_labels,
                    result=None,
                    permutation_design=exc.permutation_design,
                    environment_values=exc.environment_values,
                    excluded_sites=exc.excluded_sites,
                    message=str(exc),
                    p_value_adjusted=None,
                    p_adjust_method="holm",
                    adjustment_family_size=0,
                    alpha=alpha,
                    ordination=ordination_name,
                )
            )
        else:
            comparisons.append(
                EnvironmentVectorComparison(
                    environment_field=field,
                    axis_labels=result.axis_labels,
                    result=result,
                    permutation_design=result.permutation_design,
                    environment_values=result.environment_values,
                    excluded_sites=result.excluded_sites,
                    message="",
                    p_value_adjusted=None,
                    p_adjust_method="holm",
                    adjustment_family_size=0,
                    alpha=alpha,
                    ordination=ordination_name,
                )
            )

    family_size = len(comparisons)
    adjusted_values = holm_adjust(
        [
            comparison.result.p_value if comparison.result is not None else 1.0
            for comparison in comparisons
        ]
    )
    for index, (comparison, adjusted) in enumerate(zip(comparisons, adjusted_values)):
        comparisons[index] = replace(
            comparison,
            p_value_adjusted=(adjusted if comparison.result is not None else None),
            adjustment_family_size=family_size,
        )
    return tuple(comparisons)


def mantel_test(
    matrix_a: Sequence[Sequence[float]],
    matrix_b: Sequence[Sequence[float]],
    *,
    sites: Sequence[str] | None = None,
    matrix_a_name: str = "matrix_a",
    matrix_b_name: str = "matrix_b",
    method: str = "pearson",
    alternative: str = "two_sided",
    permutations: int = 999,
    seed: int | None = 0,
    blocks: Sequence[str] | None = None,
    permutation_block: str | None = None,
) -> MantelResult:
    """Correlate two distance matrices using whole-site permutations."""

    if permutations < 99:
        raise ValueError("Mantel permutations must be at least 99")
    normalized_method = method.lower().replace("-", "_")
    if normalized_method not in {"pearson", "spearman"}:
        raise ValueError("Mantel method must be pearson or spearman")
    normalized_alternative = alternative.lower().replace("-", "_")
    if normalized_alternative not in {"two_sided", "greater", "less"}:
        raise ValueError("Mantel alternative must be two_sided, greater, or less")
    first_distances = _validate_distances(matrix_a)
    second_distances = _validate_distances(matrix_b)
    if len(first_distances) != len(second_distances):
        raise ValueError("Mantel distance matrices must have the same size")
    if len(first_distances) < 3:
        raise ValueError("Mantel tests require at least three sites")
    names = (
        tuple(str(site) for site in sites)
        if sites is not None
        else tuple(str(index + 1) for index in range(len(first_distances)))
    )
    if (
        len(names) != len(first_distances)
        or len(set(names)) != len(names)
        or any(not name for name in names)
    ):
        raise ValueError("Mantel site names must be unique and match the matrices")
    block_values = None if blocks is None else [str(block) for block in blocks]
    design = _matrix_permutation_design(
        len(first_distances),
        block_values,
        block_field=permutation_block,
    )

    first = first_distances
    second = second_distances
    if normalized_method == "spearman":
        first = _rank_distance_matrix(first)
        second = _rank_distance_matrix(second)
    first_values = _upper_triangle(first)
    observed = _pearson_correlation(first_values, _upper_triangle(second))

    def statistic(order: Sequence[int]) -> float:
        return _pearson_correlation(first_values, _upper_triangle(second, order))

    if (
        design.unique_permutations <= permutations + 1
        and design.unique_permutations <= 100_000
    ):
        exceedances = sum(
            _is_extreme(statistic(order), observed, normalized_alternative)
            for order in _permitted_index_orders(len(first_distances), block_values)
        )
        evaluated = design.unique_permutations
        p_value = exceedances / evaluated
        mode = "exact"
    else:
        rng = random.Random(seed)
        exceedances = sum(
            _is_extreme(
                statistic(
                    _shuffled_index_order(len(first_distances), block_values, rng)
                ),
                observed,
                normalized_alternative,
            )
            for _ in range(permutations)
        )
        evaluated = permutations
        p_value = (exceedances + 1) / (permutations + 1)
        mode = "monte_carlo"

    pair_distances = tuple(
        (
            names[first_index],
            names[second_index],
            first_distances[first_index][second_index],
            second_distances[first_index][second_index],
        )
        for first_index in range(len(first_distances) - 1)
        for second_index in range(first_index + 1, len(first_distances))
    )
    return MantelResult(
        matrix_a=matrix_a_name,
        matrix_b=matrix_b_name,
        method=normalized_method,
        alternative=normalized_alternative,
        site_count=len(first_distances),
        statistic=observed,
        p_value=p_value,
        requested_permutations=permutations,
        permutations_evaluated=evaluated,
        permutation_mode=mode,
        seed=seed,
        sites=names,
        pair_distances=pair_distances,
        permutation_design=design,
    )


def bray_curtis_environment_mantel(
    communities: Mapping[str, Mapping[str, float]],
    site_metadata: Mapping[str, Mapping[str, str]],
    *,
    environment_field: str,
    metric: str = "bray_curtis",
    method: str = "pearson",
    alternative: str = "two_sided",
    permutations: int = 999,
    seed: int | None = 0,
    permutation_blocks_by_site: Mapping[str, str] | None = None,
    permutation_block: str | None = None,
) -> MantelResult:
    """Test community-dissimilarity association with one numeric metadata gradient."""

    if not environment_field:
        raise ValueError("environment_field must be non-empty")
    normalized_metric = normalize_dissimilarity_metric(metric)
    included: list[str] = []
    values: dict[str, float] = {}
    excluded: list[tuple[str, str]] = []
    for site in sorted(communities):
        if sum(float(value) for value in communities[site].values()) <= 0:
            excluded.append((site, "empty_community"))
            continue
        if site not in site_metadata:
            excluded.append((site, "missing_site_metadata"))
            continue
        raw_value = site_metadata[site].get(environment_field, "")
        if not raw_value:
            excluded.append((site, "missing_environment_value"))
            continue
        try:
            value = float(raw_value)
        except (TypeError, ValueError) as exc:
            raise ValueError(
                f"site '{site}' has a non-numeric value for '{environment_field}'"
            ) from exc
        if not isfinite(value):
            raise ValueError(
                f"site '{site}' has a non-finite value for '{environment_field}'"
            )
        included.append(site)
        values[site] = value
    if len(included) < 3:
        raise ValueError(
            f"Mantel field '{environment_field}' requires at least three "
            "non-empty sites with numeric metadata"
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
            for site in included
            if site not in permutation_blocks_by_site
            or not str(permutation_blocks_by_site[site])
        ]
        if missing:
            raise ValueError(
                "missing permutation block value for included site(s): "
                + ", ".join(missing)
            )
        blocks = [str(permutation_blocks_by_site[site]) for site in included]

    community_distances = [[0.0 for _ in included] for _ in included]
    environment_distances = [[0.0 for _ in included] for _ in included]
    for first in range(len(included) - 1):
        for second in range(first + 1, len(included)):
            first_site = included[first]
            second_site = included[second]
            community_distance = community_dissimilarity(
                communities[first_site],
                communities[second_site],
                metric=normalized_metric,
            )
            environment_distance = abs(values[first_site] - values[second_site])
            community_distances[first][second] = community_distances[second][first] = (
                community_distance
            )
            environment_distances[first][second] = environment_distances[second][
                first
            ] = environment_distance

    result = mantel_test(
        community_distances,
        environment_distances,
        sites=included,
        matrix_a_name=normalized_metric,
        matrix_b_name=f"absolute_difference:{environment_field}",
        method=method,
        alternative=alternative,
        permutations=permutations,
        seed=seed,
        blocks=blocks,
        permutation_block=permutation_block,
    )
    return replace(
        result,
        environment_field=environment_field,
        environment_metric="absolute_difference",
        environment_values=tuple((site, values[site]) for site in included),
        excluded_sites=tuple(excluded),
    )
