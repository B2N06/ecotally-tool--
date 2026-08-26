"""Auditable distance-matrix associations for community ecology."""

from __future__ import annotations

import random
from dataclasses import dataclass, replace
from itertools import permutations as ordered_permutations
from math import factorial, isfinite, sqrt
from typing import Iterator, Mapping, Sequence

from .beta import compare_communities
from .ordination import _validate_distances


@dataclass(frozen=True)
class MatrixPermutationDesign:
    """Row/column permutation design for a distance-matrix test."""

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
            "permutation block values must be non-empty and match the matrices"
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
            "restricted Mantel permutations require at least one block with "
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
    method: str = "pearson",
    alternative: str = "two_sided",
    permutations: int = 999,
    seed: int | None = 0,
    permutation_blocks_by_site: Mapping[str, str] | None = None,
    permutation_block: str | None = None,
) -> MantelResult:
    """Test Bray-Curtis association with one numeric metadata gradient."""

    if not environment_field:
        raise ValueError("environment_field must be non-empty")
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
            community_distance = compare_communities(
                communities[first_site], communities[second_site]
            ).bray_curtis_dissimilarity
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
        matrix_a_name="bray_curtis",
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
