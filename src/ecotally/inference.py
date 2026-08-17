"""Small, reproducible randomization tests for ecological comparisons."""

from __future__ import annotations

import random
from collections import Counter
from dataclasses import dataclass
from math import factorial, isfinite, sqrt
from statistics import median
from typing import Iterator, Mapping, Sequence

from .beta import compare_communities
from .ordination import _distance_eigensystem


def permutation_group_difference(
    values_by_site: Mapping[str, float],
    group_by_site: Mapping[str, str],
    *,
    metric: str,
    permutations: int = 999,
    seed: int | None = 0,
) -> dict[str, str | float | int]:
    """Compare means of exactly two groups using a two-sided label permutation."""

    if permutations < 10:
        raise ValueError("permutations must be at least 10")
    records = [
        (site, float(value), group_by_site[site])
        for site, value in values_by_site.items()
        if site in group_by_site and group_by_site[site]
    ]
    if any(not isfinite(value) for _, value, _ in records):
        raise ValueError("group comparison values must be finite")
    groups = sorted({group for _, _, group in records})
    if len(groups) != 2:
        raise ValueError("group comparison requires exactly two non-empty groups")
    first, second = groups
    first_values = [value for _, value, group in records if group == first]
    second_values = [value for _, value, group in records if group == second]
    if not first_values or not second_values:
        raise ValueError("both groups must contain at least one site")
    first_mean = sum(first_values) / len(first_values)
    second_mean = sum(second_values) / len(second_values)
    observed = second_mean - first_mean

    values = [value for _, value, _ in records]
    first_size = len(first_values)
    rng = random.Random(seed)
    exceedances = 0
    for _ in range(permutations):
        shuffled = values.copy()
        rng.shuffle(shuffled)
        permuted_first = shuffled[:first_size]
        permuted_second = shuffled[first_size:]
        difference = (
            sum(permuted_second) / len(permuted_second)
            - sum(permuted_first) / len(permuted_first)
        )
        if abs(difference) + 1e-12 >= abs(observed):
            exceedances += 1
    return {
        "metric": metric,
        "group_a": first,
        "group_b": second,
        "mean_a": first_mean,
        "mean_b": second_mean,
        "difference_b_minus_a": observed,
        "p_value": (exceedances + 1) / (permutations + 1),
        "permutations": permutations,
    }


@dataclass(frozen=True)
class PermanovaResult:
    """One-factor PERMANOVA result using a fixed distance matrix."""

    group_by: str
    metric: str
    site_count: int
    group_count: int
    degrees_of_freedom_between: int
    degrees_of_freedom_within: int
    sum_squares_between: float
    sum_squares_within: float
    sum_squares_total: float
    pseudo_f: float
    r_squared: float
    p_value: float
    requested_permutations: int
    permutations_evaluated: int
    permutation_mode: str
    seed: int | None
    excluded_site_count: int
    group_sizes: tuple[tuple[str, int], ...]

    def to_dict(self) -> dict[str, object]:
        return {
            "group_by": self.group_by,
            "metric": self.metric,
            "site_count": self.site_count,
            "group_count": self.group_count,
            "degrees_of_freedom_between": self.degrees_of_freedom_between,
            "degrees_of_freedom_within": self.degrees_of_freedom_within,
            "sum_squares_between": self.sum_squares_between,
            "sum_squares_within": self.sum_squares_within,
            "sum_squares_total": self.sum_squares_total,
            "pseudo_f": self.pseudo_f,
            "r_squared": self.r_squared,
            "p_value": self.p_value,
            "requested_permutations": self.requested_permutations,
            "permutations_evaluated": self.permutations_evaluated,
            "permutation_mode": self.permutation_mode,
            "seed": self.seed,
            "excluded_site_count": self.excluded_site_count,
            "group_sizes": ";".join(
                f"{group}:{size}" for group, size in self.group_sizes
            ),
        }

    def group_rows(self) -> list[dict[str, object]]:
        return [
            {
                "group_by": self.group_by,
                "group": group,
                "site_count": size,
            }
            for group, size in self.group_sizes
        ]


@dataclass(frozen=True)
class PermdispResult:
    """Centroid-based homogeneity test for multivariate group dispersion."""

    group_by: str
    metric: str
    center: str
    coordinate_space: str
    site_count: int
    group_count: int
    degrees_of_freedom_between: int
    degrees_of_freedom_within: int
    sum_squares_between: float
    sum_squares_within: float
    sum_squares_total: float
    f_value: float
    p_value: float
    requested_permutations: int
    permutations_evaluated: int
    permutation_mode: str
    seed: int | None
    excluded_site_count: int
    negative_eigenvalue_ratio: float
    group_summaries: tuple[tuple[str, int, float, float, float], ...]
    site_distances: tuple[tuple[str, str, float], ...]

    def to_dict(self) -> dict[str, object]:
        return {
            "group_by": self.group_by,
            "metric": self.metric,
            "center": self.center,
            "coordinate_space": self.coordinate_space,
            "site_count": self.site_count,
            "group_count": self.group_count,
            "degrees_of_freedom_between": self.degrees_of_freedom_between,
            "degrees_of_freedom_within": self.degrees_of_freedom_within,
            "sum_squares_between": self.sum_squares_between,
            "sum_squares_within": self.sum_squares_within,
            "sum_squares_total": self.sum_squares_total,
            "f_value": self.f_value,
            "p_value": self.p_value,
            "requested_permutations": self.requested_permutations,
            "permutations_evaluated": self.permutations_evaluated,
            "permutation_mode": self.permutation_mode,
            "seed": self.seed,
            "excluded_site_count": self.excluded_site_count,
            "negative_eigenvalue_ratio": self.negative_eigenvalue_ratio,
        }

    def group_rows(self) -> list[dict[str, object]]:
        return [
            {
                "group_by": self.group_by,
                "group": group,
                "site_count": size,
                "mean_distance_to_centroid": mean_distance,
                "median_distance_to_centroid": median_distance,
                "sd_distance_to_centroid": standard_deviation,
            }
            for (
                group,
                size,
                mean_distance,
                median_distance,
                standard_deviation,
            ) in self.group_summaries
        ]

    def site_rows(self) -> list[dict[str, object]]:
        return [
            {
                "site": site,
                "group_by": self.group_by,
                "group": group,
                "distance_to_centroid": distance,
            }
            for site, group, distance in self.site_distances
        ]


def _permanova_components(
    distances: Sequence[Sequence[float]],
    labels: Sequence[str],
) -> tuple[float, float, float, float]:
    size = len(labels)
    groups = sorted(set(labels))
    total = sum(
        distances[first][second] ** 2
        for first in range(size - 1)
        for second in range(first + 1, size)
    ) / size
    within = 0.0
    for group in groups:
        indices = [index for index, label in enumerate(labels) if label == group]
        within += sum(
            distances[first][second] ** 2
            for offset, first in enumerate(indices[:-1])
            for second in indices[offset + 1 :]
        ) / len(indices)
    between = total - within
    tolerance = max(total, 1e-300) * 1e-12
    if abs(between) <= tolerance:
        between = 0.0
    if within <= tolerance:
        pseudo_f = float("inf") if between > tolerance else 0.0
    else:
        pseudo_f = (between / (len(groups) - 1)) / (
            within / (size - len(groups))
        )
    return total, within, between, pseudo_f


def _unique_labelings(labels: Sequence[str]) -> Iterator[tuple[str, ...]]:
    counts = Counter(labels)
    ordered = sorted(counts)
    result = [""] * len(labels)

    def visit(position: int) -> Iterator[tuple[str, ...]]:
        if position == len(result):
            yield tuple(result)
            return
        for label in ordered:
            if counts[label] == 0:
                continue
            counts[label] -= 1
            result[position] = label
            yield from visit(position + 1)
            counts[label] += 1

    yield from visit(0)


def _unique_labeling_count(labels: Sequence[str]) -> int:
    counts = Counter(labels)
    result = factorial(len(labels))
    for count in counts.values():
        result //= factorial(count)
    return result


def _distances_to_centroids(
    eigenvalues: Sequence[float],
    eigenvectors: Sequence[Sequence[float]],
    labels: Sequence[str],
) -> list[float]:
    """Return Euclidean distances to centroids on positive PCoA axes."""

    axes = [index for index, value in enumerate(eigenvalues) if value > 0]
    scores = [
        [
            eigenvectors[site][axis] * sqrt(eigenvalues[axis])
            for axis in axes
        ]
        for site in range(len(labels))
    ]
    groups = sorted(set(labels))
    indices_by_group = {
        group: [index for index, label in enumerate(labels) if label == group]
        for group in groups
    }
    centroids = {
        group: [
            sum(scores[index][axis] for index in indices) / len(indices)
            for axis in range(len(axes))
        ]
        for group, indices in indices_by_group.items()
    }
    distances: list[float] = []
    for site, label in enumerate(labels):
        squared_distance = 0.0
        for score_axis in range(len(axes)):
            residual = scores[site][score_axis] - centroids[label][score_axis]
            squared_distance += residual * residual
        distances.append(sqrt(squared_distance))
    return distances


def _dispersion_components(
    eigenvalues: Sequence[float],
    eigenvectors: Sequence[Sequence[float]],
    labels: Sequence[str],
) -> tuple[float, float, float, float, list[float]]:
    distances = _distances_to_centroids(
        eigenvalues,
        eigenvectors,
        labels,
    )
    groups = sorted(set(labels))
    group_means = {
        group: sum(
            distance
            for distance, label in zip(distances, labels)
            if label == group
        )
        / labels.count(group)
        for group in groups
    }
    grand_mean = sum(distances) / len(distances)
    between = sum(
        labels.count(group) * (group_means[group] - grand_mean) ** 2
        for group in groups
    )
    within = sum(
        (distance - group_means[label]) ** 2
        for distance, label in zip(distances, labels)
    )
    total = between + within
    tolerance = max(total, 1e-300) * 1e-12
    if abs(between) <= tolerance:
        between = 0.0
    if within <= tolerance:
        f_value = float("inf") if between > tolerance else 0.0
    else:
        f_value = (between / (len(groups) - 1)) / (
            within / (len(labels) - len(groups))
        )
    return total, within, between, f_value, distances


def one_way_permdisp(
    distances: Sequence[Sequence[float]],
    labels: Sequence[str],
    *,
    group_by: str,
    sites: Sequence[str] | None = None,
    metric: str = "distance",
    permutations: int = 999,
    seed: int | None = 0,
    center: str = "centroid",
    excluded_site_count: int = 0,
) -> PermdispResult:
    """Test homogeneity of group dispersions in principal-coordinate space."""

    if permutations < 99:
        raise ValueError("PERMDISP permutations must be at least 99")
    if center != "centroid":
        raise ValueError("PERMDISP currently supports center='centroid' only")
    if not group_by:
        raise ValueError("PERMDISP group_by must be non-empty")
    matrix, eigenvalues, eigenvectors = _distance_eigensystem(distances)
    names = (
        tuple(str(site) for site in sites)
        if sites is not None
        else tuple(str(index + 1) for index in range(len(matrix)))
    )
    label_values = [str(label) for label in labels]
    if len(label_values) != len(matrix) or any(not label for label in label_values):
        raise ValueError("PERMDISP labels must be non-empty and match the matrix")
    if len(names) != len(matrix) or len(set(names)) != len(names) or any(
        not name for name in names
    ):
        raise ValueError("PERMDISP site names must be unique and match the matrix")
    counts = Counter(label_values)
    if len(counts) < 2:
        raise ValueError("PERMDISP requires at least two non-empty groups")
    if any(count < 2 for count in counts.values()):
        raise ValueError("PERMDISP requires at least two sites per group")
    if len(label_values) <= len(counts):
        raise ValueError("PERMDISP has no residual degrees of freedom")

    total, within, between, observed, site_values = (
        _dispersion_components(eigenvalues, eigenvectors, label_values)
    )
    distance_scale = max((abs(value) for value in site_values), default=0.0)
    distance_spread = max(site_values) - min(site_values)
    if distance_spread <= max(distance_scale, 1e-300) * 1e-10:
        raise ValueError(
            "PERMDISP is undefined because all centroid distances are identical"
        )
    if not isfinite(observed):
        raise ValueError(
            "PERMDISP is undefined because within-group distance variation is zero"
        )

    unique_count = _unique_labeling_count(label_values)
    if unique_count <= permutations + 1 and unique_count <= 100_000:
        evaluated = unique_count
        exceedances = sum(
            _dispersion_components(eigenvalues, eigenvectors, labeling)[3]
            + 1e-12
            >= observed
            for labeling in _unique_labelings(label_values)
        )
        p_value = exceedances / evaluated
        mode = "exact"
    else:
        rng = random.Random(seed)
        exceedances = 0
        for _ in range(permutations):
            permuted = label_values.copy()
            rng.shuffle(permuted)
            statistic = _dispersion_components(
                eigenvalues,
                eigenvectors,
                permuted,
            )[3]
            if statistic + 1e-12 >= observed:
                exceedances += 1
        evaluated = permutations
        p_value = (exceedances + 1) / (permutations + 1)
        mode = "monte_carlo"

    group_summaries = []
    for group in sorted(counts):
        values = [
            value
            for value, label in zip(site_values, label_values)
            if label == group
        ]
        mean_value = sum(values) / len(values)
        standard_deviation = sqrt(
            sum((value - mean_value) ** 2 for value in values)
            / (len(values) - 1)
        )
        group_summaries.append(
            (
                group,
                len(values),
                mean_value,
                median(values),
                standard_deviation,
            )
        )

    largest_positive = max(
        (value for value in eigenvalues if value > 0),
        default=0.0,
    )
    largest_negative = max(
        (-value for value in eigenvalues if value < 0),
        default=0.0,
    )
    negative_ratio = (
        largest_negative / largest_positive if largest_positive else 0.0
    )
    return PermdispResult(
        group_by=group_by,
        metric=metric,
        center=center,
        coordinate_space="positive_pcoa_axes",
        site_count=len(matrix),
        group_count=len(counts),
        degrees_of_freedom_between=len(counts) - 1,
        degrees_of_freedom_within=len(matrix) - len(counts),
        sum_squares_between=between,
        sum_squares_within=within,
        sum_squares_total=total,
        f_value=observed,
        p_value=p_value,
        requested_permutations=permutations,
        permutations_evaluated=evaluated,
        permutation_mode=mode,
        seed=seed,
        excluded_site_count=excluded_site_count,
        negative_eigenvalue_ratio=negative_ratio,
        group_summaries=tuple(group_summaries),
        site_distances=tuple(
            zip(names, label_values, site_values)
        ),
    )


def bray_curtis_permdisp(
    communities: Mapping[str, Mapping[str, float]],
    group_by_site: Mapping[str, str],
    *,
    group_by: str,
    permutations: int = 999,
    seed: int | None = 0,
) -> PermdispResult:
    """Run centroid-based PERMDISP on Bray-Curtis dissimilarities."""

    included = [
        site
        for site in sorted(communities)
        if site in group_by_site
        and group_by_site[site]
        and sum(float(value) for value in communities[site].values()) > 0
    ]
    labels = [group_by_site[site] for site in included]
    distances = [[0.0 for _ in included] for _ in included]
    for first in range(len(included) - 1):
        for second in range(first + 1, len(included)):
            value = compare_communities(
                communities[included[first]],
                communities[included[second]],
            ).bray_curtis_dissimilarity
            distances[first][second] = distances[second][first] = value
    return one_way_permdisp(
        distances,
        labels,
        group_by=group_by,
        sites=included,
        metric="bray_curtis",
        permutations=permutations,
        seed=seed,
        excluded_site_count=len(communities) - len(included),
    )


def one_way_permanova(
    communities: Mapping[str, Mapping[str, float]],
    group_by_site: Mapping[str, str],
    *,
    group_by: str,
    permutations: int = 999,
    seed: int | None = 0,
) -> PermanovaResult:
    """Test one categorical factor against Bray-Curtis dissimilarities."""

    if permutations < 99:
        raise ValueError("PERMANOVA permutations must be at least 99")
    included = [
        site
        for site in sorted(communities)
        if site in group_by_site
        and group_by_site[site]
        and sum(float(value) for value in communities[site].values()) > 0
    ]
    labels = [group_by_site[site] for site in included]
    counts = Counter(labels)
    if len(counts) < 2:
        raise ValueError("PERMANOVA requires at least two non-empty groups")
    if any(count < 2 for count in counts.values()):
        raise ValueError("PERMANOVA requires at least two non-empty sites per group")
    if len(included) <= len(counts):
        raise ValueError("PERMANOVA has no residual degrees of freedom")

    distances = [[0.0 for _ in included] for _ in included]
    for first in range(len(included) - 1):
        for second in range(first + 1, len(included)):
            value = compare_communities(
                communities[included[first]],
                communities[included[second]],
            ).bray_curtis_dissimilarity
            distances[first][second] = distances[second][first] = value

    total, within, between, observed = _permanova_components(distances, labels)
    if total == 0:
        raise ValueError("PERMANOVA is undefined because all communities are identical")
    if not isfinite(observed):
        raise ValueError(
            "PERMANOVA is undefined because within-group variation is zero"
        )

    unique_count = _unique_labeling_count(labels)
    if unique_count <= permutations + 1 and unique_count <= 100_000:
        evaluated = unique_count
        exceedances = sum(
            _permanova_components(distances, labeling)[3] + 1e-12 >= observed
            for labeling in _unique_labelings(labels)
        )
        p_value = exceedances / evaluated
        mode = "exact"
    else:
        rng = random.Random(seed)
        exceedances = 0
        for _ in range(permutations):
            permuted = labels.copy()
            rng.shuffle(permuted)
            statistic = _permanova_components(distances, permuted)[3]
            if statistic + 1e-12 >= observed:
                exceedances += 1
        evaluated = permutations
        p_value = (exceedances + 1) / (permutations + 1)
        mode = "monte_carlo"

    return PermanovaResult(
        group_by=group_by,
        metric="bray_curtis",
        site_count=len(included),
        group_count=len(counts),
        degrees_of_freedom_between=len(counts) - 1,
        degrees_of_freedom_within=len(included) - len(counts),
        sum_squares_between=between,
        sum_squares_within=within,
        sum_squares_total=total,
        pseudo_f=observed,
        r_squared=between / total,
        p_value=p_value,
        requested_permutations=permutations,
        permutations_evaluated=evaluated,
        permutation_mode=mode,
        seed=seed,
        excluded_site_count=len(communities) - len(included),
        group_sizes=tuple(sorted(counts.items())),
    )
