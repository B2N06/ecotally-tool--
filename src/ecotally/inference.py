"""Small, reproducible randomization tests for ecological comparisons."""

from __future__ import annotations

import random
from collections import Counter
from dataclasses import dataclass, replace
from itertools import combinations
from math import factorial, isfinite, sqrt
from statistics import median
from typing import Callable, Iterator, Mapping, Sequence

from .beta import community_dissimilarity, normalize_dissimilarity_metric
from .ordination import (
    _distance_eigensystem_with_correction,
    normalize_pcoa_correction,
)


def _permdisp_coordinate_space(correction: str) -> str:
    if correction == "lingoes":
        return "lingoes_corrected_pcoa_axes"
    if correction == "cailliez":
        return "cailliez_corrected_pcoa_axes"
    return "positive_pcoa_axes"


class PermdispNotComputableError(ValueError):
    """Raised when a valid design has no usable dispersion variation."""

    def __init__(
        self,
        message: str,
        *,
        permutation_design: PermutationDesign | None = None,
    ) -> None:
        super().__init__(message)
        self.permutation_design = permutation_design


@dataclass(frozen=True)
class PermutationDesign:
    """Auditable label-permutation design shared by multivariate tests."""

    scheme: str
    block_field: str
    block_count: int
    exchangeable_block_count: int
    unique_labelings: int
    block_group_counts: tuple[tuple[str, tuple[tuple[str, int], ...]], ...]

    def summary_dict(self) -> dict[str, object]:
        return {
            "permutation_scheme": self.scheme,
            "permutation_block": self.block_field,
            "permutation_block_count": self.block_count,
            "exchangeable_block_count": self.exchangeable_block_count,
            "unique_labelings": self.unique_labelings,
        }

    def block_rows(self, *, group_by: str) -> list[dict[str, object]]:
        if self.scheme != "within_blocks":
            return []
        return [
            {
                "permutation_block": self.block_field,
                "block": block,
                "site_count": sum(count for _, count in group_counts),
                "exchangeable": len(group_counts) > 1,
                "group_by": group_by,
                "group_counts": ";".join(
                    f"{group}:{count}" for group, count in group_counts
                ),
            }
            for block, group_counts in self.block_group_counts
        ]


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
        difference = sum(permuted_second) / len(permuted_second) - sum(
            permuted_first
        ) / len(permuted_first)
        if abs(difference) + 1e-12 >= abs(observed):
            exceedances += 1
    # Percentile bootstrap 95% CI for mean(group_b) - mean(group_a) using an
    # independent seeded RNG so permutation p-values remain unchanged.
    ci_rng = random.Random(0 if seed is None else seed + 104729)
    boot_diffs: list[float] = []
    boot_replicates = max(200, min(permutations, 1999))
    n_first = len(first_values)
    n_second = len(second_values)
    for _ in range(boot_replicates):
        sample_a = ci_rng.choices(first_values, k=n_first)
        sample_b = ci_rng.choices(second_values, k=n_second)
        boot_diffs.append(sum(sample_b) / n_second - sum(sample_a) / n_first)
    boot_diffs.sort()
    lo_pos = 0.025 * (boot_replicates - 1)
    hi_pos = 0.975 * (boot_replicates - 1)
    lo_idx = int(lo_pos)
    hi_idx = int(hi_pos)
    ci_lower = boot_diffs[lo_idx] * (1.0 - (lo_pos - lo_idx)) + boot_diffs[
        min(lo_idx + 1, boot_replicates - 1)
    ] * (lo_pos - lo_idx)
    ci_upper = boot_diffs[hi_idx] * (1.0 - (hi_pos - hi_idx)) + boot_diffs[
        min(hi_idx + 1, boot_replicates - 1)
    ] * (hi_pos - hi_idx)

    return {
        "metric": metric,
        "group_a": first,
        "group_b": second,
        "mean_a": first_mean,
        "mean_b": second_mean,
        "difference_b_minus_a": observed,
        "ci_level": 0.95,
        "ci_lower": ci_lower,
        "ci_upper": ci_upper,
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
    permutation_design: PermutationDesign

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
            **self.permutation_design.summary_dict(),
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

    def permutation_block_rows(self) -> list[dict[str, object]]:
        return self.permutation_design.block_rows(group_by=self.group_by)


@dataclass(frozen=True)
class PairwisePermanovaComparison:
    """One pairwise PERMANOVA result with family-wise error correction."""

    group_by: str
    group_a: str
    group_b: str
    site_count_a: int
    site_count_b: int
    result: PermanovaResult | None
    message: str
    p_value_adjusted: float | None
    p_adjust_method: str
    adjustment_family_size: int
    alpha: float
    metric: str = "bray_curtis"

    @property
    def status(self) -> str:
        return "ok" if self.result is not None else "not_computable"

    def to_dict(self) -> dict[str, object]:
        row: dict[str, object] = {
            "group_by": self.group_by,
            "metric": self.metric,
            "group_a": self.group_a,
            "group_b": self.group_b,
            "comparison": f"{self.group_a} vs {self.group_b}",
            "site_count": self.site_count_a + self.site_count_b,
            "site_count_a": self.site_count_a,
            "site_count_b": self.site_count_b,
            "degrees_of_freedom_between": "",
            "degrees_of_freedom_within": "",
            "sum_squares_between": "",
            "sum_squares_within": "",
            "sum_squares_total": "",
            "pseudo_f": "",
            "r_squared": "",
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
            "excluded_site_count": "",
            "permutation_scheme": "",
            "permutation_block": "",
            "permutation_block_count": "",
            "exchangeable_block_count": "",
            "unique_labelings": "",
            "status": self.status,
            "message": self.message,
        }
        if self.result is None:
            return row
        result = self.result
        if self.p_value_adjusted is None:
            raise RuntimeError("pairwise PERMANOVA adjustment is not finalized")
        adjusted = float(self.p_value_adjusted)
        row.update(
            {
                "site_count": result.site_count,
                "degrees_of_freedom_between": result.degrees_of_freedom_between,
                "degrees_of_freedom_within": result.degrees_of_freedom_within,
                "sum_squares_between": result.sum_squares_between,
                "sum_squares_within": result.sum_squares_within,
                "sum_squares_total": result.sum_squares_total,
                "pseudo_f": result.pseudo_f,
                "r_squared": result.r_squared,
                "p_value_raw": result.p_value,
                "p_value_adjusted": adjusted,
                "significant_raw": result.p_value <= self.alpha,
                "significant_adjusted": adjusted <= self.alpha,
                "requested_permutations": result.requested_permutations,
                "permutations_evaluated": result.permutations_evaluated,
                "permutation_mode": result.permutation_mode,
                "seed": result.seed,
                "excluded_site_count": result.excluded_site_count,
                **result.permutation_design.summary_dict(),
            }
        )
        return row

    def permutation_block_rows(self) -> list[dict[str, object]]:
        if self.result is None:
            return []
        return [
            {
                "group_a": self.group_a,
                "group_b": self.group_b,
                "comparison": f"{self.group_a} vs {self.group_b}",
                **row,
            }
            for row in self.result.permutation_block_rows()
        ]


def holm_adjust(p_values: Sequence[float]) -> list[float]:
    """Adjust p-values with Holm's step-down family-wise error procedure."""

    values = [float(value) for value in p_values]
    if any(not isfinite(value) or value < 0 or value > 1 for value in values):
        raise ValueError("p-values must be finite and between zero and one")
    adjusted = [0.0] * len(values)
    running_maximum = 0.0
    for rank, (original_index, p_value) in enumerate(
        sorted(enumerate(values), key=lambda item: (item[1], item[0]))
    ):
        candidate = (len(values) - rank) * p_value
        running_maximum = max(running_maximum, candidate)
        adjusted[original_index] = min(1.0, running_maximum)
    return adjusted


def bh_adjust(p_values: Sequence[float]) -> list[float]:
    """Adjust p-values with Benjamini-Hochberg false discovery rate control."""

    values = [float(value) for value in p_values]
    if any(not isfinite(value) or value < 0 or value > 1 for value in values):
        raise ValueError("p-values must be finite and between zero and one")
    count = len(values)
    if count == 0:
        return []
    ordered = sorted(enumerate(values), key=lambda item: (item[1], item[0]))
    adjusted = [0.0] * count
    running_minimum = 1.0
    for reverse_rank in range(count - 1, -1, -1):
        original_index, p_value = ordered[reverse_rank]
        candidate = (count / (reverse_rank + 1)) * p_value
        running_minimum = min(running_minimum, candidate)
        adjusted[original_index] = min(1.0, running_minimum)
    return adjusted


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
    permutation_design: PermutationDesign
    correction: str = "none"
    correction_constant: float = 0.0

    def to_dict(self) -> dict[str, object]:
        return {
            "group_by": self.group_by,
            "metric": self.metric,
            "center": self.center,
            "coordinate_space": self.coordinate_space,
            "correction": self.correction,
            "correction_constant": self.correction_constant,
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
            **self.permutation_design.summary_dict(),
        }

    def group_rows(self) -> list[dict[str, object]]:
        suffix = "median" if self.center == "median" else "centroid"
        return [
            {
                "group_by": self.group_by,
                "group": group,
                "site_count": size,
                f"mean_distance_to_{suffix}": mean_distance,
                f"median_distance_to_{suffix}": median_distance,
                f"sd_distance_to_{suffix}": standard_deviation,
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
        suffix = "median" if self.center == "median" else "centroid"
        return [
            {
                "site": site,
                "group_by": self.group_by,
                "group": group,
                f"distance_to_{suffix}": distance,
            }
            for site, group, distance in self.site_distances
        ]

    def permutation_block_rows(self) -> list[dict[str, object]]:
        return self.permutation_design.block_rows(group_by=self.group_by)


@dataclass(frozen=True)
class PairwisePermdispComparison:
    """One pairwise PERMDISP diagnostic with family-wise error correction."""

    group_by: str
    group_a: str
    group_b: str
    site_count_a: int
    site_count_b: int
    result: PermdispResult | None
    permutation_design: PermutationDesign | None
    message: str
    p_value_adjusted: float | None
    p_adjust_method: str
    adjustment_family_size: int
    alpha: float
    center: str = "centroid"
    metric: str = "bray_curtis"
    correction: str = "none"

    @property
    def status(self) -> str:
        return "ok" if self.result is not None else "not_computable"

    @property
    def comparison(self) -> str:
        return f"{self.group_a} vs {self.group_b}"

    def to_dict(self) -> dict[str, object]:
        row: dict[str, object] = {
            "group_by": self.group_by,
            "metric": self.metric,
            "center": self.center,
            "coordinate_space": _permdisp_coordinate_space(self.correction),
            "correction": self.correction,
            "correction_constant": (
                self.result.correction_constant if self.result is not None else ""
            ),
            "group_a": self.group_a,
            "group_b": self.group_b,
            "comparison": self.comparison,
            "site_count": self.site_count_a + self.site_count_b,
            "site_count_a": self.site_count_a,
            "site_count_b": self.site_count_b,
            "degrees_of_freedom_between": "",
            "degrees_of_freedom_within": "",
            "sum_squares_between": "",
            "sum_squares_within": "",
            "sum_squares_total": "",
            "f_value": "",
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
            "excluded_site_count": "",
            "negative_eigenvalue_ratio": "",
            "permutation_scheme": "",
            "permutation_block": "",
            "permutation_block_count": "",
            "exchangeable_block_count": "",
            "unique_labelings": "",
            "status": self.status,
            "message": self.message,
        }
        if self.permutation_design is not None:
            row.update(self.permutation_design.summary_dict())
        if self.result is None:
            return row
        result = self.result
        if self.p_value_adjusted is None:
            raise RuntimeError("pairwise PERMDISP adjustment is not finalized")
        adjusted = float(self.p_value_adjusted)
        row.update(
            {
                "site_count": result.site_count,
                "degrees_of_freedom_between": result.degrees_of_freedom_between,
                "degrees_of_freedom_within": result.degrees_of_freedom_within,
                "sum_squares_between": result.sum_squares_between,
                "sum_squares_within": result.sum_squares_within,
                "sum_squares_total": result.sum_squares_total,
                "f_value": result.f_value,
                "p_value_raw": result.p_value,
                "p_value_adjusted": adjusted,
                "significant_raw": result.p_value <= self.alpha,
                "significant_adjusted": adjusted <= self.alpha,
                "requested_permutations": result.requested_permutations,
                "permutations_evaluated": result.permutations_evaluated,
                "permutation_mode": result.permutation_mode,
                "seed": result.seed,
                "excluded_site_count": result.excluded_site_count,
                "negative_eigenvalue_ratio": result.negative_eigenvalue_ratio,
            }
        )
        return row

    def _augment_rows(self, rows: list[dict[str, object]]) -> list[dict[str, object]]:
        return [
            {
                "group_a": self.group_a,
                "group_b": self.group_b,
                "comparison": self.comparison,
                **row,
            }
            for row in rows
        ]

    def group_rows(self) -> list[dict[str, object]]:
        return self._augment_rows(self.result.group_rows()) if self.result else []

    def site_rows(self) -> list[dict[str, object]]:
        return self._augment_rows(self.result.site_rows()) if self.result else []

    def permutation_block_rows(self) -> list[dict[str, object]]:
        if self.permutation_design is None:
            return []
        return self._augment_rows(
            self.permutation_design.block_rows(group_by=self.group_by)
        )


def _permanova_components_from_squared(
    squared_distances: Sequence[Sequence[float]],
    total: float,
    labels: Sequence[str],
) -> tuple[float, float, float, float]:
    size = len(labels)
    grouped: dict[str, list[int]] = {}
    for index, label in enumerate(labels):
        grouped.setdefault(label, []).append(index)
    within = 0.0
    for indices in grouped.values():
        count = len(indices)
        group_sum = 0.0
        for offset in range(count - 1):
            row = squared_distances[indices[offset]]
            for second in indices[offset + 1 :]:
                group_sum += row[second]
        within += group_sum / count
    between = total - within
    tolerance = max(total, 1e-300) * 1e-12
    if abs(between) <= tolerance:
        between = 0.0
    if within <= tolerance:
        pseudo_f = float("inf") if between > tolerance else 0.0
    else:
        pseudo_f = (between / (len(grouped) - 1)) / (within / (size - len(grouped)))
    return total, within, between, pseudo_f


def _permanova_components(
    distances: Sequence[Sequence[float]],
    labels: Sequence[str],
) -> tuple[float, float, float, float]:
    size = len(labels)
    squared_distances = [[value * value for value in row] for row in distances]
    total = (
        sum(
            squared_distances[first][second]
            for first in range(size - 1)
            for second in range(first + 1, size)
        )
        / size
    )
    return _permanova_components_from_squared(squared_distances, total, labels)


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


def _block_indices(blocks: Sequence[str]) -> tuple[tuple[str, tuple[int, ...]], ...]:
    indices: dict[str, list[int]] = {}
    for index, block in enumerate(blocks):
        indices.setdefault(block, []).append(index)
    return tuple((block, tuple(indices[block])) for block in sorted(indices))


def _build_permutation_design(
    labels: Sequence[str],
    blocks: Sequence[str] | None,
    *,
    block_field: str | None,
) -> PermutationDesign:
    if blocks is None:
        if block_field is not None:
            raise ValueError(
                "permutation block values are required when a block field is set"
            )
        counts = tuple(sorted(Counter(labels).items()))
        unique_count = _unique_labeling_count(labels)
        return PermutationDesign(
            scheme="unrestricted",
            block_field="",
            block_count=1,
            exchangeable_block_count=1 if unique_count > 1 else 0,
            unique_labelings=unique_count,
            block_group_counts=(("all_sites", counts),),
        )

    if not block_field:
        raise ValueError(
            "a non-empty permutation block field is required with block values"
        )
    block_values = [str(block) for block in blocks]
    if len(block_values) != len(labels) or any(not block for block in block_values):
        raise ValueError(
            "permutation block values must be non-empty and match the labels"
        )

    summaries: list[tuple[str, tuple[tuple[str, int], ...]]] = []
    unique_count = 1
    exchangeable_count = 0
    for block, indices in _block_indices(block_values):
        block_labels = [labels[index] for index in indices]
        group_counts = tuple(sorted(Counter(block_labels).items()))
        summaries.append((block, group_counts))
        block_unique_count = _unique_labeling_count(block_labels)
        unique_count *= block_unique_count
        if block_unique_count > 1:
            exchangeable_count += 1
    if unique_count < 2:
        raise ValueError(
            "restricted permutations require at least one block containing "
            "more than one group"
        )
    return PermutationDesign(
        scheme="within_blocks",
        block_field=block_field,
        block_count=len(summaries),
        exchangeable_block_count=exchangeable_count,
        unique_labelings=unique_count,
        block_group_counts=tuple(summaries),
    )


def _permitted_labelings(
    labels: Sequence[str],
    blocks: Sequence[str] | None,
) -> Iterator[tuple[str, ...]]:
    if blocks is None:
        yield from _unique_labelings(labels)
        return

    partitions = _block_indices(blocks)
    result = list(labels)

    def visit(partition: int) -> Iterator[tuple[str, ...]]:
        if partition == len(partitions):
            yield tuple(result)
            return
        _, indices = partitions[partition]
        block_labels = [labels[index] for index in indices]
        for labeling in _unique_labelings(block_labels):
            for index, label in zip(indices, labeling):
                result[index] = label
            yield from visit(partition + 1)

    yield from visit(0)


def _shuffled_labeling(
    labels: Sequence[str],
    blocks: Sequence[str] | None,
    rng: random.Random,
) -> list[str]:
    permuted = list(labels)
    if blocks is None:
        rng.shuffle(permuted)
        return permuted
    for _, indices in _block_indices(blocks):
        block_labels = [labels[index] for index in indices]
        rng.shuffle(block_labels)
        for index, label in zip(indices, block_labels):
            permuted[index] = label
    return permuted


def _permutation_p_value(
    statistic: Callable[[Sequence[str]], float],
    labels: Sequence[str],
    blocks: Sequence[str] | None,
    *,
    observed: float,
    permutations: int,
    seed: int | None,
    design: PermutationDesign,
) -> tuple[float, int, str]:
    if (
        design.unique_labelings <= permutations + 1
        and design.unique_labelings <= 100_000
    ):
        exceedances = sum(
            statistic(labeling) + 1e-12 >= observed
            for labeling in _permitted_labelings(labels, blocks)
        )
        return (
            exceedances / design.unique_labelings,
            design.unique_labelings,
            "exact",
        )

    rng = random.Random(seed)
    exceedances = sum(
        statistic(_shuffled_labeling(labels, blocks, rng)) + 1e-12 >= observed
        for _ in range(permutations)
    )
    return (exceedances + 1) / (permutations + 1), permutations, "monte_carlo"


def _blocks_for_sites(
    sites: Sequence[str],
    blocks_by_site: Mapping[str, str] | None,
    *,
    block_field: str | None,
) -> list[str] | None:
    if blocks_by_site is None:
        if block_field is not None:
            raise ValueError(
                "permutation block metadata are required when a block field is set"
            )
        return None
    if not block_field:
        raise ValueError(
            "a non-empty permutation block field is required with block metadata"
        )
    missing = [
        site
        for site in sites
        if site not in blocks_by_site or not str(blocks_by_site[site])
    ]
    if missing:
        raise ValueError(
            "missing permutation block value for included site(s): "
            + ", ".join(missing)
        )
    return [str(blocks_by_site[site]) for site in sites]


def _positive_pcoa_scores(
    eigenvalues: Sequence[float],
    eigenvectors: Sequence[Sequence[float]],
    site_count: int,
) -> list[list[float]]:
    axes = [index for index, value in enumerate(eigenvalues) if value > 0]
    scales = [sqrt(eigenvalues[axis]) for axis in axes]
    return [
        [
            eigenvectors[site][axis] * scale
            for axis, scale in zip(axes, scales)
        ]
        for site in range(site_count)
    ]


def _spatial_median(points: Sequence[Sequence[float]]) -> list[float]:
    """Compute the Euclidean spatial (L1) median via Vardi-Zhang Weiszfeld iteration."""

    count = len(points)
    dimensions = len(points[0]) if points else 0
    if count == 0 or dimensions == 0:
        return []
    if count == 1:
        return list(points[0])
    mean = [
        sum(point[axis] for point in points) / count
        for axis in range(dimensions)
    ]
    if count == 2:
        return mean

    scale = max(
        sqrt(sum((point[axis] - mean[axis]) ** 2 for axis in range(dimensions)))
        for point in points
    )
    if scale == 0.0:
        return mean
    coincidence_tolerance = scale * 1e-12
    step_tolerance = scale * 1e-12
    estimate = list(mean)

    # Check if any data point itself satisfies the exact subgradient optimality
    # condition (common for odd-sized collinear groups or obtuse configurations).
    if count <= 32:
        for candidate in points:
            coincident = 0
            residual = [0.0] * dimensions
            for other in points:
                distance = sqrt(
                    sum(
                        (other[axis] - candidate[axis]) ** 2
                        for axis in range(dimensions)
                    )
                )
                if distance <= coincidence_tolerance:
                    coincident += 1
                    continue
                inv_distance = 1.0 / distance
                for axis in range(dimensions):
                    residual[axis] += (other[axis] - candidate[axis]) * inv_distance
            if sqrt(sum(value * value for value in residual)) < coincident - 1e-12:
                return list(candidate)

    for _ in range(500):
        weights_sum = 0.0
        weighted = [0.0] * dimensions
        residual = [0.0] * dimensions
        coincident = 0
        for point in points:
            distance = sqrt(
                sum((point[axis] - estimate[axis]) ** 2 for axis in range(dimensions))
            )
            if distance <= coincidence_tolerance:
                coincident += 1
                continue
            inv_distance = 1.0 / distance
            weights_sum += inv_distance
            for axis in range(dimensions):
                weighted[axis] += point[axis] * inv_distance
                residual[axis] += (point[axis] - estimate[axis]) * inv_distance
        if weights_sum == 0.0:
            return estimate
        weiszfeld = [value / weights_sum for value in weighted]
        if coincident == 0:
            candidate = weiszfeld
        else:
            residual_norm = sqrt(sum(value * value for value in residual))
            if residual_norm <= coincident + 1e-12:
                return estimate
            gamma = min(1.0, coincident / residual_norm)
            candidate = [
                (1.0 - gamma) * weiszfeld[axis] + gamma * estimate[axis]
                for axis in range(dimensions)
            ]
        step = sqrt(
            sum((candidate[axis] - estimate[axis]) ** 2 for axis in range(dimensions))
        )
        estimate = candidate
        if step <= step_tolerance:
            break
    return estimate


def _distances_to_centers_from_scores(
    scores: Sequence[Sequence[float]],
    labels: Sequence[str],
    *,
    center: str = "centroid",
) -> list[float]:
    """Return Euclidean distances to group centroids or spatial medians."""

    axis_count = len(scores[0]) if scores else 0
    indices_by_group: dict[str, list[int]] = {}
    for index, label in enumerate(labels):
        indices_by_group.setdefault(label, []).append(index)
    if center == "median":
        centers = {
            group: _spatial_median([scores[index] for index in indices])
            for group, indices in indices_by_group.items()
        }
    else:
        centers = {
            group: [
                sum(scores[index][axis] for index in indices) / len(indices)
                for axis in range(axis_count)
            ]
            for group, indices in indices_by_group.items()
        }
    distances: list[float] = []
    for site, label in enumerate(labels):
        point = scores[site]
        group_center = centers[label]
        squared_distance = 0.0
        for axis in range(axis_count):
            residual = point[axis] - group_center[axis]
            squared_distance += residual * residual
        distances.append(sqrt(squared_distance))
    return distances


def _distances_to_centroids(
    eigenvalues: Sequence[float],
    eigenvectors: Sequence[Sequence[float]],
    labels: Sequence[str],
) -> list[float]:
    """Return Euclidean distances to centroids on positive PCoA axes."""

    scores = _positive_pcoa_scores(eigenvalues, eigenvectors, len(labels))
    return _distances_to_centers_from_scores(scores, labels, center="centroid")


def _dispersion_components_from_scores(
    scores: Sequence[Sequence[float]],
    labels: Sequence[str],
    *,
    center: str = "centroid",
) -> tuple[float, float, float, float, list[float]]:
    distances = _distances_to_centers_from_scores(scores, labels, center=center)
    group_totals: dict[str, float] = {}
    group_counts: dict[str, int] = {}
    for distance, label in zip(distances, labels):
        group_totals[label] = group_totals.get(label, 0.0) + distance
        group_counts[label] = group_counts.get(label, 0) + 1
    group_means = {
        group: group_totals[group] / count for group, count in group_counts.items()
    }
    grand_mean = sum(distances) / len(distances)
    between = sum(
        count * (group_means[group] - grand_mean) ** 2
        for group, count in group_counts.items()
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
        f_value = (between / (len(group_counts) - 1)) / (
            within / (len(labels) - len(group_counts))
        )
    return total, within, between, f_value, distances


def _dispersion_components(
    eigenvalues: Sequence[float],
    eigenvectors: Sequence[Sequence[float]],
    labels: Sequence[str],
    *,
    center: str = "centroid",
) -> tuple[float, float, float, float, list[float]]:
    scores = _positive_pcoa_scores(eigenvalues, eigenvectors, len(labels))
    return _dispersion_components_from_scores(scores, labels, center=center)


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
    correction: str = "none",
    excluded_site_count: int = 0,
    blocks: Sequence[str] | None = None,
    permutation_block: str | None = None,
) -> PermdispResult:
    """Test homogeneity of group dispersions in principal-coordinate space."""

    if permutations < 99:
        raise ValueError("PERMDISP permutations must be at least 99")
    normalized_center = center.lower().strip()
    if normalized_center not in {"centroid", "median"}:
        raise ValueError("PERMDISP center must be 'centroid' or 'median'")
    normalized_correction = normalize_pcoa_correction(correction)
    if not group_by:
        raise ValueError("PERMDISP group_by must be non-empty")
    matrix, eigenvalues, eigenvectors, normalized_correction, correction_constant = (
        _distance_eigensystem_with_correction(
            distances, correction=normalized_correction
        )
    )
    names = (
        tuple(str(site) for site in sites)
        if sites is not None
        else tuple(str(index + 1) for index in range(len(matrix)))
    )
    label_values = [str(label) for label in labels]
    if len(label_values) != len(matrix) or any(not label for label in label_values):
        raise ValueError("PERMDISP labels must be non-empty and match the matrix")
    if (
        len(names) != len(matrix)
        or len(set(names)) != len(names)
        or any(not name for name in names)
    ):
        raise ValueError("PERMDISP site names must be unique and match the matrix")
    counts = Counter(label_values)
    if len(counts) < 2:
        raise ValueError("PERMDISP requires at least two non-empty groups")
    if any(count < 2 for count in counts.values()):
        raise ValueError("PERMDISP requires at least two sites per group")
    if len(label_values) <= len(counts):
        raise ValueError("PERMDISP has no residual degrees of freedom")
    block_values = None if blocks is None else [str(block) for block in blocks]
    permutation_design = _build_permutation_design(
        label_values,
        block_values,
        block_field=permutation_block,
    )

    scores = _positive_pcoa_scores(eigenvalues, eigenvectors, len(label_values))
    total, within, between, observed, site_values = _dispersion_components_from_scores(
        scores, label_values, center=normalized_center
    )
    distance_scale = max((abs(value) for value in site_values), default=0.0)
    distance_spread = max(site_values) - min(site_values)
    center_label = "spatial-median" if normalized_center == "median" else "centroid"
    if distance_spread <= max(distance_scale, 1e-300) * 1e-10:
        raise PermdispNotComputableError(
            f"PERMDISP is undefined because all {center_label} distances are identical",
            permutation_design=permutation_design,
        )
    if not isfinite(observed):
        raise PermdispNotComputableError(
            "PERMDISP is undefined because within-group distance variation is zero",
            permutation_design=permutation_design,
        )

    p_value, evaluated, mode = _permutation_p_value(
        lambda labeling: _dispersion_components_from_scores(
            scores,
            labeling,
            center=normalized_center,
        )[3],
        label_values,
        block_values,
        observed=observed,
        permutations=permutations,
        seed=seed,
        design=permutation_design,
    )

    group_summaries = []
    for group in sorted(counts):
        values = [
            value for value, label in zip(site_values, label_values) if label == group
        ]
        mean_value = sum(values) / len(values)
        standard_deviation = sqrt(
            sum((value - mean_value) ** 2 for value in values) / (len(values) - 1)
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
    negative_ratio = largest_negative / largest_positive if largest_positive else 0.0
    return PermdispResult(
        group_by=group_by,
        metric=metric,
        center=normalized_center,
        coordinate_space=_permdisp_coordinate_space(normalized_correction),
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
        site_distances=tuple(zip(names, label_values, site_values)),
        permutation_design=permutation_design,
        correction=normalized_correction,
        correction_constant=correction_constant,
    )


def bray_curtis_permdisp(
    communities: Mapping[str, Mapping[str, float]],
    group_by_site: Mapping[str, str],
    *,
    group_by: str,
    permutations: int = 999,
    seed: int | None = 0,
    center: str = "centroid",
    metric: str = "bray_curtis",
    correction: str = "none",
    permutation_blocks_by_site: Mapping[str, str] | None = None,
    permutation_block: str | None = None,
) -> PermdispResult:
    """Run centroid or spatial-median PERMDISP on community dissimilarities."""

    normalized_metric = normalize_dissimilarity_metric(metric)
    included = [
        site
        for site in sorted(communities)
        if site in group_by_site
        and group_by_site[site]
        and sum(float(value) for value in communities[site].values()) > 0
    ]
    labels = [group_by_site[site] for site in included]
    blocks = _blocks_for_sites(
        included,
        permutation_blocks_by_site,
        block_field=permutation_block,
    )
    distances = [[0.0 for _ in included] for _ in included]
    for first in range(len(included) - 1):
        for second in range(first + 1, len(included)):
            value = community_dissimilarity(
                communities[included[first]],
                communities[included[second]],
                metric=normalized_metric,
            )
            distances[first][second] = distances[second][first] = value
    return one_way_permdisp(
        distances,
        labels,
        group_by=group_by,
        sites=included,
        metric=normalized_metric,
        permutations=permutations,
        seed=seed,
        center=center,
        correction=correction,
        excluded_site_count=len(communities) - len(included),
        blocks=blocks,
        permutation_block=permutation_block,
    )


def pairwise_bray_curtis_permdisp(
    communities: Mapping[str, Mapping[str, float]],
    group_by_site: Mapping[str, str],
    *,
    group_by: str,
    permutations: int = 999,
    seed: int | None = 0,
    center: str = "centroid",
    metric: str = "bray_curtis",
    correction: str = "none",
    permutation_blocks_by_site: Mapping[str, str] | None = None,
    permutation_block: str | None = None,
    alpha: float = 0.05,
) -> tuple[PairwisePermdispComparison, ...]:
    """Run pairwise PERMDISP diagnostics with conservative Holm correction."""

    if permutations < 99:
        raise ValueError("pairwise PERMDISP permutations must be at least 99")
    normalized_center = center.lower().strip()
    if normalized_center not in {"centroid", "median"}:
        raise ValueError("pairwise PERMDISP center must be 'centroid' or 'median'")
    normalized_metric = normalize_dissimilarity_metric(metric)
    normalized_correction = normalize_pcoa_correction(correction)
    if not group_by:
        raise ValueError("pairwise PERMDISP group_by must be non-empty")
    if not 0 < alpha <= 1:
        raise ValueError("pairwise PERMDISP alpha must be greater than 0 and at most 1")
    usable_sites = [
        site
        for site in sorted(communities)
        if site in group_by_site
        and group_by_site[site]
        and sum(float(value) for value in communities[site].values()) > 0
    ]
    groups = sorted({str(group_by_site[site]) for site in usable_sites})
    if len(groups) < 2:
        raise ValueError("pairwise PERMDISP requires at least two non-empty groups")
    _blocks_for_sites(
        usable_sites,
        permutation_blocks_by_site,
        block_field=permutation_block,
    )

    comparisons: list[PairwisePermdispComparison] = []
    for group_a, group_b in combinations(groups, 2):
        pair = {group_a, group_b}
        pair_communities = {
            site: community
            for site, community in communities.items()
            if str(group_by_site.get(site, "")) in pair
        }
        pair_groups = {
            site: str(group_by_site[site])
            for site in pair_communities
            if site in group_by_site
        }
        counts = Counter(
            pair_groups[site]
            for site, community in pair_communities.items()
            if site in pair_groups
            and sum(float(value) for value in community.values()) > 0
        )
        try:
            result = bray_curtis_permdisp(
                pair_communities,
                pair_groups,
                group_by=group_by,
                permutations=permutations,
                seed=seed,
                center=normalized_center,
                metric=normalized_metric,
                correction=normalized_correction,
                permutation_blocks_by_site=permutation_blocks_by_site,
                permutation_block=permutation_block,
            )
        except PermdispNotComputableError as exc:
            result = None
            design = exc.permutation_design
            message = str(exc)
        except ValueError as exc:
            result = None
            design = None
            message = str(exc)
        else:
            design = result.permutation_design
            message = ""
        comparisons.append(
            PairwisePermdispComparison(
                group_by=group_by,
                group_a=group_a,
                group_b=group_b,
                site_count_a=counts.get(group_a, 0),
                site_count_b=counts.get(group_b, 0),
                result=result,
                permutation_design=design,
                message=message,
                p_value_adjusted=None,
                p_adjust_method="holm",
                adjustment_family_size=0,
                alpha=alpha,
                center=normalized_center,
                metric=normalized_metric,
                correction=normalized_correction,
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


def one_way_permanova(
    communities: Mapping[str, Mapping[str, float]],
    group_by_site: Mapping[str, str],
    *,
    group_by: str,
    permutations: int = 999,
    seed: int | None = 0,
    metric: str = "bray_curtis",
    permutation_blocks_by_site: Mapping[str, str] | None = None,
    permutation_block: str | None = None,
) -> PermanovaResult:
    """Test one categorical factor against community dissimilarities."""

    if permutations < 99:
        raise ValueError("PERMANOVA permutations must be at least 99")
    normalized_metric = normalize_dissimilarity_metric(metric)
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
    blocks = _blocks_for_sites(
        included,
        permutation_blocks_by_site,
        block_field=permutation_block,
    )
    permutation_design = _build_permutation_design(
        labels,
        blocks,
        block_field=permutation_block,
    )

    distances = [[0.0 for _ in included] for _ in included]
    for first in range(len(included) - 1):
        for second in range(first + 1, len(included)):
            value = community_dissimilarity(
                communities[included[first]],
                communities[included[second]],
                metric=normalized_metric,
            )
            distances[first][second] = distances[second][first] = value

    squared_distances = [[value * value for value in row] for row in distances]
    total_ss = (
        sum(
            squared_distances[first][second]
            for first in range(len(included) - 1)
            for second in range(first + 1, len(included))
        )
        / len(included)
    )
    total, within, between, observed = _permanova_components_from_squared(
        squared_distances, total_ss, labels
    )
    if total == 0:
        raise ValueError("PERMANOVA is undefined because all communities are identical")
    if not isfinite(observed):
        raise ValueError(
            "PERMANOVA is undefined because within-group variation is zero"
        )

    p_value, evaluated, mode = _permutation_p_value(
        lambda labeling: _permanova_components_from_squared(
            squared_distances, total_ss, labeling
        )[3],
        labels,
        blocks,
        observed=observed,
        permutations=permutations,
        seed=seed,
        design=permutation_design,
    )

    return PermanovaResult(
        group_by=group_by,
        metric=normalized_metric,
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
        permutation_design=permutation_design,
    )


def pairwise_bray_curtis_permanova(
    communities: Mapping[str, Mapping[str, float]],
    group_by_site: Mapping[str, str],
    *,
    group_by: str,
    permutations: int = 999,
    seed: int | None = 0,
    metric: str = "bray_curtis",
    permutation_blocks_by_site: Mapping[str, str] | None = None,
    permutation_block: str | None = None,
    alpha: float = 0.05,
) -> tuple[PairwisePermanovaComparison, ...]:
    """Run all pairwise group PERMANOVAs and apply Holm correction."""

    if permutations < 99:
        raise ValueError("pairwise PERMANOVA permutations must be at least 99")
    normalized_metric = normalize_dissimilarity_metric(metric)
    if not group_by:
        raise ValueError("pairwise PERMANOVA group_by must be non-empty")
    if not 0 < alpha <= 1:
        raise ValueError(
            "pairwise PERMANOVA alpha must be greater than 0 and at most 1"
        )
    usable_sites = [
        site
        for site in sorted(communities)
        if site in group_by_site
        and group_by_site[site]
        and sum(float(value) for value in communities[site].values()) > 0
    ]
    groups = sorted({str(group_by_site[site]) for site in usable_sites})
    if len(groups) < 2:
        raise ValueError("pairwise PERMANOVA requires at least two non-empty groups")
    _blocks_for_sites(
        usable_sites,
        permutation_blocks_by_site,
        block_field=permutation_block,
    )

    comparisons: list[PairwisePermanovaComparison] = []
    for group_a, group_b in combinations(groups, 2):
        pair = {group_a, group_b}
        pair_communities = {
            site: community
            for site, community in communities.items()
            if str(group_by_site.get(site, "")) in pair
        }
        pair_groups = {
            site: str(group_by_site[site])
            for site in pair_communities
            if site in group_by_site
        }
        counts = Counter(
            pair_groups[site]
            for site, community in pair_communities.items()
            if site in pair_groups
            and sum(float(value) for value in community.values()) > 0
        )
        try:
            result = one_way_permanova(
                pair_communities,
                pair_groups,
                group_by=group_by,
                permutations=permutations,
                seed=seed,
                metric=normalized_metric,
                permutation_blocks_by_site=permutation_blocks_by_site,
                permutation_block=permutation_block,
            )
        except ValueError as exc:
            result = None
            message = str(exc)
        else:
            message = ""
        comparisons.append(
            PairwisePermanovaComparison(
                group_by=group_by,
                group_a=group_a,
                group_b=group_b,
                site_count_a=counts.get(group_a, 0),
                site_count_b=counts.get(group_b, 0),
                result=result,
                message=message,
                p_value_adjusted=None,
                p_adjust_method="holm",
                adjustment_family_size=0,
                alpha=alpha,
                metric=normalized_metric,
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
