"""Dependency-light principal coordinates analysis for ecological distances."""

from __future__ import annotations

from dataclasses import dataclass
from math import copysign, isfinite, sqrt
from typing import Mapping, Sequence

from .beta import community_dissimilarity, normalize_dissimilarity_metric

SUPPORTED_PCOA_CORRECTIONS = ("none", "lingoes", "cailliez")


def normalize_pcoa_correction(correction: str) -> str:
    """Validate and normalize a PCoA negative-eigenvalue correction name."""

    normalized = correction.lower().strip().replace("-", "_")
    if normalized not in SUPPORTED_PCOA_CORRECTIONS:
        raise ValueError("PCoA correction must be none, lingoes, or cailliez")
    return normalized


@dataclass(frozen=True)
class PCoAResult:
    """Principal coordinates and eigenvalue diagnostics."""

    labels: tuple[str, ...]
    eigenvalues: tuple[float, ...]
    proportions_explained: tuple[float, ...]
    coordinates: tuple[tuple[float, ...], ...]
    requested_dimensions: int
    negative_eigenvalue_ratio: float
    correction: str = "none"
    correction_constant: float = 0.0

    @property
    def positive_axis_count(self) -> int:
        return sum(value > 0 for value in self.eigenvalues)

    @property
    def negative_axis_count(self) -> int:
        return sum(value < 0 for value in self.eigenvalues)

    def coordinate_rows(self) -> list[dict[str, object]]:
        rows: list[dict[str, object]] = []
        for label, values in zip(self.labels, self.coordinates):
            row: dict[str, object] = {"site": label}
            row.update(
                {
                    f"pcoa{index}": value
                    for index, value in enumerate(values, start=1)
                }
            )
            rows.append(row)
        return rows

    def axis_rows(self) -> list[dict[str, object]]:
        cumulative = 0.0
        rows: list[dict[str, object]] = []
        for index, (eigenvalue, proportion) in enumerate(
            zip(self.eigenvalues, self.proportions_explained),
            start=1,
        ):
            if eigenvalue > 0:
                cumulative += proportion
                status = "positive"
            elif eigenvalue < 0:
                status = "negative"
            else:
                status = "zero"
            rows.append(
                {
                    "axis": index,
                    "eigenvalue": eigenvalue,
                    "proportion_explained": proportion,
                    "cumulative_proportion": cumulative,
                    "status": status,
                }
            )
        return rows

    def diagnostic_row(self, *, metric: str) -> dict[str, object]:
        return {
            "metric": metric,
            "correction": self.correction,
            "correction_constant": self.correction_constant,
            "site_count": len(self.labels),
            "requested_dimensions": self.requested_dimensions,
            "positive_axis_count": self.positive_axis_count,
            "negative_axis_count": self.negative_axis_count,
            "negative_eigenvalue_ratio": self.negative_eigenvalue_ratio,
            "substantial_negative_eigenvalues": (
                self.negative_eigenvalue_ratio > 0.01
            ),
        }


def _validate_distances(
    distances: Sequence[Sequence[float]],
) -> list[list[float]]:
    matrix = [[float(value) for value in row] for row in distances]
    size = len(matrix)
    if size < 2 or any(len(row) != size for row in matrix):
        raise ValueError("distance matrix must be square with at least two sites")
    for first in range(size):
        for second in range(size):
            value = matrix[first][second]
            if not isfinite(value) or value < 0:
                raise ValueError("distances must be finite and non-negative")
            if first == second and abs(value) > 1e-12:
                raise ValueError("distance matrix diagonal must be zero")
            if abs(value - matrix[second][first]) > 1e-10:
                raise ValueError("distance matrix must be symmetric")
            if first != second:
                average = (value + matrix[second][first]) / 2
                matrix[first][second] = matrix[second][first] = average
    return matrix


def _double_center_matrix(values: Sequence[Sequence[float]]) -> list[list[float]]:
    size = len(values)
    row_means = [sum(row) / size for row in values]
    grand_mean = sum(row_means) / size
    return [
        [
            -0.5
            * (
                values[first][second]
                - row_means[first]
                - row_means[second]
                + grand_mean
            )
            for second in range(size)
        ]
        for first in range(size)
    ]


def _double_center(distances: Sequence[Sequence[float]]) -> list[list[float]]:
    squared = [[value * value for value in row] for row in distances]
    return _double_center_matrix(squared)


def _jacobi_eigh(
    matrix: Sequence[Sequence[float]],
    *,
    relative_tolerance: float = 1e-13,
) -> tuple[list[float], list[list[float]]]:
    """Return eigenvalues/eigenvectors of a real symmetric matrix."""

    values = [list(row) for row in matrix]
    size = len(values)
    vectors = [
        [1.0 if row == column else 0.0 for column in range(size)]
        for row in range(size)
    ]
    scale = max(abs(value) for row in values for value in row)
    threshold = relative_tolerance * scale
    max_sweeps = max(30, size * 8)

    for _ in range(max_sweeps):
        largest = 0.0
        for first in range(size - 1):
            for second in range(first + 1, size):
                cross = values[first][second]
                largest = max(largest, abs(cross))
                if abs(cross) <= threshold:
                    continue
                difference = values[second][second] - values[first][first]
                if difference == 0:
                    tangent = 1.0
                else:
                    ratio = difference / (2 * cross)
                    tangent = copysign(1.0, ratio) / (
                        abs(ratio) + sqrt(1 + ratio * ratio)
                    )
                cosine = 1 / sqrt(1 + tangent * tangent)
                sine = tangent * cosine
                first_diagonal = values[first][first]
                second_diagonal = values[second][second]

                for index in range(size):
                    if index in (first, second):
                        continue
                    first_value = values[index][first]
                    second_value = values[index][second]
                    rotated_first = cosine * first_value - sine * second_value
                    rotated_second = sine * first_value + cosine * second_value
                    values[index][first] = values[first][index] = rotated_first
                    values[index][second] = values[second][index] = rotated_second

                values[first][first] = (
                    cosine * cosine * first_diagonal
                    - 2 * sine * cosine * cross
                    + sine * sine * second_diagonal
                )
                values[second][second] = (
                    sine * sine * first_diagonal
                    + 2 * sine * cosine * cross
                    + cosine * cosine * second_diagonal
                )
                values[first][second] = values[second][first] = 0.0

                for index in range(size):
                    first_vector = vectors[index][first]
                    second_vector = vectors[index][second]
                    vectors[index][first] = (
                        cosine * first_vector - sine * second_vector
                    )
                    vectors[index][second] = (
                        sine * first_vector + cosine * second_vector
                    )
        if largest <= threshold:
            break
    else:
        raise RuntimeError("PCoA eigendecomposition did not converge")

    eigenvalues = [values[index][index] for index in range(size)]
    order = sorted(range(size), key=lambda index: (-eigenvalues[index], index))
    ordered_values = [eigenvalues[index] for index in order]
    ordered_vectors = [
        [vectors[row][index] for index in order] for row in range(size)
    ]
    return ordered_values, ordered_vectors


def _clean_eigenvalues(eigenvalues: Sequence[float]) -> list[float]:
    scale = max((abs(value) for value in eigenvalues), default=0.0)
    numerical_tolerance = scale * 1e-11
    return [
        0.0 if abs(value) <= numerical_tolerance else value
        for value in eigenvalues
    ]


def _cailliez_constant(
    distances: Sequence[Sequence[float]],
    b2: Sequence[Sequence[float]],
    min_eigenvalue: float,
) -> float:
    """Compute the Cailliez (1983) additive constant c2 making D + c2 Euclidean."""

    size = len(distances)
    b1 = _double_center_matrix(distances)
    inv_n = 1.0 / size

    def has_negative_eigenvalue(constant: float) -> bool:
        half_c2 = 0.5 * constant * constant
        two_c = 2.0 * constant
        candidate = [
            [
                b2[first][second]
                + two_c * b1[first][second]
                + half_c2 * ((1.0 if first == second else 0.0) - inv_n)
                for second in range(size)
            ]
            for first in range(size)
        ]
        eigs, _ = _jacobi_eigh(candidate)
        scale = max((abs(v) for v in eigs), default=1.0)
        return min(eigs) < -1e-12 * max(scale, 1e-30)

    low = 0.0
    max_dist = max(max(row) for row in distances)
    high = max(2.0 * sqrt(max(-min_eigenvalue, 0.0)), max_dist, 1e-12)
    while has_negative_eigenvalue(high):
        low = high
        high *= 2.0

    for _ in range(60):
        mid = 0.5 * (low + high)
        if has_negative_eigenvalue(mid):
            low = mid
        else:
            high = mid
    return high


def _distance_eigensystem_with_correction(
    distances: Sequence[Sequence[float]],
    *,
    correction: str = "none",
) -> tuple[list[list[float]], list[float], list[list[float]], str, float]:
    """Validate distances and return eigensystem with optional Lingoes/Cailliez fix."""

    normalized = normalize_pcoa_correction(correction)
    matrix = _validate_distances(distances)
    b2 = _double_center(matrix)
    eigenvalues, eigenvectors = _jacobi_eigh(b2)
    cleaned = _clean_eigenvalues(eigenvalues)
    smallest = min(cleaned)
    if normalized == "none" or smallest >= 0.0:
        return matrix, cleaned, eigenvectors, normalized, 0.0

    size = len(matrix)
    if normalized == "lingoes":
        constant = -smallest
        adjusted = [
            [
                0.0
                if first == second
                else sqrt(matrix[first][second] ** 2 + 2.0 * constant)
                for second in range(size)
            ]
            for first in range(size)
        ]
    else:
        constant = _cailliez_constant(matrix, b2, smallest)
        adjusted = [
            [
                0.0 if first == second else matrix[first][second] + constant
                for second in range(size)
            ]
            for first in range(size)
        ]

    corrected_eigs, corrected_vecs = _jacobi_eigh(_double_center(adjusted))
    corrected_cleaned = _clean_eigenvalues(corrected_eigs)
    corrected_cleaned = [0.0 if v < 0.0 and abs(v) <= max(corrected_cleaned, default=1.0) * 1e-9 else v for v in corrected_cleaned]
    return adjusted, corrected_cleaned, corrected_vecs, normalized, constant


def _distance_eigensystem(
    distances: Sequence[Sequence[float]],
    *,
    correction: str = "none",
) -> tuple[list[list[float]], list[float], list[list[float]]]:
    """Validate a distance matrix and return its cleaned PCoA eigensystem."""

    matrix, cleaned, eigenvectors, _corr, _const = _distance_eigensystem_with_correction(
        distances, correction=correction
    )
    return matrix, cleaned, eigenvectors


def principal_coordinates(
    distances: Sequence[Sequence[float]],
    *,
    labels: Sequence[str] | None = None,
    dimensions: int = 2,
    correction: str = "none",
) -> PCoAResult:
    """Perform classical PCoA on a symmetric distance matrix."""

    if dimensions < 1:
        raise ValueError("PCoA dimensions must be at least 1")
    matrix, cleaned, eigenvectors, normalized_correction, constant = (
        _distance_eigensystem_with_correction(distances, correction=correction)
    )
    size = len(matrix)
    maximum_dimensions = max(2, size - 1)
    if dimensions > maximum_dimensions:
        raise ValueError(
            "PCoA dimensions cannot exceed "
            f"{maximum_dimensions} for {size} sites"
        )
    names = (
        tuple(labels)
        if labels is not None
        else tuple(str(index + 1) for index in range(size))
    )
    if len(names) != size or len(set(names)) != size or any(not name for name in names):
        raise ValueError("PCoA labels must be unique, non-empty, and match the matrix")

    positive_total = sum(value for value in cleaned if value > 0)
    proportions = [
        value / positive_total if value > 0 and positive_total else 0.0
        for value in cleaned
    ]
    positive_indices = [
        index for index, value in enumerate(cleaned) if value > 0
    ]
    used_indices = positive_indices[: min(dimensions, len(positive_indices))]
    coordinate_rows: list[tuple[float, ...]] = []
    for site_index in range(size):
        coordinates = [
            eigenvectors[site_index][axis] * sqrt(cleaned[axis])
            for axis in used_indices
        ]
        coordinates.extend(0.0 for _ in range(dimensions - len(coordinates)))
        coordinate_rows.append(tuple(coordinates))

    # Eigenvector signs are arbitrary. Orient each exported axis so the first
    # largest-magnitude score is positive, making repeated runs byte-stable.
    mutable_coordinates = [list(row) for row in coordinate_rows]
    for axis in range(dimensions):
        largest_magnitude = max(
            abs(mutable_coordinates[site_index][axis])
            for site_index in range(size)
        )
        pivot = next(
            site_index
            for site_index in range(size)
            if abs(mutable_coordinates[site_index][axis])
            >= largest_magnitude * (1 - 1e-12)
        )
        if mutable_coordinates[pivot][axis] < 0:
            for site_index in range(size):
                mutable_coordinates[site_index][axis] *= -1

    largest_positive = max((value for value in cleaned if value > 0), default=0.0)
    largest_negative = max((-value for value in cleaned if value < 0), default=0.0)
    negative_ratio = (
        largest_negative / largest_positive if largest_positive else 0.0
    )
    return PCoAResult(
        labels=names,
        eigenvalues=tuple(cleaned),
        proportions_explained=tuple(proportions),
        coordinates=tuple(tuple(row) for row in mutable_coordinates),
        requested_dimensions=dimensions,
        negative_eigenvalue_ratio=negative_ratio,
        correction=normalized_correction,
        correction_constant=constant,
    )


def community_pcoa(
    communities: Mapping[str, Mapping[str, float]],
    *,
    metric: str = "bray_curtis",
    dimensions: int = 2,
    correction: str = "none",
) -> PCoAResult:
    """Run PCoA on pairwise dissimilarities among non-empty sites."""

    normalized_metric = normalize_dissimilarity_metric(metric)
    usable = {
        site: community
        for site, community in communities.items()
        if sum(float(value) for value in community.values()) > 0
    }
    labels = sorted(usable)
    if len(labels) < 2:
        raise ValueError("PCoA requires at least two non-empty sites")
    distances = [[0.0 for _ in labels] for _ in labels]
    for first in range(len(labels) - 1):
        for second in range(first + 1, len(labels)):
            value = community_dissimilarity(
                usable[labels[first]],
                usable[labels[second]],
                metric=normalized_metric,
            )
            distances[first][second] = distances[second][first] = value
    return principal_coordinates(
        distances,
        labels=labels,
        dimensions=dimensions,
        correction=correction,
    )


def bray_curtis_pcoa(
    communities: Mapping[str, Mapping[str, float]],
    *,
    dimensions: int = 2,
    correction: str = "none",
) -> PCoAResult:
    """Run PCoA on Bray-Curtis dissimilarities among non-empty sites."""

    return community_pcoa(
        communities,
        metric="bray_curtis",
        dimensions=dimensions,
        correction=correction,
    )
