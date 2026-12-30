"""Local and species contributions to beta diversity."""

from __future__ import annotations

import random
from math import isfinite, sqrt
from typing import Mapping


def beta_contributions(
    communities: Mapping[str, Mapping[str, float]],
) -> dict[str, list[dict[str, str | float]]]:
    """Partition Hellinger variance into LCBD and SCBD contributions."""

    non_empty: dict[str, dict[str, float]] = {}
    for site, community in communities.items():
        cleaned: dict[str, float] = {}
        for species, abundance in community.items():
            value = float(abundance)
            if value < 0 or not isfinite(value):
                raise ValueError("abundances must be finite and non-negative")
            cleaned[species] = value
        if sum(cleaned.values()) > 0:
            non_empty[site] = cleaned
    if not non_empty:
        raise ValueError("at least one non-empty site is required")

    sites = sorted(non_empty)
    species = sorted(
        {
            name
            for community in non_empty.values()
            for name, abundance in community.items()
            if abundance > 0
        }
    )
    matrix: list[list[float]] = []
    for site in sites:
        total = sum(non_empty[site].values())
        matrix.append(
            [sqrt(non_empty[site].get(name, 0.0) / total) for name in species]
        )
    column_means = [
        sum(row[index] for row in matrix) / len(matrix)
        for index in range(len(species))
    ]
    squared = [
        [
            (row[index] - column_means[index]) ** 2
            for index in range(len(species))
        ]
        for row in matrix
    ]
    site_ss = [sum(row) for row in squared]
    species_ss = [
        sum(row[index] for row in squared) for index in range(len(species))
    ]
    total_ss = sum(site_ss)
    return {
        "lcbd": [
            {"site": site, "lcbd": value / total_ss if total_ss > 0 else 0.0}
            for site, value in zip(sites, site_ss)
        ],
        "scbd": [
            {"species": name, "scbd": value / total_ss if total_ss > 0 else 0.0}
            for name, value in zip(species, species_ss)
        ],
    }


def lcbd_significance(
    communities: Mapping[str, Mapping[str, float]],
    *,
    permutations: int = 999,
    seed: int | None = 0,
) -> list[dict[str, str | float | int]]:
    """Test LCBD with independent column permutations of Hellinger profiles."""

    if permutations < 10:
        raise ValueError("permutations must be at least 10")
    non_empty: dict[str, dict[str, float]] = {}
    for site, community in communities.items():
        cleaned: dict[str, float] = {}
        for species, abundance in community.items():
            value = float(abundance)
            if value < 0 or not isfinite(value):
                raise ValueError("abundances must be finite and non-negative")
            cleaned[species] = value
        if sum(cleaned.values()) > 0:
            non_empty[site] = cleaned
    if not non_empty:
        raise ValueError("at least one non-empty site is required")
    sites = sorted(non_empty)
    species = sorted(
        {
            name
            for community in non_empty.values()
            for name, value in community.items()
            if value > 0
        }
    )
    matrix = []
    for site in sites:
        total = sum(non_empty[site].values())
        matrix.append(
            [sqrt(non_empty[site].get(name, 0.0) / total) for name in species]
        )

    site_count = len(sites)
    species_count = len(species)
    column_means = [
        sum(row[index] for row in matrix) / site_count
        for index in range(species_count)
    ]
    # Permuting entries within a species column preserves that column's mean
    # and the dataset's total sum of squares, so per-cell squared deviations
    # can be precomputed once and shuffled directly.
    squared_columns = [
        [
            (matrix[row_index][column] - column_means[column]) ** 2
            for row_index in range(site_count)
        ]
        for column in range(species_count)
    ]
    observed_ss = [
        sum(squared_columns[column][row_index] for column in range(species_count))
        for row_index in range(site_count)
    ]
    total_ss = sum(observed_ss)
    observed = [
        value / total_ss if total_ss > 0 else 0.0 for value in observed_ss
    ]
    exceedances = [0] * site_count
    rng = random.Random(seed)
    for _ in range(permutations):
        permuted_ss = [0.0] * site_count
        for column_values in squared_columns:
            shuffled = column_values.copy()
            rng.shuffle(shuffled)
            for row_index, value in enumerate(shuffled):
                permuted_ss[row_index] += value
        for index, value in enumerate(permuted_ss):
            lcbd_value = value / total_ss if total_ss > 0 else 0.0
            if lcbd_value + 1e-12 >= observed[index]:
                exceedances[index] += 1
    return [
        {
            "site": site,
            "lcbd": observed[index],
            "p_value": (exceedances[index] + 1) / (permutations + 1),
            "permutations": permutations,
        }
        for index, site in enumerate(sites)
    ]
