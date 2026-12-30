"""Indicator species analysis (IndVal) for community ecology.

Implements Dufrêne & Legendre (1997, Ecological Monographs 67:345-366) with
group-size-equalized specificity (A), fidelity (B), IndVal = A * B,
sqrt(IndVal) (De Cáceres & Legendre 2009), exact or fixed-seed Monte Carlo
permutations (unrestricted or within blocks), and Benjamini-Hochberg FDR plus
Holm multiplicity adjustments.
"""

from __future__ import annotations

import random
from collections import Counter
from dataclasses import dataclass, replace
from math import isfinite, sqrt
from typing import Mapping, Sequence

from .inference import (
    PermutationDesign,
    _blocks_for_sites,
    _build_permutation_design,
    _permitted_labelings,
    _shuffled_labeling,
    bh_adjust,
    holm_adjust,
)


@dataclass(frozen=True)
class IndicatorSpeciesEntry:
    """One species' indicator-value summary for its strongest associated group."""

    species: str
    group_by: str
    associated_group: str
    specificity: float
    fidelity: float
    indval: float
    sqrt_indval: float
    p_value_raw: float
    p_value_bh: float
    p_value_holm: float
    alpha: float
    site_count: int
    group_count: int
    requested_permutations: int
    permutations_evaluated: int
    permutation_mode: str
    seed: int | None
    permutation_design: PermutationDesign

    def to_dict(self) -> dict[str, object]:
        return {
            "species": self.species,
            "group_by": self.group_by,
            "associated_group": self.associated_group,
            "specificity_A": self.specificity,
            "fidelity_B": self.fidelity,
            "indval": self.indval,
            "sqrt_indval": self.sqrt_indval,
            "p_value_raw": self.p_value_raw,
            "p_value_bh": self.p_value_bh,
            "p_value_holm": self.p_value_holm,
            "alpha": self.alpha,
            "significant_raw": self.p_value_raw <= self.alpha,
            "significant_bh": self.p_value_bh <= self.alpha,
            "significant_holm": self.p_value_holm <= self.alpha,
            "site_count": self.site_count,
            "group_count": self.group_count,
            "requested_permutations": self.requested_permutations,
            "permutations_evaluated": self.permutations_evaluated,
            "permutation_mode": self.permutation_mode,
            "seed": self.seed,
            **self.permutation_design.summary_dict(),
        }


def _species_max_indval(
    abundances: Sequence[float],
    labels: Sequence[str],
    groups: Sequence[str],
    group_sizes: Mapping[str, int],
) -> tuple[str, float, float, float]:
    """Return (best_group, specificity_A, fidelity_B, indval) for one species."""

    sums = {group: 0.0 for group in groups}
    presences = {group: 0 for group in groups}
    for value, label in zip(abundances, labels):
        if value > 0.0:
            sums[label] += value
            presences[label] += 1
    means = {group: sums[group] / group_sizes[group] for group in groups}
    mean_total = sum(means.values())
    if mean_total <= 0.0:
        return groups[0], 0.0, 0.0, 0.0

    best_group = groups[0]
    best_a = 0.0
    best_b = 0.0
    best_indval = -1.0
    for group in groups:
        specificity = means[group] / mean_total
        fidelity = presences[group] / group_sizes[group]
        indval = specificity * fidelity
        if indval > best_indval + 1e-15:
            best_indval = indval
            best_group = group
            best_a = specificity
            best_b = fidelity
    return best_group, best_a, best_b, max(0.0, best_indval)


def indicator_species_analysis(
    communities: Mapping[str, Mapping[str, float]],
    group_by_site: Mapping[str, str],
    *,
    group_by: str,
    permutations: int = 999,
    seed: int | None = 0,
    permutation_blocks_by_site: Mapping[str, str] | None = None,
    permutation_block: str | None = None,
    alpha: float = 0.05,
) -> tuple[IndicatorSpeciesEntry, ...]:
    """Compute Dufrêne-Legendre IndVal with permutation p-values and BH/Holm FDR."""

    if permutations < 99:
        raise ValueError("IndVal permutations must be at least 99")
    if not group_by:
        raise ValueError("IndVal group_by must be non-empty")
    if not 0.0 < alpha <= 1.0:
        raise ValueError("IndVal alpha must be in (0, 1]")

    included: list[str] = []
    cleaned_communities: dict[str, dict[str, float]] = {}
    for site in sorted(communities):
        cleaned: dict[str, float] = {}
        for species, raw in communities[site].items():
            value = float(raw)
            if value < 0.0 or not isfinite(value):
                raise ValueError("abundances must be finite and non-negative")
            cleaned[species] = value
        if site in group_by_site and group_by_site[site] and sum(cleaned.values()) > 0.0:
            included.append(site)
            cleaned_communities[site] = cleaned

    labels = [str(group_by_site[site]) for site in included]
    counts = Counter(labels)
    groups = tuple(sorted(counts))
    if len(groups) < 2:
        raise ValueError("IndVal requires at least two non-empty groups")
    if any(count < 2 for count in counts.values()):
        raise ValueError("IndVal requires at least two non-empty sites per group")

    blocks = _blocks_for_sites(
        included,
        permutation_blocks_by_site,
        block_field=permutation_block,
    )
    design = _build_permutation_design(
        labels,
        blocks,
        block_field=permutation_block,
    )

    species_names = sorted(
        {
            species
            for community in cleaned_communities.values()
            for species, value in community.items()
            if value > 0.0
        }
    )
    if not species_names:
        raise ValueError("IndVal requires at least one observed species")

    abundance_vectors = {
        species: [cleaned_communities[site].get(species, 0.0) for site in included]
        for species in species_names
    }
    observed_stats = {
        species: _species_max_indval(abundance_vectors[species], labels, groups, counts)
        for species in species_names
    }
    exceedances = {species: 0 for species in species_names}

    # Evaluate every species against the same permutation sequence for coherent testing.
    if (
        design.unique_labelings <= permutations + 1
        and design.unique_labelings <= 100_000
    ):
        for labeling in _permitted_labelings(labels, blocks):
            for species in species_names:
                _, _, _, perm_indval = _species_max_indval(
                    abundance_vectors[species], labeling, groups, counts
                )
                if perm_indval + 1e-12 >= observed_stats[species][3]:
                    exceedances[species] += 1
        evaluated = design.unique_labelings
        mode = "exact"
        raw_p_values = [exceedances[species] / evaluated for species in species_names]
    else:
        rng = random.Random(seed)
        for _ in range(permutations):
            labeling = _shuffled_labeling(labels, blocks, rng)
            for species in species_names:
                _, _, _, perm_indval = _species_max_indval(
                    abundance_vectors[species], labeling, groups, counts
                )
                if perm_indval + 1e-12 >= observed_stats[species][3]:
                    exceedances[species] += 1
        evaluated = permutations
        mode = "monte_carlo"
        raw_p_values = [
            (exceedances[species] + 1) / (permutations + 1) for species in species_names
        ]

    bh_values = bh_adjust(raw_p_values)
    holm_values = holm_adjust(raw_p_values)

    entries = [
        IndicatorSpeciesEntry(
            species=species,
            group_by=group_by,
            associated_group=observed_stats[species][0],
            specificity=observed_stats[species][1],
            fidelity=observed_stats[species][2],
            indval=observed_stats[species][3],
            sqrt_indval=sqrt(observed_stats[species][3]),
            p_value_raw=raw_p,
            p_value_bh=bh_p,
            p_value_holm=holm_p,
            alpha=alpha,
            site_count=len(included),
            group_count=len(groups),
            requested_permutations=permutations,
            permutations_evaluated=evaluated,
            permutation_mode=mode,
            seed=seed,
            permutation_design=design,
        )
        for species, raw_p, bh_p, holm_p in zip(
            species_names, raw_p_values, bh_values, holm_values
        )
    ]
    entries.sort(key=lambda item: (-item.indval, item.p_value_raw, item.species))
    return tuple(entries)
