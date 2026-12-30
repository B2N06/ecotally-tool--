"""Coverage-based rarefaction and extrapolation for Hill numbers (q = 0, 1, 2).

Implements the unified individual-based sampling framework of Chao & Jost
(2012, Ecology 93:2533-2547) and Chao et al. (2014, Ecological Monographs
84:45-67) with log-space hypergeometric evaluation to avoid overflow on large
community counts.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import asdict, dataclass
from math import ceil, exp, floor, isfinite, lgamma, log, sqrt
from typing import Iterable, Mapping, Sequence

from .diversity import calculate_diversity
from .estimation import expected_richness


@dataclass(frozen=True)
class CoverageCurvePoint:
    """One interpolated, observed, or extrapolated Hill-diversity point."""

    sample_size: float
    coverage: float
    method: str
    hill_q0: float
    hill_q1: float
    hill_q2: float

    def to_dict(self) -> dict[str, float | str]:
        return asdict(self)


@dataclass(frozen=True)
class CoverageStandardizedSite:
    """One site standardized to a common target sample coverage."""

    site: str
    observed_abundance: int
    observed_richness: int
    observed_coverage: float
    max_safe_coverage: float
    target_coverage: float
    effective_sample_size: float | str
    method: str
    hill_q0: float | str
    hill_q1: float | str
    hill_q2: float | str
    status: str
    message: str

    def to_dict(self) -> dict[str, object]:
        return asdict(self)


def _positive_integer_counts(abundances: Iterable[float]) -> list[int]:
    values = list(abundances)
    if not values:
        raise ValueError("at least one abundance is required")
    counts: list[int] = []
    for raw in values:
        value = float(raw)
        if value < 0 or not isfinite(value) or not value.is_integer():
            raise ValueError(
                "coverage-based rarefaction requires non-negative integer counts"
            )
        if value > 0:
            counts.append(int(value))
    if not counts:
        raise ValueError("total abundance must be greater than zero")
    return counts


def _chao_f0_and_gap(counts: Sequence[int]) -> tuple[int, int, int, float, float]:
    """Return (n, f1, f2, f0_hat, A_gap) following Chao et al. (2014)."""

    total = sum(counts)
    f1 = sum(1 for count in counts if count == 1)
    f2 = sum(1 for count in counts if count == 2)
    if total <= 1:
        return total, f1, f2, 0.0, 0.0
    if f2 > 0:
        f0_hat = ((total - 1) / total) * (f1 * f1) / (2.0 * f2)
    else:
        f0_hat = ((total - 1) / total) * (f1 * (f1 - 1)) / 2.0
    if f1 > 0 and f0_hat > 0.0:
        a_gap = (total * f0_hat) / (total * f0_hat + f1)
    else:
        a_gap = 0.0
    return total, f1, f2, f0_hat, a_gap


def chao_jost_coverage(abundances: Iterable[float]) -> float:
    """Estimate sample coverage using the Chao-Jost (2012) estimator."""

    counts = _positive_integer_counts(abundances)
    total, f1, _f2, _f0_hat, a_gap = _chao_f0_and_gap(counts)
    if total == 1:
        return 0.0
    return max(0.0, min(1.0, 1.0 - (f1 / total) * a_gap))


def sample_coverage_at_size(abundances: Iterable[float], sample_size: float) -> float:
    """Expected sample coverage at interpolated or extrapolated sample size m."""

    counts = _positive_integer_counts(abundances)
    if not isfinite(sample_size) or sample_size < 1.0:
        raise ValueError("sample_size must be finite and at least 1")
    total, f1, _f2, _f0_hat, a_gap = _chao_f0_and_gap(counts)
    if total == 1:
        return 0.0 if sample_size <= 1.0 else 1.0
    if abs(sample_size - total) <= 1e-12:
        return max(0.0, min(1.0, 1.0 - (f1 / total) * a_gap))
    if sample_size > total:
        extra = sample_size - total
        if f1 == 0 or a_gap == 0.0:
            return 1.0
        return max(0.0, min(1.0, 1.0 - (f1 / total) * (a_gap ** (extra + 1.0))))

    # Interpolation for 1 <= m < n (Chao et al. 2014 Eq. 15).
    m_low = int(floor(sample_size))
    m_high = int(ceil(sample_size))
    if m_low == m_high:
        return _interpolated_coverage_int(counts, total, m_low)
    c_low = _interpolated_coverage_int(counts, total, m_low)
    c_high = (
        max(0.0, min(1.0, 1.0 - (f1 / total) * a_gap))
        if m_high == total
        else _interpolated_coverage_int(counts, total, m_high)
    )
    fraction = sample_size - m_low
    return c_low * (1.0 - fraction) + c_high * fraction


def _interpolated_coverage_int(counts: Sequence[int], total: int, size: int) -> float:
    log_denom = lgamma(total) - lgamma(total - size)
    freq = Counter(counts)
    absent_weight = 0.0
    for count, multiplicity in freq.items():
        remaining = total - count
        if remaining >= size:
            log_ratio = (
                lgamma(remaining + 1) - lgamma(remaining - size + 1) - log_denom
            )
            absent_weight += multiplicity * (count / total) * exp(log_ratio)
    return max(0.0, min(1.0, 1.0 - absent_weight))


def _chao_wang_jost_asymptotic_entropy(
    counts: Sequence[int], total: int, f1: int, a_gap: float
) -> float:
    """Chao, Wang & Jost (2013, MEE) asymptotic Shannon entropy estimator."""

    if total <= 1:
        return 0.0
    freq = Counter(counts)
    # Build harmonic differences H(n-1) - H(x-1) = psi(n) - psi(x) cleanly.
    max_x = min(total - 1, max(freq))
    harmonic = [0.0] * (total + 1)
    running = 0.0
    for index in range(1, total):
        running += 1.0 / index
        harmonic[index] = running
    total_harmonic = harmonic[total - 1]

    first_term = 0.0
    for count, multiplicity in freq.items():
        if count <= max_x:
            psi_diff = total_harmonic - harmonic[count - 1]
            first_term += multiplicity * (count / total) * psi_diff

    # Exact positive-term series for (f1 / n) * (1 - A)^(1 - n) * (-ln A - sum_{r=1}^{n-1} (1 - A)^r / r)
    # = (f1 / n) * sum_{k=0}^{inf} a_gap^(k + 1) / (n + k), immune to cancellation.
    second_term = 0.0
    if f1 > 0 and 0.0 < a_gap < 1.0:
        power = a_gap
        series = 0.0
        for step in range(20000):
            term = power / (total + step)
            series += term
            if term <= 1e-16 * (series + 1.0):
                break
            power *= a_gap
        second_term = (f1 / total) * series

    observed_h = calculate_diversity(counts).shannon
    return max(observed_h, first_term + second_term)


def _hill_q0_at_size(counts: Sequence[int], sample_size: float) -> float:
    total, f1, _f2, f0_hat, _a_gap = _chao_f0_and_gap(counts)
    if abs(sample_size - total) <= 1e-12:
        return float(len(counts))
    if sample_size > total:
        extra = sample_size - total
        if f0_hat <= 0.0 or f1 == 0:
            return float(len(counts))
        base = 1.0 - f1 / (total * f0_hat + f1)
        return float(len(counts)) + f0_hat * (1.0 - base**extra)
    m_low = int(floor(sample_size))
    m_high = int(ceil(sample_size))
    if m_low == m_high:
        return expected_richness(counts, m_low)
    v_low = expected_richness(counts, m_low)
    v_high = expected_richness(counts, m_high)
    fraction = sample_size - m_low
    return v_low * (1.0 - fraction) + v_high * fraction


def _hill_q1_interpolated_int(counts: Sequence[int], total: int, size: int) -> float:
    if size <= 1:
        return 1.0
    if size == total:
        return calculate_diversity(counts).hill_q1
    freq = Counter(counts)
    log_choose_n_m = lgamma(total + 1) - lgamma(size + 1) - lgamma(total - size + 1)
    entropy = 0.0
    for count, multiplicity in freq.items():
        k_min = max(1, size - (total - count))
        k_max = min(count, size)
        if size > 200 and (k_max - k_min) > 160:
            # Hypergeometric mass concentrates tightly around mean +/- 12 SD.
            mean = size * count / total
            variance = (
                size
                * (count / total)
                * ((total - count) / total)
                * ((total - size) / max(1, total - 1))
            )
            radius = max(40, int(ceil(12.0 * sqrt(max(variance, 1.0)))))
            k_min = max(k_min, int(floor(mean)) - radius)
            k_max = min(k_max, int(ceil(mean)) + radius)
        log_x_fact = lgamma(count + 1)
        log_nx_fact = lgamma(total - count + 1)
        species_entropy = 0.0
        for k in range(k_min, k_max + 1):
            log_prob = (
                log_x_fact
                - lgamma(k + 1)
                - lgamma(count - k + 1)
                + log_nx_fact
                - lgamma(size - k + 1)
                - lgamma(total - count - size + k + 1)
                - log_choose_n_m
            )
            if log_prob < -40.0:
                continue
            proportion = k / size
            species_entropy -= proportion * log(proportion) * exp(log_prob)
        entropy += multiplicity * species_entropy
    return exp(max(0.0, entropy))


def _hill_q1_at_size(counts: Sequence[int], sample_size: float) -> float:
    total, f1, _f2, _f0_hat, a_gap = _chao_f0_and_gap(counts)
    if abs(sample_size - total) <= 1e-12:
        return calculate_diversity(counts).hill_q1
    if sample_size > total:
        extra = sample_size - total
        h_obs = calculate_diversity(counts).shannon
        h_asy = _chao_wang_jost_asymptotic_entropy(counts, total, f1, a_gap)
        h_extrap = (total / (total + extra)) * h_obs + (
            extra / (total + extra)
        ) * h_asy
        return exp(max(0.0, h_extrap))
    m_low = int(floor(sample_size))
    m_high = int(ceil(sample_size))
    if m_low == m_high:
        return _hill_q1_interpolated_int(counts, total, m_low)
    v_low = _hill_q1_interpolated_int(counts, total, m_low)
    v_high = _hill_q1_interpolated_int(counts, total, m_high)
    fraction = sample_size - m_low
    return v_low * (1.0 - fraction) + v_high * fraction


def _hill_q2_at_size(counts: Sequence[int], sample_size: float) -> float:
    total = sum(counts)
    if sample_size <= 1.0 or total <= 1:
        return 1.0
    pair_rate = sum(count * (count - 1) for count in counts) / (total * (total - 1))
    denominator = (1.0 / sample_size) + (1.0 - 1.0 / sample_size) * pair_rate
    return 1.0 / denominator if denominator > 0.0 else float(sample_size)


def hill_at_sample_size(
    abundances: Iterable[float], sample_size: float
) -> CoverageCurvePoint:
    """Evaluate coverage and Hill numbers q = 0, 1, 2 at sample size m."""

    counts = _positive_integer_counts(abundances)
    if not isfinite(sample_size) or sample_size < 1.0:
        raise ValueError("sample_size must be finite and at least 1")
    total = sum(counts)
    if abs(sample_size - total) <= 1e-12:
        method = "observed"
    elif sample_size < total:
        method = "interpolated"
    else:
        method = "extrapolated"
    return CoverageCurvePoint(
        sample_size=float(sample_size),
        coverage=sample_coverage_at_size(counts, sample_size),
        method=method,
        hill_q0=_hill_q0_at_size(counts, sample_size),
        hill_q1=_hill_q1_at_size(counts, sample_size),
        hill_q2=_hill_q2_at_size(counts, sample_size),
    )


def hill_rarefaction_extrapolation(
    abundances: Iterable[float],
    *,
    points: int = 16,
    extrapolation_factor: float = 2.0,
) -> list[CoverageCurvePoint]:
    """Generate a combined rarefaction-and-extrapolation curve for q = 0, 1, 2."""

    counts = _positive_integer_counts(abundances)
    if points < 4:
        raise ValueError("points must be at least 4")
    if not isfinite(extrapolation_factor) or extrapolation_factor < 1.0:
        raise ValueError("extrapolation_factor must be finite and at least 1.0")
    total = sum(counts)
    max_size = max(total, int(round(total * extrapolation_factor)))
    interp_points = max(2, points // 2)
    extrap_points = max(2, points - interp_points)
    sizes: set[int] = {1, total}
    for index in range(interp_points):
        sizes.add(round(1 + index * (total - 1) / max(1, interp_points - 1)))
    if max_size > total:
        sizes.add(max_size)
        for index in range(1, extrap_points + 1):
            sizes.add(round(total + index * (max_size - total) / extrap_points))
    return [hill_at_sample_size(counts, float(size)) for size in sorted(sizes)]


def _solve_sample_size_for_coverage(
    counts: Sequence[int],
    target_coverage: float,
    *,
    max_extrapolation_factor: float = 2.0,
) -> tuple[float | None, str]:
    total, f1, _f2, _f0_hat, a_gap = _chao_f0_and_gap(counts)
    if total < 2:
        return None, "site has fewer than two individuals"
    c_obs = sample_coverage_at_size(counts, float(total))
    max_size = total * max_extrapolation_factor
    c_max = sample_coverage_at_size(counts, max_size)
    if target_coverage > c_max + 1e-12:
        return (
            None,
            f"target coverage {target_coverage:.4f} exceeds safe 2x extrapolation limit "
            f"({c_max:.4f})",
        )
    if abs(target_coverage - c_obs) <= 1e-12:
        return float(total), "observed"
    if target_coverage > c_obs:
        if f1 == 0 or a_gap <= 0.0:
            return float(total), "observed"
        ratio = total * (1.0 - target_coverage) / f1
        if ratio <= 0.0:
            return max_size, "extrapolated"
        extra = log(ratio) / log(a_gap) - 1.0
        size = min(max_size, max(float(total), total + extra))
        return size, "extrapolated"

    # Interpolation: binary search on integer m in [1, total].
    c_one = sample_coverage_at_size(counts, 1.0)
    if target_coverage <= c_one + 1e-12:
        return 1.0, "interpolated"
    low, high = 1, total
    while high - low > 1:
        mid = (low + high) // 2
        if sample_coverage_at_size(counts, float(mid)) < target_coverage:
            low = mid
        else:
            high = mid
    c_low = sample_coverage_at_size(counts, float(low))
    c_high = sample_coverage_at_size(counts, float(high))
    span = c_high - c_low
    fraction = (target_coverage - c_low) / span if span > 1e-15 else 0.0
    return low + max(0.0, min(1.0, fraction)), "interpolated"


def standardize_by_coverage(
    communities: Mapping[str, Mapping[str, float]],
    *,
    target_coverage: float | None = None,
    max_extrapolation_factor: float = 2.0,
) -> tuple[float, list[CoverageStandardizedSite]]:
    """Standardize Hill diversity (q = 0, 1, 2) across sites by sample coverage.

    When ``target_coverage`` is omitted, uses the Chao & Jost (2012) base
    coverage: the minimum safe extrapolated coverage (at 2x reference size)
    across all sites with at least two integer individuals.
    """

    if target_coverage is not None and (
        not isfinite(target_coverage) or not 0.0 < target_coverage <= 1.0
    ):
        raise ValueError("target_coverage must be finite and in (0, 1]")
    if not isfinite(max_extrapolation_factor) or max_extrapolation_factor < 1.0:
        raise ValueError("max_extrapolation_factor must be finite and at least 1.0")

    usable: dict[str, list[int]] = {}
    excluded: dict[str, str] = {}
    for site in sorted(communities):
        raw_values = list(communities[site].values())
        if sum(float(v) for v in raw_values) <= 0:
            excluded[site] = "empty_community"
            continue
        try:
            counts = _positive_integer_counts(raw_values)
        except ValueError:
            excluded[site] = "non_integer_abundance"
            continue
        if sum(counts) < 2:
            excluded[site] = "fewer_than_two_individuals"
            continue
        usable[site] = counts

    if not usable:
        raise ValueError(
            "coverage standardization requires at least one site with at least "
            "two integer individuals"
        )

    observed_cov = {
        site: sample_coverage_at_size(counts, float(sum(counts)))
        for site, counts in usable.items()
    }
    max_safe_cov = {
        site: sample_coverage_at_size(
            counts, float(sum(counts)) * max_extrapolation_factor
        )
        for site, counts in usable.items()
    }
    chosen_target = (
        float(target_coverage)
        if target_coverage is not None
        else min(max_safe_cov.values())
    )

    rows: list[CoverageStandardizedSite] = []
    for site in sorted(communities):
        if site in excluded:
            rows.append(
                CoverageStandardizedSite(
                    site=site,
                    observed_abundance=0,
                    observed_richness=0,
                    observed_coverage=0.0,
                    max_safe_coverage=0.0,
                    target_coverage=chosen_target,
                    effective_sample_size="",
                    method="",
                    hill_q0="",
                    hill_q1="",
                    hill_q2="",
                    status="not_computable",
                    message=excluded[site],
                )
            )
            continue
        counts = usable[site]
        size, label = _solve_sample_size_for_coverage(
            counts,
            chosen_target,
            max_extrapolation_factor=max_extrapolation_factor,
        )
        if size is None:
            rows.append(
                CoverageStandardizedSite(
                    site=site,
                    observed_abundance=sum(counts),
                    observed_richness=len(counts),
                    observed_coverage=observed_cov[site],
                    max_safe_coverage=max_safe_cov[site],
                    target_coverage=chosen_target,
                    effective_sample_size="",
                    method="",
                    hill_q0="",
                    hill_q1="",
                    hill_q2="",
                    status="exceeds_safe_extrapolation",
                    message=label,
                )
            )
            continue
        point = hill_at_sample_size(counts, size)
        rows.append(
            CoverageStandardizedSite(
                site=site,
                observed_abundance=sum(counts),
                observed_richness=len(counts),
                observed_coverage=observed_cov[site],
                max_safe_coverage=max_safe_cov[site],
                target_coverage=chosen_target,
                effective_sample_size=size,
                method=label,
                hill_q0=point.hill_q0,
                hill_q1=point.hill_q1,
                hill_q2=point.hill_q2,
                status="ok",
                message="",
            )
        )
    return chosen_target, rows
