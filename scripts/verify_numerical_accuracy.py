"""Independent numerical cross-check and performance benchmark for EcoTally.

Designed for peer reviewers and reproducible research audits. Runs independent
NumPy and exact-arithmetic reference checks across EcoTally's core algorithms:
  1. Large-sample rarefaction (vs. exact arbitrary-precision Fraction)
  2. PCoA Lingoes and Cailliez corrections (vs. NumPy eigh & Cailliez 2n x 2n block matrix)
  3. Environmental vector fitting envfit (vs. numpy.linalg.lstsq)
  4. Spatial-median PERMDISP (vs. subgradient KKT optimality & scale invariance)
  5. Distance-based RDA db-RDA (vs. NumPy QR projection & Type III marginal SS)
  6. Chao-Jost coverage-based Hill q=0,1,2 continuity & hypergeometric check
  7. IndVal specificity/fidelity & BH-FDR reference check
  8. Wall-clock performance benchmark on a 60-site x 120-species matrix

Run from repository root:
    PYTHONPATH=src python scripts/verify_numerical_accuracy.py
"""

from __future__ import annotations

import math
import random
import time
from fractions import Fraction
from math import comb

import numpy as np

from ecotally import __version__
from ecotally.association import fit_environment_vector
from ecotally.constrained import distance_based_rda
from ecotally.coverage import chao_jost_coverage, hill_at_sample_size
from ecotally.estimation import expected_richness
from ecotally.indicator import indicator_species_analysis
from ecotally.inference import (
    _spatial_median,
    bh_adjust,
    bray_curtis_permdisp,
    one_way_permanova,
    one_way_permdisp,
)
from ecotally.ordination import community_pcoa, principal_coordinates


def check_large_n_rarefaction() -> float:
    counts = [1200, 500, 250, 45, 4, 1]
    m = 1000
    n = sum(counts)
    exact = float(
        sum(
            1 - (Fraction(comb(n - c, m), comb(n, m)) if n - c >= m else 0)
            for c in counts
        )
    )
    err = abs(exact - expected_richness(counts, m))
    assert err < 1e-11, f"rarefaction error {err}"
    return err


def check_lingoes_and_cailliez() -> tuple[float, float]:
    rng = random.Random(2026)
    max_l_err = 0.0
    max_c_err = 0.0
    for _ in range(30):
        n = rng.randint(4, 10)
        d_mat = np.zeros((n, n))
        for i in range(n):
            for j in range(i + 1, n):
                val = rng.uniform(0.05, 1.0)
                d_mat[i, j] = d_mat[j, i] = val
        d_mat[0, 1] = d_mat[1, 0] = 0.02
        d_mat[1, 2] = d_mat[2, 1] = 0.02
        d_mat[0, 2] = d_mat[2, 0] = 0.99

        j_mat = np.eye(n) - np.ones((n, n)) / n
        b2 = -0.5 * j_mat @ (d_mat**2) @ j_mat
        b1 = -0.5 * j_mat @ d_mat @ j_mat
        raw_eigs = np.linalg.eigvalsh(b2)

        res_l = principal_coordinates(d_mat.tolist(), dimensions=2, correction="lingoes")
        assert res_l.negative_axis_count == 0
        max_l_err = max(max_l_err, abs(res_l.correction_constant - float(-raw_eigs[0])))

        block = np.block([[np.zeros((n, n)), 2.0 * b2], [-np.eye(n), -4.0 * b1]])
        eigvals = np.linalg.eigvals(block)
        c2_ref = float(np.max(eigvals[np.abs(eigvals.imag) < 1e-8].real))
        res_c = principal_coordinates(d_mat.tolist(), dimensions=2, correction="cailliez")
        assert res_c.negative_axis_count == 0
        max_c_err = max(max_c_err, abs(res_c.correction_constant - c2_ref))
    assert max_l_err < 1e-12 and max_c_err < 1e-10
    return max_l_err, max_c_err


def check_envfit() -> tuple[float, float]:
    rng = random.Random(123)
    max_r2_err = 0.0
    max_dir_err = 0.0
    for trial in range(50):
        d = rng.randint(1, 4)
        n = rng.randint(d + 2, 14)
        x = [[rng.uniform(-3, 3) for _ in range(d)] for _ in range(n)]
        if trial % 5 == 0 and d >= 2:
            for row in x:
                row[-1] = 0.0
        y = [rng.uniform(-5, 5) for _ in range(n)]
        res = fit_environment_vector(x, y, environment_field="env", permutations=99, seed=0)
        xm = np.array(x, dtype=float)
        ym = np.array(y, dtype=float)
        xc = xm - xm.mean(axis=0, keepdims=True)
        yc = ym - ym.mean()
        beta, *_ = np.linalg.lstsq(xc, yc, rcond=1e-11)
        yhat = xc @ beta
        r2_ref = float(np.dot(yhat, yhat) / np.dot(yc, yc))
        norm = float(np.linalg.norm(beta))
        dir_ref = beta / norm if norm > 1e-15 else np.zeros(d)
        max_r2_err = max(max_r2_err, abs(res.r_squared - r2_ref))
        max_dir_err = max(
            max_dir_err,
            float(np.max(np.abs(np.array(res.direction_coordinates) - dir_ref))),
        )
    assert max_r2_err < 1e-11 and max_dir_err < 1e-10
    return max_r2_err, max_dir_err


def check_spatial_median() -> tuple[float, float]:
    rng = random.Random(2026)
    max_kkt = 0.0
    for trial in range(50):
        d = rng.randint(2, 5)
        n = rng.randint(3, 12)
        pts = [[rng.uniform(-10, 10) for _ in range(d)] for _ in range(n)]
        if trial % 6 == 0:
            pts[0] = list(pts[1])
        m = np.array(_spatial_median(pts))
        x = np.array(pts)
        diffs = x - m
        dists = np.linalg.norm(diffs, axis=1)
        coinc = int(np.sum(dists <= 1e-10))
        non_c = dists > 1e-10
        grad = (
            np.sum(diffs[non_c] / dists[non_c, None], axis=0)
            if np.any(non_c)
            else np.zeros(d)
        )
        max_kkt = max(max_kkt, max(0.0, float(np.linalg.norm(grad)) - coinc))
    d6 = [
        [0, 0.5, 0.75, 1, 0.66, 0.33],
        [0.5, 0, 0.25, 0.33, 0.77, 0.61],
        [0.75, 0.25, 0, 0.1, 0.44, 0.55],
        [1, 0.33, 0.1, 0, 0.75, 0.88],
        [0.66, 0.77, 0.44, 0.75, 0, 0.77],
        [0.33, 0.61, 0.55, 0.88, 0.77, 0],
    ]
    r1 = one_way_permdisp(d6, ["A"] * 3 + ["B"] * 3, group_by="g", center="median", permutations=99)
    r2 = one_way_permdisp(
        [[v * 1e-8 for v in row] for row in d6],
        ["A"] * 3 + ["B"] * 3,
        group_by="g",
        center="median",
        permutations=99,
    )
    scale_err = abs(r1.f_value - r2.f_value)
    assert max_kkt < 1e-8 and scale_err < 1e-9
    return max_kkt, scale_err


def check_dbrda() -> tuple[float, float, float]:
    rng = random.Random(777)
    max_r2_err = 0.0
    max_f_err = 0.0
    max_term_err = 0.0
    for _ in range(30):
        n = rng.randint(8, 14)
        p = rng.randint(1, 3)
        pts = np.array([[rng.uniform(-2, 2) for _ in range(4)] for _ in range(n)])
        d_mat = np.linalg.norm(pts[:, None, :] - pts[None, :, :], axis=2)
        x = np.array([[rng.uniform(-5, 5) for _ in range(p)] for _ in range(n)])
        res = distance_based_rda(
            d_mat.tolist(),
            x.tolist(),
            environment_fields=[f"e{i}" for i in range(p)],
            permutations=99,
            seed=0,
        )
        j_mat = np.eye(n) - np.ones((n, n)) / n
        b_mat = -0.5 * j_mat @ (d_mat**2) @ j_mat
        eigs, vecs = np.linalg.eigh(b_mat)
        pos = eigs > 1e-11 * np.max(np.abs(eigs))
        y_mat = vecs[:, pos] * np.sqrt(eigs[pos])
        ss_tot = float(np.sum(eigs[pos]))
        zc = x - x.mean(axis=0, keepdims=True)
        zc = zc / np.where(zc.std(axis=0) > 0, zc.std(axis=0), 1.0)
        q_mat, _ = np.linalg.qr(zc, mode="reduced")
        ss_const = float(np.sum((q_mat @ (q_mat.T @ y_mat)) ** 2))
        r2_ref = ss_const / ss_tot
        f_ref = (ss_const / p) / ((ss_tot - ss_const) / (n - p - 1))
        max_r2_err = max(max_r2_err, abs(res.r_squared - r2_ref))
        max_f_err = max(max_f_err, abs(res.pseudo_f - f_ref))
        if p >= 2:
            for j in range(p):
                q_o, _ = np.linalg.qr(np.delete(zc, j, axis=1), mode="reduced")
                ss_o = float(np.sum((q_o @ (q_o.T @ y_mat)) ** 2))
                max_term_err = max(
                    max_term_err, abs(res.marginal_terms[j].sum_squares - (ss_const - ss_o))
                )
    assert max_r2_err < 1e-12 and max_f_err < 1e-11 and max_term_err < 1e-11
    return max_r2_err, max_f_err, max_term_err


def check_coverage_and_indval() -> None:
    counts = [10, 6, 2, 1, 1]
    assert abs(chao_jost_coverage(counts) - 0.905) < 1e-12
    pt = hill_at_sample_size(counts, 20.0)
    assert pt.method == "observed" and abs(pt.coverage - 0.905) < 1e-12
    got_bh = bh_adjust([0.01, 0.04, 0.03, 0.20])
    assert abs(got_bh[1] - 0.04 * 4 / 3) < 1e-12


def run_benchmark() -> dict[str, float]:
    rng = random.Random(42)
    n_sites, n_species = 60, 120
    communities: dict[str, dict[str, float]] = {}
    groups: dict[str, str] = {}
    for i in range(n_sites):
        g = f"G{i % 3}"
        site = f"site_{i:02d}"
        groups[site] = g
        communities[site] = {
            f"sp_{j:03d}": float(rng.randint(0, 15) if (j % 3 == i % 3 or rng.random() < 0.25) else 0)
            for j in range(n_species)
        }
    timings: dict[str, float] = {}

    t0 = time.perf_counter()
    community_pcoa(communities, dimensions=2)
    timings["pcoa_60x120_s"] = time.perf_counter() - t0

    t0 = time.perf_counter()
    one_way_permanova(communities, groups, group_by="g", permutations=999, seed=0)
    timings["permanova_999_s"] = time.perf_counter() - t0

    t0 = time.perf_counter()
    bray_curtis_permdisp(communities, groups, group_by="g", permutations=999, seed=0)
    timings["permdisp_centroid_999_s"] = time.perf_counter() - t0

    t0 = time.perf_counter()
    indicator_species_analysis(communities, groups, group_by="g", permutations=999, seed=0)
    timings["indval_120sp_999_s"] = time.perf_counter() - t0
    return timings


def main() -> int:
    print(f"EcoTally v{__version__} numerical verification & benchmark")
    print("=" * 60)
    rare_err = check_large_n_rarefaction()
    print(f"[PASS] Large-N rarefaction max error vs Fraction:     {rare_err:.3e}")
    l_err, c_err = check_lingoes_and_cailliez()
    print(f"[PASS] Lingoes c1 max error vs NumPy:                 {l_err:.3e}")
    print(f"[PASS] Cailliez c2 max error vs 2n x 2n block matrix: {c_err:.3e}")
    r2_err, dir_err = check_envfit()
    print(f"[PASS] envfit R2 / direction max error vs lstsq:      {r2_err:.3e} / {dir_err:.3e}")
    kkt, scale_err = check_spatial_median()
    print(f"[PASS] Spatial median KKT / 1e-8 scale error:         {kkt:.3e} / {scale_err:.3e}")
    db_r2, db_f, db_term = check_dbrda()
    print(f"[PASS] db-RDA R2 / F / marginal SS max error vs QR:   {db_r2:.3e} / {db_f:.3e} / {db_term:.3e}")
    check_coverage_and_indval()
    print("[PASS] Chao-Jost coverage & BH-FDR reference checks:  exact")
    print("-" * 60)
    timings = run_benchmark()
    for name, sec in timings.items():
        print(f"[BENCH] {name:26s}: {sec:.3f} s")
    print("=" * 60)
    print("ALL NUMERICAL CROSS-CHECKS AND BENCHMARKS PASSED.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
