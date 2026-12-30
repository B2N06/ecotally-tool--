"""Command-line interface for EcoTally."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from itertools import combinations
from pathlib import Path

from . import __version__
from .association import bray_curtis_environment_mantel, bray_curtis_pcoa_envfit
from .beta import (
    compare_communities,
    dissimilarity_label,
    normalize_dissimilarity_metric,
)
from .constrained import community_dbrda
from .contribution import beta_contributions, lcbd_significance
from .coverage import (
    chao_jost_coverage,
    hill_rarefaction_extrapolation,
    standardize_by_coverage,
)
from .dbrda_svg import render_dbrda_svg
from .diversity import calculate_diversity, hill_number
from .estimation import estimate_richness, expected_richness, rarefaction_curve
from .functional import calculate_functional_diversity, standardize_traits
from .indicator import indicator_species_analysis
from .inference import (
    PermdispNotComputableError,
    bray_curtis_permdisp,
    one_way_permanova,
    pairwise_bray_curtis_permanova,
    pairwise_bray_curtis_permdisp,
    permutation_group_difference,
)
from .io import read_communities_csv, read_site_metadata_csv, read_traits_csv
from .ordination import community_pcoa
from .ordination_svg import render_ordination_svg
from .quality import audit_communities
from .rarefaction_svg import render_rarefaction_svg
from .summary import rank_abundance, summarize_dataset, summarize_species
from .svg import render_diversity_svg
from .uncertainty import bootstrap_diversity


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="ecotally", description="Reproducible community-diversity summaries"
    )
    parser.add_argument("--version", action="version", version=__version__)
    parser.add_argument("input", type=Path, help="long-form CSV input")
    parser.add_argument(
        "-o", "--output", type=Path, help="output file (default: stdout)"
    )
    parser.add_argument(
        "--format",
        choices=("csv", "json", "markdown", "matrix", "svg", "bundle"),
        default="csv",
        help="output format",
    )
    parser.add_argument(
        "--layout",
        choices=("auto", "long", "wide"),
        default="auto",
        help="input layout (default: detect automatically)",
    )
    parser.add_argument(
        "--bootstrap",
        type=int,
        default=0,
        metavar="N",
        help="add reproducible bootstrap intervals using N replicates",
    )
    parser.add_argument(
        "--rarefaction",
        type=int,
        default=0,
        metavar="POINTS",
        help="add individual-based rarefaction curves",
    )
    parser.add_argument(
        "--coverage-standardization",
        action="store_true",
        help=(
            "compute Chao-Jost coverage-based rarefaction/extrapolation curves "
            "and equal-coverage Hill diversity (q = 0, 1, 2)"
        ),
    )
    parser.add_argument(
        "--target-coverage",
        type=float,
        default=None,
        metavar="C",
        help=(
            "target sample coverage in (0, 1] for equal-coverage Hill "
            "standardization (implies --coverage-standardization)"
        ),
    )
    parser.add_argument(
        "--metric",
        choices=("jaccard", "sorensen", "bray_curtis"),
        default="bray_curtis",
        help="dissimilarity metric for matrix, PCoA, PERMANOVA, PERMDISP, Mantel, and envfit",
    )
    parser.add_argument(
        "--traits",
        type=Path,
        help="numeric species-trait CSV for functional diversity",
    )
    parser.add_argument(
        "--standardize-traits",
        action="store_true",
        help="z-score traits before calculating functional distances",
    )
    parser.add_argument(
        "--hill-orders",
        type=_parse_hill_orders,
        default=[],
        metavar="Q,Q,...",
        help="add a Hill diversity profile for comma-separated orders",
    )
    parser.add_argument(
        "--lcbd-permutations",
        type=int,
        default=0,
        metavar="N",
        help="test LCBD significance using N column permutations",
    )
    parser.add_argument(
        "--site-metadata",
        type=Path,
        help="CSV with site-level grouping, location, or time fields",
    )
    parser.add_argument(
        "--group-by",
        help="site metadata field used for group-level community summaries",
    )
    parser.add_argument(
        "--group-permutations",
        type=int,
        default=0,
        metavar="N",
        help="test a two-group mean difference using N label permutations",
    )
    parser.add_argument(
        "--group-metric",
        choices=("richness", "shannon", "simpson"),
        default="shannon",
        help="site metric used by the two-group permutation test",
    )
    parser.add_argument(
        "--pcoa-axes",
        type=int,
        default=0,
        metavar="N",
        help="export N community principal coordinate axes",
    )
    parser.add_argument(
        "--pcoa-correction",
        choices=("none", "lingoes", "cailliez"),
        default="none",
        help=(
            "negative-eigenvalue correction for PCoA and PERMDISP: "
            "none (default), lingoes, or cailliez"
        ),
    )
    parser.add_argument(
        "--permanova-permutations",
        type=int,
        default=0,
        metavar="N",
        help="test group composition with one-way Bray-Curtis PERMANOVA",
    )
    parser.add_argument(
        "--permanova-seed",
        type=int,
        default=0,
        metavar="N",
        help="random seed for Monte Carlo PERMANOVA permutations",
    )
    parser.add_argument(
        "--permdisp-permutations",
        type=int,
        default=0,
        metavar="N",
        help=(
            "test homogeneity of Bray-Curtis group dispersion; automatically "
            "uses the PERMANOVA permutation count when omitted"
        ),
    )
    parser.add_argument(
        "--permdisp-center",
        choices=("centroid", "median"),
        default="centroid",
        help=(
            "group center used for PERMDISP distances: centroid (default) or "
            "spatial median"
        ),
    )
    parser.add_argument(
        "--pairwise-permanova",
        action="store_true",
        help=(
            "run post-hoc PERMANOVA for every group pair and apply Holm "
            "family-wise p-value adjustment"
        ),
    )
    parser.add_argument(
        "--pairwise-permdisp",
        action="store_true",
        help=(
            "run PERMDISP for every group pair and apply Holm family-wise "
            "p-value adjustment"
        ),
    )
    parser.add_argument(
        "--permutation-block",
        metavar="FIELD",
        help=(
            "restrict PERMANOVA/PERMDISP labels and Mantel/envfit site permutations "
            "within levels of this site metadata field"
        ),
    )
    parser.add_argument(
        "--envfit-field",
        action="append",
        default=[],
        metavar="FIELD",
        help=(
            "fit one continuous metadata vector to Bray-Curtis PCoA scores; "
            "repeat for multiple fields (Holm-adjusted)"
        ),
    )
    parser.add_argument(
        "--envfit-permutations",
        type=int,
        default=999,
        metavar="N",
        help="site permutations per requested envfit field",
    )
    parser.add_argument(
        "--envfit-seed",
        type=int,
        default=0,
        metavar="N",
        help="random seed for Monte Carlo envfit permutations",
    )
    parser.add_argument(
        "--dbrda-field",
        action="append",
        default=[],
        metavar="FIELD",
        help=(
            "constrain community dissimilarities by one numeric metadata "
            "predictor in distance-based RDA (repeat for multiple predictors)"
        ),
    )
    parser.add_argument(
        "--dbrda-permutations",
        type=int,
        default=999,
        metavar="N",
        help="site permutations for global and marginal db-RDA tests",
    )
    parser.add_argument(
        "--dbrda-seed",
        type=int,
        default=0,
        metavar="N",
        help="random seed for Monte Carlo db-RDA permutations",
    )
    parser.add_argument(
        "--indval-permutations",
        type=int,
        default=0,
        metavar="N",
        help=(
            "run Dufrêne-Legendre indicator species analysis (IndVal) for "
            "--group-by groups using N permutations (BH-FDR & Holm adjusted)"
        ),
    )
    parser.add_argument(
        "--indval-seed",
        type=int,
        default=0,
        metavar="N",
        help="random seed for Monte Carlo IndVal permutations",
    )
    parser.add_argument(
        "--mantel-field",
        action="append",
        default=[],
        metavar="FIELD",
        help=(
            "test Bray-Curtis association with one numeric metadata gradient; "
            "repeat for multiple fields"
        ),
    )
    parser.add_argument(
        "--mantel-method",
        choices=("pearson", "spearman"),
        default="pearson",
        help="correlation applied to paired distance entries",
    )
    parser.add_argument(
        "--mantel-alternative",
        choices=("two-sided", "greater", "less"),
        default="two-sided",
        help="Mantel permutation-test alternative (default: two-sided)",
    )
    parser.add_argument(
        "--mantel-permutations",
        type=int,
        default=999,
        metavar="N",
        help="row/column permutations per requested Mantel field",
    )
    parser.add_argument(
        "--mantel-seed",
        type=int,
        default=0,
        metavar="N",
        help="random seed for Monte Carlo Mantel permutations",
    )
    return parser


def _parse_hill_orders(value: str) -> list[float]:
    try:
        orders = [float(part.strip()) for part in value.split(",") if part.strip()]
    except ValueError as exc:
        raise argparse.ArgumentTypeError("Hill orders must be numbers") from exc
    if not orders or any(order < 0 for order in orders):
        raise argparse.ArgumentTypeError("Hill orders must be non-negative")
    return orders


def analyze(
    path: Path,
    *,
    layout: str = "auto",
    metric: str = "bray_curtis",
    bootstrap: int = 0,
    rarefaction: int = 0,
    coverage_standardization: bool = False,
    target_coverage: float | None = None,
    traits_path: Path | None = None,
    standardize_trait_values: bool = False,
    hill_orders: list[float] | None = None,
    lcbd_permutations: int = 0,
    site_metadata_path: Path | None = None,
    group_by: str | None = None,
    group_permutations: int = 0,
    group_metric: str = "shannon",
    pcoa_axes: int = 0,
    pcoa_correction: str = "none",
    permanova_permutations: int = 0,
    permanova_seed: int | None = 0,
    permdisp_permutations: int = 0,
    permdisp_center: str = "centroid",
    pairwise_permanova: bool = False,
    pairwise_permdisp: bool = False,
    permutation_block: str | None = None,
    envfit_fields: list[str] | None = None,
    envfit_permutations: int = 999,
    envfit_seed: int | None = 0,
    dbrda_fields: list[str] | None = None,
    dbrda_permutations: int = 999,
    dbrda_seed: int | None = 0,
    indval_permutations: int = 0,
    indval_seed: int | None = 0,
    mantel_fields: list[str] | None = None,
    mantel_method: str = "pearson",
    mantel_alternative: str = "two_sided",
    mantel_permutations: int = 999,
    mantel_seed: int | None = 0,
) -> dict[str, list[dict[str, object]]]:
    normalized_metric = normalize_dissimilarity_metric(metric)
    communities = read_communities_csv(path, layout=layout)
    site_metadata = (
        read_site_metadata_csv(site_metadata_path) if site_metadata_path else {}
    )
    traits = read_traits_csv(traits_path) if traits_path else None
    if traits and standardize_trait_values:
        traits = standardize_traits(traits)
    if group_by and not site_metadata_path:
        raise ValueError("--group-by requires --site-metadata")
    if group_permutations and not group_by:
        raise ValueError("--group-permutations requires --group-by")
    if pcoa_axes < 0:
        raise ValueError("--pcoa-axes must be non-negative")
    if permanova_permutations and not group_by:
        raise ValueError("--permanova-permutations requires --group-by")
    if permdisp_permutations and not group_by:
        raise ValueError("--permdisp-permutations requires --group-by")
    if pairwise_permanova and not group_by:
        raise ValueError("--pairwise-permanova requires --group-by")
    if pairwise_permanova and not permanova_permutations:
        raise ValueError("--pairwise-permanova requires --permanova-permutations")
    if pairwise_permdisp and not group_by:
        raise ValueError("--pairwise-permdisp requires --group-by")
    if pairwise_permdisp and not (permdisp_permutations or permanova_permutations):
        raise ValueError(
            "--pairwise-permdisp requires PERMDISP or PERMANOVA permutations"
        )
    requested_mantel_fields = list(
        dict.fromkeys(field.strip() for field in (mantel_fields or []) if field.strip())
    )
    if mantel_fields and len(requested_mantel_fields) != len(mantel_fields):
        raise ValueError("Mantel metadata fields must be non-empty and unique")
    if requested_mantel_fields and not site_metadata_path:
        raise ValueError("--mantel-field requires --site-metadata")
    if requested_mantel_fields and mantel_permutations < 99:
        raise ValueError("--mantel-permutations must be at least 99")
    requested_envfit_fields = list(
        dict.fromkeys(field.strip() for field in (envfit_fields or []) if field.strip())
    )
    if envfit_fields and len(requested_envfit_fields) != len(envfit_fields):
        raise ValueError("envfit metadata fields must be non-empty and unique")
    if requested_envfit_fields and not site_metadata_path:
        raise ValueError("--envfit-field requires --site-metadata")
    if requested_envfit_fields and not pcoa_axes:
        raise ValueError("--envfit-field requires --pcoa-axes")
    if requested_envfit_fields and envfit_permutations < 99:
        raise ValueError("--envfit-permutations must be at least 99")
    requested_dbrda_fields = list(
        dict.fromkeys(field.strip() for field in (dbrda_fields or []) if field.strip())
    )
    if dbrda_fields and len(requested_dbrda_fields) != len(dbrda_fields):
        raise ValueError("db-RDA metadata fields must be non-empty and unique")
    if requested_dbrda_fields and not site_metadata_path:
        raise ValueError("--dbrda-field requires --site-metadata")
    if requested_dbrda_fields and dbrda_permutations < 99:
        raise ValueError("--dbrda-permutations must be at least 99")
    if indval_permutations and not group_by:
        raise ValueError("--indval-permutations requires --group-by")
    if indval_permutations and indval_permutations < 99:
        raise ValueError("--indval-permutations must be at least 99")
    if permutation_block and not site_metadata_path:
        raise ValueError("--permutation-block requires --site-metadata")
    if permutation_block and not (
        permanova_permutations
        or permdisp_permutations
        or indval_permutations
        or requested_mantel_fields
        or requested_envfit_fields
        or requested_dbrda_fields
    ):
        raise ValueError(
            "--permutation-block requires PERMANOVA, PERMDISP, IndVal, Mantel, envfit, or db-RDA analysis"
        )
    normalized_permdisp_center = permdisp_center.lower().strip()
    if normalized_permdisp_center not in {"centroid", "median"}:
        raise ValueError("--permdisp-center must be centroid or median")
    enable_coverage = coverage_standardization or (target_coverage is not None)
    if target_coverage is not None and not (0.0 < target_coverage <= 1.0):
        raise ValueError("--target-coverage must be in (0, 1]")
    from .ordination import normalize_pcoa_correction

    normalized_pcoa_correction = normalize_pcoa_correction(pcoa_correction)
    effective_permdisp_permutations = permdisp_permutations or permanova_permutations
    sites: list[dict[str, object]] = []
    uncertainty: list[dict[str, object]] = []
    rarefaction_rows: list[dict[str, object]] = []
    functional: list[dict[str, object]] = []
    hill_profile: list[dict[str, object]] = []
    for site in sorted(communities):
        row: dict[str, object] = {"site": site}
        if site in site_metadata:
            row.update(
                {f"meta_{key}": value for key, value in site_metadata[site].items()}
            )
        try:
            result = calculate_diversity(communities[site].values())
            row.update(result.to_dict())
            row.update(estimate_richness(communities[site].values()).to_dict())
            row["chao_jost_coverage"] = chao_jost_coverage(communities[site].values())
        except ValueError:
            if sum(communities[site].values()) == 0:
                row["status"] = "empty"
            else:
                # Continuous measures (for example biomass) have valid
                # diversity metrics but no individual-based estimator.
                row.update(calculate_diversity(communities[site].values()).to_dict())
        sites.append(row)
        if bootstrap and sum(communities[site].values()) > 0:
            intervals = bootstrap_diversity(
                communities[site].values(), replicates=bootstrap
            )
            for metric, values in intervals.items():
                uncertainty.append({"site": site, "metric": metric, **values})
        if rarefaction and sum(communities[site].values()) > 0:
            for point in rarefaction_curve(
                communities[site].values(), points=rarefaction
            ):
                rarefaction_rows.append({"site": site, **point})
        if traits and sum(communities[site].values()) > 0:
            result = calculate_functional_diversity(communities[site], traits)
            functional.extend(result.to_rows(site))
        if hill_orders and sum(communities[site].values()) > 0:
            hill_profile.extend(
                {
                    "site": site,
                    "order": order,
                    "diversity": hill_number(communities[site].values(), order),
                }
                for order in hill_orders
            )
    pairwise: list[dict[str, object]] = []
    for first, second in combinations(sorted(communities), 2):
        try:
            result = compare_communities(communities[first], communities[second])
            pairwise.append({"site_a": first, "site_b": second, **result.to_dict()})
        except ValueError:
            pairwise.append({"site_a": first, "site_b": second, "status": "undefined"})
    ordination: list[dict[str, object]] = []
    ordination_axes: list[dict[str, object]] = []
    ordination_diagnostics: list[dict[str, object]] = []
    pcoa_result = None
    if pcoa_axes:
        pcoa_result = community_pcoa(
            communities,
            metric=normalized_metric,
            dimensions=pcoa_axes,
            correction=normalized_pcoa_correction,
        )
        ordination = pcoa_result.coordinate_rows()
        for row in ordination:
            site = str(row["site"])
            row.update(
                {
                    f"meta_{key}": value
                    for key, value in site_metadata.get(site, {}).items()
                }
            )
            if group_by:
                row["group_by"] = group_by
                row["group"] = site_metadata.get(site, {}).get(group_by, "")
        ordination_axes = pcoa_result.axis_rows()
        ordination_diagnostics = [pcoa_result.diagnostic_row(metric=normalized_metric)]
    dataset = summarize_dataset(communities).to_dict()
    non_empty_communities = [
        community
        for community in communities.values()
        if sum(community.values()) > 0
    ]
    if non_empty_communities and all(
        float(value).is_integer()
        for community in non_empty_communities
        for value in community.values()
    ):
        standardized_size = int(
            min(sum(community.values()) for community in non_empty_communities)
        )
        dataset["standardized_sample_size"] = standardized_size
        standardized = [
            expected_richness(community.values(), standardized_size)
            for community in non_empty_communities
        ]
        dataset["mean_standardized_richness"] = sum(standardized) / len(standardized)
    coverage_hill: list[dict[str, object]] = []
    coverage_curves: list[dict[str, object]] = []
    resolved_target_coverage: float | str = ""
    if enable_coverage:
        resolved_target_coverage, standardized_rows = standardize_by_coverage(
            communities, target_coverage=target_coverage
        )
        coverage_hill = [row.to_dict() for row in standardized_rows]
        curve_points = max(16, rarefaction) if rarefaction else 16
        for site in sorted(communities):
            raw_vals = list(communities[site].values())
            if (
                sum(float(v) for v in raw_vals) >= 2
                and all(float(v).is_integer() for v in raw_vals)
            ):
                for point in hill_rarefaction_extrapolation(
                    raw_vals, points=curve_points
                ):
                    coverage_curves.append({"site": site, **point.to_dict()})
    metadata: dict[str, object] = {
        "ecotally_version": __version__,
        "source_file": path.name,
        "source_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "input_layout": layout,
        "bootstrap_replicates": bootstrap,
        "rarefaction_points": rarefaction,
        "coverage_standardization": enable_coverage,
        "target_coverage": resolved_target_coverage,
        "traits_standardized": standardize_trait_values,
        "hill_orders": ",".join(str(order) for order in (hill_orders or [])),
        "lcbd_permutations": lcbd_permutations,
        "group_by": group_by or "",
        "group_permutations": group_permutations,
        "group_metric": group_metric,
        "pcoa_axes": pcoa_axes,
        "pcoa_metric": normalized_metric if pcoa_axes else "",
        "pcoa_correction": normalized_pcoa_correction if (pcoa_axes or effective_permdisp_permutations) else "",
        "multivariate_metric": normalized_metric,
        "permanova_permutations": permanova_permutations,
        "permanova_seed": permanova_seed,
        "permdisp_permutations": effective_permdisp_permutations,
        "permdisp_center": (
            normalized_permdisp_center if effective_permdisp_permutations else ""
        ),
        "permdisp_coordinate_space": (
            (
                "lingoes_corrected_pcoa_axes"
                if normalized_pcoa_correction == "lingoes"
                else (
                    "cailliez_corrected_pcoa_axes"
                    if normalized_pcoa_correction == "cailliez"
                    else "positive_pcoa_axes"
                )
            )
            if effective_permdisp_permutations
            else ""
        ),
        "pairwise_permanova": pairwise_permanova,
        "pairwise_p_adjust_method": "holm" if pairwise_permanova else "",
        "pairwise_permdisp": pairwise_permdisp,
        "pairwise_permdisp_p_adjust_method": ("holm" if pairwise_permdisp else ""),
        "permutation_block": permutation_block or "",
        "envfit_fields": ",".join(requested_envfit_fields),
        "envfit_permutations": (
            envfit_permutations if requested_envfit_fields else 0
        ),
        "envfit_seed": envfit_seed if requested_envfit_fields else "",
        "envfit_p_adjust_method": ("holm" if requested_envfit_fields else ""),
        "dbrda_fields": ",".join(requested_dbrda_fields),
        "dbrda_permutations": (dbrda_permutations if requested_dbrda_fields else 0),
        "dbrda_seed": dbrda_seed if requested_dbrda_fields else "",
        "indval_permutations": indval_permutations,
        "indval_seed": indval_seed if indval_permutations else "",
        "mantel_fields": ",".join(requested_mantel_fields),
        "mantel_method": mantel_method if requested_mantel_fields else "",
        "mantel_alternative": (
            mantel_alternative.replace("-", "_") if requested_mantel_fields else ""
        ),
        "mantel_permutations": (mantel_permutations if requested_mantel_fields else 0),
        "mantel_seed": mantel_seed if requested_mantel_fields else "",
    }
    if traits_path:
        metadata["traits_file"] = traits_path.name
        metadata["traits_sha256"] = hashlib.sha256(traits_path.read_bytes()).hexdigest()
    if site_metadata_path:
        metadata["site_metadata_file"] = site_metadata_path.name
        metadata["site_metadata_sha256"] = hashlib.sha256(
            site_metadata_path.read_bytes()
        ).hexdigest()
    metadata_issues: list[dict[str, str]] = []
    for site in sorted(set(communities) - set(site_metadata)):
        if site_metadata_path:
            metadata_issues.append(
                {
                    "severity": "warning",
                    "code": "missing_site_metadata",
                    "site": site,
                    "message": "Observation site has no matching metadata row.",
                }
            )
    for site in sorted(set(site_metadata) - set(communities)):
        metadata_issues.append(
            {
                "severity": "info",
                "code": "unused_site_metadata",
                "site": site,
                "message": "Metadata site has no observations.",
            }
        )
    known_fields = {field for values in site_metadata.values() for field in values}
    if permutation_block and permutation_block not in known_fields:
        raise ValueError(f"site metadata has no field '{permutation_block}'")
    for field in requested_mantel_fields:
        if field not in known_fields:
            raise ValueError(f"site metadata has no field '{field}'")
    for field in requested_envfit_fields:
        if field not in known_fields:
            raise ValueError(f"site metadata has no field '{field}'")
    for field in requested_dbrda_fields:
        if field not in known_fields:
            raise ValueError(f"site metadata has no field '{field}'")

    group_summary: list[dict[str, object]] = []
    if group_by:
        if group_by not in known_fields:
            raise ValueError(f"site metadata has no field '{group_by}'")
        groups: dict[str, dict[str, dict[str, float]]] = {}
        for site, community in communities.items():
            group = site_metadata.get(site, {}).get(group_by, "")
            if group:
                groups.setdefault(group, {})[site] = community
        if not groups:
            raise ValueError(f"site metadata field '{group_by}' has no usable values")
        for group, group_communities in sorted(groups.items()):
            result = summarize_dataset(group_communities).to_dict()
            group_summary.append({"group_by": group_by, "group": group, **result})
    groups_by_site = (
        {
            site: values.get(group_by, "")
            for site, values in site_metadata.items()
        }
        if group_by
        else {}
    )
    group_test: list[dict[str, object]] = []
    if group_permutations and group_by:
        values_by_site = {
            str(row["site"]): float(row[group_metric])
            for row in sites
            if group_metric in row
        }
        group_test.append(
            permutation_group_difference(
                values_by_site,
                groups_by_site,
                metric=group_metric,
                permutations=group_permutations,
            )
        )
    permanova: list[dict[str, object]] = []
    permanova_groups: list[dict[str, object]] = []
    permutation_blocks: list[dict[str, object]] = []
    blocks_by_site = (
        {
            site: values.get(permutation_block, "")
            for site, values in site_metadata.items()
        }
        if permutation_block
        else None
    )
    if permanova_permutations and group_by:
        result = one_way_permanova(
            communities,
            groups_by_site,
            group_by=group_by,
            permutations=permanova_permutations,
            seed=permanova_seed,
            metric=normalized_metric,
            permutation_blocks_by_site=blocks_by_site,
            permutation_block=permutation_block,
        )
        permanova = [result.to_dict()]
        permanova_groups = result.group_rows()
        permutation_blocks = result.permutation_block_rows()
    permdisp: list[dict[str, object]] = []
    permdisp_groups: list[dict[str, object]] = []
    permdisp_sites: list[dict[str, object]] = []
    if effective_permdisp_permutations and group_by:
        try:
            dispersion = bray_curtis_permdisp(
                communities,
                groups_by_site,
                group_by=group_by,
                permutations=effective_permdisp_permutations,
                seed=permanova_seed,
                center=normalized_permdisp_center,
                metric=normalized_metric,
                correction=normalized_pcoa_correction,
                permutation_blocks_by_site=blocks_by_site,
                permutation_block=permutation_block,
            )
        except PermdispNotComputableError as exc:
            row: dict[str, object] = {
                "group_by": group_by,
                "metric": normalized_metric,
                "center": normalized_permdisp_center,
                "coordinate_space": "positive_pcoa_axes",
                "status": "not_computable",
                "message": str(exc),
            }
            if exc.permutation_design is not None:
                row.update(exc.permutation_design.summary_dict())
                if not permutation_blocks:
                    permutation_blocks = exc.permutation_design.block_rows(
                        group_by=group_by
                    )
            permdisp = [row]
        else:
            permdisp = [dispersion.to_dict()]
            permdisp_groups = dispersion.group_rows()
            permdisp_sites = dispersion.site_rows()
            if not permutation_blocks:
                permutation_blocks = dispersion.permutation_block_rows()
    pairwise_permanova_rows: list[dict[str, object]] = []
    pairwise_permutation_blocks: list[dict[str, object]] = []
    if pairwise_permanova and group_by:
        comparisons = pairwise_bray_curtis_permanova(
            communities,
            groups_by_site,
            group_by=group_by,
            permutations=permanova_permutations,
            seed=permanova_seed,
            metric=normalized_metric,
            permutation_blocks_by_site=blocks_by_site,
            permutation_block=permutation_block,
        )
        pairwise_permanova_rows = [comparison.to_dict() for comparison in comparisons]
        pairwise_permutation_blocks = [
            row
            for comparison in comparisons
            for row in comparison.permutation_block_rows()
        ]
    pairwise_permdisp_rows: list[dict[str, object]] = []
    pairwise_permdisp_groups: list[dict[str, object]] = []
    pairwise_permdisp_sites: list[dict[str, object]] = []
    pairwise_permdisp_blocks: list[dict[str, object]] = []
    if pairwise_permdisp and group_by:
        dispersion_comparisons = pairwise_bray_curtis_permdisp(
            communities,
            groups_by_site,
            group_by=group_by,
            permutations=effective_permdisp_permutations,
            seed=permanova_seed,
            center=normalized_permdisp_center,
            metric=normalized_metric,
            correction=normalized_pcoa_correction,
            permutation_blocks_by_site=blocks_by_site,
            permutation_block=permutation_block,
        )
        pairwise_permdisp_rows = [
            comparison.to_dict() for comparison in dispersion_comparisons
        ]
        pairwise_permdisp_groups = [
            row
            for comparison in dispersion_comparisons
            for row in comparison.group_rows()
        ]
        pairwise_permdisp_sites = [
            row
            for comparison in dispersion_comparisons
            for row in comparison.site_rows()
        ]
        pairwise_permdisp_blocks = [
            row
            for comparison in dispersion_comparisons
            for row in comparison.permutation_block_rows()
        ]
    envfit: list[dict[str, object]] = []
    envfit_sites: list[dict[str, object]] = []
    envfit_blocks: list[dict[str, object]] = []
    if requested_envfit_fields:
        vector_comparisons = bray_curtis_pcoa_envfit(
            communities,
            site_metadata,
            environment_fields=requested_envfit_fields,
            pcoa=pcoa_result,
            metric=normalized_metric,
            dimensions=pcoa_axes,
            permutations=envfit_permutations,
            seed=envfit_seed,
            permutation_blocks_by_site=blocks_by_site,
            permutation_block=permutation_block,
        )
        envfit = [comparison.to_dict() for comparison in vector_comparisons]
        envfit_sites = [
            row for comparison in vector_comparisons for row in comparison.site_rows()
        ]
        envfit_blocks = [
            row
            for comparison in vector_comparisons
            for row in comparison.permutation_block_rows()
        ]
    dbrda: list[dict[str, object]] = []
    dbrda_axes: list[dict[str, object]] = []
    dbrda_sites: list[dict[str, object]] = []
    dbrda_biplot: list[dict[str, object]] = []
    dbrda_terms: list[dict[str, object]] = []
    dbrda_blocks: list[dict[str, object]] = []
    if requested_dbrda_fields:
        constrained = community_dbrda(
            communities,
            site_metadata,
            environment_fields=requested_dbrda_fields,
            metric=normalized_metric,
            correction=normalized_pcoa_correction,
            permutations=dbrda_permutations,
            seed=dbrda_seed,
            permutation_blocks_by_site=blocks_by_site,
            permutation_block=permutation_block,
        )
        dbrda = [constrained.to_dict()]
        dbrda_axes = constrained.axis_rows()
        dbrda_sites = constrained.site_rows()
        for row in dbrda_sites:
            site = str(row["site"])
            if group_by:
                row["group_by"] = group_by
                row["group"] = site_metadata.get(site, {}).get(group_by, "")
        dbrda_biplot = constrained.biplot_rows()
        dbrda_terms = constrained.term_rows()
        dbrda_blocks = constrained.permutation_block_rows()
    indicator_species: list[dict[str, object]] = []
    if indval_permutations and group_by:
        indval_entries = indicator_species_analysis(
            communities,
            groups_by_site,
            group_by=group_by,
            permutations=indval_permutations,
            seed=indval_seed,
            permutation_blocks_by_site=blocks_by_site,
            permutation_block=permutation_block,
        )
        indicator_species = [entry.to_dict() for entry in indval_entries]
    mantel: list[dict[str, object]] = []
    mantel_sites: list[dict[str, object]] = []
    mantel_distances: list[dict[str, object]] = []
    mantel_blocks: list[dict[str, object]] = []
    for field in requested_mantel_fields:
        association = bray_curtis_environment_mantel(
            communities,
            site_metadata,
            environment_field=field,
            metric=normalized_metric,
            method=mantel_method,
            alternative=mantel_alternative,
            permutations=mantel_permutations,
            seed=mantel_seed,
            permutation_blocks_by_site=blocks_by_site,
            permutation_block=permutation_block,
        )
        mantel.append(association.to_dict())
        mantel_sites.extend(association.site_rows())
        mantel_distances.extend(association.distance_rows())
        mantel_blocks.extend(association.permutation_block_rows())
    contributions = beta_contributions(communities)
    return {
        "metadata": [metadata],
        "dataset": [dataset],
        "sites": sites,
        "species": summarize_species(communities),
        "rank_abundance": rank_abundance(communities),
        "pairwise": pairwise,
        "ordination": ordination,
        "ordination_axes": ordination_axes,
        "ordination_diagnostics": ordination_diagnostics,
        "quality": [issue.to_dict() for issue in audit_communities(communities)],
        "uncertainty": uncertainty,
        "rarefaction": rarefaction_rows,
        "coverage_hill": coverage_hill,
        "coverage_curves": coverage_curves,
        "functional": functional,
        "hill_profile": hill_profile,
        "lcbd": contributions["lcbd"],
        "scbd": contributions["scbd"],
        "lcbd_significance": (
            lcbd_significance(communities, permutations=lcbd_permutations)
            if lcbd_permutations
            else []
        ),
        "metadata_issues": metadata_issues,
        "group_summary": group_summary,
        "group_test": group_test,
        "permanova": permanova,
        "permanova_groups": permanova_groups,
        "permutation_blocks": permutation_blocks,
        "permdisp": permdisp,
        "permdisp_groups": permdisp_groups,
        "permdisp_sites": permdisp_sites,
        "pairwise_permanova": pairwise_permanova_rows,
        "pairwise_permutation_blocks": pairwise_permutation_blocks,
        "pairwise_permdisp": pairwise_permdisp_rows,
        "pairwise_permdisp_groups": pairwise_permdisp_groups,
        "pairwise_permdisp_sites": pairwise_permdisp_sites,
        "pairwise_permdisp_blocks": pairwise_permdisp_blocks,
        "mantel": mantel,
        "mantel_sites": mantel_sites,
        "mantel_distances": mantel_distances,
        "mantel_blocks": mantel_blocks,
        "envfit": envfit,
        "envfit_sites": envfit_sites,
        "envfit_blocks": envfit_blocks,
        "dbrda": dbrda,
        "dbrda_axes": dbrda_axes,
        "dbrda_sites": dbrda_sites,
        "dbrda_biplot": dbrda_biplot,
        "dbrda_terms": dbrda_terms,
        "dbrda_blocks": dbrda_blocks,
        "indicator_species": indicator_species,
    }


def render(
    report: dict[str, list[dict[str, object]]],
    output_format: str,
    *,
    metric: str = "bray_curtis",
) -> str:
    if output_format == "json":
        return json.dumps(report, ensure_ascii=False, indent=2) + "\n"
    if output_format == "markdown":
        return render_markdown(report)
    if output_format == "matrix":
        return render_matrix(report, metric)
    if output_format == "svg":
        return render_diversity_svg(report)
    rows = report["sites"]
    return _rows_to_csv(rows)


def _rows_to_csv(rows: list[dict[str, object]]) -> str:
    if not rows:
        return ""
    from io import StringIO

    buffer = StringIO(newline="")
    columns = list(dict.fromkeys(key for row in rows for key in row))
    writer = csv.DictWriter(buffer, fieldnames=columns, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return buffer.getvalue()


def write_bundle(
    report: dict[str, list[dict[str, object]]], output_dir: Path
) -> list[str]:
    """Write a deterministic multi-file analysis bundle."""

    output_dir.mkdir(parents=True, exist_ok=True)
    written = ["report.json"]
    (output_dir / "report.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    for section, rows in report.items():
        if rows:
            filename = f"{section}.csv"
            (output_dir / filename).write_text(_rows_to_csv(rows), encoding="utf-8")
            written.append(filename)
    (output_dir / "report.md").write_text(
        render_markdown(report),
        encoding="utf-8",
    )
    written.append("report.md")
    (output_dir / "methods.md").write_text(
        render_methods(report),
        encoding="utf-8",
    )
    written.append("methods.md")
    if report.get("ordination"):
        (output_dir / "ordination.svg").write_text(
            render_ordination_svg(report),
            encoding="utf-8",
        )
        written.append("ordination.svg")
    if report.get("coverage_curves"):
        (output_dir / "rarefaction.svg").write_text(
            render_rarefaction_svg(report),
            encoding="utf-8",
        )
        written.append("rarefaction.svg")
    if report.get("dbrda") and len(report.get("dbrda_sites") or []) >= 2:
        (output_dir / "dbrda.svg").write_text(
            render_dbrda_svg(report),
            encoding="utf-8",
        )
        written.append("dbrda.svg")
    checksums = {
        filename: hashlib.sha256((output_dir / filename).read_bytes()).hexdigest()
        for filename in written
    }
    manifest = {
        "format": "ecotally-analysis-bundle",
        "version": 2,
        "ecotally_version": __version__,
        "files": written,
        "sha256": checksums,
    }
    (output_dir / "manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    return ["manifest.json", *written]


def render_matrix(report: dict[str, list[dict[str, object]]], metric: str) -> str:
    """Render a square, symmetric dissimilarity matrix as CSV."""

    field = f"{metric}_dissimilarity"
    sites = sorted(str(row["site"]) for row in report["sites"])
    values = {(site, site): 0.0 for site in sites}
    for row in report["pairwise"]:
        if field in row:
            first, second = str(row["site_a"]), str(row["site_b"])
            values[(first, second)] = values[(second, first)] = float(row[field])

    from io import StringIO

    buffer = StringIO(newline="")
    writer = csv.writer(buffer, lineterminator="\n")
    writer.writerow(["site", *sites])
    for site in sites:
        writer.writerow([site, *(values.get((site, other), "") for other in sites)])
    return buffer.getvalue()


def _display(value: object) -> str:
    text = f"{value:.4f}" if isinstance(value, float) else str(value)
    return text.replace("|", "\\|").replace("\r\n", " ").replace("\n", " ")


def _markdown_table(rows: list[dict[str, object]]) -> str:
    if not rows:
        return "_No comparisons available._\n"
    columns = list(dict.fromkeys(key for row in rows for key in row))
    lines = [
        "| " + " | ".join(columns) + " |",
        "| " + " | ".join("---" for _ in columns) + " |",
    ]
    lines.extend(
        "| " + " | ".join(_display(row.get(column, "")) for column in columns) + " |"
        for row in rows
    )
    return "\n".join(lines) + "\n"


def render_markdown(report: dict[str, list[dict[str, object]]]) -> str:
    """Render a self-contained, human-readable analysis report."""

    raw_metric = str(
        (report.get("metadata") or [{}])[0].get("multivariate_metric")
        or (report.get("metadata") or [{}])[0].get("pcoa_metric")
        or "bray_curtis"
    )
    try:
        metric_label = dissimilarity_label(raw_metric)
    except ValueError:
        metric_label = raw_metric
    permdisp_center = (report.get("permdisp") or [{}])[0].get("center", "centroid")
    pairwise_permdisp_center = (report.get("pairwise_permdisp") or [{}])[0].get(
        "center", permdisp_center
    )
    center_noun = "spatial medians" if permdisp_center == "median" else "centroids"
    pairwise_center_noun = (
        "spatial medians" if pairwise_permdisp_center == "median" else "centroids"
    )
    return (
        "# EcoTally biodiversity report\n\n"
        "## Reproducibility metadata\n\n"
        + _markdown_table(report.get("metadata", []))
        + "\n"
        "## Dataset overview\n\n" + _markdown_table(report.get("dataset", [])) + "\n"
        "## Alpha diversity and sampling completeness\n\n"
        + _markdown_table(report["sites"])
        + "\n## Species occupancy\n\n"
        + _markdown_table(report.get("species", []))
        + "\n## Rank-abundance data\n\n"
        + _markdown_table(report.get("rank_abundance", []))
        + "\n## Pairwise beta diversity\n\n"
        + _markdown_table(report["pairwise"])
        + f"\n## {metric_label} principal coordinates\n\n"
        + _markdown_table(report.get("ordination", []))
        + "\n## PCoA eigenvalues and explained proportions\n\n"
        + _markdown_table(report.get("ordination_axes", []))
        + "\n## PCoA diagnostics\n\n"
        + _markdown_table(report.get("ordination_diagnostics", []))
        + "\n## Data quality\n\n"
        + _markdown_table(report.get("quality", []))
        + "\n## Bootstrap uncertainty\n\n"
        + _markdown_table(report.get("uncertainty", []))
        + "\n## Rarefaction curves\n\n"
        + _markdown_table(report.get("rarefaction", []))
        + "\n## Equal-coverage Hill diversity (q = 0, 1, 2)\n\n"
        + _markdown_table(report.get("coverage_hill", []))
        + "\n## Coverage-based rarefaction and extrapolation curves\n\n"
        + _markdown_table(report.get("coverage_curves", []))
        + "\n## Functional diversity\n\n"
        + _markdown_table(report.get("functional", []))
        + "\n## Hill diversity profile\n\n"
        + _markdown_table(report.get("hill_profile", []))
        + "\n## Local contributions to beta diversity\n\n"
        + _markdown_table(report.get("lcbd", []))
        + "\n## Species contributions to beta diversity\n\n"
        + _markdown_table(report.get("scbd", []))
        + "\n## LCBD permutation significance\n\n"
        + _markdown_table(report.get("lcbd_significance", []))
        + "\n## Site metadata issues\n\n"
        + _markdown_table(report.get("metadata_issues", []))
        + "\n## Group summaries\n\n"
        + _markdown_table(report.get("group_summary", []))
        + "\n## Two-group permutation test\n\n"
        + _markdown_table(report.get("group_test", []))
        + "\n## One-way PERMANOVA\n\n"
        + _markdown_table(report.get("permanova", []))
        + "\n## PERMANOVA group sizes\n\n"
        + _markdown_table(report.get("permanova_groups", []))
        + "\n## Permutation blocks\n\n"
        + _markdown_table(report.get("permutation_blocks", []))
        + "\n## Pairwise post-hoc PERMANOVA with Holm adjustment\n\n"
        + _markdown_table(report.get("pairwise_permanova", []))
        + "\n## Pairwise PERMANOVA permutation blocks\n\n"
        + _markdown_table(report.get("pairwise_permutation_blocks", []))
        + "\n## Homogeneity of multivariate dispersion (PERMDISP)\n\n"
        + _markdown_table(report.get("permdisp", []))
        + "\n## PERMDISP group summaries\n\n"
        + _markdown_table(report.get("permdisp_groups", []))
        + f"\n## Site distances to group {center_noun}\n\n"
        + _markdown_table(report.get("permdisp_sites", []))
        + "\n## Pairwise PERMDISP with Holm adjustment\n\n"
        + _markdown_table(report.get("pairwise_permdisp", []))
        + "\n## Pairwise PERMDISP group summaries\n\n"
        + _markdown_table(report.get("pairwise_permdisp_groups", []))
        + f"\n## Pairwise distances to group {pairwise_center_noun}\n\n"
        + _markdown_table(report.get("pairwise_permdisp_sites", []))
        + "\n## Pairwise PERMDISP permutation blocks\n\n"
        + _markdown_table(report.get("pairwise_permdisp_blocks", []))
        + "\n## Community-environment Mantel tests\n\n"
        + _markdown_table(report.get("mantel", []))
        + "\n## Mantel site and environmental-value audit\n\n"
        + _markdown_table(report.get("mantel_sites", []))
        + "\n## Mantel paired distances\n\n"
        + _markdown_table(report.get("mantel_distances", []))
        + "\n## Mantel permutation blocks\n\n"
        + _markdown_table(report.get("mantel_blocks", []))
        + "\n## Ordination environmental vectors (envfit)\n\n"
        + _markdown_table(report.get("envfit", []))
        + "\n## Environmental vector site audit\n\n"
        + _markdown_table(report.get("envfit_sites", []))
        + "\n## Environmental vector permutation blocks\n\n"
        + _markdown_table(report.get("envfit_blocks", []))
        + "\n## Distance-based redundancy analysis (db-RDA)\n\n"
        + _markdown_table(report.get("dbrda", []))
        + "\n## db-RDA axes\n\n"
        + _markdown_table(report.get("dbrda_axes", []))
        + "\n## db-RDA marginal (Type III) predictor effects\n\n"
        + _markdown_table(report.get("dbrda_terms", []))
        + "\n## db-RDA site scores\n\n"
        + _markdown_table(report.get("dbrda_sites", []))
        + "\n## db-RDA biplot correlations\n\n"
        + _markdown_table(report.get("dbrda_biplot", []))
        + "\n## db-RDA permutation blocks\n\n"
        + _markdown_table(report.get("dbrda_blocks", []))
        + "\n## Indicator species analysis (IndVal)\n\n"
        + _markdown_table(report.get("indicator_species", []))
        + "\n_Metrics are calculated by EcoTally. See the project documentation "
        "for formulas and data conventions._\n"
    )


def render_methods(report: dict[str, list[dict[str, object]]]) -> str:
    """Render manuscript-ready methods text with parameters and caveats."""

    metadata = (report.get("metadata") or [{}])[0]
    raw_metric = str(
        metadata.get("multivariate_metric")
        or metadata.get("pcoa_metric")
        or "bray_curtis"
    )
    try:
        metric_label = dissimilarity_label(raw_metric)
    except ValueError:
        metric_label = raw_metric
    pcoa_axes = int(metadata.get("pcoa_axes", 0) or 0)
    permanova = (report.get("permanova") or [{}])[0]
    permdisp = (report.get("permdisp") or [{}])[0]
    pairwise_results = report.get("pairwise_permanova") or []
    pairwise_dispersion_results = report.get("pairwise_permdisp") or []
    mantel_results = report.get("mantel") or []
    envfit_results = report.get("envfit") or []
    dbrda_results = report.get("dbrda") or []
    indicator_results = report.get("indicator_species") or []
    permutation_result = permanova or permdisp
    if permutation_result.get("permutation_scheme") == "within_blocks":
        permutation_wording = (
            "Treatment labels were permuted only within "
            f"{permutation_result['permutation_block_count']} levels of "
            f"`{permutation_result['permutation_block']}`; "
            f"{permutation_result['exchangeable_block_count']} blocks allowed "
            "label exchange."
        )
    else:
        permutation_wording = "Labels were permuted without block restrictions."
    lines = [
        "# Reproducible methods text",
        "",
        "## Suggested manuscript wording",
        "",
        (
            "Community diversity was calculated with EcoTally "
            f"v{metadata.get('ecotally_version', __version__)}. Species richness, "
            "Shannon entropy, Simpson diversity (1 − Σp²), inverse Simpson "
            "diversity, and Pielou evenness were calculated from site-level "
            "abundances."
        ),
    ]
    coverage_hill_rows = report.get("coverage_hill") or []
    if coverage_hill_rows:
        target_cov = coverage_hill_rows[0].get("target_coverage", "")
        ok_sites = [r for r in coverage_hill_rows if r.get("status") == "ok"]
        extrap_count = sum(1 for r in ok_sites if r.get("method") == "extrapolated")
        lines.append(
            "Sample-completeness standardization followed the Chao & Jost "
            "(2012) and Chao et al. (2014) coverage-based rarefaction and "
            f"extrapolation framework for Hill numbers q = 0, 1, and 2 at target "
            f"coverage C = {float(target_cov):.4f} ({len(ok_sites)} computable "
            f"site(s), {extrap_count} extrapolated within the 2× reference "
            "sample-size limit; exported in `coverage_hill.csv`, "
            "`coverage_curves.csv`, and `rarefaction.svg`)."
        )
    if pcoa_axes:
        corr_name = str(metadata.get("pcoa_correction", "none") or "none")
        corr_clause = (
            f" with {corr_name.capitalize()} negative-eigenvalue correction"
            if corr_name in {"lingoes", "cailliez"}
            else ""
        )
        lines.append(
            "Compositional differences among sites were summarized by principal "
            f"coordinates analysis (PCoA) of {metric_label} dissimilarities{corr_clause}. "
            f"The exported score table contains the first {pcoa_axes} requested "
            "axis/axes; axis proportions use the sum of positive eigenvalues."
        )
    if permanova:
        lines.append(
            "Differences in community composition among "
            f"{permanova['group_count']} levels of "
            f"`{permanova['group_by']}` were tested with one-way PERMANOVA on "
            f"{metric_label} dissimilarities "
            f"(pseudo-F = {float(permanova['pseudo_f']):.4g}, "
            f"R² = {float(permanova['r_squared']):.4g}, "
            f"p = {float(permanova['p_value']):.4g}; "
            f"{permanova['permutation_mode']}, "
            f"{permanova['permutations_evaluated']} labelings/permutations, "
            f"seed {permanova['seed']})."
        )
    if pairwise_results:
        computable = [row for row in pairwise_results if row.get("status") == "ok"]
        significant = [
            row for row in computable if bool(row.get("significant_adjusted"))
        ]
        not_computable = [row for row in pairwise_results if row.get("status") != "ok"]
        family_size = int(
            pairwise_results[0].get("adjustment_family_size", len(pairwise_results))
        )
        lines.append(
            "Post-hoc pairwise PERMANOVA comparisons were calculated for all "
            f"group pairs. The Holm family contained {family_size} requested "
            f"hypotheses, of which {len(computable)} were computable; unavailable "
            "pairs were conservatively treated as non-rejected. Holm's step-down "
            "family-wise procedure used alpha = 0.05. Pair-specific sample "
            "sizes, pseudo-F, R², raw and adjusted p-values, permutation counts, "
            "and exchangeability audits are reported in "
            "`pairwise_permanova.csv`."
        )
        if significant:
            lines.append(
                "Pairs meeting the Holm-adjusted 0.05 threshold were "
                + "; ".join(
                    f"{row['group_a']} vs {row['group_b']} "
                    f"(adjusted p = {float(row['p_value_adjusted']):.4g})"
                    for row in significant
                )
                + "."
            )
        if not_computable:
            lines.append(
                f"{len(not_computable)} requested pairwise comparison(s) were "
                "not computable under the supplied data or permutation design "
                "and remain visible with reasons in the exported table."
            )
    if permdisp and permdisp.get("status") != "not_computable":
        permdisp_center_label = (
            "spatial-median"
            if permdisp.get("center") == "median"
            else "centroid-based"
        )
        lines.append(
            "Homogeneity of multivariate dispersion was assessed with "
            f"{permdisp_center_label} PERMDISP in the positive-eigenvalue {metric_label} "
            "PCoA coordinate space "
            f"(F = {float(permdisp['f_value']):.4g}, "
            f"p = {float(permdisp['p_value']):.4g}; "
            f"{permdisp['permutation_mode']}, "
            f"{permdisp['permutations_evaluated']} labelings/permutations, "
            f"seed {permdisp['seed']})."
        )
    elif permdisp:
        lines.append(
            "PERMDISP was requested but was not computable for this dataset: "
            f"{permdisp.get('message', 'insufficient dispersion information')}."
        )
    if pairwise_dispersion_results:
        computable_dispersion = [
            row for row in pairwise_dispersion_results if row.get("status") == "ok"
        ]
        significant_dispersion = [
            row
            for row in computable_dispersion
            if bool(row.get("significant_adjusted"))
        ]
        failed_dispersion = len(pairwise_dispersion_results) - len(
            computable_dispersion
        )
        dispersion_family_size = int(
            pairwise_dispersion_results[0].get(
                "adjustment_family_size", len(pairwise_dispersion_results)
            )
        )
        pairwise_center_label = (
            "spatial-median"
            if pairwise_dispersion_results[0].get("center") == "median"
            else "centroid"
        )
        lines.append(
            f"Pairwise {pairwise_center_label} PERMDISP diagnostics were calculated in the "
            f"positive-eigenvalue {metric_label} PCoA space. The Holm family "
            f"contained {dispersion_family_size} requested hypotheses; "
            f"{len(computable_dispersion)} were computable and unavailable "
            "pairs were conservatively non-rejected. Group distance summaries, "
            "site distances, raw and adjusted p-values, and permutation audits "
            "are reported in `pairwise_permdisp.csv` and its companion tables."
        )
        if significant_dispersion:
            lines.append(
                "Pairs with unequal dispersion at the Holm-adjusted 0.05 "
                "threshold were "
                + "; ".join(
                    f"{row['group_a']} vs {row['group_b']} "
                    f"(adjusted p = {float(row['p_value_adjusted']):.4g})"
                    for row in significant_dispersion
                )
                + "."
            )
        if failed_dispersion:
            lines.append(
                f"{failed_dispersion} requested pairwise dispersion "
                "comparison(s) were not computable and remain visible with "
                "reasons in the exported table."
            )
    if permanova or permdisp:
        lines.append(permutation_wording)
    for mantel in mantel_results:
        if mantel.get("permutation_scheme") == "within_blocks":
            mantel_permutation_text = (
                "Rows and columns of the environmental distance matrix were "
                f"permuted only within {mantel['permutation_block_count']} "
                f"levels of `{mantel['permutation_block']}`."
            )
        else:
            mantel_permutation_text = (
                "Rows and columns of the environmental distance matrix were "
                "permuted without block restrictions."
            )
        lines.append(
            f"The association between {metric_label} community dissimilarity and "
            "absolute pairwise differences in "
            f"`{mantel['environment_field']}` was assessed with a "
            f"{mantel['method']} Mantel test using the "
            f"{mantel['alternative']} alternative "
            f"(r = {float(mantel['mantel_r']):.4g}, "
            f"p = {float(mantel['p_value']):.4g}; "
            f"{mantel['permutation_mode']}, "
            f"{mantel['permutations_evaluated']} permutations, "
            f"seed {mantel['seed']}). {mantel_permutation_text}"
        )
    if envfit_results:
        computable_vectors = [
            row for row in envfit_results if row.get("status") == "ok"
        ]
        significant_vectors = [
            row for row in computable_vectors if bool(row.get("significant_adjusted"))
        ]
        unavailable_vectors = len(envfit_results) - len(computable_vectors)
        vector_family_size = int(
            envfit_results[0].get("adjustment_family_size", len(envfit_results))
        )
        lines.append(
            "Continuous environmental gradients were fitted as linear vectors "
            f"onto the {metric_label} PCoA site scores (`envfit`), scaling vector "
            "lengths by sqrt(R²) and assessing significance via site "
            f"permutations across a Holm-adjusted family of {vector_family_size} "
            f"requested field(s) ({len(computable_vectors)} computable; alpha = 0.05). "
            "Direction cosines, arrow coordinates, raw and Holm-adjusted p-values, "
            "and site exclusions are exported in `envfit.csv` and `envfit_sites.csv`."
        )
        if significant_vectors:
            lines.append(
                "Environmental vectors meeting the Holm-adjusted 0.05 threshold were "
                + "; ".join(
                    f"`{row['environment_field']}` "
                    f"(R² = {float(row['r_squared']):.4g}, "
                    f"adjusted p = {float(row['p_value_adjusted']):.4g})"
                    for row in significant_vectors
                )
                + "."
            )
        if unavailable_vectors:
            lines.append(
                f"{unavailable_vectors} requested environmental vector(s) were "
                "not computable and remain visible with reasons in `envfit.csv`."
            )
    if dbrda_results:
        db = dbrda_results[0]
        corr_clause = (
            f" with {str(db['correction']).capitalize()} correction"
            if db.get("correction") in {"lingoes", "cailliez"}
            else ""
        )
        lines.append(
            f"Distance-based redundancy analysis (db-RDA; Legendre & Anderson 1999) "
            f"constrained {metric_label} dissimilarities{corr_clause} by "
            f"`{db['environment_fields']}` across {db['site_count']} sites "
            f"(R² = {float(db['r_squared']):.4g}, Peres-Neto adjusted R² = "
            f"{float(db['adjusted_r_squared']):.4g}, pseudo-F = "
            f"{float(db['pseudo_f']):.4g}, p = {float(db['p_value']):.4g}; "
            f"{db['permutation_mode']}, {db['permutations_evaluated']} permutations, "
            f"seed {db['seed']}). Marginal Type III term tests with Holm adjustment "
            "and biplot scores are exported in `dbrda_terms.csv`, `dbrda_biplot.csv`, "
            "and `dbrda.svg`."
        )
    if indicator_results:
        sig_bh = [r for r in indicator_results if bool(r.get("significant_bh"))]
        lines.append(
            "Indicator species analysis (IndVal; Dufrêne & Legendre 1997) "
            f"evaluated {len(indicator_results)} species across groups of "
            f"`{indicator_results[0]['group_by']}` using "
            f"{indicator_results[0]['permutations_evaluated']} "
            f"{indicator_results[0]['permutation_mode']} permutations "
            f"(seed {indicator_results[0]['seed']}), with Benjamini–Hochberg "
            f"FDR and Holm p-value adjustments ({len(sig_bh)} species met "
            "BH-FDR ≤ 0.05; exported in `indicator_species.csv`)."
        )
    lines.extend(
        (
            "",
            "## Reproducibility record",
            "",
            f"- Community file: `{metadata.get('source_file', '')}`",
            f"- Community SHA-256: `{metadata.get('source_sha256', '')}`",
            f"- Input layout: `{metadata.get('input_layout', '')}`",
            f"- Bootstrap replicates: {metadata.get('bootstrap_replicates', 0)}",
            f"- Rarefaction points: {metadata.get('rarefaction_points', 0)}",
            (
                "- Coverage standardization and target C: "
                f"{metadata.get('coverage_standardization', False)}, "
                f"{metadata.get('target_coverage', '')}"
            ),
            f"- PCoA axes requested: {pcoa_axes}",
            f"- PCoA correction: {metadata.get('pcoa_correction', '')}",
            (
                "- PERMANOVA permutations requested: "
                f"{metadata.get('permanova_permutations', 0)}"
            ),
            f"- PERMANOVA seed: {metadata.get('permanova_seed', 0)}",
            (
                "- Pairwise PERMANOVA and p adjustment: "
                f"{metadata.get('pairwise_permanova', False)}, "
                f"{metadata.get('pairwise_p_adjust_method', '')}"
            ),
            (
                "- Pairwise PERMDISP and p adjustment: "
                f"{metadata.get('pairwise_permdisp', False)}, "
                f"{metadata.get('pairwise_permdisp_p_adjust_method', '')}"
            ),
            f"- Permutation block field: {metadata.get('permutation_block', '')}",
            (
                "- PERMDISP permutations requested: "
                f"{metadata.get('permdisp_permutations', 0)}"
            ),
            (
                "- PERMDISP center and coordinates: "
                f"{metadata.get('permdisp_center', '')}, "
                f"{metadata.get('permdisp_coordinate_space', '')}"
            ),
            f"- Mantel fields: {metadata.get('mantel_fields', '')}",
            f"- Mantel method: {metadata.get('mantel_method', '')}",
            f"- Mantel alternative: {metadata.get('mantel_alternative', '')}",
            (
                "- Mantel permutations requested: "
                f"{metadata.get('mantel_permutations', 0)}"
            ),
            f"- Mantel seed: {metadata.get('mantel_seed', '')}",
            f"- Envfit fields: {metadata.get('envfit_fields', '')}",
            (
                "- Envfit permutations requested: "
                f"{metadata.get('envfit_permutations', 0)}"
            ),
            f"- Envfit seed: {metadata.get('envfit_seed', '')}",
            (
                "- Envfit p adjustment: "
                f"{metadata.get('envfit_p_adjust_method', '')}"
            ),
            f"- db-RDA fields: {metadata.get('dbrda_fields', '')}",
            (
                "- db-RDA permutations requested: "
                f"{metadata.get('dbrda_permutations', 0)}"
            ),
            f"- db-RDA seed: {metadata.get('dbrda_seed', '')}",
            (
                "- IndVal permutations requested and seed: "
                f"{metadata.get('indval_permutations', 0)}, "
                f"{metadata.get('indval_seed', '')}"
            ),
            "",
            "## Reporting cautions",
            "",
            "- PCoA is descriptive; axis orientation has no biological meaning.",
            (
                "- Bray–Curtis can yield negative PCoA eigenvalues. Inspect "
                "`ordination_diagnostics.csv` before interpreting the plot."
            ),
            (
                "- PERMANOVA can respond to differences in within-group "
                "dispersion as well as group location. Check dispersion and "
                "confirm that permutation units are exchangeable under the "
                "sampling design."
            ),
            (
                "- A significant PERMDISP result indicates unequal within-group "
                "dispersion, not a difference in group centroids; interpret a "
                "corresponding PERMANOVA cautiously."
            ),
            (
                "- Treat the Holm-adjusted p-value as the primary pairwise "
                "result. Pairwise tests should follow a pre-specified omnibus "
                "question rather than be selected after inspecting the data."
            ),
            (
                "- A Holm-significant pairwise PERMDISP indicates unequal "
                "spread for that pair, not different centroids. Interpret the "
                "matching pairwise PERMANOVA cautiously."
            ),
            (
                "- Restricted label permutations control the randomization "
                "scheme but do not fit the block as an explanatory term. Use "
                "them only when treatment labels are exchangeable within each "
                "specified block."
            ),
            (
                "- Mantel r describes association between distance matrices, "
                "not a response slope, causal effect, or independent evidence "
                "from every pairwise distance."
            ),
            (
                "- Spatial or temporal autocorrelation and shared gradients "
                "can produce a Mantel association. The test does not identify "
                "the responsible ecological mechanism."
            ),
            (
                "- P-values for multiple requested environmental fields are "
                "not multiplicity-adjusted; treat such scans as exploratory."
            ),
            (
                "- Fitted environmental vectors (`envfit`) assume linear trends "
                "within the selected PCoA axes and inherit any distortion from "
                "excluded or negative axes; treat Holm-adjusted p-values as "
                "exploratory ordination summaries rather than causal proof."
            ),
            "- Do not interpret observational group differences as causal effects.",
            "",
            "## Method references",
            "",
            (
                "- Anderson, M. J. (2001). A new method for non-parametric "
                "multivariate analysis of variance. *Austral Ecology*, 26, 32–46. "
                "https://doi.org/10.1111/j.1442-9993.2001.01070.pp.x"
            ),
            (
                "- Gower, J. C. (1966). Some distance properties of latent root "
                "and vector methods used in multivariate analysis. *Biometrika*, "
                "53, 325–338."
            ),
            (
                "- Anderson, M. J. (2006). Distance-based tests for homogeneity "
                "of multivariate dispersions. *Biometrics*, 62, 245–253. "
                "https://doi.org/10.1111/j.1541-0420.2005.00440.x"
            ),
            (
                "- Holm, S. (1979). A simple sequentially rejective multiple "
                "test procedure. *Scandinavian Journal of Statistics*, 6, "
                "65–70."
            ),
            (
                "- Legendre, P. & Anderson, M. J. (1999). Distance-based "
                "redundancy analysis: testing multispecies responses in "
                "multifactorial ecological experiments. *Ecological Monographs*, "
                "69, 1–24. https://doi.org/10.1890/"
                "0012-9615%281999%29069%5B0001%3ADBRATM%5D2.0.CO%3B2"
            ),
            (
                "- Mantel, N. (1967). The detection of disease clustering and "
                "a generalized regression approach. *Cancer Research*, 27, "
                "209–220."
            ),
            (
                "- Chao, A. & Jost, L. (2012). Coverage-based rarefaction and "
                "extrapolation: standardizing samples by completeness rather "
                "than size. *Ecology*, 93(12), 2533–2547. "
                "https://doi.org/10.1890/11-1952.1"
            ),
            (
                "- Chao, A., Gotelli, N. J., Hsieh, T. C., Sander, E. L., "
                "Ma, K. H., Colwell, R. K. & Ellison, A. M. (2014). "
                "Rarefaction and extrapolation with Hill numbers: a framework "
                "for sampling and estimation in species diversity studies. "
                "*Ecological Monographs*, 84(1), 45–67. "
                "https://doi.org/10.1890/13-0133.1"
            ),
            (
                "- Peres-Neto, P. R., Legendre, P., Dray, S. & Borcard, D. (2006). "
                "Variation partitioning of species data matrices: estimation and "
                "comparison of fractions. *Ecology*, 87(10), 2614–2625. "
                "https://doi.org/10.1890/0012-9658(2006)87[2614:VPOSDM]2.0.CO;2"
            ),
            (
                "- Dufrêne, M. & Legendre, P. (1997). Species assemblages and "
                "indicator species: the need for a flexible asymmetrical approach. "
                "*Ecological Monographs*, 67(3), 345–366. "
                "https://doi.org/10.1890/0012-9615(1997)067[0345:SAAIST]2.0.CO;2"
            ),
            (
                "- Benjamini, Y. & Hochberg, Y. (1995). Controlling the false "
                "discovery rate: a practical and powerful approach to multiple "
                "testing. *Journal of the Royal Statistical Society B*, 57(1), "
                "289–300."
            ),
            "",
        )
    )
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        report = analyze(
            args.input,
            layout=args.layout,
            metric=args.metric,
            bootstrap=args.bootstrap,
            rarefaction=args.rarefaction,
            coverage_standardization=args.coverage_standardization,
            target_coverage=args.target_coverage,
            traits_path=args.traits,
            standardize_trait_values=args.standardize_traits,
            hill_orders=args.hill_orders,
            lcbd_permutations=args.lcbd_permutations,
            site_metadata_path=args.site_metadata,
            group_by=args.group_by,
            group_permutations=args.group_permutations,
            group_metric=args.group_metric,
            pcoa_axes=args.pcoa_axes,
            pcoa_correction=args.pcoa_correction,
            permanova_permutations=args.permanova_permutations,
            permanova_seed=args.permanova_seed,
            permdisp_permutations=args.permdisp_permutations,
            permdisp_center=args.permdisp_center,
            pairwise_permanova=args.pairwise_permanova,
            pairwise_permdisp=args.pairwise_permdisp,
            permutation_block=args.permutation_block,
            envfit_fields=args.envfit_field,
            envfit_permutations=args.envfit_permutations,
            envfit_seed=args.envfit_seed,
            dbrda_fields=args.dbrda_field,
            dbrda_permutations=args.dbrda_permutations,
            dbrda_seed=args.dbrda_seed,
            indval_permutations=args.indval_permutations,
            indval_seed=args.indval_seed,
            mantel_fields=args.mantel_field,
            mantel_method=args.mantel_method,
            mantel_alternative=args.mantel_alternative,
            mantel_permutations=args.mantel_permutations,
            mantel_seed=args.mantel_seed,
        )
        if args.format == "bundle":
            if not args.output:
                raise ValueError("bundle format requires --output DIRECTORY")
            write_bundle(report, args.output)
            return 0
        content = render(report, args.format, metric=args.metric)
        if args.output:
            args.output.write_text(content, encoding="utf-8")
        else:
            sys.stdout.write(content)
        return 0
    except (OSError, ValueError) as exc:
        print(f"ecotally: error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
