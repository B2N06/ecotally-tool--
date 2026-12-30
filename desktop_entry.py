"""PyInstaller entry point for the EcoTally desktop application."""

import sys


def _self_test() -> int:
    """Exercise the packaged analysis path without opening a window."""
    from pathlib import Path
    from tempfile import TemporaryDirectory

    from ecotally.association import (
        bray_curtis_environment_mantel,
        bray_curtis_pcoa_envfit,
    )
    from ecotally.cli import analyze
    from ecotally.constrained import community_dbrda
    from ecotally.coverage import standardize_by_coverage
    from ecotally.desktop import analysis_options
    from ecotally.indicator import indicator_species_analysis
    from ecotally.inference import (
        bray_curtis_permdisp,
        pairwise_bray_curtis_permanova,
        pairwise_bray_curtis_permdisp,
    )

    if getattr(sys, "frozen", False):
        from tkinter import Tk

        root = Tk()
        root.withdraw()
        root.update_idletasks()
        root.destroy()

    with TemporaryDirectory(prefix="ecotally-self-test-") as directory:
        source = Path(directory) / "observations.csv"
        source.write_text(
            "site,species,abundance\n"
            "forest,oak,3\n"
            "forest,birch,1\n"
            "meadow,grass,4\n"
            "meadow,clover,2\n",
            encoding="utf-8",
        )
        report = analyze(source, pcoa_axes=2)
    sites = report.get("sites", [])
    if len(sites) != 2:
        raise RuntimeError("Packaged analysis self-test returned unexpected results")
    if len(report.get("ordination", [])) != 2:
        raise RuntimeError("Packaged PCoA self-test returned unexpected results")
    communities = {
        "a1": {"x": 9, "y": 1},
        "a2": {"x": 7, "y": 3},
        "a3": {"x": 6, "y": 4},
        "b1": {"x": 4, "y": 6},
        "b2": {"x": 2, "y": 8},
        "b3": {"x": 1, "y": 9},
    }
    groups = {site: site[0].upper() for site in communities}
    pairs = {site: f"pair-{site[1]}" for site in communities}
    dispersion = bray_curtis_permdisp(
        communities,
        groups,
        group_by="habitat",
        permutations=99,
        permutation_blocks_by_site=pairs,
        permutation_block="pair",
    )
    if (
        dispersion.site_count != 6
        or dispersion.center != "centroid"
        or dispersion.permutation_design.scheme != "within_blocks"
        or dispersion.permutations_evaluated != 8
    ):
        raise RuntimeError("Packaged PERMDISP self-test returned unexpected results")
    median_dispersion = bray_curtis_permdisp(
        communities,
        groups,
        group_by="habitat",
        permutations=99,
        center="median",
        permutation_blocks_by_site=pairs,
        permutation_block="pair",
    )
    if (
        median_dispersion.site_count != 6
        or median_dispersion.center != "median"
        or median_dispersion.permutations_evaluated != 8
    ):
        raise RuntimeError(
            "Packaged spatial-median PERMDISP self-test returned unexpected results"
        )
    metadata = {
        site: {"elevation": str(100 + index * 10)}
        for index, site in enumerate(communities)
    }
    association = bray_curtis_environment_mantel(
        communities,
        metadata,
        environment_field="elevation",
        permutations=99,
        permutation_blocks_by_site=pairs,
        permutation_block="pair",
    )
    if (
        association.site_count != 6
        or association.permutation_design.scheme != "within_blocks"
        or association.permutations_evaluated != 8
    ):
        raise RuntimeError("Packaged Mantel self-test returned unexpected results")
    vectors = bray_curtis_pcoa_envfit(
        communities,
        metadata,
        environment_fields=["elevation"],
        permutations=99,
        permutation_blocks_by_site=pairs,
        permutation_block="pair",
    )
    vector_row = vectors[0].to_dict()
    if (
        len(vectors) != 1
        or vector_row["status"] != "ok"
        or vector_row["adjustment_family_size"] != 1
        or vector_row["permutations_evaluated"] != 8
    ):
        raise RuntimeError("Packaged envfit self-test returned unexpected results")
    target_cov, cov_rows = standardize_by_coverage(communities)
    if not (0.0 < target_cov <= 1.0) or len(cov_rows) != 6:
        raise RuntimeError("Packaged coverage standardization self-test failed")
    dbrda = community_dbrda(
        communities,
        metadata,
        environment_fields=["elevation"],
        correction="lingoes",
        permutations=99,
        permutation_blocks_by_site=pairs,
        permutation_block="pair",
    )
    if dbrda.site_count != 6 or dbrda.correction != "lingoes":
        raise RuntimeError("Packaged db-RDA self-test failed")
    indicators = indicator_species_analysis(
        communities,
        groups,
        group_by="habitat",
        permutations=99,
        permutation_blocks_by_site=pairs,
        permutation_block="pair",
    )
    if len(indicators) != 2:
        raise RuntimeError("Packaged IndVal self-test failed")
    pairwise = pairwise_bray_curtis_permanova(
        communities,
        groups,
        group_by="habitat",
        permutations=99,
        permutation_blocks_by_site=pairs,
        permutation_block="pair",
    )
    pairwise_row = pairwise[0].to_dict()
    if (
        len(pairwise) != 1
        or pairwise_row["status"] != "ok"
        or pairwise_row["adjustment_family_size"] != 1
        or pairwise_row["unique_labelings"] != 8
    ):
        raise RuntimeError(
            "Packaged pairwise PERMANOVA self-test returned unexpected results"
        )
    pairwise_dispersion = pairwise_bray_curtis_permdisp(
        communities,
        groups,
        group_by="habitat",
        permutations=99,
        permutation_blocks_by_site=pairs,
        permutation_block="pair",
    )
    pairwise_dispersion_row = pairwise_dispersion[0].to_dict()
    if (
        len(pairwise_dispersion) != 1
        or pairwise_dispersion_row["status"] != "ok"
        or pairwise_dispersion_row["adjustment_family_size"] != 1
        or pairwise_dispersion_row["unique_labelings"] != 8
    ):
        raise RuntimeError(
            "Packaged pairwise PERMDISP self-test returned unexpected results"
        )
    options = analysis_options(
        sampling=False,
        uncertainty=False,
        hill_profile=False,
        traits_path=None,
    )
    if options["bootstrap"] != 0:
        raise RuntimeError("Packaged desktop option mapping is unavailable")
    return 0


def _main() -> int:
    if "--self-test" in sys.argv[1:]:
        return _self_test()

    from ecotally.desktop import main

    main()
    return 0


if __name__ == "__main__":
    raise SystemExit(_main())
