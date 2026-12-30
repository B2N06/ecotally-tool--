"""Small, transparent tools for community ecology."""

__version__ = "0.40.0"

from .association import (
    EnvironmentVectorComparison,
    EnvironmentVectorNotComputableError,
    EnvironmentVectorResult,
    MantelResult,
    MatrixPermutationDesign,
    bray_curtis_environment_mantel,
    bray_curtis_pcoa_envfit,
    fit_environment_vector,
    mantel_test,
)
from .beta import (
    PairwiseResult,
    community_dissimilarity,
    compare_communities,
)
from .constrained import (
    DbRDAMarginalTerm,
    DbRDAResult,
    community_dbrda,
    distance_based_rda,
)
from .contribution import beta_contributions, lcbd_significance
from .coverage import (
    CoverageCurvePoint,
    CoverageStandardizedSite,
    chao_jost_coverage,
    hill_at_sample_size,
    hill_rarefaction_extrapolation,
    sample_coverage_at_size,
    standardize_by_coverage,
)
from .diversity import DiversityResult, calculate_diversity, hill_number
from .estimation import RichnessEstimate, estimate_richness, rarefaction_curve
from .functional import (
    FunctionalResult,
    calculate_functional_diversity,
    standardize_traits,
)
from .indicator import IndicatorSpeciesEntry, indicator_species_analysis
from .inference import (
    PairwisePermanovaComparison,
    PairwisePermdispComparison,
    PermanovaResult,
    PermdispNotComputableError,
    PermdispResult,
    PermutationDesign,
    bh_adjust,
    bray_curtis_permdisp,
    holm_adjust,
    one_way_permanova,
    one_way_permdisp,
    pairwise_bray_curtis_permanova,
    pairwise_bray_curtis_permdisp,
    permutation_group_difference,
)
from .ordination import (
    PCoAResult,
    bray_curtis_pcoa,
    community_pcoa,
    principal_coordinates,
)
from .quality import QualityIssue, audit_communities
from .summary import (
    DatasetSummary,
    rank_abundance,
    summarize_dataset,
    summarize_species,
)
from .uncertainty import bootstrap_diversity

__all__ = [
    "DiversityResult",
    "PairwiseResult",
    "calculate_diversity",
    "hill_number",
    "compare_communities",
    "community_dissimilarity",
    "RichnessEstimate",
    "estimate_richness",
    "rarefaction_curve",
    "CoverageCurvePoint",
    "CoverageStandardizedSite",
    "chao_jost_coverage",
    "sample_coverage_at_size",
    "hill_at_sample_size",
    "hill_rarefaction_extrapolation",
    "standardize_by_coverage",
    "DatasetSummary",
    "summarize_dataset",
    "summarize_species",
    "rank_abundance",
    "QualityIssue",
    "audit_communities",
    "bootstrap_diversity",
    "FunctionalResult",
    "calculate_functional_diversity",
    "standardize_traits",
    "EnvironmentVectorComparison",
    "EnvironmentVectorNotComputableError",
    "EnvironmentVectorResult",
    "MantelResult",
    "MatrixPermutationDesign",
    "fit_environment_vector",
    "bray_curtis_pcoa_envfit",
    "mantel_test",
    "bray_curtis_environment_mantel",
    "beta_contributions",
    "lcbd_significance",
    "permutation_group_difference",
    "PermutationDesign",
    "PermdispNotComputableError",
    "PermdispResult",
    "one_way_permdisp",
    "bray_curtis_permdisp",
    "PairwisePermanovaComparison",
    "PairwisePermdispComparison",
    "bh_adjust",
    "holm_adjust",
    "IndicatorSpeciesEntry",
    "indicator_species_analysis",
    "pairwise_bray_curtis_permanova",
    "pairwise_bray_curtis_permdisp",
    "PermanovaResult",
    "one_way_permanova",
    "PCoAResult",
    "principal_coordinates",
    "community_pcoa",
    "bray_curtis_pcoa",
    "DbRDAMarginalTerm",
    "DbRDAResult",
    "distance_based_rda",
    "community_dbrda",
]
