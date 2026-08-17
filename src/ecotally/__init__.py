"""Small, transparent tools for community ecology."""

__version__ = "0.31.0"

from .association import (
    MantelResult,
    MatrixPermutationDesign,
    bray_curtis_environment_mantel,
    mantel_test,
)
from .beta import PairwiseResult, compare_communities
from .contribution import beta_contributions, lcbd_significance
from .diversity import DiversityResult, calculate_diversity, hill_number
from .estimation import RichnessEstimate, estimate_richness, rarefaction_curve
from .functional import (
    FunctionalResult,
    calculate_functional_diversity,
    standardize_traits,
)
from .inference import (
    PermanovaResult,
    PermdispNotComputableError,
    PermdispResult,
    PermutationDesign,
    bray_curtis_permdisp,
    one_way_permanova,
    one_way_permdisp,
    permutation_group_difference,
)
from .ordination import PCoAResult, bray_curtis_pcoa, principal_coordinates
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
    "RichnessEstimate",
    "estimate_richness",
    "rarefaction_curve",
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
    "MantelResult",
    "MatrixPermutationDesign",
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
    "PermanovaResult",
    "one_way_permanova",
    "PCoAResult",
    "principal_coordinates",
    "bray_curtis_pcoa",
]
