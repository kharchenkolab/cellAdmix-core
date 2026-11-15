"""Python API for the C++ cellAdmix core."""

from .dataset import CellAdmix
from .factor_sources import CellAdmixFactorSourceScore
from .fit import CellAdmixFit
from .score import CellAdmixScore
from .correction import CellAdmixCorrection
from .audit import CellAdmixAudit, CellAdmixCleanupReport
from .collection import (
    CellAdmixCollection,
    CellAdmixCollectionAudit,
    CellAdmixCollectionCleanupReport,
    CellAdmixCollectionCorrection,
    CellAdmixCollectionGenerativeCorrection,
    CellAdmixCollectionGenerativeModel,
    CellAdmixCollectionScore,
    CellAdmixConsensusFit,
)
from .generative import GenerativeDecisions, influence_summary, plot_influence_overview, pool_decisions, share_programs
from .io import read_annotation
from .plotting import plot_annotation_tree, plot_spatial
from .spatialdata import add_corrected_counts_to_spatialdata, add_fit_to_spatialdata, from_spatialdata
from .outputs import add_to_anndata, to_anndata
from .state import annotation_knn_purity

__version__ = "0.0.1"

__all__ = [
    "CellAdmix",
    "CellAdmixFactorSourceScore",
    "CellAdmixFit",
    "CellAdmixScore",
    "CellAdmixCorrection",
    "CellAdmixCollection",
    "CellAdmixConsensusFit",
    "CellAdmixCollectionScore",
    "CellAdmixCollectionCorrection",
    "CellAdmixCollectionAudit",
    "CellAdmixCollectionCleanupReport",
    "CellAdmixCollectionGenerativeModel",
    "CellAdmixCollectionGenerativeCorrection",
    "GenerativeDecisions",
    "pool_decisions",
    "share_programs",
    "influence_summary",
    "plot_influence_overview",
    "read_annotation",
    "plot_spatial",
    "plot_annotation_tree",
    "annotation_knn_purity",
    "from_spatialdata",
    "add_fit_to_spatialdata",
    "add_corrected_counts_to_spatialdata",
    "to_anndata",
    "add_to_anndata",
]
