"""
Cell-cell communication analysis tools for spatial transcriptomics data.

Architecture:
    All CCC results are stored in a unified structure at adata.uns["ccc"].
    This ensures consistency across methods and simplifies visualization.

Storage Structure:
    adata.uns["ccc"] = {
        "method": str,           # "liana", "cellphonedb", "cellchat_r", "fastccc"
        "analysis_type": str,    # "cluster" or "spatial"
        "species": str,          # "human", "mouse", "zebrafish"
        "database": str,         # Resource/database used
        "lr_pairs": list[str],   # Standardized format: "LIGAND^RECEPTOR"
        "top_lr_pairs": list[str],
        "n_pairs": int,
        "n_significant": int,
        "results": DataFrame,    # Main results (standardized)
        "pvalues": DataFrame,    # P-values (optional)
        "autocrine": {           # Autocrine loop detection results
            "n_loops": int,
            "top_pairs": list[str],
            "results": DataFrame | None,
        },
        "statistics": dict,      # Method-specific statistics
        "method_data": dict,     # Method-specific raw data
    }

    For spatial analysis, additional data in adata.obsm:
        "ccc_spatial_scores": ndarray  # (n_spots, n_pairs)
        "ccc_spatial_pvals": ndarray   # (n_spots, n_pairs) optional
"""

import logging
import os
import shutil
import ssl
import tempfile
import threading
import urllib.request
import zipfile
from collections import defaultdict
from collections.abc import Iterable
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING, Any, Optional

import numpy as np
import pandas as pd

from ..config import get_cache_dir
from ..models.analysis import CellCommunicationResult
from ..models.data import CellCommunicationParameters
from ..utils import validate_obs_column
from ..utils.adata_utils import (
    build_nonnegative_log_view,
    get_raw_data_source,
    get_spatial_key,
    to_dense,
)
from ..utils.async_utils import run_sync
from ..utils.compute import top_n_desc_indices
from ..utils.dependency_manager import require, require_module, validate_r_environment
from ..utils.exceptions import (
    ChatSpatialError,
    DataCompatibilityError,
    DataError,
    DataNotFoundError,
    DependencyError,
    ParameterError,
    ProcessingError,
)
from ..utils.statistics import adjust_pvalues

if TYPE_CHECKING:
    from ..spatial_mcp_adapter import ToolContext

logger = logging.getLogger(__name__)

# =============================================================================
# Unified CCC Storage Structure
# =============================================================================

# Storage keys (single source of truth)
CCC_UNS_KEY = "ccc"  # Main storage in adata.uns
# Shared obsm keys written before 1.7.0; read only for files saved then.
CCC_SPATIAL_SCORES_KEY = "ccc_spatial_scores"
CCC_SPATIAL_PVALS_KEY = "ccc_spatial_pvals"
# method_data fields naming the obsm keys that hold a spatial run's matrices.
SPATIAL_SCORES_OBSM_FIELD = "spatial_scores_obsm_key"
SPATIAL_PVALS_OBSM_FIELD = "spatial_pvals_obsm_key"
# Run-scoped LIANA kernel graph built from liana_bandwidth/liana_cutoff
_LIANA_CONNECTIVITY_KEY = "liana_kernel_connectivities"
# Options the FastCCC Cauchy combination merges (its upstream defaults)
_FASTCCC_CAUCHY_SUMMARIES = ("Mean", "Median", "Q3", "Quantile_0.9")
_FASTCCC_CAUCHY_AGGREGATIONS = ("Minimum", "Average")
_FASTCCC_CAUCHY_COMBINATIONS = ("Arithmetic", "Geometric")
_FASTCCC_SINGLE_METHOD_FIELDS = frozenset(
    {
        "fastccc_single_unit_summary",
        "fastccc_complex_aggregation",
        "fastccc_lr_combination",
    }
)
CELLPHONEDB_DATABASE_VERSION = "v5.0.0"
CELLPHONEDB_REQUIRED_TABLES = (
    "protein_table.csv",
    "interaction_table.csv",
    "gene_table.csv",
    "complex_composition_table.csv",
    "complex_table.csv",
    "multidata_table.csv",
    "gene_synonym_to_gene_name.csv",
    "receptor_to_transcription_factor.csv",
)
FASTCCC_REQUIRED_TABLES = (
    "protein_table.csv",
    "interaction_table.csv",
    "gene_table.csv",
    "complex_composition_table.csv",
    "complex_table.csv",
)
_CELLPHONEDB_DOWNLOAD_LOCK = threading.Lock()


@dataclass
class CCCAutocrine:
    """Autocrine loop detection results."""

    n_loops: int = 0
    top_pairs: list[str] = field(default_factory=list)
    results: Optional[pd.DataFrame] = None


@dataclass
class CCCStorage:
    """Unified storage structure for cell-cell communication results.

    This dataclass defines the canonical structure for all CCC results,
    regardless of the analysis method used. It ensures consistency across
    LIANA, CellPhoneDB, CellChat R, and FastCCC.

    All LR pairs are stored in standardized format: "LIGAND^RECEPTOR"
    """

    # === Core metadata ===
    method: str  # "liana", "cellphonedb", "cellchat_r", "fastccc"
    analysis_type: str  # "cluster" or "spatial"
    species: str  # "human", "mouse", "zebrafish"
    database: str  # Resource/database used

    # === Standardized LR pairs (format: "LIGAND^RECEPTOR") ===
    lr_pairs: list[str] = field(default_factory=list)
    top_lr_pairs: list[str] = field(default_factory=list)
    n_pairs: int = 0
    n_significant: int = 0

    # === Results (standardized DataFrames) ===
    results: Optional[pd.DataFrame] = None  # Main results
    pvalues: Optional[pd.DataFrame] = None  # P-values matrix

    # === Autocrine analysis ===
    autocrine: CCCAutocrine = field(default_factory=CCCAutocrine)

    # === Statistics and method-specific data ===
    statistics: dict = field(default_factory=dict)
    method_data: dict = field(default_factory=dict)  # Raw method-specific data

    def to_dict(self) -> dict[str, Any]:
        """Convert to dictionary for storage in adata.uns."""
        return {
            "method": self.method,
            "analysis_type": self.analysis_type,
            "species": self.species,
            "database": self.database,
            "lr_pairs": self.lr_pairs,
            "top_lr_pairs": self.top_lr_pairs,
            "n_pairs": self.n_pairs,
            "n_significant": self.n_significant,
            "results": self.results,
            "pvalues": self.pvalues,
            "autocrine": {
                "n_loops": self.autocrine.n_loops,
                "top_pairs": self.autocrine.top_pairs,
            },
            "statistics": self.statistics,
            "method_data": self.method_data,
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "CCCStorage":
        """Create from dictionary stored in adata.uns."""
        autocrine_data = data.get("autocrine", {})
        return cls(
            method=data["method"],
            analysis_type=data["analysis_type"],
            species=data["species"],
            database=data["database"],
            lr_pairs=data.get("lr_pairs", []),
            top_lr_pairs=data.get("top_lr_pairs", []),
            n_pairs=data.get("n_pairs", 0),
            n_significant=data.get("n_significant", 0),
            results=data.get("results"),
            pvalues=data.get("pvalues"),
            autocrine=CCCAutocrine(
                n_loops=autocrine_data.get("n_loops", 0),
                top_pairs=autocrine_data.get("top_pairs", []),
                results=autocrine_data.get("results"),
            ),
            statistics=data.get("statistics", {}),
            method_data=data.get("method_data", {}),
        )


def standardize_lr_pair(pair_str: object) -> str:
    """Standardize LR pair format to 'LIGAND^RECEPTOR'.

    Uses ``^`` as the ligand-receptor separator because:
    - ``^`` never appears in gene/complex names
    - ``_`` and ``-`` appear inside complex names (e.g. ICAM1_ITGB2, HLA-A)
    - Using ``_`` as separator would conflate different pairs
      (e.g. ``ITGAL^ICAM1_ITGB2`` ≠ ``ITGAL_ICAM1^ITGB2``)

    Input formats handled:
    - 'LIGAND^RECEPTOR'   -> 'LIGAND^RECEPTOR' (no change)
    - 'LIGAND_RECEPTOR'   -> 'LIGAND^RECEPTOR' (single underscore → ^)
    - 'LIGAND-RECEPTOR'   -> 'LIGAND^RECEPTOR' (single dash, no underscore → ^)
    - 'COMPLEX1_COMPLEX2' -> kept as-is when no ^ present and ambiguous

    For inputs without ``^``, the first ``_`` that is NOT inside a known
    complex pattern is treated as the separator.  As a simple heuristic
    we split on the *first* ``_`` only when the string contains exactly
    one ``_`` (unambiguous single-gene ligand/receptor).  When no ``_``
    is present but exactly one ``-`` exists, the dash is treated as the
    separator (e.g. LIANA output format).  Multi-separator strings
    without ``^`` are returned unchanged to avoid lossy guessing.
    """
    pair_str = str(pair_str)
    if "^" in pair_str:
        return pair_str  # Already canonical

    n_underscores = pair_str.count("_")
    if n_underscores == 1:
        # Unambiguous: single underscore separates ligand from receptor
        return pair_str.replace("_", "^", 1)

    if n_underscores == 0 and pair_str.count("-") == 1:
        # No underscores, single dash — treat dash as separator
        # (e.g. LIANA's "LIGAND-RECEPTOR" format)
        return pair_str.replace("-", "^", 1)

    # Ambiguous multi-separator or no separator — return as-is
    return pair_str


def _unique_standardized_lr_pairs(pairs: Iterable[str]) -> list[str]:
    seen: set[str] = set()
    unique_pairs: list[str] = []
    for pair in pairs:
        if pd.isna(pair) or str(pair).strip() == "":
            continue
        standardized_pair = standardize_lr_pair(pair)
        if standardized_pair in seen:
            continue
        seen.add(standardized_pair)
        unique_pairs.append(standardized_pair)
    return unique_pairs


def _top_unique_lr_pairs(ranked_pairs: Iterable[str], n_top: int) -> list[str]:
    """Take the best ``n_top`` distinct pairs from a ranked sequence.

    The same ligand-receptor pair is scored once per cell-type pair, so taking
    the first ``n_top`` rows and deduplicating afterwards returns fewer pairs
    than asked for. Deduplicating first keeps the requested count while
    preserving the caller's ranking.
    """
    return _unique_standardized_lr_pairs(ranked_pairs)[:n_top]


def _cell_pair_columns(df: Optional[pd.DataFrame], *, self_only: bool = False) -> list:
    """Numeric ``"sender|receiver"`` columns of a matrix-format result table.

    CellPhoneDB and FastCCC return one column per cell-type pair alongside
    string metadata columns; ``self_only`` narrows the selection to the
    autocrine (sender == receiver) columns.
    """
    if df is None or not hasattr(df, "columns"):
        return []
    numeric_columns = set(df.select_dtypes(include=[np.number]).columns)
    selected = []
    for column in df.columns:
        if column not in numeric_columns or "|" not in str(column):
            continue
        sender, _, receiver = str(column).partition("|")
        if self_only and sender != receiver:
            continue
        selected.append(column)
    return selected


def _lr_pair_labels(df: pd.DataFrame) -> pd.Series:
    """Ligand-receptor labels of a matrix-format result table."""
    if "interacting_pair" in df.columns:
        return df["interacting_pair"]
    return pd.Series(df.index, index=df.index)


def _rank_matrix_rows_by_strength(df: pd.DataFrame, columns: list) -> pd.DataFrame:
    """Order rows by mean interaction strength over ``columns`` (strongest first)."""
    if not columns:
        return df
    mean_strength = np.nanmean(df[columns].to_numpy(dtype=float), axis=1)
    order = top_n_desc_indices(mean_strength, len(df), sanitize_nonfinite=True)
    return df.iloc[order]


def _build_fastccc_lri_pair_map(database_dir: str) -> dict[str, str]:
    gene_table = pd.read_csv(f"{database_dir}/gene_table.csv")
    id_to_symbol = (
        gene_table[["protein_id", "hgnc_symbol"]]
        .dropna()
        .set_index("protein_id")["hgnc_symbol"]
        .astype(str)
        .to_dict()
    )

    complex_composition = pd.read_csv(f"{database_dir}/complex_composition_table.csv")
    complex_table = pd.read_csv(f"{database_dir}/complex_table.csv")
    complex_table = complex_table.merge(
        complex_composition,
        left_on="complex_multidata_id",
        right_on="complex_multidata_id",
    )
    for complex_id, rows in complex_table.groupby("complex_multidata_id"):
        symbols = [
            id_to_symbol.get(protein_id, str(protein_id))
            for protein_id in rows["protein_multidata_id"].tolist()
        ]
        id_to_symbol[complex_id] = "_".join(symbols)

    interactions = pd.read_csv(f"{database_dir}/interaction_table.csv")
    return {
        str(row.id_cp_interaction): standardize_lr_pair(
            f"{id_to_symbol.get(row.multidata_1_id, row.multidata_1_id)}^"
            f"{id_to_symbol.get(row.multidata_2_id, row.multidata_2_id)}"
        )
        for row in interactions.itertuples(index=False)
    }


def _normalize_fastccc_matrix(
    matrix: Optional[pd.DataFrame], lri_pair_map: dict[str, str]
) -> Optional[pd.DataFrame]:
    if matrix is None:
        return None

    index_has_cell_pairs = any("|" in str(index) for index in matrix.index)
    column_has_cell_pairs = any("|" in str(column) for column in matrix.columns)
    normalized = (
        matrix.T.copy()
        if index_has_cell_pairs and not column_has_cell_pairs
        else matrix.copy()
    )
    normalized.index = [
        lri_pair_map.get(str(index), standardize_lr_pair(str(index)))
        for index in normalized.index
    ]
    return normalized


def spatial_ccc_obsm_keys(
    adata: Any, storage: "CCCStorage", method: Optional[str] = None
) -> tuple[str, str]:
    """obsm keys holding the per-observation scores and p-values of a spatial run.

    Runs since 1.7.0 name them in ``method_data``; earlier files carry them
    under ``ccc_spatial_*_{method}`` or, for the latest run, the shared
    ``ccc_spatial_scores`` / ``ccc_spatial_pvals`` keys.
    """
    scores_key = storage.method_data.get(SPATIAL_SCORES_OBSM_FIELD)
    pvals_key = storage.method_data.get(SPATIAL_PVALS_OBSM_FIELD)
    if scores_key is None:
        if method:
            scores_key = f"ccc_spatial_scores_{method}"
        elif CCC_SPATIAL_SCORES_KEY in adata.obsm:
            scores_key = CCC_SPATIAL_SCORES_KEY
        else:
            scores_key = f"ccc_spatial_scores_{storage.method}"
    if pvals_key is None:
        if method:
            pvals_key = f"ccc_spatial_pvals_{method}"
        elif CCC_SPATIAL_PVALS_KEY in adata.obsm:
            pvals_key = CCC_SPATIAL_PVALS_KEY
        else:
            pvals_key = f"ccc_spatial_pvals_{storage.method}"
    return str(scores_key), str(pvals_key)


def store_ccc_results(adata: Any, storage: CCCStorage) -> None:
    """Store CCC results in unified structure.

    Args:
        adata: AnnData object
        storage: CCCStorage dataclass with results
    """
    adata.uns[CCC_UNS_KEY] = storage.to_dict()


def get_ccc_results(adata: Any) -> Optional[CCCStorage]:
    """Retrieve CCC results from unified structure.

    Args:
        adata: AnnData object

    Returns:
        CCCStorage if results exist, None otherwise
    """
    if CCC_UNS_KEY not in adata.uns:
        return None
    return CCCStorage.from_dict(adata.uns[CCC_UNS_KEY])


def has_ccc_results(adata: Any) -> bool:
    """Check if CCC results exist."""
    return CCC_UNS_KEY in adata.uns


async def analyze_cell_communication(
    data_id: str,
    ctx: "ToolContext",
    params: CellCommunicationParameters,  # No default - must be provided by caller (LLM)
) -> CellCommunicationResult:
    """Analyze cell-cell communication in spatial transcriptomics data.

    All results are stored in a unified structure at adata.uns["ccc"].
    See module docstring for storage structure details.

    Args:
        data_id: Dataset ID
        ctx: ToolContext for data access and logging
        params: Cell communication analysis parameters

    Returns:
        CellCommunicationResult with analysis summary
    """
    source_adata = await ctx.get_adata(data_id)

    try:
        # Restrict the analysis to a subset of observations when requested.
        # The backends run on an isolated copy of the subset; results are
        # published on the full dataset.
        subset_mask = _subset_mask(source_adata, params)
        # Cells without a cell-type label would otherwise form a "nan" group.
        analysis_mask, n_missing_labels = _exclude_unlabeled(
            source_adata, params, subset_mask
        )
        if n_missing_labels:
            await ctx.warning(
                f"Excluded {n_missing_labels} observations with no label in "
                f"adata.obs['{params.cell_type_key}'] from {params.method}; "
                "they belong to no cell type."
            )
        analysis_source = (
            source_adata
            if analysis_mask is None
            else _subset_for_analysis(source_adata, analysis_mask, params)
        )

        # === Method-specific validation ===
        await _validate_ccc_params(analysis_source, params, ctx)

        # CCC backends and result publication both write incrementally. Keep
        # those mutations on a candidate until analysis, metadata, and export
        # have all completed successfully.
        adata = source_adata.copy()
        analysis_adata = adata if analysis_mask is None else analysis_source

        # === Run analysis (returns CCCStorage) ===
        storage = await _run_ccc_analysis(analysis_adata, params, ctx)
        if n_missing_labels:
            storage.statistics["n_obs_missing_cell_type"] = n_missing_labels
        if subset_mask is not None:
            storage.statistics["subset_key"] = params.subset_key
            storage.statistics["subset_categories"] = list(
                params.subset_categories or []
            )
        if analysis_mask is not None:
            storage.statistics["n_obs_analyzed"] = int(analysis_mask.sum())
            # Per-observation scores cover the subset only; place them in the
            # full observation axis with missing values elsewhere.
            for key in ("spatial_scores", "spatial_pvals"):
                values = storage.method_data.get(key)
                if values is not None:
                    expanded = np.full(
                        (adata.n_obs, values.shape[1]), np.nan, dtype=float
                    )
                    expanded[analysis_mask] = values
                    storage.method_data[key] = expanded

        # === Extract autocrine loops and integrate into storage ===
        _integrate_autocrine_detection(storage, params.plot_top_pairs)

        # === Per-observation spatial matrices: one copy, in obsm ===
        # Dense n_obs x n_LR scores and p-values are stored once, under the
        # per-method obsm keys the metadata points to. The uns snapshots keep
        # only those key names: storing the arrays there too, and under the
        # shared obsm keys, wrote every matrix four times to h5ad.
        spatial_scores = storage.method_data.pop("spatial_scores", None)
        spatial_pvals = storage.method_data.pop("spatial_pvals", None)
        if storage.analysis_type == "spatial" and spatial_scores is not None:
            method_scores_key = f"ccc_spatial_scores_{params.method}"
            adata.obsm[method_scores_key] = spatial_scores
            storage.method_data[SPATIAL_SCORES_OBSM_FIELD] = method_scores_key
            if spatial_pvals is not None:
                method_pvals_key = f"ccc_spatial_pvals_{params.method}"
                adata.obsm[method_pvals_key] = spatial_pvals
                storage.method_data[SPATIAL_PVALS_OBSM_FIELD] = method_pvals_key
            # Matrices of an earlier run under the shared keys would now
            # describe a different analysis than uns['ccc'].
            for legacy_key in (CCC_SPATIAL_SCORES_KEY, CCC_SPATIAL_PVALS_KEY):
                adata.obsm.pop(legacy_key, None)

        # === Store results in unified structure ===
        store_ccc_results(adata, storage)

        # Per-method snapshot so earlier metadata remains valid
        method_ccc_key = f"ccc_{params.method}"
        adata.uns[method_ccc_key] = storage.to_dict()

        # === Store scientific metadata for reproducibility ===
        from ..utils.adata_utils import store_analysis_metadata
        from ..utils.results_export import export_analysis_result

        obsm_keys: list[str] = []
        if storage.analysis_type == "spatial":
            obsm_keys.append(f"ccc_spatial_scores_{params.method}")
            pvals_key = f"ccc_spatial_pvals_{params.method}"
            if pvals_key in adata.obsm:
                obsm_keys.append(pvals_key)

        results_keys: dict[str, list[str]] = {
            "obs": [],
            "obsm": obsm_keys,
            "uns": [method_ccc_key],
        }

        store_analysis_metadata(
            adata,
            analysis_name=f"cell_communication_{params.method}",
            method=params.method,
            parameters={
                "cell_type_key": params.cell_type_key,
                "min_cells": params.min_cells,
                "subset_key": params.subset_key,
                "subset_categories": (
                    list(params.subset_categories)
                    if params.subset_categories is not None
                    else None
                ),
            },
            results_keys=results_keys,
            statistics={
                "n_lr_pairs": storage.n_pairs,
                "n_significant_pairs": storage.n_significant,
                "analysis_type": storage.analysis_type,
            },
            species=params.species,
            database=storage.database,
        )

        export_analysis_result(adata, data_id, f"cell_communication_{params.method}")

        # === Create MCP response ===
        result = CellCommunicationResult(
            data_id=data_id,
            method=storage.method,
            species=storage.species,
            database=storage.database,
            analysis_type=storage.analysis_type,
            n_lr_pairs=storage.n_pairs,
            n_significant_pairs=storage.n_significant,
            top_lr_pairs=storage.top_lr_pairs,
            n_autocrine_loops=storage.autocrine.n_loops,
            top_autocrine_loops=storage.autocrine.top_pairs,
            results_key=method_ccc_key,
            statistics=storage.statistics,
            n_obs_analyzed=(
                int(analysis_mask.sum()) if analysis_mask is not None else None
            ),
        )
        await ctx.set_adata(data_id, adata)
        return result

    except ChatSpatialError:
        raise
    except Exception as e:
        raise ProcessingError(f"Error in cell communication analysis: {e}") from e


def _subset_mask(
    adata: Any, params: CellCommunicationParameters
) -> Optional[np.ndarray]:
    """Return the observations selected by subset_key/subset_categories."""
    if params.subset_key is None or params.subset_categories is None:
        return None
    validate_obs_column(adata, params.subset_key, "Subset column")
    values = adata.obs[params.subset_key]
    present = values.notna().to_numpy()
    labels = values.astype(str).to_numpy()
    available = set(labels[present])
    missing = sorted(set(params.subset_categories) - available)
    if missing:
        raise ParameterError(
            f"subset_categories {missing} not found in adata.obs['{params.subset_key}']. "
            f"Available: {sorted(available)[:20]}"
        )
    mask = present & np.isin(labels, list(params.subset_categories))
    return mask


def _uses_cell_type_labels(params: CellCommunicationParameters) -> bool:
    """Whether the selected backend groups observations by cell type.

    LIANA's spatial (bivariate) mode scores each observation without groups.
    """
    if params.method == "liana":
        return not params.perform_spatial_analysis
    return True


def _exclude_unlabeled(
    adata: Any,
    params: CellCommunicationParameters,
    subset_mask: Optional[np.ndarray],
) -> tuple[Optional[np.ndarray], int]:
    """Combine the subset with the observations that carry a cell-type label.

    Returns the observations to analyze (``None`` for all of them) and the
    number excluded for a missing (NaN/None/empty) label.
    """
    if not _uses_cell_type_labels(params):
        return subset_mask, 0
    if params.cell_type_key not in adata.obs.columns:
        # LIANA without the column runs spatially; the others fail validation.
        return subset_mask, 0
    labels = adata.obs[params.cell_type_key]
    labeled = (labels.notna() & (labels.astype(str).str.strip() != "")).to_numpy()
    scope = np.ones(adata.n_obs, dtype=bool) if subset_mask is None else subset_mask
    n_missing = int(np.count_nonzero(scope & ~labeled))
    if n_missing == 0:
        return subset_mask, 0
    if not (scope & labeled).any():
        where = " in the selected subset" if subset_mask is not None else ""
        raise DataError(
            f"No observations{where} have a label in "
            f"adata.obs['{params.cell_type_key}'] ({n_missing} missing). "
            f"Annotate cell types before running {params.method}."
        )
    return scope & labeled, n_missing


def _subset_for_analysis(
    adata: Any, mask: np.ndarray, params: CellCommunicationParameters
) -> Any:
    """Copy the selected observations, dropping cell types absent from them."""
    subset = adata[mask].copy()
    key = params.cell_type_key
    if key in subset.obs and isinstance(subset.obs[key].dtype, pd.CategoricalDtype):
        subset.obs[key] = subset.obs[key].cat.remove_unused_categories()
    return subset


def _reject_pipe_in_labels(adata: Any, params: CellCommunicationParameters) -> None:
    """Reject labels that would make ``"sender|receiver"`` columns ambiguous."""
    labels = pd.unique(adata.obs[params.cell_type_key].astype(str))
    with_pipe = [label for label in labels if "|" in label]
    if with_pipe:
        raise ParameterError(
            f"{params.method} names cell-type pairs 'sender|receiver', so labels "
            f"in adata.obs['{params.cell_type_key}'] cannot contain '|': "
            f"{with_pipe[:5]}. Rename these labels and rerun."
        )


async def _validate_ccc_params(
    adata: Any, params: CellCommunicationParameters, ctx: "ToolContext"
) -> None:
    """Validate CCC parameters before analysis."""
    if params.method == "liana":
        if (
            params.perform_spatial_analysis
            and params.liana_bandwidth is None
            and "spatial_connectivities" not in adata.obsp
        ):
            raise DataNotFoundError(
                "Spatial connectivity required for LIANA+ spatial analysis: "
                "adata.obsp['spatial_connectivities'] was not found. Either run "
                "compute_embeddings (compute_spatial_neighbors=True, the default) "
                "to build the spatial graph, or set liana_bandwidth to build a "
                "LIANA Gaussian-kernel graph for this run."
            )
        validate_obs_column(adata, params.cell_type_key, "Cell type")
        if params.species == "mouse" and params.liana_resource == "consensus":
            await ctx.warning(
                "Using 'consensus' for mouse data. Consider liana_resource='mouseconsensus'."
            )

    elif params.method == "cellphonedb":
        validate_obs_column(adata, params.cell_type_key, "Cell type")
        _reject_pipe_in_labels(adata, params)
        # Only the gene count is read; the matrix is not copied.
        raw_result = get_raw_data_source(
            adata, prefer_complete_genes=True, copy_raw=False
        )
        if len(raw_result.var_names) < 5000:
            await ctx.warning(
                f"Gene count ({len(raw_result.var_names)}) is relatively low. "
                "This may limit the number of interactions found."
            )
        if adata.n_obs < 100:
            await ctx.warning(
                f"Cell count ({adata.n_obs}) is relatively low. "
                "This may affect statistical power."
            )

    elif params.method in ("cellchat_r", "fastccc"):
        validate_obs_column(adata, params.cell_type_key, "Cell type")
        if params.method == "fastccc":
            _reject_pipe_in_labels(adata, params)


async def _run_ccc_analysis(
    adata: Any, params: CellCommunicationParameters, ctx: "ToolContext"
) -> CCCStorage:
    """Run CCC analysis and return unified storage structure."""
    if params.method == "liana":
        return await _analyze_communication_liana(adata, params, ctx)

    elif params.method == "cellphonedb":
        return await _analyze_communication_cellphonedb(adata, params, ctx)

    elif params.method == "cellchat_r":
        return _analyze_communication_cellchat_r(adata, params, ctx)

    elif params.method == "fastccc":
        return await _analyze_communication_fastccc(adata, params, ctx)

    else:
        raise ParameterError(
            f"Unsupported method: {params.method}. "
            "Supported methods: 'liana', 'cellphonedb', 'cellchat_r', 'fastccc'"
        )


def _integrate_autocrine_detection(storage: CCCStorage, n_top: int) -> None:
    """Extract autocrine loops and integrate into CCCStorage.

    Autocrine signaling: source == target cell type. Only pairs the backend
    itself called significant are counted, so ``n_loops`` stays comparable with
    ``n_significant`` instead of degenerating into "every pair the database
    contains"; loops are ranked by interaction strength.
    """
    if storage.analysis_type == "spatial":
        # Spatial analysis doesn't have cell type pairs
        return

    if storage.results is None or len(storage.results) == 0:
        return

    results = storage.results

    # Method-specific autocrine extraction
    if storage.method == "liana" and "source" in results.columns:
        # LIANA cluster: direct source == target filter
        autocrine_df = results[results["source"] == results["target"]].copy()
        if "magnitude_rank" in autocrine_df.columns:
            alpha = storage.statistics.get("significance_threshold")
            if alpha is not None:
                autocrine_df = autocrine_df[autocrine_df["magnitude_rank"] <= alpha]
            autocrine_df = autocrine_df.sort_values("magnitude_rank")
        if len(autocrine_df) > 0:
            autocrine_df["lr_pair"] = (
                autocrine_df["ligand_complex"] + "^" + autocrine_df["receptor_complex"]
            )
            unique_pairs = _unique_standardized_lr_pairs(autocrine_df["lr_pair"])
            storage.autocrine = CCCAutocrine(
                n_loops=len(unique_pairs),
                top_pairs=unique_pairs[:n_top],
                results=autocrine_df,
            )

    elif storage.method in ("cellphonedb", "fastccc"):
        # Matrix format: columns are "celltype1|celltype2"
        autocrine_cols = _cell_pair_columns(results, self_only=True)
        if autocrine_cols:
            # Strength is non-zero for nearly every catalogued pair, so
            # significance -- not "strength > 0" -- decides what is a loop.
            pvalues = storage.pvalues
            pvalue_cols = _cell_pair_columns(pvalues, self_only=True)
            pair_calls = storage.method_data.get("significant_pair_mask")
            self_calls = (
                [
                    column
                    for column in pair_calls.columns
                    if str(column).partition("|")[0] == str(column).partition("|")[2]
                ]
                if isinstance(pair_calls, pd.DataFrame)
                else []
            )
            if (
                isinstance(pair_calls, pd.DataFrame)
                and self_calls
                and len(pair_calls) == len(results)
            ):
                # The backend's own call on the autocrine entry itself: same
                # threshold and multiple-testing correction as n_significant.
                mask = pair_calls[self_calls].to_numpy(dtype=bool).any(axis=1).copy()
            elif pvalues is not None and pvalue_cols and len(pvalues) == len(results):
                threshold = float(storage.statistics.get("pvalue_threshold", 0.05))
                significant = (pvalues[pvalue_cols] <= threshold).any(axis=1)
                # Pandas 3 may expose a read-only NumPy view under copy-on-write.
                # We refine this mask below, so take explicit ownership of the
                # mutable buffer instead of depending on pandas' view semantics.
                mask = significant.to_numpy(dtype=bool, copy=True)
            else:
                mask = (
                    (results[autocrine_cols] > 0)
                    .any(axis=1)
                    .to_numpy(dtype=bool, copy=True)
                )
            # A loop is a significant pair that signals within one cell type,
            # so it also has to clear the backend's own multiple-testing call.
            # Deciding it here instead would duplicate that correction.
            called_significant = storage.method_data.get("significant_lr_mask")
            if called_significant is not None and len(called_significant) == len(
                results
            ):
                mask &= np.asarray(called_significant, dtype=bool)
            autocrine_df = results.loc[mask].copy()
            if len(autocrine_df) > 0:
                autocrine_df = _rank_matrix_rows_by_strength(
                    autocrine_df, autocrine_cols
                )
                unique_pairs = _unique_standardized_lr_pairs(
                    _lr_pair_labels(autocrine_df)
                )
                storage.autocrine = CCCAutocrine(
                    n_loops=len(unique_pairs),
                    top_pairs=unique_pairs[:n_top],
                    results=autocrine_df,
                )

    elif storage.method == "cellchat_r" and "prob_matrix" in storage.method_data:
        # CellChat: extract diagonal from 3D probability matrix
        prob_matrix = storage.method_data["prob_matrix"]
        if prob_matrix is not None and len(prob_matrix.shape) == 3:
            if len(storage.lr_pairs) != prob_matrix.shape[2]:
                raise ProcessingError(
                    "CellChat LR pair metadata does not match the probability matrix: "
                    f"received {len(storage.lr_pairs)} pairs for shape "
                    f"{prob_matrix.shape}."
                )
            # Diagonal (sender == receiver) entries, interactions last.
            diagonal_probs = np.einsum("iij->ij", prob_matrix)
            # A loop is an autocrine entry CellChat itself calls significant
            # (p < 0.05 with nonzero probability, as for n_significant), not
            # any entry with a probability above zero.
            pval_matrix = storage.method_data.get("pval_matrix")
            if pval_matrix is not None and np.shape(pval_matrix) == prob_matrix.shape:
                called = (np.einsum("iij->ij", pval_matrix) < 0.05) & (
                    diagonal_probs > 0
                )
            else:
                called = diagonal_probs > 0
            autocrine_mask = called.any(axis=0)
            if autocrine_mask.any():
                # Strongest first, by the autocrine probability that was called.
                strength = np.where(called, diagonal_probs, 0.0).sum(axis=0)
                order = np.argsort(-strength, kind="stable")
                order = order[autocrine_mask[order]]
                autocrine_pairs = np.asarray(storage.lr_pairs)[order].tolist()
                unique_pairs = _unique_standardized_lr_pairs(autocrine_pairs)
                storage.autocrine = CCCAutocrine(
                    n_loops=len(unique_pairs),
                    top_pairs=unique_pairs[:n_top],
                    results=None,  # Raw matrix format, not DataFrame
                )


async def _analyze_communication_liana(
    adata: Any, params: CellCommunicationParameters, ctx: "ToolContext"
) -> CCCStorage:
    """Analyze cell communication using LIANA+.

    Returns:
        CCCStorage with unified results structure
    """
    li = require("liana", ctx, feature="LIANA+ cell communication analysis")
    from ..utils.gene_annotations import ENSEMBL_NAMES_HINT, looks_like_ensembl_ids

    ensembl_names = looks_like_ensembl_ids(adata.var_names)
    if ensembl_names:
        await ctx.warning(f"LIANA+ resources list gene symbols. {ENSEMBL_NAMES_HINT}")

    connectivity_key = "spatial_connectivities"
    try:
        if params.perform_spatial_analysis and params.liana_bandwidth is not None:
            # liana_bandwidth and liana_cutoff are the arguments of LIANA's own
            # kernel graph, li.ut.spatial_neighbors. Build that graph for this
            # run only, so it neither replaces nor is replaced by a shared
            # spatial_connectivities graph from another tool.
            spatial_key = get_spatial_key(adata)
            if spatial_key is None:
                raise DataNotFoundError(
                    "liana_bandwidth needs spatial coordinates in adata.obsm."
                )
            adata.obsp[_LIANA_CONNECTIVITY_KEY] = li.ut.spatial_neighbors(
                adata,
                bandwidth=params.liana_bandwidth,
                cutoff=params.liana_cutoff,
                kernel="gaussian",
                spatial_key=spatial_key,
                inplace=False,
            )
            connectivity_key = _LIANA_CONNECTIVITY_KEY
        elif params.perform_spatial_analysis and (
            "liana_cutoff" in params.model_fields_set
        ):
            await ctx.warning(
                "liana_cutoff applies only to the graph built from liana_bandwidth; "
                "the existing adata.obsp['spatial_connectivities'] was used as is."
            )

        if not params.species:
            raise ParameterError(
                "Species parameter is required! "
                "Specify species='human', 'mouse', or 'zebrafish'."
            )

        # Determine analysis type
        has_clusters = params.cell_type_key in adata.obs.columns

        if has_clusters and not params.perform_spatial_analysis:
            return _run_liana_cluster_analysis(adata, params, ctx, li)
        else:
            return _run_liana_spatial_analysis(
                adata, params, ctx, li, connectivity_key=connectivity_key
            )

    except ChatSpatialError:
        raise
    except Exception as e:
        hint = f" {ENSEMBL_NAMES_HINT}" if ensembl_names else ""
        raise ProcessingError(f"LIANA+ analysis failed: {e}{hint}") from e
    finally:
        adata.obsp.pop(_LIANA_CONNECTIVITY_KEY, None)


def _get_liana_resource_name(species: str, resource_preference: str) -> str:
    """Get appropriate LIANA+ resource name based on species with enhanced resource support"""
    if species == "mouse":
        # Mouse-specific resources
        mouse_resources = ["mouseconsensus", "cellphonedb", "celltalkdb", "icellnet"]

        if resource_preference == "consensus":
            return "mouseconsensus"  # Auto-map consensus to mouseconsensus for mouse
        elif resource_preference in mouse_resources:
            return (
                resource_preference  # Use as specified if it's a valid mouse resource
            )
        else:
            # For non-mouse-specific resources, still use them but could warn
            return resource_preference
    else:
        # For human or other species, use as specified
        return resource_preference


def _liana_pair_labels(liana_res: pd.DataFrame) -> list[str]:
    """``LIGAND^RECEPTOR`` label of every row of a LIANA result table, in order."""
    return (
        liana_res["ligand_complex"].astype(str)
        + "^"
        + liana_res["receptor_complex"].astype(str)
    ).tolist()


def _run_liana_cluster_analysis(
    adata: Any,
    params: CellCommunicationParameters,
    ctx: "ToolContext",
    li: Any,
) -> CCCStorage:
    """Run LIANA+ cluster-based analysis.

    Returns:
        CCCStorage with unified results structure
    """
    groupby_col = params.cell_type_key
    validate_obs_column(adata, groupby_col, "Cell type")

    resource_name = _get_liana_resource_name(params.species, params.liana_resource)
    n_perms = params.liana_n_perms

    # LIANA scores log-normalized expression (it warns "Make sure that
    # normalized counts are passed!" otherwise), and its use_raw follows the
    # scanpy convention that adata.raw is log-normalized. Here adata.raw holds
    # counts and the default adata.X holds Pearson residuals, whose expr_prop
    # filter is meaningless because almost no residual is zero. Score a
    # log-normalized view of the counts instead.
    expression, expression_source = build_nonnegative_log_view(
        adata, feature="LIANA+ cell communication", complete_genes=True
    )

    # Run LIANA+ rank aggregate
    li.mt.rank_aggregate(
        expression,
        groupby=groupby_col,
        resource_name=resource_name,
        expr_prop=params.liana_nz_prop,
        min_cells=params.min_cells,
        n_perms=n_perms,
        verbose=False,
        use_raw=False,
    )

    # Get results from LIANA's storage location
    liana_res = expression.uns["liana_res"]
    adata.uns["liana_res"] = liana_res
    n_lr_pairs = len(liana_res)

    # Calculate significance
    significance_alpha = params.liana_significance_alpha
    n_significant = len(liana_res[liana_res["magnitude_rank"] <= significance_alpha])

    # Extract top LR pairs (standardized format: LIGAND^RECEPTOR)
    lr_pairs: list[str] = []
    top_lr_pairs: list[str] = []

    if "magnitude_rank" in liana_res.columns and len(liana_res) > 0:
        # All LR pairs. One vectorized concatenation instead of iterrows, which
        # builds a Series per row of a table with one row per cell-type pair.
        lr_pairs = _liana_pair_labels(liana_res)
        # Top pairs by magnitude rank. The same pair is scored once per
        # cell-type pair, so rank everything and then keep the best distinct
        # pairs -- truncating first would return fewer pairs than requested.
        ranked = liana_res.sort_values("magnitude_rank")
        top_lr_pairs = _top_unique_lr_pairs(
            _liana_pair_labels(ranked), params.plot_top_pairs
        )

    # Build unified storage structure
    return CCCStorage(
        method="liana",
        analysis_type="cluster",
        species=params.species,
        database=resource_name,
        lr_pairs=lr_pairs,
        top_lr_pairs=top_lr_pairs,
        n_pairs=n_lr_pairs,
        n_significant=n_significant,
        results=liana_res,
        pvalues=None,  # P-values embedded in results DataFrame (magnitude_rank column)
        statistics={
            "groupby": groupby_col,
            "n_permutations": n_perms,
            "significance_threshold": significance_alpha,
            "expression_source": expression_source,
        },
        method_data={},  # All data in results field
    )


def _run_liana_spatial_analysis(
    adata: Any,
    params: CellCommunicationParameters,
    ctx: "ToolContext",
    li: Any,
    connectivity_key: str = "spatial_connectivities",
) -> CCCStorage:
    """Run LIANA+ spatial bivariate analysis.

    Returns:
        CCCStorage with unified results structure
    """
    resource_name = _get_liana_resource_name(params.species, params.liana_resource)
    n_perms = params.liana_n_perms
    nz_prop = params.liana_nz_prop
    global_metric = params.liana_global_metric
    alpha = params.liana_significance_alpha

    # Bivariate metrics and the nz_prop filter read expression, not residuals:
    # build the same log-normalized view as the cluster analysis and carry the
    # spatial graph over to it.
    expression, expression_source = build_nonnegative_log_view(
        adata, feature="LIANA+ spatial bivariate analysis", complete_genes=True
    )
    for key in adata.obsp:
        expression.obsp[key] = adata.obsp[key]
    for key in adata.obsm:
        expression.obsm[key] = adata.obsm[key]

    # Run LIANA+ bivariate analysis
    lrdata = li.mt.bivariate(
        expression,
        resource_name=resource_name,
        local_name=params.liana_local_metric,
        global_name=global_metric,
        connectivity_key=connectivity_key,
        n_perms=n_perms,
        mask_negatives=False,
        add_categories=True,
        nz_prop=nz_prop,
        use_raw=False,
        verbose=False,
    )

    n_lr_pairs = lrdata.n_vars

    # FDR correction for significance (NaN-safe)
    pvals_col = f"{global_metric}_pvals"
    pvals = lrdata.var[pvals_col].values.astype(float)
    valid_mask = np.isfinite(pvals)

    reject = np.zeros(len(pvals), dtype=bool)
    pvals_corrected = np.full(len(pvals), np.nan)
    if valid_mask.any():
        reject, pvals_corrected = adjust_pvalues(
            pvals,
            alpha=alpha,
            method="fdr_bh",
            ctx=ctx,
            feature="LIANA spatial interaction p-value correction",
        )
    n_significant = int(reject.sum())

    # Store corrected p-values in results
    lrdata.var[f"{pvals_col}_corrected"] = pvals_corrected
    lrdata.var[f"{global_metric}_significant"] = reject

    # Extract LR pairs (standardized format)
    all_lr_pairs = [standardize_lr_pair(p) for p in lrdata.var.index.tolist()]

    # Top pairs by global metric
    top_df = lrdata.var.nlargest(params.plot_top_pairs, global_metric)
    top_lr_pairs = _unique_standardized_lr_pairs(top_df.index.tolist())

    # Prepare spatial scores for storage
    spatial_scores = to_dense(lrdata.X)
    spatial_pvals = (
        to_dense(lrdata.layers["pvals"]) if "pvals" in lrdata.layers else None
    )

    # Build unified storage structure
    return CCCStorage(
        method="liana",
        analysis_type="spatial",
        species=params.species,
        database=resource_name,
        lr_pairs=all_lr_pairs,
        top_lr_pairs=top_lr_pairs,
        n_pairs=n_lr_pairs,
        n_significant=n_significant,
        results=lrdata.var,  # DataFrame with global metrics and p-values
        pvalues=None,  # P-values are in results DataFrame
        statistics={
            "local_metric": params.liana_local_metric,
            "global_metric": global_metric,
            "n_permutations": n_perms,
            "nz_proportion": nz_prop,
            "fdr_method": "Benjamini-Hochberg",
            "alpha": alpha,
            "expression_source": expression_source,
            "connectivity_key": connectivity_key,
            **(
                {"bandwidth": params.liana_bandwidth, "cutoff": params.liana_cutoff}
                if connectivity_key == _LIANA_CONNECTIVITY_KEY
                else {}
            ),
        },
        method_data={
            "spatial_scores": spatial_scores,  # Per-spot scores for adata.obsm
            "spatial_pvals": spatial_pvals,  # Per-spot p-values for adata.obsm
        },
    )


def _download_cellphonedb_release(
    target_dir: Path,
    version: str,
    ssl_context: ssl.SSLContext,
) -> None:
    """Download one CellPhoneDB database archive using a scoped TLS context."""
    release_url = (
        f"https://github.com/ventolab/cellphonedb-data/archive/refs/tags/{version}.zip"
    )

    # ZipFile needs a seekable input, so spool the release instead of retaining
    # the entire repository archive in memory.
    with (
        urllib.request.urlopen(release_url, context=ssl_context) as response,
        tempfile.TemporaryFile() as release_file,
    ):
        shutil.copyfileobj(response, release_file)
        release_file.seek(0)

        with zipfile.ZipFile(release_file) as release:
            database_members = [
                member
                for member in release.infolist()
                if not member.is_dir()
                and member.filename.rsplit("/", maxsplit=1)[-1] == "cellphonedb.zip"
            ]
            if len(database_members) != 1:
                raise DependencyError(
                    "CellPhoneDB release must contain exactly one "
                    "cellphonedb.zip archive."
                )

            with (
                release.open(database_members[0]) as source,
                (target_dir / "cellphonedb.zip").open("wb") as destination,
            ):
                shutil.copyfileobj(source, destination)


def _is_complete_cellphonedb_archive(path: Path) -> bool:
    """Return whether an archive contains the tables shared by CCC backends."""
    if not path.is_file() or not zipfile.is_zipfile(path):
        return False
    try:
        with zipfile.ZipFile(path) as archive:
            members: dict[str, int] = defaultdict(int)
            for name in archive.namelist():
                if name and not name.endswith("/"):
                    members[Path(name).name] += 1
    except (OSError, zipfile.BadZipFile):
        return False
    return all(members[name] == 1 for name in CELLPHONEDB_REQUIRED_TABLES)


def _ensure_cellphonedb_database(output_dir: str) -> str:
    """Return an atomically cached, validated CellPhoneDB database path."""

    cache_dir = Path(output_dir)
    cache_dir.mkdir(parents=True, exist_ok=True)
    db_path = cache_dir / "cellphonedb.zip"

    if _is_complete_cellphonedb_archive(db_path):
        return str(db_path)

    with _CELLPHONEDB_DOWNLOAD_LOCK:
        # Another caller may have populated the cache while this caller waited.
        if _is_complete_cellphonedb_archive(db_path):
            return str(db_path)
        db_path.unlink(missing_ok=True)

        import certifi

        try:
            ssl_context = ssl.create_default_context(cafile=certifi.where())
            with tempfile.TemporaryDirectory(
                dir=cache_dir,
                prefix=".download-",
            ) as staging_dir:
                _download_cellphonedb_release(
                    Path(staging_dir),
                    CELLPHONEDB_DATABASE_VERSION,
                    ssl_context,
                )

                staged_database = Path(staging_dir) / "cellphonedb.zip"
                if not _is_complete_cellphonedb_archive(staged_database):
                    raise DependencyError(
                        "CellPhoneDB download did not produce a complete "
                        "cellphonedb.zip archive."
                    )
                os.replace(staged_database, db_path)

            return str(db_path)

        except DependencyError:
            raise
        except Exception as e:
            error_msg = (
                f"Failed to download CellPhoneDB database: {e}\n\n"
                "Troubleshooting:\n"
                "1. Check internet connection\n"
                "2. Verify CellPhoneDB version compatibility\n"
                "3. Try manually downloading database:\n"
                "   from cellphonedb.utils import db_utils\n"
                f"   db_utils.download_database('/path/to/dir', "
                f"'{CELLPHONEDB_DATABASE_VERSION}')"
            )
            raise DependencyError(error_msg) from e


def _ensure_fastccc_database_dir(output_dir: str) -> str:
    """Extract FastCCC tables from the shared, versioned CellPhoneDB cache."""
    cache_dir = Path(output_dir)
    database_dir = cache_dir / "fastccc"

    def _is_complete_directory() -> bool:
        return all((database_dir / name).is_file() for name in FASTCCC_REQUIRED_TABLES)

    if _is_complete_directory():
        return str(database_dir)

    archive_path = Path(_ensure_cellphonedb_database(str(cache_dir)))
    with _CELLPHONEDB_DOWNLOAD_LOCK:
        if _is_complete_directory():
            return str(database_dir)

        with (
            zipfile.ZipFile(archive_path) as archive,
            tempfile.TemporaryDirectory(dir=cache_dir, prefix=".fastccc-") as staging,
        ):
            members_by_name: dict[str, list[str]] = defaultdict(list)
            for member in archive.namelist():
                if member and not member.endswith("/"):
                    members_by_name[Path(member).name].append(member)

            invalid = [
                name
                for name in FASTCCC_REQUIRED_TABLES
                if len(members_by_name[name]) != 1
            ]
            if invalid:
                raise DependencyError(
                    "CellPhoneDB archive has missing or ambiguous FastCCC tables: "
                    f"{', '.join(invalid)}"
                )

            staging_dir = Path(staging)
            for name in FASTCCC_REQUIRED_TABLES:
                with (
                    archive.open(members_by_name[name][0]) as source,
                    (staging_dir / name).open("wb") as destination,
                ):
                    shutil.copyfileobj(source, destination)

            database_dir.mkdir(parents=True, exist_ok=True)
            for name in FASTCCC_REQUIRED_TABLES:
                os.replace(staging_dir / name, database_dir / name)

    if not _is_complete_directory():
        raise DependencyError("FastCCC database extraction did not complete")
    return str(database_dir)


def _cellphonedb_label_codes(labels: Iterable[str]) -> dict[str, str]:
    """Map cell type labels to neutral codes for CellPhoneDB's text inputs.

    Codes follow the sorted labels, so CellPhoneDB's column order matches the
    order it would give the labels themselves.
    """
    unique_labels = sorted({str(label) for label in labels})
    width = len(str(max(len(unique_labels) - 1, 0)))
    return {
        label: f"celltype{index:0{width}d}" for index, label in enumerate(unique_labels)
    }


def _restore_cellphonedb_labels(table: Any, code_to_label: dict[str, str]) -> Any:
    """Rename CellPhoneDB label and ``"sender|receiver"`` columns back to labels."""
    if table is None or not hasattr(table, "columns"):
        return table

    def _rename(column: Any) -> Any:
        name = str(column)
        if name in code_to_label:
            return code_to_label[name]
        sender, separator, receiver = name.partition("|")
        if separator and sender in code_to_label and receiver in code_to_label:
            return f"{code_to_label[sender]}|{code_to_label[receiver]}"
        return column

    return table.rename(columns=_rename)


# Characters that make the csv module quote a field (delimiter, quote character
# and line terminator of the excel-tab dialect used below).
_CSV_QUOTED_CHARACTERS = ("\t", '"', "\r", "\n")


def _write_cellphonedb_counts(
    path: str, X: Any, var_names: Iterable[str], cell_codes: list[str]
) -> None:
    """Write CellPhoneDB's genes x cells counts table, one gene per row.

    Expression is streamed one gene at a time, so the matrix is never
    densified. Every value is written as ``str()`` of its NumPy scalar, but only
    the stored non-zero entries are formatted: a spatial matrix is mostly
    zeros, whose text is the same string every time.
    """
    import csv

    import scipy.sparse as sp

    sparse_matrix: sp.csc_matrix | None = None
    dense_matrix: np.ndarray | None = None
    if sp.issparse(X):
        sparse_matrix = sp.csc_matrix(X)
        # Per-column slices of the buffers must hold each cell once.
        sparse_matrix.sum_duplicates()
        zero_text = str(sparse_matrix.dtype.type(0))
        n_cells = sparse_matrix.shape[0]
    else:
        dense_matrix = np.asarray(X)
        zero_text = str(dense_matrix.dtype.type(0))
        n_cells = dense_matrix.shape[0]

    row_text = np.empty(n_cells, dtype=object)
    with open(path, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow([""] + list(cell_codes))
        for i, gene_name in enumerate(var_names):
            if sparse_matrix is not None:
                start, end = sparse_matrix.indptr[i], sparse_matrix.indptr[i + 1]
                rows = sparse_matrix.indices[start:end]
                values = np.asarray(sparse_matrix.data[start:end])
            else:
                assert dense_matrix is not None
                column = dense_matrix[:, i]
                # -0.0 compares equal to 0 but is written "-0.0".
                rows = np.flatnonzero((column != 0) | np.signbit(column))
                values = column[rows]
            row_text[:] = zero_text
            row_text[rows] = values.astype(str)
            name = str(gene_name)
            if any(char in name for char in _CSV_QUOTED_CHARACTERS):
                # Let the csv module quote the name exactly as before.
                writer.writerow([name, *row_text])
            else:
                # Numbers never need quoting, so this is the csv module's line.
                f.write("\t".join([name, *row_text]) + "\r\n")


async def _analyze_communication_cellphonedb(
    adata: Any, params: CellCommunicationParameters, ctx: "ToolContext"
) -> CCCStorage:
    """Analyze cell communication using CellPhoneDB.

    Returns:
        CCCStorage with unified results structure
    """
    # CellPhoneDB is human-only; validate this before loading optional modules.
    if params.species != "human":
        raise ParameterError(
            f"CellPhoneDB only supports human data. "
            f"Your data species: '{params.species}'. "
            f"For {params.species} data, please use:\n"
            f"  - method='liana' with liana_resource='mouseconsensus' (for mouse)\n"
            f"  - method='cellchat_r' (has built-in mouse/human databases)"
        )

    import os
    import tempfile

    cpdb_statistical_analysis_method = require_module(
        "cellphonedb",
        "cellphonedb.src.core.methods.cpdb_statistical_analysis_method",
        ctx,
        feature="CellPhoneDB cell communication analysis",
    )

    microenvs_file: str | None = None
    try:
        import time

        start_time = time.time()

        # Use cell_type_key from params (required field, no auto-detect)
        cell_type_col = params.cell_type_key

        validate_obs_column(adata, cell_type_col, "Cell type")

        # CellPhoneDB's counts file is normalized expression: it averages it
        # per cell type and calls a gene expressed in a cell when it is above
        # zero (``threshold`` is that fraction). The default adata.X holds
        # Pearson residuals, which are negative for half of the matrix and
        # almost never zero, so write a log-normalized view of the counts.
        adata_for_analysis, _expression_source = build_nonnegative_log_view(
            adata, feature="CellPhoneDB", complete_genes=True
        )

        # Import pandas for DataFrame operations
        import pandas as pd

        # CellPhoneDB reads its text inputs back with pandas type inference,
        # which turns barcodes such as "0001" into integers that no longer
        # match the counts header and labels such as "NA" into "nan". Neutral
        # codes cross the file boundary instead; labels are restored on the
        # result tables below and barcodes never appear in them.
        cell_labels = adata_for_analysis.obs[cell_type_col].astype(str).to_numpy()
        label_codes = _cellphonedb_label_codes(cell_labels)
        code_to_label = {code: label for label, code in label_codes.items()}
        cell_codes = [f"cell{i}" for i in range(adata_for_analysis.n_obs)]
        meta_df = pd.DataFrame(
            {
                "Cell": cell_codes,
                "cell_type": [label_codes[label] for label in cell_labels],
            }
        )

        # Create microenvironments file if spatial data is available and requested
        if (
            params.cellphonedb_use_microenvironments
            and get_spatial_key(adata) is not None
        ):
            # The log-normalized view carries obs but not obsm, so read the
            # coordinates from adata; both share the same cells in order.
            microenvs_file = await _create_microenvironments_file(
                adata, params, ctx, label_codes=label_codes
            )

        # CellPhoneDB documents debug_seed as a single-threaded testing option
        # and mutates NumPy's process-global legacy RNG when it is enabled.
        # Leave it disabled by default and restore the caller's RNG state only
        # when the user explicitly opts into that upstream behavior.
        debug_seed = params.cellphonedb_debug_seed
        if debug_seed is not None and params.cellphonedb_iterations < 50:
            # The single-threaded loop debug_seed selects reports progress
            # with `i % round(iterations / 100)`, a modulo by zero below 50.
            raise ParameterError(
                "cellphonedb_debug_seed runs CellPhoneDB single-threaded, which "
                "needs cellphonedb_iterations of at least 50 "
                f"(got {params.cellphonedb_iterations})."
            )
        rng_state = np.random.get_state() if debug_seed is not None else None

        # Run CellPhoneDB statistical analysis
        try:
            with tempfile.TemporaryDirectory() as temp_dir:
                # Save data to temporary files
                counts_file = os.path.join(temp_dir, "counts.txt")
                meta_file = os.path.join(temp_dir, "meta.txt")

                _write_cellphonedb_counts(
                    counts_file,
                    adata_for_analysis.X,
                    adata_for_analysis.var_names,
                    cell_codes,
                )

                meta_df.to_csv(meta_file, sep="\t", index=False)

                try:
                    cache_dir = (
                        get_cache_dir() / "cellphonedb" / CELLPHONEDB_DATABASE_VERSION
                    )
                    db_path = await run_sync(
                        _ensure_cellphonedb_database,
                        str(cache_dir),
                    )
                except DependencyError:
                    raise
                except Exception as db_error:
                    raise DependencyError(
                        f"CellPhoneDB database setup failed: {db_error}"
                    ) from db_error

                # Run the analysis using CellPhoneDB v5 API
                try:
                    # STRICT: CellPhoneDB v5 ONLY
                    call_kwargs = {
                        "cpdb_file_path": db_path,
                        "meta_file_path": meta_file,
                        "counts_file_path": counts_file,
                        "counts_data": "hgnc_symbol",
                        "threshold": params.cellphonedb_threshold,
                        "result_precision": params.cellphonedb_result_precision,
                        "pvalue": params.cellphonedb_pvalue,
                        "iterations": params.cellphonedb_iterations,
                        "output_path": temp_dir,
                        "microenvs_file_path": microenvs_file,
                        "score_interactions": False,
                    }
                    if debug_seed is not None:
                        call_kwargs.update(debug_seed=debug_seed, threads=1)

                    result = cpdb_statistical_analysis_method.call(**call_kwargs)
                except KeyError as key_error:
                    raise ProcessingError(
                        f"CellPhoneDB found no L-R interactions. "
                        f"CellPhoneDB is human-only; use "
                        f"method='liana' for mouse data. "
                        f"Error: {key_error}"
                    ) from key_error
                except Exception as api_error:
                    raise ProcessingError(
                        f"CellPhoneDB analysis failed: "
                        f"{str(api_error)}. "
                        f"Consider using method='liana' "
                        f"as alternative."
                    ) from api_error

                # Validate CellPhoneDB v5 format
                if not isinstance(result, dict):
                    raise ProcessingError(
                        f"CellPhoneDB returned unexpected format: "
                        f"{type(result).__name__}. "
                        f"Expected dict from CellPhoneDB v5. "
                        f"Check installation: "
                        f"pip install 'cellphonedb>=5.0.0'"
                    )

                # Check for empty results (no interactions found)
                if not result or "significant_means" not in result:
                    raise DataNotFoundError(
                        "CellPhoneDB found no L-R interactions. "
                        "CellPhoneDB is human-only; use "
                        "method='liana' for mouse data."
                    )

                # Extract results from CellPhoneDB v5 dict format
                deconvoluted = _restore_cellphonedb_labels(
                    result.get("deconvoluted"), code_to_label
                )
                means = _restore_cellphonedb_labels(result.get("means"), code_to_label)
                pvalues = _restore_cellphonedb_labels(
                    result.get("pvalues"), code_to_label
                )
                significant_means = _restore_cellphonedb_labels(
                    result.get("significant_means"), code_to_label
                )
                # Results stored in unified CCCStorage.method_data
        finally:
            if rng_state is not None:
                np.random.set_state(rng_state)

        # Calculate statistics
        n_lr_pairs = (
            len(means) if means is not None and hasattr(means, "__len__") else 0
        )

        # Filter significant pairs based on p-values
        # CellPhoneDB v5 returns all pairs in 'significant_means', so manual filtering is needed
        if (
            pvalues is None
            or not hasattr(pvalues, "values")
            or means is None
            or not hasattr(means, "index")
        ):
            raise DataNotFoundError(
                "CellPhoneDB p-values unavailable - cannot identify significant interactions. "
                "Try method='liana' as alternative."
            )

        # Filter pairs where ANY cell-cell interaction has p < threshold
        # WITH multiple testing correction for cell type pairs
        threshold = params.cellphonedb_pvalue
        correction_method = params.cellphonedb_correction_method

        # Use nanmin to find minimum p-value across all cell type pairs
        # A pair is significant if its minimum p-value < threshold (after correction)
        # Identify cell-type pair columns (contain "|" separator)
        # This avoids including non-p-value numeric metadata columns
        ct_pair_cols = [c for c in pvalues.columns if "|" in str(c)]
        if ct_pair_cols:
            try:
                pval_array = pvalues[ct_pair_cols].values.astype(float)
            except (ValueError, TypeError) as exc:
                raise ProcessingError("CellPhoneDB p-values are not numeric.") from exc
        else:
            # Fallback: use numeric columns (may include metadata)
            pval_array = pvalues.select_dtypes(include=[np.number]).values
        if pval_array.shape[0] == 0 or pval_array.shape[1] == 0:
            raise ProcessingError("CellPhoneDB p-values are not numeric.")

        # Apply multiple testing correction if requested
        # Correct p-values for each L-R pair across its cell type pairs to control FPR
        n_cell_type_pairs = pval_array.shape[1]
        n_lr_pairs_total = pval_array.shape[0]

        # Which (L-R pair, cell-type pair) entries are called significant; an
        # L-R pair is significant when any of its entries is. Autocrine loops
        # read the sender == receiver entries of this same call.
        significant_entries = np.zeros(pval_array.shape, dtype=bool)

        if correction_method == "none":
            # No correction: use minimum p-value (not recommended)
            min_pvals = np.nanmin(pval_array, axis=1)
            mask = min_pvals < threshold
            with np.errstate(invalid="ignore"):
                significant_entries = pval_array < threshold

            await ctx.warning(
                f"Multiple testing correction disabled. With {n_cell_type_pairs} cell type pairs, consider using 'fdr_bh' or 'bonferroni'."
            )

            # For 'none', we don't have corrected p-values per se, just use min
            min_pvals_corrected = min_pvals.copy()

        else:
            # CORRECT APPROACH: For each L-R pair, correct its cell type pair p-values
            # Then check if ANY cell type pair remains significant after correction
            mask = np.zeros(n_lr_pairs_total, dtype=bool)
            min_pvals_corrected = np.ones(
                n_lr_pairs_total
            )  # Store minimum corrected p-value

            n_uncorrected_sig = 0
            n_corrected_sig = 0

            for i in range(n_lr_pairs_total):
                # Get p-values for this L-R pair across all cell type pairs
                pvals_this_lr = pval_array[i, :]

                # Filter NaN before multiple testing correction
                valid_mask_lr = ~np.isnan(pvals_this_lr)
                pvals_valid = pvals_this_lr[valid_mask_lr]

                # Count uncorrected significance (NaN-safe)
                n_uncorrected_sig += int(
                    np.any(pvals_valid < threshold) if pvals_valid.size > 0 else False
                )

                if pvals_valid.size == 0:
                    # All NaN — no valid p-values for this LR pair
                    continue

                if pvals_valid.size == 1:
                    # Single p-value — no correction needed
                    reject_this_lr = pvals_valid < threshold
                    pvals_corrected_valid = pvals_valid.copy()
                else:
                    reject_this_lr, pvals_corrected_valid = adjust_pvalues(
                        pvals_valid,
                        alpha=threshold,
                        method=correction_method,
                        ctx=ctx,
                        feature="CellPhoneDB interaction p-value correction",
                    )

                significant_entries[i, valid_mask_lr] = reject_this_lr

                # This L-R pair is significant if ANY cell type pair
                # is significant after correction
                if np.any(reject_this_lr):
                    mask[i] = True
                    n_corrected_sig += 1

                # Store minimum corrected p-value for this L-R pair
                min_pvals_corrected[i] = float(np.nanmin(pvals_corrected_valid))

        n_significant_pairs = int(np.sum(mask))

        # Update significant_means to match filtered results
        if n_significant_pairs > 0:
            significant_indices = means.index[mask]
            significant_means = means.loc[significant_indices]
        else:
            # No significant interactions found
            await ctx.warning(
                f"No significant interactions found at p < {threshold}. Consider adjusting threshold or using method='liana'."
            )

        # Get top LR pairs, strongest first. CellPhoneDB returns interactions
        # in database order, so ranking by interaction strength is what makes
        # "top" mean anything.
        top_lr_pairs: list[str] = []
        if significant_means is not None and hasattr(significant_means, "columns"):
            ranked_means = _rank_matrix_rows_by_strength(
                significant_means, _cell_pair_columns(significant_means)
            )
            top_lr_pairs = _top_unique_lr_pairs(
                _lr_pair_labels(ranked_means), params.plot_top_pairs
            )

        end_time = time.time()
        analysis_time = end_time - start_time

        n_cell_types = meta_df["cell_type"].nunique()
        n_cell_type_pairs = n_cell_types**2

        # Add correction statistics (useful for understanding results)
        # When correction_method != "none", n_uncorrected_sig and n_corrected_sig
        # are always defined in the else branch above (lines 1008-1009)
        correction_stats: dict[str, int | float] = {}
        if correction_method != "none":
            correction_stats["n_uncorrected_significant"] = int(n_uncorrected_sig)
            correction_stats["n_corrected_significant"] = int(n_corrected_sig)
            if n_uncorrected_sig > 0:
                correction_stats["reduction_percentage"] = round(
                    (1 - n_corrected_sig / n_uncorrected_sig) * 100, 2
                )

        # Extract all LR pairs (standardized format)
        all_lr_pairs: list[str] = []
        if means is not None and "interacting_pair" in means.columns:
            all_lr_pairs = [
                standardize_lr_pair(p) for p in means["interacting_pair"].tolist()
            ]
        elif means is not None:
            all_lr_pairs = [standardize_lr_pair(str(p)) for p in means.index.tolist()]

        top_lr_standardized = top_lr_pairs

        statistics = {
            "iterations": params.cellphonedb_iterations,
            "threshold": params.cellphonedb_threshold,
            "pvalue_threshold": params.cellphonedb_pvalue,
            "n_cell_types": n_cell_types,
            "n_cell_type_pairs": n_cell_type_pairs,
            "multiple_testing_correction": correction_method,
            "microenvironments_used": microenvs_file is not None,
            "analysis_time_seconds": analysis_time,
        }

        # Add correction stats if available
        if correction_stats:
            statistics["correction_statistics"] = correction_stats

        # Build unified storage structure
        return CCCStorage(
            method="cellphonedb",
            analysis_type="cluster",
            species=params.species,
            database="cellphonedb",
            lr_pairs=all_lr_pairs,
            top_lr_pairs=top_lr_standardized,
            n_pairs=n_lr_pairs,
            n_significant=n_significant_pairs,
            results=means,  # Main results DataFrame
            pvalues=pvalues,  # P-values DataFrame
            statistics=statistics,
            method_data={
                "deconvoluted": deconvoluted,  # CellPhoneDB deconvoluted results
                "significant_means": significant_means,  # Filtered significant means
                "min_pvals_corrected": min_pvals_corrected,  # Corrected p-values
                # Row-aligned with `results`; lets autocrine detection reuse the
                # correction applied here instead of re-deriving it.
                "significant_lr_mask": np.asarray(mask, dtype=bool),
                # The same call per cell-type pair (columns of `pvalues`).
                "significant_pair_mask": (
                    pd.DataFrame(
                        significant_entries,
                        index=pvalues.index,
                        columns=ct_pair_cols,
                    )
                    if ct_pair_cols
                    else None
                ),
            },
        )

    except ChatSpatialError:
        raise
    except Exception as e:
        raise ProcessingError(f"CellPhoneDB analysis failed: {e}") from e
    finally:
        # Cleanup: Remove temporary microenvironments file if created
        if microenvs_file is not None:
            try:
                Path(microenvs_file).unlink(missing_ok=True)
            except OSError as cleanup_error:
                logger.debug(
                    "Failed to remove microenvironments file %s: %s",
                    microenvs_file,
                    cleanup_error,
                )


async def _create_microenvironments_file(
    adata: Any,
    params: CellCommunicationParameters,
    ctx: "ToolContext",
    label_codes: Optional[dict[str, str]] = None,
) -> Optional[str]:
    """Create a caller-owned CellPhoneDB microenvironments file."""
    temp_path: str | None = None
    try:
        import tempfile

        from sklearn.neighbors import NearestNeighbors

        spatial_key = get_spatial_key(adata)
        if spatial_key is None:
            return None

        spatial_coords = adata.obsm[spatial_key]
        validate_obs_column(adata, params.cell_type_key, "Cell type")
        if len(spatial_coords) < 2:
            await ctx.warning(
                "CellPhoneDB microenvironments require at least two observations."
            )
            return None

        # Determine spatial radius
        if params.cellphonedb_spatial_radius is not None:
            radius = params.cellphonedb_spatial_radius
        else:
            # Auto-determine radius based on data density
            # Use median distance to 5th nearest neighbor as a heuristic
            n_neighbors = min(6, len(spatial_coords))
            nn = NearestNeighbors(n_neighbors=n_neighbors)
            nn.fit(spatial_coords)
            distances, _ = nn.kneighbors(spatial_coords)
            radius = max(
                float(np.median(distances[:, -1]) * 2),
                float(np.finfo(float).eps),
            )

        # Find spatial neighbors for each cell
        nn = NearestNeighbors(radius=radius)
        nn.fit(spatial_coords)
        neighbor_matrix = nn.radius_neighbors_graph(spatial_coords)

        cell_types = adata.obs[params.cell_type_key].values

        # Create microenvironments by cell type co-occurrence
        # Optimized: Vectorized neighbor extraction (6.7x faster than row-by-row)
        rows, cols = neighbor_matrix.nonzero()
        neighbor_types = cell_types[cols]

        # Aggregate cell types per row using defaultdict
        row_to_types = defaultdict(set)
        for r, ct in zip(rows, neighbor_types, strict=True):
            row_to_types[r].add(ct)

        # Build microenvironment assignments
        microenv_assignments = {}
        cell_type_to_microenv = defaultdict(set)
        microenv_counter = 0

        for neighbor_cell_types in row_to_types.values():
            if len(neighbor_cell_types) > 1:  # At least 2 different cell types
                microenv_signature = tuple(sorted(neighbor_cell_types))

                if microenv_signature not in microenv_assignments:
                    microenv_assignments[microenv_signature] = (
                        f"microenv_{microenv_counter}"
                    )
                    microenv_counter += 1

                microenv_name = microenv_assignments[microenv_signature]
                for ct in neighbor_cell_types:
                    cell_type_to_microenv[ct].add(microenv_name)

        # Create final microenvironments list (cell_type, microenvironment)
        microenvs: list[tuple[Any, str]] = []
        for cell_type, microenv_set in cell_type_to_microenv.items():
            microenvs.extend((cell_type, microenv) for microenv in microenv_set)

        if not microenvs:
            await ctx.warning(
                "No mixed cell-type neighborhoods were found; "
                "continuing without CellPhoneDB microenvironments."
            )
            return None

        # Save the CellPhoneDB two-column microenvironment format.
        with tempfile.NamedTemporaryFile(
            mode="w",
            encoding="utf-8",
            delete=False,
            suffix="_microenvironments.txt",
        ) as temp_file:
            temp_path = temp_file.name
            temp_file.write("cell_type\tmicroenvironment\n")
            for cell_type, microenv in microenvs:
                if label_codes is not None:
                    cell_type = label_codes[str(cell_type)]
                temp_file.write(f"{cell_type}\t{microenv}\n")

        return temp_path

    except Exception as e:
        if temp_path is not None:
            try:
                Path(temp_path).unlink(missing_ok=True)
            except OSError as cleanup_error:
                logger.debug(
                    "Failed to remove incomplete microenvironments file %s: %s",
                    temp_path,
                    cleanup_error,
                )
        await ctx.warning(f"Failed to create microenvironments file: {e}")
        return None


def _cellchat_r_labels(labels: Iterable[str]) -> dict[str, str]:
    """Map cell type labels to the names passed to CellChat.

    CellChat's ``setIdent`` stops on a label equal to ``"0"``. When any label
    starts with a digit, every label gets the same ``cluster_`` prefix, which
    keeps the mapping one-to-one so results can be renamed back.
    """
    unique_labels = list(dict.fromkeys(str(label) for label in labels))
    if any(label[:1].isdigit() for label in unique_labels):
        return {label: f"cluster_{label}" for label in unique_labels}
    return {label: label for label in unique_labels}


def _analyze_communication_cellchat_r(
    adata: Any, params: CellCommunicationParameters, ctx: "ToolContext"
) -> CCCStorage:
    """Analyze cell communication using native R CellChat package.

    This implementation uses rpy2 to call the original R CellChat package,
    which includes full features like mediator proteins and signaling pathways
    that are not available in the LIANA simplified implementation.

    Returns:
        CCCStorage with unified results structure
    """
    try:
        import time

        start_time = time.time()

        # Validate cell type column
        validate_obs_column(adata, params.cell_type_key, "Cell type")

        # Check for spatial data
        spatial_key = get_spatial_key(adata)
        has_spatial = spatial_key is not None

        # createCellChat documents its input as "a normalized (NOT count) data
        # matrix", and nothing downstream normalizes: identifyOverExpressedGenes
        # runs presto::wilcoxauc straight off object@data.signaling. The scale
        # matters because computeCommunProb divides by max(data) and then feeds
        # a Hill function with a fixed half-saturation Kh = 0.5. On counts the
        # divisor is one extreme gene (IGKC at 8745 on a lymph node), which
        # leaves every ligand-receptor product four orders of magnitude below
        # Kh — the saturation the mass-action model exists to express never
        # engages. CellChat's own normalizeData(scale.factor = 10000,
        # do.log = TRUE) is exactly the view built here.
        expression, expression_source = build_nonnegative_log_view(
            adata, feature="CellChat", complete_genes=True
        )

        r_env = validate_r_environment(
            ctx,
            required_packages=["CellChat"],
            package_install_commands={
                "CellChat": "devtools::install_github('jinworks/CellChat')"
            },
        )
        ro = r_env.robjects

        # Run CellChat in R - start early to get gene list for pre-filtering
        with r_env.local_context(pandas=True, numpy=True) as r_context:
            # Set species-specific database
            species_db_map = {
                "human": "CellChatDB.human",
                "mouse": "CellChatDB.mouse",
                "zebrafish": "CellChatDB.zebrafish",
            }
            db_name = species_db_map.get(params.species, "CellChatDB.human")

            # Memory optimization: Get CellChatDB gene list and pre-filter
            # This reduces memory from O(n_cells × n_all_genes) to O(n_cells × n_db_genes)
            # Typical savings: 20000 genes → 1500 genes = 13x memory reduction
            ro.r(
                f"""
                CellChatDB <- {db_name}
                # Get all genes used in CellChatDB (ligands, receptors, cofactors)
                cellchat_genes <- unique(c(
                    CellChatDB$geneInfo$Symbol,
                    unlist(strsplit(CellChatDB$interaction$ligand, "_")),
                    unlist(strsplit(CellChatDB$interaction$receptor, "_"))
                ))
                cellchat_genes <- cellchat_genes[!is.na(cellchat_genes)]
            """
            )
            cellchat_genes_r = ro.r("cellchat_genes")
            cellchat_genes = set(cellchat_genes_r)

            # Filter to genes present in both data and CellChatDB
            common_genes = expression.var_names.intersection(cellchat_genes)

            if len(common_genes) == 0:
                raise DataCompatibilityError(
                    f"No genes overlap between data and {db_name}. "
                    f"Check if species parameter matches your data."
                )

            # Create expression matrix with only CellChatDB genes (memory efficient)
            gene_indices = [expression.var_names.get_loc(g) for g in common_genes]
            expr_data = to_dense(expression.X[:, gene_indices]).T
            expr_matrix = pd.DataFrame(
                expr_data,
                index=common_genes,
                columns=adata.obs_names,
            )

            # Prepare metadata. CellChat rejects the label "0", so labels are
            # renamed for R and the names CellChat returns are mapped back.
            cell_labels = adata.obs[params.cell_type_key].astype(str).to_numpy()
            label_to_r = _cellchat_r_labels(cell_labels)
            r_to_label = {r_label: label for label, r_label in label_to_r.items()}
            meta_df = pd.DataFrame(
                {"labels": [label_to_r[label] for label in cell_labels]},
                index=adata.obs_names,
            )

            # Prepare spatial coordinates if available
            spatial_locs = None
            if has_spatial and params.cellchat_distance_use:
                spatial_coords = adata.obsm[spatial_key]
                spatial_locs = pd.DataFrame(
                    spatial_coords[:, :2],
                    index=adata.obs_names,
                    columns=["x", "y"],
                )

            # Transfer data to R
            r_context["expr_matrix"] = expr_matrix
            r_context["meta_df"] = meta_df

            # Create CellChat object (db_name already set during gene pre-filtering)
            if (
                has_spatial
                and params.cellchat_distance_use
                and spatial_locs is not None
            ):
                # Spatial mode
                r_context["spatial_locs"] = spatial_locs

                # CellChat v2 requires spatial.factors with 'ratio' and 'tol':
                # - ratio: conversion factor from pixels to micrometers (um)
                # - tol: tolerance factor (half of spot/cell size in um)
                # Use user-configurable parameters for platform flexibility
                pixel_ratio = params.cellchat_pixel_ratio
                spatial_tol = params.cellchat_spatial_tol
                r_context["pixel_ratio"] = pixel_ratio
                r_context["spatial_tol"] = spatial_tol
                ro.r(
                    """
                    spatial.factors <- data.frame(
                        ratio = pixel_ratio,
                        tol = spatial_tol
                    )

                    cellchat <- createCellChat(
                        object = as.matrix(expr_matrix),
                        meta = meta_df,
                        group.by = "labels",
                        datatype = "spatial",
                        coordinates = as.matrix(spatial_locs),
                        spatial.factors = spatial.factors
                    )
                """
                )
            else:
                # Non-spatial mode
                ro.r(
                    """
                    cellchat <- createCellChat(
                        object = as.matrix(expr_matrix),
                        meta = meta_df,
                        group.by = "labels"
                    )
                """
                )

            # Set database
            ro.r(
                f"""
                CellChatDB <- {db_name}
            """
            )

            # Subset database by category if specified
            if params.cellchat_db_category != "All":
                ro.r(
                    f"""
                    CellChatDB.use <- subsetDB(
                        CellChatDB,
                        search = "{params.cellchat_db_category}"
                    )
                    cellchat@DB <- CellChatDB.use
                """
                )
            else:
                ro.r(
                    """
                    cellchat@DB <- CellChatDB
                """
                )

            # Preprocessing
            ro.r(
                """
                cellchat <- subsetData(cellchat)
                cellchat <- identifyOverExpressedGenes(cellchat)
                cellchat <- identifyOverExpressedInteractions(cellchat)
            """
            )

            # Compute communication probability
            if has_spatial and params.cellchat_distance_use:
                # Spatial mode with distance constraints
                # CellChat v2 requires either contact.range or contact.knn.k
                if params.cellchat_contact_range is not None:
                    contact_param = f"contact.range = {params.cellchat_contact_range}"
                else:
                    contact_param = f"contact.knn.k = {params.cellchat_contact_knn_k}"

                ro.r(
                    f"""
                    cellchat <- computeCommunProb(
                        cellchat,
                        type = "{params.cellchat_type}",
                        trim = {params.cellchat_trim},
                        population.size = {str(params.cellchat_population_size).upper()},
                        distance.use = TRUE,
                        interaction.range = {params.cellchat_interaction_range},
                        scale.distance = {params.cellchat_scale_distance},
                        {contact_param}
                    )
                """
                )
            else:
                # Non-spatial mode
                ro.r(
                    f"""
                    cellchat <- computeCommunProb(
                        cellchat,
                        type = "{params.cellchat_type}",
                        trim = {params.cellchat_trim},
                        population.size = {str(params.cellchat_population_size).upper()}
                    )
                """
                )

            # Filter communication
            ro.r(
                f"""
                cellchat <- filterCommunication(cellchat, min.cells = {params.cellchat_min_cells})
            """
            )

            # Compute pathway-level communication
            ro.r(
                """
                cellchat <- computeCommunProbPathway(cellchat)
            """
            )

            # Aggregate network
            ro.r(
                """
                cellchat <- aggregateNet(cellchat)
            """
            )

            # Extract results
            ro.r(
                """
                # Get LR pairs
                lr_pairs <- cellchat@LR$LRsig

                # Get communication probabilities
                net <- cellchat@net

                # Get pathway-level probabilities
                netP <- cellchat@netP

                # Count interactions
                n_lr_pairs <- dim(net$prob)[3]

                # Get top pathways
                pathway_names <- rownames(netP$prob)
                if (length(pathway_names) > 0) {
                    # Sum probabilities across cell type pairs for each pathway
                    pathway_sums <- rowSums(netP$prob, na.rm = TRUE)
                    top_pathway_idx <- order(pathway_sums, decreasing = TRUE)[1:min(10, length(pathway_names))]
                    top_pathways <- pathway_names[top_pathway_idx]
                } else {
                    top_pathways <- character(0)
                }
            """
            )

            # Convert results back to Python (force native types for h5ad compatibility)
            n_lr_pairs = int(ro.r("n_lr_pairs")[0])
            # Force str() to ensure Python native strings (not rpy2 objects)
            top_pathways = [str(x) for x in ro.r("top_pathways")]

            # Get full results for storage
            lr_pairs_df = ro.r("as.data.frame(lr_pairs)")
            # net$prob is a 3D array (n_cell_types x n_cell_types x n_lr_pairs)
            # Don't use as.matrix() which would flatten it
            prob_matrix = ro.r("net$prob")
            pval_matrix = ro.r("net$pval")
            lr_axis_names = [str(x) for x in ro.r("dimnames(net$prob)[[3]]")]
            # Report the user's labels, not the names used inside R.
            cell_type_names = [
                r_to_label.get(str(x), str(x)) for x in ro.r("rownames(net$prob)")
            ]

            # Convert results to Python objects with explicit type conversion
            lr_pairs_df_py = pd.DataFrame(lr_pairs_df)
            # Ensure all string columns are Python str (not rpy2 objects)
            for col in lr_pairs_df_py.select_dtypes(include=["object"]).columns:
                lr_pairs_df_py[col] = lr_pairs_df_py[col].astype(str)
            prob_matrix_np = np.array(prob_matrix, dtype=np.float64)
            pval_matrix_np = np.array(pval_matrix, dtype=np.float64)

        end_time = time.time()
        analysis_time = end_time - start_time

        # Extract all LR pairs (standardized format)
        all_lr_pairs = [standardize_lr_pair(pair) for pair in lr_axis_names]
        if not all_lr_pairs and "interaction_name" in lr_pairs_df_py.columns:
            all_lr_pairs = [
                standardize_lr_pair(p)
                for p in lr_pairs_df_py["interaction_name"].tolist()
            ]

        # An interaction is significant when any sender-receiver pair has a
        # nonzero probability at CellChat's p < 0.05 (subsetCommunication's
        # default), counted once per ligand-receptor pair like the other methods.
        significant_entries = (pval_matrix_np < 0.05) & (prob_matrix_np > 0)
        n_significant_pairs = (
            int(significant_entries.any(axis=(0, 1)).sum())
            if prob_matrix_np.ndim == 3
            else 0
        )

        # Rank interactions by total communication probability; CellChat's
        # LRsig table is in database order, so its head is not "top".
        top_lr_standardized: list[str] = []
        if prob_matrix_np.ndim == 3 and len(lr_axis_names) == prob_matrix_np.shape[2]:
            strength = np.nansum(prob_matrix_np, axis=(0, 1))
            order = np.argsort(-strength, kind="stable")
            top_lr_standardized = _top_unique_lr_pairs(
                (standardize_lr_pair(lr_axis_names[i]) for i in order),
                params.plot_top_pairs,
            )

        # Build unified storage structure
        return CCCStorage(
            method="cellchat_r",
            analysis_type="cluster",
            species=params.species,
            database=f"CellChatDB.{params.species}",
            lr_pairs=all_lr_pairs,
            top_lr_pairs=top_lr_standardized,
            n_pairs=n_lr_pairs,
            n_significant=n_significant_pairs,
            results=lr_pairs_df_py,  # LR pairs DataFrame
            pvalues=None,  # P-values are in 3D matrix format
            statistics={
                "db_category": params.cellchat_db_category,
                "aggregation_type": params.cellchat_type,
                "trim": params.cellchat_trim,
                "population_size": params.cellchat_population_size,
                "min_cells": params.cellchat_min_cells,
                "spatial_mode": has_spatial and params.cellchat_distance_use,
                "analysis_time_seconds": analysis_time,
                "expression_source": expression_source,
                "top_pathways": top_pathways[:5] if top_pathways else [],
            },
            method_data={
                "prob_matrix": prob_matrix_np,  # 3D array (sources x targets x interactions)
                "pval_matrix": pval_matrix_np,  # 3D array (sources x targets x interactions)
                "lr_names": lr_axis_names,  # Names for the interaction matrix axis
                "cell_type_names": cell_type_names,  # Cell type names for matrix axes
                "top_pathways": top_pathways,  # Ranked pathway names
            },
        )

    except ChatSpatialError:
        raise
    except Exception as e:
        raise ProcessingError(f"CellChat R analysis failed: {e}") from e


async def _analyze_communication_fastccc(
    adata: Any, params: CellCommunicationParameters, ctx: "ToolContext"
) -> CCCStorage:
    """Analyze cell communication using FastCCC permutation-free framework.

    FastCCC uses FFT-based convolution to compute p-values analytically,
    making it extremely fast for large datasets (16M cells in minutes).

    Reference: Nature Communications 2025 (https://github.com/Svvord/FastCCC)

    Args:
        adata: AnnData object with expression data
        params: Cell communication analysis parameters
        ctx: ToolContext for logging and data access

    Returns:
        CCCStorage with unified results
    """
    import glob
    import os
    import tempfile
    import time

    import pandas as pd

    try:
        start_time = time.time()

        # Species check: FastCCC uses CellPhoneDB v5 which is human-only
        # Reference: https://github.com/ventolab/cellphonedb
        # "CellphoneDB is a publicly available repository of HUMAN curated
        # receptors, ligands and their interactions"
        if params.species != "human":
            raise ParameterError(
                f"FastCCC only supports human data (uses CellPhoneDB v5 database). "
                f"Your data species: '{params.species}'. "
                f"For {params.species} data, please use:\n"
                f"  - method='liana' with liana_resource='mouseconsensus' (for mouse)\n"
                f"  - method='cellchat_r' (has built-in mouse/human databases)"
            )

        fastccc = require("fastccc", ctx, feature="FastCCC cell communication analysis")
        if params.fastccc_use_cauchy:
            cauchy_analysis = fastccc.Cauchy_combination_of_statistical_analysis_methods
            # The Cauchy combination runs every summary/aggregation/combination
            # choice and merges their p-values, so the single choices are unused.
            overridden = sorted(_FASTCCC_SINGLE_METHOD_FIELDS & params.model_fields_set)
            if overridden:
                await ctx.warning(
                    f"{', '.join(overridden)} apply only with fastccc_use_cauchy=False; "
                    "the Cauchy combination merges all of their options."
                )
        else:
            statistical_analysis = fastccc.statistical_analysis_method

        # Validate cell type column
        validate_obs_column(adata, params.cell_type_key, "Cell type")

        # FastCCC requires normalized log1p-transformed data (max < 14). The
        # view log-normalizes counts, passes log data through, and refuses
        # signed residuals, which FastCCC would otherwise accept silently.
        expression, _expression_source = build_nonnegative_log_view(
            adata, feature="FastCCC", complete_genes=True
        )

        # Create temporary directory for FastCCC I/O
        with tempfile.TemporaryDirectory() as temp_dir:
            # Save expression data as h5ad for FastCCC
            counts_file = os.path.join(temp_dir, "counts.h5ad")

            # Create a minimal AnnData for saving (FastCCC reads h5ad directly).
            # Sparse matrices stay sparse to avoid densifying Visium-scale data.
            import anndata as ad

            temp_adata = ad.AnnData(
                X=expression.X,
                obs=pd.DataFrame(index=list(adata.obs_names)),
                var=pd.DataFrame(index=list(expression.var_names)),
            )

            # Make var names unique (FastCCC requirement)
            temp_adata.var_names_make_unique()

            # Add cell type labels to obs
            temp_adata.obs[params.cell_type_key] = adata.obs[
                params.cell_type_key
            ].values

            # Save to h5ad
            temp_adata.write_h5ad(counts_file)

            cache_dir = get_cache_dir() / "cellphonedb" / CELLPHONEDB_DATABASE_VERSION
            database_dir = await run_sync(
                _ensure_fastccc_database_dir,
                str(cache_dir),
            )

            # Output directory for results
            output_dir = os.path.join(temp_dir, "results")
            os.makedirs(output_dir, exist_ok=True)

            # Run FastCCC analysis
            lri_pair_map = _build_fastccc_lri_pair_map(database_dir)

            if params.fastccc_use_cauchy:
                # Cauchy combination method (more robust, multiple parameter combinations)
                # Note: This function saves results to files and returns None
                cauchy_analysis(
                    database_file_path=database_dir,
                    celltype_file_path=None,  # Using meta_key instead
                    counts_file_path=counts_file,
                    convert_type="hgnc_symbol",
                    single_unit_summary_list=list(_FASTCCC_CAUCHY_SUMMARIES),
                    complex_aggregation_list=list(_FASTCCC_CAUCHY_AGGREGATIONS),
                    LR_combination_list=list(_FASTCCC_CAUCHY_COMBINATIONS),
                    min_percentile=params.fastccc_min_percentile,
                    save_path=output_dir,
                    meta_key=params.cell_type_key,
                    use_DEG=params.fastccc_use_deg,
                )

                # Read results from saved files (Cauchy method saves to files)
                pval_files = sorted(
                    glob.glob(os.path.join(output_dir, "*_Cauchy_pvals.tsv"))
                )
                if not pval_files:
                    raise ProcessingError(
                        "FastCCC Cauchy combination did not produce output files"
                    )
                if len(pval_files) > 1:
                    raise ProcessingError(
                        f"Expected 1 Cauchy result file, found {len(pval_files)}. "
                        "Possible residual files from a previous run."
                    )

                pval_file = pval_files[0]
                task_id = os.path.basename(pval_file).replace("_Cauchy_pvals.tsv", "")

                # Read combined results
                pvalues = pd.read_csv(pval_file, index_col=0, sep="\t")
                strength_file = os.path.join(
                    output_dir, f"{task_id}_average_interactions_strength.tsv"
                )
                interactions_strength = pd.read_csv(
                    strength_file, index_col=0, sep="\t"
                )

                # Percentages are in individual method files, use first one
                pct_files = glob.glob(
                    os.path.join(output_dir, f"{task_id}*percents_analysis.tsv")
                )
                if pct_files:
                    percentages = pd.read_csv(pct_files[0], index_col=0, sep="\t")
                else:
                    percentages = None

            else:
                # Single method (faster)
                interactions_strength, pvalues, percentages = statistical_analysis(
                    database_file_path=database_dir,
                    celltype_file_path=None,  # Using meta_key instead
                    counts_file_path=counts_file,
                    convert_type="hgnc_symbol",
                    single_unit_summary=params.fastccc_single_unit_summary,
                    complex_aggregation=params.fastccc_complex_aggregation,
                    LR_combination=params.fastccc_lr_combination,
                    min_percentile=params.fastccc_min_percentile,
                    save_path=output_dir,
                    meta_key=params.cell_type_key,
                    use_DEG=params.fastccc_use_deg,
                )

        # Process results
        interactions_strength = _normalize_fastccc_matrix(
            interactions_strength, lri_pair_map
        )
        pvalues = _normalize_fastccc_matrix(pvalues, lri_pair_map)
        percentages = _normalize_fastccc_matrix(percentages, lri_pair_map)
        n_lr_pairs = len(pvalues) if pvalues is not None else 0

        # Count significant pairs (with multiple-testing correction)
        threshold = params.fastccc_pvalue_threshold
        significant_lr_mask = np.zeros(n_lr_pairs, dtype=bool)
        if pvalues is not None and hasattr(pvalues, "values"):
            # Get minimum p-value across cell type pair columns only.
            # Filter by "|" separator to exclude any numeric metadata columns.
            ct_pair_cols = [
                c
                for c in pvalues.select_dtypes(include=[np.number]).columns
                if "|" in str(c)
            ]
            if not ct_pair_cols:
                n_significant_pairs = 0
            else:
                pval_array = pvalues[ct_pair_cols].values
                n_ct_pairs = pval_array.shape[1]
                min_pvals = np.nanmin(pval_array, axis=1)
                # Bonferroni-correct for #cell-type-pairs tested per LR pair,
                # then BH-FDR across LR pairs for a consistent significance
                corrected_min = np.minimum(min_pvals * n_ct_pairs, 1.0)
                valid_mask = ~np.isnan(corrected_min)
                if valid_mask.any():
                    reject, _ = adjust_pvalues(
                        corrected_min,
                        alpha=threshold,
                        method="fdr_bh",
                        ctx=ctx,
                        feature="FastCCC interaction p-value correction",
                    )
                    significant_lr_mask = np.asarray(reject, dtype=bool)
                    n_significant_pairs = int(significant_lr_mask.sum())
                else:
                    n_significant_pairs = 0
        else:
            n_significant_pairs = 0

        # Get all LR pairs and top LR pairs based on interaction strength
        all_lr_pairs = []
        top_lr_standardized: list[str] = []
        if interactions_strength is not None and hasattr(
            interactions_strength, "index"
        ):
            all_lr_pairs = [str(p) for p in interactions_strength.index]

            # Sort by mean interaction strength across cell type pair columns
            ranked_strength = _rank_matrix_rows_by_strength(
                interactions_strength, _cell_pair_columns(interactions_strength)
            )
            top_lr_standardized = _top_unique_lr_pairs(
                _lr_pair_labels(ranked_strength), params.plot_top_pairs
            )

        end_time = time.time()
        analysis_time = end_time - start_time

        # Build CCCStorage
        return CCCStorage(
            method="fastccc",
            analysis_type="cluster",  # FastCCC is cluster-level analysis
            species=params.species,
            database="CellPhoneDB_v5",
            lr_pairs=all_lr_pairs,
            top_lr_pairs=top_lr_standardized,
            n_pairs=n_lr_pairs,
            n_significant=n_significant_pairs,
            results=interactions_strength,
            pvalues=pvalues,
            statistics={
                "use_cauchy": params.fastccc_use_cauchy,
                **(
                    {
                        "single_unit_summary": "Cauchy combination of "
                        + ", ".join(_FASTCCC_CAUCHY_SUMMARIES),
                        "complex_aggregation": "Cauchy combination of "
                        + ", ".join(_FASTCCC_CAUCHY_AGGREGATIONS),
                        "lr_combination": "Cauchy combination of "
                        + ", ".join(_FASTCCC_CAUCHY_COMBINATIONS),
                    }
                    if params.fastccc_use_cauchy
                    else {
                        "single_unit_summary": params.fastccc_single_unit_summary,
                        "complex_aggregation": params.fastccc_complex_aggregation,
                        "lr_combination": params.fastccc_lr_combination,
                    }
                ),
                "min_percentile": params.fastccc_min_percentile,
                "pvalue_threshold": threshold,
                "use_deg": params.fastccc_use_deg,
                "n_lr_pairs_tested": n_lr_pairs,
                "analysis_time_seconds": analysis_time,
                "permutation_free": True,  # Key FastCCC feature
            },
            method_data={
                "percentages": percentages,  # Expression percentages per cell type
                # Row-aligned with `results`; lets autocrine detection reuse the
                # correction applied here instead of re-deriving it.
                "significant_lr_mask": significant_lr_mask,
            },
        )

    except ChatSpatialError:
        raise
    except Exception as e:
        raise ProcessingError(f"FastCCC analysis failed: {e}") from e


# Legacy autocrine functions removed - now using _integrate_autocrine_detection()
# which extracts directly from CCCStorage for consistency
