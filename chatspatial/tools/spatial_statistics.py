"""
A module for quantitative spatial analysis of spatial transcriptomics data.

This module provides a collection of functions to compute various spatial
statistics. It includes methods for assessing global and local spatial
autocorrelation, analyzing neighborhood compositions, and evaluating spatial
patterns of cell clusters.

Key functionalities include:
- Global spatial autocorrelation (Moran's I, Geary's C).
- Local spatial autocorrelation (Local Moran's I / LISA for cluster detection).
- Local spatial statistics for hotspot detection (Getis-Ord Gi*).
- Cluster-based analysis (Neighborhood Enrichment, Co-occurrence, Ripley's K).
- Spatial network analysis (Centrality Scores, Network Properties).
- Bivariate spatial correlation analysis (Bivariate Moran's I).
- Categorical spatial analysis (Join Count, Local Join Count statistics).
- Spatial centrality measures for tissue architecture.

The primary entry point is the `analyze_spatial_statistics` function, which
dispatches tasks to the appropriate analysis function based on user parameters.
All 13 analysis types are accessible through this unified interface with a
unified 'genes' parameter for consistent gene selection across methods.
"""

from __future__ import annotations

import warnings
from collections.abc import AsyncIterator, Sequence
from contextlib import asynccontextmanager, contextmanager
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any, Callable, Optional, get_args

import anndata as ad
import numpy as np
import pandas as pd
import squidpy as sq

from ..utils.dependency_manager import require, require_module

if TYPE_CHECKING:
    from ..spatial_mcp_adapter import ToolContext

from ..models.analysis import SpatialStatisticsResult
from ..models.data import SpatialStatisticsParameters
from ..utils.adata_utils import (
    ensure_categorical,
    get_spatial_key,
    log_normalized_counts,
    require_spatial_coords,
    resolve_expression_source,
    select_genes_for_analysis,
    store_analysis_metadata,
    to_dense,
    validate_adata_basics,
    validate_obs_column,
)
from ..utils.compute import ensure_spatial_neighbors, spatial_graph_params
from ..utils.device_utils import allocated_cpu_count
from ..utils.exceptions import (
    ChatSpatialError,
    DataError,
    ParameterError,
    ProcessingError,
)
from ..utils.results_export import export_analysis_result
from ..utils.statistics import adjust_pvalues

# ============================================================================
# ANALYSIS REGISTRY TYPES
# ============================================================================

# Unified handler signature: all handlers take (adata, params, ctx)
_AnalysisHandler = Callable[
    ["ad.AnnData", SpatialStatisticsParameters, "ToolContext"],
    dict[str, Any],
]


@dataclass(frozen=True, slots=True)
class _AnalysisConfig:
    """Configuration for a registered spatial analysis type."""

    handler: _AnalysisHandler
    needs_cluster: bool
    metadata_keys: dict[str, list[str]]
    # Statistics that divide by a total, rather than by a spread around the
    # mean, are only defined on a non-negative variable with a true zero.
    needs_nonnegative_expression: bool = False
    # Handlers that build their own libpysal k-NN weights from the coordinates
    # with k = n_neighbors instead of reading obsp['spatial_connectivities'].
    # Their result must report that graph, not the stored squidpy graph.
    builds_own_knn: bool = False


# Genes tested by local_moran when neither genes nor n_top_genes is given.
_LOCAL_MORAN_DEFAULT_N_GENES = 5


def _has_negative_values(X: Any) -> bool:
    """Whether any stored value of a dense or sparse matrix is negative."""
    from scipy.sparse import issparse

    if issparse(X):
        return bool(X.data.size) and bool(X.data.min() < 0)
    values = np.asarray(X)
    return bool(values.size) and bool(np.nanmin(values) < 0)


@asynccontextmanager
async def _nonnegative_expression(
    adata: "ad.AnnData",
    ctx: "ToolContext",
    analysis_type: str,
) -> "AsyncIterator[None]":
    """Lend a total-based statistic log-normalized expression, not residuals.

    Getis-Ord Gi* divides a neighbourhood sum by the global sum of the
    variable, so it needs a variable with a true zero (Getis & Ord 1992).
    Pearson residuals are centred instead: their global sum sits near zero and
    is as often negative as positive, and a negative denominator flips the
    sign of every z-score. The tool then reports a hot spot as a cold one —
    on a lymph node, CCL21 and IGKC lost all of their hot spots and correlated
    at rho = -0.86 with the same statistic computed on counts.

    The matrix lent is the stored counts, normalized by library size and
    log-transformed: the representation ``normalization='log'`` leaves in
    ``X``, so Gi* answers the same question whichever normalization ran. Raw
    counts would also be non-negative, but a spot sequenced twice as deeply
    would then look like a hot spot for every gene.

    The substitution lasts only as long as the statistic runs. This object is
    published back as the dataset afterwards, so leaving counts in ``X`` would
    silently undo the user's normalization for every later step — PCA on the
    swapped matrix explained 0.99 of the variance instead of 0.30.

    Moran's I and Geary's C are unaffected: both work from deviations around
    the mean, which residuals carry perfectly well.
    """
    if not _has_negative_values(adata.X):
        # Non-negative X is used as is; the helper only flags raw counts.
        await resolve_expression_source(adata, ctx, feature=f"{analysis_type} analysis")
        yield
        return

    lent = log_normalized_counts(adata)
    if lent is None:
        raise DataError(
            f"{analysis_type} needs non-negative expression, but adata.X holds "
            "negative values (Pearson residuals or scaled data) and no integer "
            "counts covering the current genes were found in adata.raw, "
            "layers['counts'] or X. Re-run preprocess_data on the raw counts, "
            "or use a deviation-based statistic (moran, geary, local_moran)."
        )
    matrix, source = lent
    await ctx.warning(
        f"adata.X holds negative values, which {analysis_type} cannot use as "
        f"expression. Running {analysis_type} on log1p-normalized counts from "
        f"{source} instead; adata.X is left unchanged."
    )

    original = adata.X
    adata.X = matrix
    try:
        yield
    finally:
        adata.X = original


async def _warn_about_groups_without_a_neighbourhood(
    adata: "ad.AnnData",
    ctx: "ToolContext",
    cluster_key: str,
) -> None:
    """Name the groups that the spatial graph never connects to themselves.

    Neighbourhood enrichment, co-occurrence and Ripley all ask how often a
    group sits next to itself or next to another. A group whose members share
    no edge has no neighbourhood to measure: every edge it has leaves it, so
    its z-scores rest on a handful of boundary edges and rank alongside
    genuine domains without any sign that they mean something different. On a
    lymph node, STAGATE returned a 2-spot domain with zero internal edges
    whose pairs then led the enrichment ranking.

    The criterion is read from the graph rather than chosen: a group with no
    internal edge is not a spatial domain, whatever its size.
    """
    connectivities = adata.obsp.get("spatial_connectivities")
    if connectivities is None:
        return

    # One pass over the edges instead of slicing the graph once per group.
    # Codes follow order of appearance (pd.unique's order); missing labels
    # get -1 and belong to no group.
    codes, groups = pd.factorize(adata.obs[cluster_key].to_numpy())
    edges = connectivities.tocoo()
    internal = (codes[edges.row] == codes[edges.col]) & (codes[edges.row] >= 0)
    internal_weight = np.bincount(
        codes[edges.row][internal],
        weights=np.abs(edges.data[internal]),
        minlength=len(groups),
    )
    sizes = np.bincount(codes[codes >= 0], minlength=len(groups))
    isolated: list[tuple[str, int]] = [
        (str(group), int(size))
        for group, size, weight in zip(groups, sizes, internal_weight, strict=True)
        if size > 0 and weight == 0
    ]

    if not isolated:
        return

    described = ", ".join(f"'{group}' ({size} spots)" for group, size in isolated)
    await ctx.warning(
        f"{len(isolated)} group(s) in '{cluster_key}' share no spatial edge with "
        f"themselves: {described}. They have no neighbourhood, so any enrichment "
        "reported for them comes from a handful of boundary edges rather than "
        "from co-location."
    )


def _build_results_keys(
    analysis_type: str,
    genes: Optional[list[str]],
    cluster_key: Optional[str] = None,
) -> dict[str, list[str]]:
    """Build results_keys dict for metadata storage from registry."""
    base: dict[str, list[str]] = {"obs": [], "var": [], "obsm": [], "uns": []}

    if analysis_type not in _ANALYSIS_REGISTRY:
        return base

    template = _ANALYSIS_REGISTRY[analysis_type].metadata_keys

    # Static keys from registry
    for key_type, keys in template.items():
        base[key_type].extend(keys)

    # Dynamic keys based on cluster_key (for cluster-based analyses)
    if cluster_key:
        if analysis_type == "neighborhood":
            # squidpy stores as {cluster_key}_nhood_enrichment
            base["uns"] = [f"{cluster_key}_nhood_enrichment"]
        elif analysis_type == "co_occurrence":
            # squidpy stores as {cluster_key}_co_occurrence
            base["uns"] = [f"{cluster_key}_co_occurrence"]
        elif analysis_type == "centrality":
            # squidpy stores as {cluster_key}_centrality_scores
            base["uns"] = [f"{cluster_key}_centrality_scores"]
        elif analysis_type == "ripley":
            # squidpy stores as {cluster_key}_ripley_{mode}, default mode is L
            base["uns"] = [f"{cluster_key}_ripley_L"]

    # Dynamic keys based on genes (for analyses that store per-gene results)
    if genes:
        if analysis_type == "local_moran":
            # Match actual storage keys in _analyze_local_moran()
            for gene in genes:
                base["obs"].extend(
                    [
                        f"{gene}_local_morans",
                        f"{gene}_lisa_cluster",
                        f"{gene}_lisa_pvalue",
                    ]
                )
        elif analysis_type == "getis_ord":
            for gene in genes:
                base["obs"].extend(
                    [
                        f"{gene}_getis_ord_z",
                        f"{gene}_getis_ord_p",
                        f"{gene}_getis_ord_p_corrected",
                    ]
                )

    return base


# ============================================================================
# MAIN ENTRY POINT
# ============================================================================


async def analyze_spatial_statistics(
    data_id: str,
    ctx: ToolContext,
    params: SpatialStatisticsParameters,  # No default - must be provided by caller (LLM)
) -> SpatialStatisticsResult:
    """Serve as the central dispatcher for executing various spatial analysis methods.

    This function validates the input data, computes a spatial neighbor graph if one
    does not exist, and routes the analysis to the appropriate specialized function
    based on the `analysis_type` parameter. Results from the analysis are added to
    the `AnnData` object within the data store. Note that visualization is handled
    by a separate function.

    Args:
        data_id: The identifier for the dataset.
        ctx: Tool context for data access and logging.
        params: An object containing the parameters for the analysis, including the
            specific `analysis_type` to perform.

    Returns:
        An object containing the statistical results and metadata from the analysis.

    Raises:
        DataNotFoundError: If the specified dataset is not found in the data store.
        ParameterError: If the provided parameters are not valid for the requested analysis.
        ProcessingError: If an error occurs during the execution of the analysis.
    """
    # Validate parameters (use registry as single source of truth)
    if params.analysis_type not in _ANALYSIS_REGISTRY:
        raise ParameterError(f"Unsupported analysis type: {params.analysis_type}")
    if params.n_neighbors <= 0:
        raise ParameterError(f"n_neighbors must be positive, got {params.n_neighbors}")
    # Defer n_neighbors >= n_obs check until after adata is loaded

    # Retrieve dataset via ToolContext
    try:
        source_adata = await ctx.get_adata(data_id)

        # Basic validation: min 10 cells, spatial coordinates exist
        validate_adata_basics(source_adata, min_obs=10)
        require_spatial_coords(source_adata)

        # n_neighbors must be < n_obs for KNN graph construction
        if params.n_neighbors >= source_adata.n_obs:
            raise ParameterError(
                f"n_neighbors ({params.n_neighbors}) must be less than "
                f"the number of cells ({source_adata.n_obs})"
            )

        # Validate cluster_key for analyses that require it (derived from registry)
        config = _ANALYSIS_REGISTRY[params.analysis_type]
        if config.needs_cluster:
            if params.cluster_key is None:
                raise ParameterError(
                    f"cluster_key is required for {params.analysis_type} analysis"
                )
            validate_obs_column(source_adata, params.cluster_key, "Cluster key")

        # Neighbor construction and every registered analysis mutate AnnData.
        # Keep the complete workflow on a candidate until metadata and export
        # succeed so a failed statistic cannot leave a mixed old/new graph.
        adata = source_adata.copy()
        if config.needs_cluster:
            assert params.cluster_key is not None
            ensure_categorical(adata, params.cluster_key)

        # Ensure spatial neighbors using detected key (supports X_spatial, etc.)
        # An existing graph (e.g. from compute_embeddings) is reused unless the
        # caller explicitly asked for n_neighbors and the stored graph was
        # built differently; then the requested kNN graph replaces it.
        detected_key = get_spatial_key(adata) or "spatial"
        n_neighbors_requested = "n_neighbors" in params.model_fields_set
        had_graph = "spatial_connectivities" in adata.obsp
        built = ensure_spatial_neighbors(
            adata,
            n_neighs=params.n_neighbors,
            spatial_key=detected_key,
            rebuild_if_different=n_neighbors_requested,
        )
        spatial_graph: dict[str, Any] = dict(spatial_graph_params(adata) or {})
        spatial_graph["source"] = (
            "existing" if not built else "rebuilt" if had_graph else "computed"
        )
        if built and had_graph:
            await ctx.warning(
                "Replaced the stored spatial graph with a generic "
                f"{params.n_neighbors}-nearest-neighbor graph as requested by n_neighbors."
            )
        if config.builds_own_knn:
            # This statistic weighs spots with its own k-NN graph built from the
            # coordinates, so the stored graph above is not the one it used.
            spatial_graph = {
                "coord_type": "generic",
                "n_neighbors": params.n_neighbors,
                "source": "knn_from_coordinates",
            }
        if config.needs_cluster:
            assert params.cluster_key is not None
            await _warn_about_groups_without_a_neighbourhood(
                adata, ctx, params.cluster_key
            )

        if config.needs_nonnegative_expression:
            async with _nonnegative_expression(adata, ctx, params.analysis_type):
                result = config.handler(adata, params, ctx)
        else:
            result = config.handler(adata, params, ctx)

        # Ensure result is a dictionary
        if not isinstance(result, dict):
            if hasattr(result, "dict"):
                result = result.dict()
            else:
                raise ProcessingError("Invalid result format from analysis function")

        # Handlers run synchronously; they hand caveats back for the client.
        for message in result.get("warnings", []):
            await ctx.warning(message)

        # Add metadata
        result.update(
            {
                "n_cells": adata.n_obs,
                "n_neighbors": spatial_graph.get("n_neighbors", params.n_neighbors),
                "spatial_graph": spatial_graph,
            }
        )

        # Store scientific metadata for reproducibility
        # Use actual analyzed genes (may differ from params.genes when auto-selected)
        actual_genes = result.get("genes_analyzed", params.genes)
        # Build results keys from registry (single source of truth)
        results_keys_dict = _build_results_keys(
            params.analysis_type, actual_genes, params.cluster_key
        )

        # Prepare parameters dict (heterogeneous value types)
        parameters_dict: dict[str, int | float | str | list[str]] = {
            "n_neighbors": params.n_neighbors,
        }
        for key, value in spatial_graph.items():
            if not isinstance(value, bool):
                parameters_dict[f"spatial_graph_{key}"] = value
        if params.cluster_key:
            parameters_dict["cluster_key"] = params.cluster_key
        if params.genes:
            parameters_dict["genes"] = params.genes
        if params.gene_selection == "all":
            parameters_dict["gene_selection"] = "all"
        # Add n_perms based on analysis type
        if params.analysis_type == "neighborhood":
            parameters_dict["n_perms"] = params.neighborhood_n_perms
        if params.analysis_type in ["moran", "geary"]:
            parameters_dict["n_perms"] = params.moran_n_perms
        if params.analysis_type == "local_moran":
            parameters_dict["n_perms"] = params.local_moran_permutations
        random_seed = _ANALYSIS_SEEDS.get(params.analysis_type)
        if random_seed is not None:
            parameters_dict["random_seed"] = random_seed
        # Add getis_ord-specific params for downstream consumers (viz, export)
        if params.analysis_type == "getis_ord":
            parameters_dict["alpha"] = params.getis_ord_alpha
            parameters_dict["correction"] = params.getis_ord_correction
            # z_threshold is derived from alpha; store for downstream consumers
            if "parameters" in result and "z_threshold" in result["parameters"]:
                parameters_dict["z_threshold"] = result["parameters"]["z_threshold"]

        # Extract summary fields for MCP response (detailed statistics excluded)
        summary = _extract_result_summary(result, params.analysis_type)

        # Extract statistics for metadata
        statistics_dict: dict[str, int | float] = {
            "n_cells": adata.n_obs,
        }
        if "n_significant" in result:
            statistics_dict["n_significant"] = summary["n_significant"]
        if "mean_score" in result:
            statistics_dict["mean_score"] = result["mean_score"]

        # Store metadata
        analysis_name = f"spatial_stats_{params.analysis_type}"
        store_analysis_metadata(
            adata,
            analysis_name=analysis_name,
            method=params.analysis_type,
            parameters=parameters_dict,
            results_keys=results_keys_dict,
            statistics=statistics_dict,
        )

        # Export results to CSV for reproducibility
        export_analysis_result(adata, data_id, analysis_name)

        tool_result = SpatialStatisticsResult(
            data_id=data_id,
            analysis_type=params.analysis_type,
            n_features_analyzed=summary["n_features_analyzed"],
            n_significant=summary["n_significant"],
            top_features=summary["top_features"],
            summary_metrics=summary["summary_metrics"],
            # Per-spot analyses write their results as obs columns and have no
            # single uns table; the metadata entry lists every column they
            # wrote, so it is what a caller needs to find them.
            results_key=summary.get("results_key") or f"{analysis_name}_metadata",
            spatial_graph=spatial_graph,
            random_seed=random_seed,
            statistics=result,  # Excluded from MCP response via Field(exclude=True)
        )
        await ctx.set_adata(data_id, adata)
        return tool_result

    except ChatSpatialError:
        raise
    except Exception as e:
        raise ProcessingError(f"Error in {params.analysis_type} analysis: {e}") from e


# ============================================================================
# HELPER FUNCTIONS
# ============================================================================


def _cluster_labels_for_dimension(
    adata: ad.AnnData, cluster_key: str | None, n_labels: int
) -> list[str]:
    if not cluster_key or cluster_key not in adata.obs.columns:
        return [str(i) for i in range(n_labels)]

    cluster_col = adata.obs[cluster_key]
    if isinstance(cluster_col.dtype, pd.CategoricalDtype):
        all_labels = list(cluster_col.cat.categories)
        counts = cluster_col.value_counts(sort=False, dropna=True)
        observed_labels = counts.index[counts.to_numpy() > 0].tolist()
    else:
        all_labels = observed_labels = list(cluster_col.dropna().unique())

    if len(all_labels) == n_labels:
        return [str(label) for label in all_labels]
    if len(observed_labels) == n_labels:
        return [str(label) for label in observed_labels]
    return [str(i) for i in range(n_labels)]


def _summarize_co_occurrence_payload(
    payload: dict[str, Any], labels: list[str]
) -> dict[str, Any]:
    try:
        occ = np.asarray(payload.get("occ"), dtype=float)
    except (TypeError, ValueError):
        return {"top_features": [], "summary_metrics": {}}

    if occ.ndim != 3:
        return {"top_features": [], "summary_metrics": {}}

    finite_mask = np.isfinite(occ)
    if not finite_mask.any():
        return {"top_features": [], "summary_metrics": {}}

    finite_occ = np.where(finite_mask, occ, np.nan)
    n_rows, _n_cols, n_intervals = finite_occ.shape

    pair_max = np.nanmax(finite_occ, axis=2)
    top_features = _rank_symmetric_pairs(pair_max, labels)

    peak_index = np.unravel_index(np.nanargmax(finite_occ), finite_occ.shape)
    peak_interval_index = int(peak_index[2])
    summary_metrics: dict[str, float] = {
        "n_intervals": float(n_intervals),
        "mean_co_occurrence": float(np.nanmean(finite_occ)),
        "peak_co_occurrence": float(finite_occ[peak_index]),
        "peak_interval_index": float(peak_interval_index),
    }

    interval_edges = payload.get("interval")
    if interval_edges is not None:
        try:
            interval_edges = np.asarray(interval_edges, dtype=float)
        except (TypeError, ValueError):
            interval_edges = None
    if interval_edges is not None and interval_edges.ndim == 1:
        interval_indices = [0, -1, peak_interval_index, peak_interval_index + 1]
    else:
        interval_indices = []
    if (
        interval_edges is not None
        and interval_edges.ndim == 1
        and len(interval_edges) > peak_interval_index + 1
        and np.isfinite(interval_edges[interval_indices]).all()
    ):
        summary_metrics.update(
            {
                "distance_min": float(interval_edges[0]),
                "distance_max": float(interval_edges[-1]),
                "peak_distance_midpoint": float(
                    (
                        interval_edges[peak_interval_index]
                        + interval_edges[peak_interval_index + 1]
                    )
                    / 2
                ),
            }
        )

    return {"top_features": top_features, "summary_metrics": summary_metrics}


def _centrality_scores_to_dataframe(scores: Any) -> pd.DataFrame:
    if isinstance(scores, pd.DataFrame):
        return scores
    if isinstance(scores, dict):
        first_value = next(iter(scores.values()), None)
        if isinstance(first_value, dict):
            return pd.DataFrame.from_dict(scores, orient="index")
        try:
            return pd.DataFrame(scores)
        except ValueError:
            return pd.DataFrame.from_dict(scores, orient="index")
    return pd.DataFrame()


def _summarize_centrality_scores(scores: Any) -> dict[str, Any]:
    scores_df = _centrality_scores_to_dataframe(scores)
    if scores_df.empty:
        return {"top_features": [], "summary_metrics": {}}

    numeric_scores = scores_df.select_dtypes(include="number")
    if numeric_scores.empty:
        numeric_scores = scores_df.apply(pd.to_numeric, errors="coerce").dropna(
            axis=1, how="all"
        )
    if numeric_scores.empty:
        return {"top_features": [], "summary_metrics": {}}

    if "degree_centrality" in numeric_scores.columns:
        primary_metric = "degree_centrality"
    elif "mean_degree" in numeric_scores.columns:
        primary_metric = "mean_degree"
    elif "degree" in numeric_scores.columns:
        primary_metric = "degree"
    else:
        primary_metric = numeric_scores.columns[0]

    primary_scores = (
        numeric_scores[primary_metric].dropna().sort_values(ascending=False)
    )
    top_features = [str(label) for label in primary_scores.index[:10]]

    summary_metrics: dict[str, float] = {
        "n_centrality_metrics": float(len(numeric_scores.columns)),
        "top_centrality_score": (
            float(primary_scores.iloc[0]) if len(primary_scores) else 0.0
        ),
    }
    metrics = [
        primary_metric,
        *[metric for metric in numeric_scores.columns if metric != primary_metric][:2],
    ]
    for metric in metrics:
        metric_values = numeric_scores[metric].dropna()
        if metric_values.empty:
            continue
        metric_key = str(metric).replace(" ", "_")
        if metric_key.startswith("mean_"):
            metric_key = metric_key.removeprefix("mean_")
        summary_metrics[f"top_{metric_key}"] = float(metric_values.max())
        summary_metrics[f"average_{metric_key}"] = float(metric_values.mean())

    return {"top_features": top_features, "summary_metrics": summary_metrics}


def _rank_features_by_count(counts: dict[str, Any], limit: int = 10) -> list[str]:
    """Order features by how much the statistic found, most first.

    Per-feature analyses accumulate their results one gene or one category at a
    time, so iterating them returns the caller's input order, which says
    nothing about where the statistic actually found structure. Ties break on
    the feature name to keep the response reproducible.
    """
    ordered = sorted(counts.items(), key=lambda item: (-float(item[1]), str(item[0])))
    return [str(name) for name, _count in ordered[:limit]]


def _rank_symmetric_pairs(
    matrix: Any,
    labels: Sequence[Any],
    *,
    limit: int = 10,
    minimum: Optional[float] = None,
) -> list[str]:
    """Rank the distinct cluster pairs of a symmetric cluster x cluster matrix.

    Neighborhood enrichment and co-occurrence both produce symmetric matrices,
    so (i, j) and (j, i) are one finding and reporting both spends half the
    response on mirror images. The diagonal is excluded because a spatially
    coherent cluster neighbours itself by construction: with as many clusters
    as response slots, self-pairs would fill the list with a property of
    spatial data instead of a result. Ties break on position so repeated runs
    agree.
    """
    values = np.asarray(matrix, dtype=float)
    if values.ndim != 2 or values.shape[0] != values.shape[1]:
        return []

    n_clusters = values.shape[0]
    pair_labels = (
        [str(label) for label in labels]
        if len(labels) == n_clusters
        else [str(index) for index in range(n_clusters)]
    )

    # Read both directions so an off-diagonal value is never dropped if a
    # backend ever returns the relation on one side only.
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        symmetric = np.fmax(values, values.T)

    rows, cols = np.triu_indices(n_clusters, k=1)
    scores = symmetric[rows, cols]
    keep = np.isfinite(scores)
    if minimum is not None:
        keep &= scores > minimum
    rows, cols, scores = rows[keep], cols[keep], scores[keep]

    order = np.argsort(-scores, kind="stable")[:limit]
    return [f"{pair_labels[rows[i]]}-{pair_labels[cols[i]]}" for i in order]


def _summarize_bivariate_moran_pairs(
    result: dict[str, Any], threshold: float = 0.3
) -> dict[str, Any]:
    bivariate_results = result.get("bivariate_morans_i", {})
    finite_pairs = [
        (str(pair), float(value))
        for pair, value in bivariate_results.items()
        if np.isfinite(value)
    ]
    notable_pairs = [
        (pair, value) for pair, value in finite_pairs if abs(value) > threshold
    ]
    notable_pairs.sort(key=lambda item: abs(item[1]), reverse=True)

    values = [value for _pair, value in finite_pairs]
    summary_metrics = {
        "mean_bivariate_i": float(result.get("mean_bivariate_i", 0.0)),
        "notable_abs_i_threshold": float(threshold),
        "max_bivariate_i": float(max(values)) if values else 0.0,
        "min_bivariate_i": float(min(values)) if values else 0.0,
        "max_abs_bivariate_i": float(
            max((abs(value) for value in values), default=0.0)
        ),
    }

    return {
        "n_significant": len(notable_pairs),
        "top_features": [pair for pair, _value in notable_pairs[:10]],
        "summary_metrics": summary_metrics,
    }


def _extract_result_summary(
    result: dict[str, Any], analysis_type: str
) -> dict[str, Any]:
    """Extract compact summary from analysis result for MCP response.

    This function extracts the most informative fields from detailed analysis results,
    keeping the MCP response small while preserving actionable insights for the LLM.

    Args:
        result: Full result dictionary from analysis function
        analysis_type: Type of spatial analysis performed

    Returns:
        Dictionary with standardized summary fields:
        - n_features_analyzed: Number of genes/clusters analyzed
        - n_significant: Number of significant results
        - top_features: List of top significant features (max 10)
        - summary_metrics: Key numeric metrics
        - results_key: Key in adata.uns holding one results table, left None by
          analyses that write per-spot obs columns instead
    """
    summary: dict[str, Any] = {
        "n_features_analyzed": 0,
        "n_significant": None,
        "top_features": [],
        "summary_metrics": {},
        "results_key": None,
    }

    # Extract based on analysis type
    if analysis_type == "moran":
        summary["n_features_analyzed"] = result.get("n_genes_analyzed", 0)
        summary["n_significant"] = result.get("n_significant")
        summary["top_features"] = result.get("top_highest_autocorrelation", [])[:10]
        summary["summary_metrics"] = {"mean_morans_i": result.get("mean_morans_i", 0.0)}
        summary["results_key"] = result.get("analysis_key")

    elif analysis_type == "geary":
        summary["n_features_analyzed"] = result.get("n_genes_analyzed", 0)
        summary["n_significant"] = result.get("n_significant")
        summary["top_features"] = result.get("top_positive_autocorrelation", [])[:10]
        summary["summary_metrics"] = {
            "mean_gearys_c": result.get("mean_gearys_c", 0.0),
            "min_gearys_c": result.get("min_gearys_c", 0.0),
            "max_gearys_c": result.get("max_gearys_c", 0.0),
        }
        summary["results_key"] = result.get("analysis_key")

    elif analysis_type == "local_moran":
        # Match field names from _analyze_local_moran return value
        genes_analyzed = result.get("genes_analyzed", [])
        summary["n_features_analyzed"] = len(genes_analyzed)

        # Compute statistics from per-gene results
        per_gene_results = result.get("results", {})
        summary["top_features"] = _rank_features_by_count(
            {
                gene: gene_result.get("n_significant", 0)
                for gene, gene_result in per_gene_results.items()
            }
        )
        total_significant = sum(
            r.get("n_significant", 0) for r in per_gene_results.values()
        )
        summary["n_significant"] = total_significant

        # Compute mean hotspots/coldspots per gene
        n_genes = len(per_gene_results)
        if n_genes > 0:
            total_hotspots = sum(
                r.get("n_hotspots", 0) for r in per_gene_results.values()
            )
            total_coldspots = sum(
                r.get("n_coldspots", 0) for r in per_gene_results.values()
            )
            summary["summary_metrics"] = {
                "mean_hotspots_per_gene": total_hotspots / n_genes,
                "mean_coldspots_per_gene": total_coldspots / n_genes,
            }
        else:
            summary["summary_metrics"] = {
                "mean_hotspots_per_gene": 0.0,
                "mean_coldspots_per_gene": 0.0,
            }

    elif analysis_type == "getis_ord":
        summary["n_features_analyzed"] = len(result.get("genes_analyzed", []))
        per_gene_results = result.get("results", {})
        # Corrected counts exist only where a multiple-testing correction ran;
        # one lookup per gene keeps the totals and the ranking on the same
        # numbers.
        spot_counts = {
            gene: int(
                gene_result.get(
                    "n_hot_spots_corrected", gene_result.get("n_hot_spots", 0)
                )
            )
            + int(
                gene_result.get(
                    "n_cold_spots_corrected", gene_result.get("n_cold_spots", 0)
                )
            )
            for gene, gene_result in per_gene_results.items()
        }
        total_hot = sum(
            int(r.get("n_hot_spots_corrected", r.get("n_hot_spots", 0)))
            for r in per_gene_results.values()
        )
        total_cold = sum(
            int(r.get("n_cold_spots_corrected", r.get("n_cold_spots", 0)))
            for r in per_gene_results.values()
        )
        summary["top_features"] = _rank_features_by_count(spot_counts)
        summary["n_significant"] = total_hot + total_cold
        summary["summary_metrics"] = {
            "total_hotspots": total_hot,
            "total_coldspots": total_cold,
        }

    elif analysis_type == "neighborhood":
        summary["n_features_analyzed"] = result.get("n_clusters", 0)
        summary["n_significant"] = result.get("n_enriched_pairs", 0)
        summary["top_features"] = result.get("top_enriched_pairs", [])[:10]
        summary["summary_metrics"] = {
            "max_enrichment": result.get("max_enrichment", 0.0),
            "min_enrichment": result.get("min_enrichment", 0.0),
            "z_threshold": result.get("z_threshold", 0.0),
            "n_depleted_pairs": result.get("n_depleted_pairs", 0),
            "max_self_enrichment": result.get("max_self_enrichment", 0.0),
            "n_self_enriched_clusters": result.get("n_self_enriched_clusters", 0),
        }
        summary["results_key"] = result.get("analysis_key")

    elif analysis_type in ("co_occurrence", "ripley", "centrality"):
        # Cluster-keyed analyses share one response shape; each supplies what it
        # actually computed and omits what it does not (n_significant stays None
        # for the purely descriptive ones).
        summary["n_features_analyzed"] = result.get("n_clusters", 0)
        summary["n_significant"] = result.get("n_significant")
        summary["top_features"] = result.get("top_features", [])[:10]
        summary["summary_metrics"] = result.get("summary_metrics", {})
        summary["results_key"] = result.get("analysis_key")

    elif analysis_type == "bivariate_moran":
        summary["n_features_analyzed"] = result.get("n_pairs_analyzed", 0)
        summary.update(_summarize_bivariate_moran_pairs(result))

    elif analysis_type == "join_count":
        # Binary join count - always 2 categories
        summary["n_features_analyzed"] = 2
        alpha_value = result.get("alpha", 0.05)
        alpha = float(alpha_value) if isinstance(alpha_value, (int, float)) else 0.05
        p_value = result.get("p_value")
        finite_p_value = (
            float(p_value)
            if isinstance(p_value, (int, float)) and np.isfinite(p_value)
            else None
        )
        summary["n_significant"] = (
            1 if finite_p_value is not None and finite_p_value < alpha else 0
        )
        summary["summary_metrics"] = {
            "bb_joins": result.get("bb", 0),
            "ww_joins": result.get("ww", 0),
            "bw_joins": result.get("bw", 0),
            "total_joins": result.get("J", 0),
        }
        if finite_p_value is not None:
            summary["summary_metrics"]["p_value"] = finite_p_value

    elif analysis_type == "local_join_count":
        # Match field names from _analyze_local_join_count return value
        summary["n_features_analyzed"] = result.get("n_categories", 0)
        # Sum n_significant across all categories from per_category_stats
        per_category_stats = result.get("per_category_stats", {})
        total_significant = sum(
            stats.get("n_significant", 0) for stats in per_category_stats.values()
        )
        summary["n_significant"] = total_significant
        summary["top_features"] = _rank_features_by_count(
            {
                str(category): stats.get("n_significant", 0)
                for category, stats in per_category_stats.items()
            }
        )
        # Compute mean hotspots per category
        n_categories = len(per_category_stats)
        if n_categories > 0:
            total_hotspots = sum(
                stats.get("n_hotspots", 0) for stats in per_category_stats.values()
            )
            summary["summary_metrics"] = {
                "mean_hotspots_per_category": total_hotspots / n_categories,
                "total_significant_clusters": total_significant,
            }
        else:
            summary["summary_metrics"] = {
                "mean_hotspots_per_category": 0.0,
                "total_significant_clusters": 0,
            }

    elif analysis_type == "network_properties":
        summary["n_features_analyzed"] = int(result.get("n_nodes", 0))
        summary["results_key"] = result.get("analysis_key")
        summary["summary_metrics"] = {
            k: v
            for k, v in result.items()
            # bool is an int subclass, and summary_metrics is numeric, so a
            # flag would surface as a bare 0/1. n_components already says
            # whether the graph is connected.
            if isinstance(v, (int, float))
            and not isinstance(v, bool)
            and k not in ("n_cells", "n_neighbors")
        }

    elif analysis_type == "spatial_centrality":
        centrality_summary = _summarize_centrality_scores(
            result.get("cluster_centrality", {})
        )
        summary["results_key"] = result.get("analysis_key")
        summary["n_features_analyzed"] = len(result.get("cluster_centrality", {}))
        summary["top_features"] = centrality_summary["top_features"]
        summary_metrics = centrality_summary["summary_metrics"].copy()
        for key, value in result.get("global_stats", {}).items():
            if isinstance(value, (int, float)):
                summary_metrics[f"global_{key}"] = float(value)
        summary["summary_metrics"] = summary_metrics

    return summary


# Seed of every permutation or simulation null in this module (squidpy's
# spatial_autocorr and ripley, esda's local statistics and join counts), so a
# recorded call replays to the same p-values. No parameter exposes it; it is the
# value the R deconvolution backends use (R_RANDOM_SEED). The statistics
# themselves (Moran's I, Geary's C, local I, Gi*) do not depend on it.
PERMUTATION_SEED = 42

# The seed each analysis's null distribution is drawn with. Neighborhood
# enrichment has always used squidpy's seed=0 and keeps it, so its results do
# not change; analyses without a random null are absent.
_ANALYSIS_SEEDS = {
    "moran": PERMUTATION_SEED,
    "geary": PERMUTATION_SEED,
    "ripley": PERMUTATION_SEED,
    "getis_ord": PERMUTATION_SEED,
    "local_moran": PERMUTATION_SEED,
    "join_count": PERMUTATION_SEED,
    "local_join_count": PERMUTATION_SEED,
    "neighborhood": 0,
}


@contextmanager
def _seeded_numpy_global_rng(seed: int):
    """Seed NumPy's global RNG for a call that offers no seed, then restore it.

    The process-wide lock keeps a concurrent tool body from drawing from, or
    reseeding, the global RNG in between.
    """
    from ..utils.async_utils import GLOBAL_RNG_LOCK

    with GLOBAL_RNG_LOCK:
        state = np.random.get_state()
        np.random.seed(seed)
        try:
            yield
        finally:
            np.random.set_state(state)


def _get_optimal_n_jobs(n_obs: int, requested_n_jobs: Optional[int] = None) -> int:
    """Determine optimal number of parallel jobs based on data size."""
    import os

    if requested_n_jobs is not None:
        if requested_n_jobs == -1:
            # "All cores" means the CPUs this process was allocated, not every
            # core of the machine (os.cpu_count() reports a whole cluster node).
            return allocated_cpu_count()
        return requested_n_jobs

    # Smart defaults based on data size. squidpy's permutation p-values depend
    # on the worker count, so these stay fixed numbers rather than following
    # the allocation.
    if n_obs < 1000:
        return 1  # Single thread for small data
    elif n_obs < 5000:
        return min(2, os.cpu_count() or 1)
    else:
        return min(4, os.cpu_count() or 1)


# ============================================================================
# CORE ANALYSIS FUNCTIONS
# ============================================================================


def _rank_extremes(
    scores: pd.Series,
    *,
    strongest: str,
    limit: int = 10,
) -> tuple[list[str], list[str]]:
    """Split a ranked statistic into its strongest and weakest features.

    A feature must never appear in both lists — it cannot be at once the
    strongest and the weakest signal. The strongest end is therefore filled
    first: with few features it holds the complete ranking and the weakest end
    stays empty, because it could only repeat the same features in reverse.

    Args:
        scores: Per-feature statistic indexed by feature name.
        strongest: Which end of the scale means the strongest signal —
            ``"largest"`` for Moran's I, ``"smallest"`` for Geary's C.
        limit: Maximum number of features per list.

    Returns:
        ``(strongest, weakest)`` feature names, strongest signal first in each.
    """
    n_strongest = min(limit, len(scores))
    n_weakest = min(limit, len(scores) - n_strongest)

    # One ordering feeds both ends, so ties cannot place a feature in both.
    ordered = scores.sort_values(ascending=strongest == "smallest").index.tolist()
    weakest = list(reversed(ordered[len(ordered) - n_weakest :])) if n_weakest else []
    return ordered[:n_strongest], weakest


def _select_autocorrelation_genes(
    adata: ad.AnnData, params: SpatialStatisticsParameters, analysis_name: str
) -> list[str]:
    """Genes for a gene-level autocorrelation statistic (Moran's I, Geary's C)."""
    if params.genes is None and params.gene_selection == "all":
        return adata.var_names.astype(str).tolist()
    return select_genes_for_analysis(
        adata,
        genes=params.genes,
        n_genes=params.n_top_genes,
        analysis_name=analysis_name,
    )


def _add_rank_column(results_df: pd.DataFrame, statistic: str, ascending: bool) -> None:
    """Rank genes by the statistic, 1 = strongest autocorrelation (NaN last)."""
    results_df["rank"] = (
        results_df[statistic]
        .rank(ascending=ascending, method="first", na_option="bottom")
        .astype(int)
    )


def _analyze_morans_i(
    adata: ad.AnnData,
    params: SpatialStatisticsParameters,
    ctx: "ToolContext",
) -> dict[str, Any]:
    """
    Calculates Moran's I to measure global spatial autocorrelation for genes.

    Moran's I is a statistic that indicates whether the expression of a gene is
    spatially clustered, dispersed, or randomly distributed.
    - A value near +1.0 indicates strong clustering of similar expression values.
    - A value near -1.0 indicates dispersion (a checkerboard-like pattern).
    - A value near 0 indicates a random spatial distribution.

    The analysis is performed on highly variable genes by default, but a
    specific gene list can be provided.
    """
    genes = _select_autocorrelation_genes(adata, params, "Moran's I")

    # Optimize parallelization
    n_jobs = _get_optimal_n_jobs(adata.n_obs, params.n_jobs)

    # Run spatial autocorrelation
    sq.gr.spatial_autocorr(
        adata,
        mode="moran",
        genes=genes,
        n_perms=params.moran_n_perms,
        two_tailed=params.moran_two_tailed,
        n_jobs=n_jobs,
        backend=params.backend,
        seed=_ANALYSIS_SEEDS["moran"],
        show_progress_bar=False,
    )

    # Extract results
    moran_key = "moranI"
    if moran_key in adata.uns:
        results_df = adata.uns[moran_key]

        # Apply FDR correction for multiple testing across genes
        raw_pvals = results_df["pval_norm"].values
        _, fdr_pvals = adjust_pvalues(
            raw_pvals,
            method="fdr_bh",
            ctx=ctx,
            feature="Moran's I gene-level p-value correction",
        )
        results_df["pval_norm_fdr"] = fdr_pvals
        _add_rank_column(results_df, "I", ascending=False)
        adata.uns[moran_key] = results_df

        # Use FDR-corrected significance
        significant_genes = results_df[
            results_df["pval_norm_fdr"] < 0.05
        ].index.tolist()

        highest, lowest = _rank_extremes(results_df["I"], strongest="largest")

        return {
            "n_genes_analyzed": len(genes),
            "n_significant": len(significant_genes),
            "top_highest_autocorrelation": highest,
            "top_lowest_autocorrelation": lowest,
            "mean_morans_i": float(results_df["I"].mean()),
            "analysis_key": moran_key,
            "note": "top_highest/top_lowest refer to autocorrelation strength, not positive/negative correlation",
        }

    raise ProcessingError("Moran's I computation did not produce results")


def _analyze_gearys_c(
    adata: ad.AnnData,
    params: SpatialStatisticsParameters,
    ctx: "ToolContext",
) -> dict[str, Any]:
    """Compute Geary's C spatial autocorrelation."""
    genes = _select_autocorrelation_genes(adata, params, "Geary's C")

    sq.gr.spatial_autocorr(
        adata,
        mode="geary",
        genes=genes,
        n_perms=params.moran_n_perms,
        two_tailed=params.moran_two_tailed,
        n_jobs=_get_optimal_n_jobs(adata.n_obs, params.n_jobs),
        backend=params.backend,
        seed=_ANALYSIS_SEEDS["geary"],
        show_progress_bar=False,
    )

    geary_key = "gearyC"
    if geary_key in adata.uns:
        results_df = adata.uns[geary_key]
        if isinstance(results_df, pd.DataFrame):
            if "pval_norm" in results_df.columns:
                raw_pvals = results_df["pval_norm"].values
                _, fdr_pvals = adjust_pvalues(
                    raw_pvals,
                    method="fdr_bh",
                    ctx=ctx,
                    feature="Geary's C gene-level p-value correction",
                )
                results_df["pval_norm_fdr"] = fdr_pvals
            _add_rank_column(results_df, "C", ascending=True)
            adata.uns[geary_key] = results_df

            if "pval_norm_fdr" in results_df.columns:
                significant_genes = results_df[
                    results_df["pval_norm_fdr"] < 0.05
                ].index.tolist()
            elif "pval_norm" in results_df.columns:
                significant_genes = results_df[
                    results_df["pval_norm"] < 0.05
                ].index.tolist()
            else:
                significant_genes = []

            positive, weak = _rank_extremes(results_df["C"], strongest="smallest")

            return {
                "n_genes_analyzed": len(genes),
                "n_significant": len(significant_genes),
                "top_positive_autocorrelation": positive,
                "top_weak_autocorrelation": weak,
                "mean_gearys_c": float(results_df["C"].mean()),
                "min_gearys_c": float(results_df["C"].min()),
                "max_gearys_c": float(results_df["C"].max()),
                "analysis_key": geary_key,
                "note": "Lower Geary's C indicates stronger positive spatial autocorrelation",
            }

    raise ProcessingError("Geary's C computation did not produce results")


def _analyze_neighborhood_enrichment(
    adata: ad.AnnData,
    params: SpatialStatisticsParameters,
    ctx: "ToolContext",
) -> dict[str, Any]:
    """Compute neighborhood enrichment analysis."""
    cluster_key = params.cluster_key
    n_jobs = _get_optimal_n_jobs(adata.n_obs, params.n_jobs)
    sq.gr.nhood_enrichment(
        adata,
        cluster_key=cluster_key,
        n_perms=params.neighborhood_n_perms,
        n_jobs=n_jobs,
        backend=params.backend,
        seed=_ANALYSIS_SEEDS["neighborhood"],
        show_progress_bar=False,
    )

    analysis_key = f"{cluster_key}_nhood_enrichment"
    if analysis_key in adata.uns:
        z_scores = adata.uns[analysis_key]["zscore"]

        # Use nanmax/nanmin to handle NaN values from sparse cell type distributions
        # NaN can occur when certain cell type pairs have insufficient neighborhoods
        z_threshold = 1.96
        upper_rows, upper_cols = np.triu_indices_from(z_scores)
        upper_z = z_scores[upper_rows, upper_cols]
        cluster_labels = list(adata.obs[cluster_key].cat.categories)
        enriched_mask = upper_z > z_threshold
        depleted_mask = upper_z < -z_threshold
        # Self-enrichment leaves the ranked pairs (see _rank_symmetric_pairs)
        # but stays reported, because a cluster that does not neighbour itself
        # is itself a finding.
        self_z = np.diagonal(z_scores)
        finite_self_z = self_z[np.isfinite(self_z)]
        return {
            "n_clusters": len(z_scores),
            "n_enriched_pairs": int(np.nansum(enriched_mask)),
            "n_depleted_pairs": int(np.nansum(depleted_mask)),
            "top_enriched_pairs": _rank_symmetric_pairs(
                z_scores, cluster_labels, minimum=z_threshold
            ),
            "z_threshold": z_threshold,
            "max_enrichment": float(np.nanmax(z_scores)),
            "min_enrichment": float(np.nanmin(z_scores)),
            "max_self_enrichment": (
                float(finite_self_z.max()) if finite_self_z.size else 0.0
            ),
            "n_self_enriched_clusters": int((finite_self_z > z_threshold).sum()),
            "analysis_key": analysis_key,
        }

    raise ProcessingError("Neighborhood enrichment did not produce results")


def _analyze_co_occurrence(
    adata: ad.AnnData,
    params: SpatialStatisticsParameters,
    ctx: "ToolContext",
) -> dict[str, Any]:
    """Compute co-occurrence analysis.

    Args:
        adata: AnnData object with spatial coordinates
        params: Parameters including cluster_key and co_occurrence_interval
        ctx: Tool context for logging

    Returns:
        Analysis results with n_clusters and analysis_key
    """
    cluster_key = params.cluster_key
    # Get interval from params (default: 50)
    interval = (
        params.co_occurrence_interval
        if params.co_occurrence_interval is not None
        else 50
    )

    sq.gr.co_occurrence(adata, cluster_key=cluster_key, interval=interval)

    analysis_key = f"{cluster_key}_co_occurrence"
    if analysis_key in adata.uns:
        co_occurrence = adata.uns[analysis_key]["occ"]
        interval_data = adata.uns[analysis_key].get("interval", None)

        result = {
            "n_clusters": len(co_occurrence),
            "analysis_key": analysis_key,
            # interval_data contains bin edges (length = n_intervals + 1)
            "n_intervals": (
                len(interval_data) - 1 if interval_data is not None else interval
            ),
        }

        # Store interval info for visualization
        if interval_data is not None:
            result["distance_range"] = (
                float(interval_data[0]),
                float(interval_data[-1]),
            )

        labels = _cluster_labels_for_dimension(adata, cluster_key, len(co_occurrence))
        result.update(_summarize_co_occurrence_payload(adata.uns[analysis_key], labels))
        return result

    raise ProcessingError("Co-occurrence analysis did not produce results")


def _analyze_ripleys_k(
    adata: ad.AnnData,
    params: SpatialStatisticsParameters,
    ctx: "ToolContext",
) -> dict[str, Any]:
    """Compute Ripley's K function."""
    cluster_key = params.cluster_key
    try:
        sq.gr.ripley(
            adata,
            cluster_key=cluster_key,
            mode="L",  # L-function (variance-stabilized)
            n_simulations=20,
            n_observations=min(1000, adata.n_obs),
            max_dist=None,
            n_steps=50,
            seed=_ANALYSIS_SEEDS["ripley"],
        )

        # Get number of clusters from the cluster key
        n_clusters = len(adata.obs[cluster_key].unique())

        analysis_key = f"{cluster_key}_ripley_L"

        # squidpy compares each cluster against a simulated envelope and stores
        # one p-value row per cluster category, in category order.
        categories = [
            str(c) for c in adata.obs[cluster_key].astype("category").cat.categories
        ]
        pvalues = np.asarray(adata.uns.get(analysis_key, {}).get("pvalues", []))

        n_significant: int | None = None
        top_features: list[str] = []
        summary_metrics: dict[str, float] = {}
        if pvalues.size and pvalues.shape[0] == len(categories):
            # A cluster departs from spatial randomness if any distance bin does.
            significant_bins = (pvalues < 0.05).sum(axis=1)
            n_significant = int((significant_bins > 0).sum())
            top_features = [
                categories[i]
                for i in np.argsort(-significant_bins, kind="stable")
                if significant_bins[i] > 0
            ]
            summary_metrics = {
                "n_distance_bins": float(pvalues.shape[1]),
                "max_significant_bins": float(significant_bins.max()),
                "mean_significant_bins": float(significant_bins.mean()),
            }

        return {
            "analysis_completed": True,
            "analysis_key": analysis_key,
            "n_clusters": n_clusters,
            "n_significant": n_significant,
            "top_features": top_features,
            "summary_metrics": summary_metrics,
        }
    except ChatSpatialError:
        raise
    except Exception as e:
        raise ProcessingError(f"Ripley's K analysis failed: {e}") from e


def _analyze_getis_ord(
    adata: ad.AnnData,
    params: SpatialStatisticsParameters,
    ctx: "ToolContext",
) -> dict[str, Any]:
    """
    Performs Getis-Ord Gi* analysis to identify local spatial clusters.

    This method identifies statistically significant hot spots (clusters of high
    gene expression) and cold spots (clusters of low gene expression). It computes
    a Z-score for each spot, where high positive Z-scores indicate hot spots and
    low negative Z-scores indicate cold spots.

    The significance threshold is determined by params.getis_ord_alpha, and
    multiple testing correction is applied according to params.getis_ord_correction.

    References
    ----------
    Getis, A. & Ord, J.K. (1992). The Analysis of Spatial Association by Use of
    Distance Statistics. Geographical Analysis, 24(3), 189-206.

    Ord, J.K. & Getis, A. (1995). Local Spatial Autocorrelation Statistics:
    Distributional Issues and an Application. Geographical Analysis, 27(4), 286-306.
    """
    # Unified gene selection
    genes = select_genes_for_analysis(
        adata,
        genes=params.genes,
        n_genes=params.n_top_genes,
        analysis_name="Getis-Ord Gi*",
    )

    getis_ord_results = {}
    warnings_out: list[str] = []

    getisord = require_module("esda", "esda.getisord", feature="Getis-Ord Gi* analysis")
    weights = require_module(
        "libpysal", "libpysal.weights", feature="Getis-Ord Gi* analysis"
    )
    from scipy.stats import norm

    try:
        # Calculate Z-score threshold from alpha level (two-tailed test)
        z_threshold = norm.ppf(1 - params.getis_ord_alpha / 2)

        coords = require_spatial_coords(adata)
        w = weights.KNN.from_array(coords, k=params.n_neighbors)
        w.transform = "r"
        # n_jobs=None picks by size; Getis-Ord's per-gene worker start-up costs
        # more than it saves on Visium-sized data, so 1 stays the default.
        n_jobs = _get_optimal_n_jobs(adata.n_obs, params.n_jobs)

        # OPTIMIZATION: Extract all genes at once before loop (batch extraction)
        # This provides 50-150x speedup by avoiding repeated AnnData slicing overhead
        y_all_genes = to_dense(adata[:, genes].X)

        # Collect all results for batch assignment (avoids DataFrame fragmentation)
        all_z_scores = {}
        all_pvalues = {}

        for i, gene in enumerate(genes):
            # OPTIMIZATION: Direct indexing from pre-extracted dense matrix (fast!)
            y = y_all_genes[:, i].astype(np.float64)

            # keep_simulations=False: p_sim and Zs do not depend on it, and
            # keeping them stores an n_spots x permutations array per gene.
            local_g = getisord.G_Local(
                y,
                w,
                transform="R",
                star=True,
                keep_simulations=False,
                # esda's own default n_jobs=-1 means os.cpu_count() worker
                # processes: every core of a cluster node, however few the job
                # was allocated. The seeded permutations do not depend on it.
                n_jobs=n_jobs,
                seed=_ANALYSIS_SEEDS["getis_ord"],
            )

            # Collect results (don't assign to obs yet - causes fragmentation)
            all_z_scores[gene] = local_g.Zs
            all_pvalues[gene] = local_g.p_sim

            # Count hotspots/coldspots using Z-threshold
            getis_ord_results[gene] = {
                "mean_z": float(np.mean(local_g.Zs)),
                "std_z": float(np.std(local_g.Zs)),
                "n_hot_spots": int(np.sum(local_g.Zs > z_threshold)),
                "n_cold_spots": int(np.sum(local_g.Zs < -z_threshold)),
                "n_significant_raw": int(
                    np.sum(local_g.p_sim < params.getis_ord_alpha)
                ),
            }

        # Batch assign z-scores and p-values to adata.obs (avoids fragmentation)
        obs_updates = {}
        for gene in genes:
            obs_updates[f"{gene}_getis_ord_z"] = all_z_scores[gene]
            obs_updates[f"{gene}_getis_ord_p"] = all_pvalues[gene]

        # Apply multiple testing correction if requested.
        # Both methods correct within each gene across spots (consistent family).
        if params.getis_ord_correction != "none":
            if params.getis_ord_correction == "bonferroni":
                # p_sim is a permutation p-value, at least 1/(permutations + 1),
                # so the Bonferroni-corrected value cannot fall below
                # n_spots/(permutations + 1). Past that floor no spot can ever
                # be significant, whatever the data.
                n_permutations = (
                    getattr(local_g, "permutations", None) if genes else None
                )
                if n_permutations:
                    p_floor = adata.n_obs / (n_permutations + 1)
                    if p_floor >= params.getis_ord_alpha:
                        warnings_out.append(
                            "getis_ord_correction='bonferroni' cannot detect any "
                            f"hot or cold spot here: with {n_permutations} "
                            f"permutations and {adata.n_obs} spots the smallest "
                            f"corrected p-value is {min(p_floor, 1.0):.3g}, above "
                            f"getis_ord_alpha={params.getis_ord_alpha}. Use "
                            "getis_ord_correction='fdr_bh'."
                        )
                for gene in genes:
                    p_values = all_pvalues[gene]
                    n_spots = len(p_values)
                    p_corrected = np.minimum(p_values * n_spots, 1.0)
                    obs_updates[f"{gene}_getis_ord_p_corrected"] = p_corrected

                    corrected_alpha = params.getis_ord_alpha / n_spots
                    corrected_z_threshold = norm.ppf(1 - corrected_alpha / 2)

                    z_scores = all_z_scores[gene]
                    significant_mask = p_corrected < params.getis_ord_alpha
                    getis_ord_results[gene]["n_significant_corrected"] = int(
                        np.sum(significant_mask)
                    )
                    getis_ord_results[gene]["n_hot_spots_corrected"] = int(
                        np.sum((z_scores > corrected_z_threshold) & significant_mask)
                    )
                    getis_ord_results[gene]["n_cold_spots_corrected"] = int(
                        np.sum((z_scores < -corrected_z_threshold) & significant_mask)
                    )

            elif params.getis_ord_correction == "fdr_bh":
                for gene in genes:
                    p_values = np.asarray(all_pvalues[gene], dtype=float)
                    _, p_corrected = adjust_pvalues(
                        p_values,
                        alpha=params.getis_ord_alpha,
                        method="fdr_bh",
                        ctx=ctx,
                        feature="Getis-Ord spot-level p-value correction",
                    )
                    obs_updates[f"{gene}_getis_ord_p_corrected"] = p_corrected

                    sig_mask = p_corrected < params.getis_ord_alpha
                    getis_ord_results[gene]["n_significant_corrected"] = int(
                        np.nansum(sig_mask)
                    )

                    z_scores = all_z_scores[gene]
                    getis_ord_results[gene]["n_hot_spots_corrected"] = int(
                        np.sum((z_scores > z_threshold) & sig_mask)
                    )
                    getis_ord_results[gene]["n_cold_spots_corrected"] = int(
                        np.sum((z_scores < -z_threshold) & sig_mask)
                    )

        # Single batch update to adata.obs (avoids DataFrame fragmentation warning)
        import pandas as pd

        new_cols_df = pd.DataFrame(obs_updates, index=adata.obs.index)
        for col in new_cols_df.columns:
            adata.obs[col] = new_cols_df[col]

    except ChatSpatialError:
        raise
    except Exception as e:
        raise ProcessingError(f"Getis-Ord analysis failed: {e}") from e

    total_hotspots = 0
    total_coldspots = 0
    for result in getis_ord_results.values():
        total_hotspots += int(
            result.get("n_hot_spots_corrected", result.get("n_hot_spots", 0))
        )
        total_coldspots += int(
            result.get("n_cold_spots_corrected", result.get("n_cold_spots", 0))
        )

    return {
        "method": "Getis-Ord Gi* (star=True)",
        "n_genes_analyzed": len(getis_ord_results),
        "genes_analyzed": list(getis_ord_results),
        "n_significant": total_hotspots + total_coldspots,
        "parameters": {
            "n_neighbors": params.n_neighbors,
            "alpha": params.getis_ord_alpha,
            "z_threshold": float(z_threshold),
            "correction": params.getis_ord_correction,
        },
        "results": getis_ord_results,
        "warnings": warnings_out,
    }


def _analyze_centrality(
    adata: ad.AnnData,
    params: SpatialStatisticsParameters,
    ctx: "ToolContext",
) -> dict[str, Any]:
    """Compute centrality scores."""
    cluster_key = params.cluster_key
    sq.gr.centrality_scores(adata, cluster_key=cluster_key)

    analysis_key = f"{cluster_key}_centrality_scores"
    if analysis_key in adata.uns:
        scores = adata.uns[analysis_key]
        scores_df = _centrality_scores_to_dataframe(scores)
        n_clusters = len(scores_df.index)

        result = {
            "analysis_completed": True,
            "analysis_key": analysis_key,
            "n_clusters": n_clusters,
        }
        result.update(_summarize_centrality_scores(scores_df))
        return result

    raise ProcessingError("Centrality analysis did not produce results")


# ============================================================================
# ADVANCED ANALYSIS FUNCTIONS (from spatial_statistics.py)
# ============================================================================


def _analyze_bivariate_moran(
    adata: ad.AnnData,
    params: SpatialStatisticsParameters,
    ctx: "ToolContext",
) -> dict[str, Any]:
    """
    Calculates Bivariate Moran's I to assess spatial correlation between two genes.

    This statistic measures how the expression of one gene in a specific location
    relates to the expression of a second gene in neighboring locations. It is useful
    for identifying pairs of genes that are co-localized or spatially exclusive.
    A positive value suggests that high expression of gene A is surrounded by high
    expression of gene B.
    """
    # Get gene pairs from parameters - NO ARBITRARY DEFAULTS
    if not params.gene_pairs:
        raise ParameterError("Bivariate Moran's I requires gene_pairs parameter.")
    gene_pairs = params.gene_pairs

    results = {}

    weights = require_module(
        "libpysal", "libpysal.weights", feature="Bivariate Moran's I analysis"
    )

    try:
        coords = require_spatial_coords(adata)
        w = weights.KNN.from_array(coords, k=params.n_neighbors)
        w.transform = "R"

        # OPTIMIZATION: Extract all unique genes involved in pairs (batch extraction)
        # This provides 20-40x speedup by avoiding repeated AnnData slicing
        # See test_spatial_statistics_extreme_scale.py for performance validation
        all_genes_in_pairs = list(
            set([g for pair in gene_pairs for g in pair if g in adata.var_names])
        )

        expr_all = to_dense(adata[:, all_genes_in_pairs].X)

        # Create gene index mapping for fast lookup
        gene_to_idx = {gene: i for i, gene in enumerate(all_genes_in_pairs)}

        for gene1, gene2 in gene_pairs:
            if gene1 in adata.var_names and gene2 in adata.var_names:
                # OPTIMIZATION: Direct indexing from pre-extracted matrix (fast!)
                idx1 = gene_to_idx[gene1]
                idx2 = gene_to_idx[gene2]
                x = expr_all[:, idx1].flatten()
                y = expr_all[:, idx2].flatten()

                # Compute bivariate Moran's I using sparse matrix operations
                # Formula: I_xy = (n / S0) * (x - x̄)ᵀ W (y - ȳ) / sqrt(Var(x) * Var(y))
                # Reference: Wartenberg (1985), Anselin et al. (2002)
                n = len(x)
                x_mean = np.mean(x)
                y_mean = np.mean(y)

                # Centered values
                x_centered = x - x_mean
                y_centered = y - y_mean

                # OPTIMIZED: Use sparse matrix multiplication instead of O(n²) loop
                # numerator = Σᵢ Σⱼ wᵢⱼ(xᵢ - x̄)(yⱼ - ȳ) = (x - x̄)ᵀ @ W @ (y - ȳ)
                numerator = float(x_centered @ w.sparse @ y_centered)

                # FIX: Bivariate Moran's I uses sqrt of product of both variances
                # Not just x's variance (which was the bug)
                var_x = np.sum(x_centered**2)
                var_y = np.sum(y_centered**2)
                denominator = np.sqrt(var_x * var_y)

                if denominator > 0:
                    moran_i = (n / w.sparse.sum()) * (numerator / denominator)
                else:
                    moran_i = 0.0

                results[f"{gene1}_vs_{gene2}"] = float(moran_i)

    except ChatSpatialError:
        raise
    except Exception as e:
        raise ProcessingError(f"Bivariate Moran's I failed: {e}") from e

    # Build result dict
    result_dict: dict[str, Any] = {
        "n_pairs_analyzed": len(results),
        "bivariate_morans_i": results,
        "mean_bivariate_i": float(np.mean(list(results.values()))) if results else 0,
    }

    # Store results in adata.uns for persistence and export
    adata.uns["bivariate_moran"] = result_dict

    # Pairs naming a gene that is not in the matrix were skipped; say so
    # rather than returning fewer pairs than were asked for.
    skipped = [
        f"{gene1}_vs_{gene2}"
        for gene1, gene2 in gene_pairs
        if gene1 not in adata.var_names or gene2 not in adata.var_names
    ]
    if skipped:
        return {
            **result_dict,
            "skipped_pairs": skipped,
            "warnings": [
                f"Bivariate Moran's I skipped {len(skipped)} gene pair(s) with a "
                f"gene absent from the expression matrix: {skipped[:5]}."
            ],
        }
    return result_dict


def _analyze_join_count(
    adata: ad.AnnData,
    params: SpatialStatisticsParameters,
    ctx: "ToolContext",
) -> dict[str, Any]:
    """Compute traditional Join Count statistics for BINARY categorical spatial data.

    IMPORTANT: This method only works for binary data (exactly 2 categories).
    For multi-category data (>2 categories), use 'local_join_count' instead.

    Join Count statistics (Cliff & Ord 1981) measure spatial autocorrelation in
    binary categorical data by counting the number of joins between neighboring
    spatial units of the same or different categories.

    Returns three types of joins:
        - BB (Black-Black): Both neighbors are category 1
        - WW (White-White): Both neighbors are category 0
        - BW (Black-White): Neighbors are different categories

    Args:
        adata: Annotated data object with spatial coordinates in .obsm['spatial'].
        params: Analysis parameters including cluster_key (must have exactly 2
            categories) and n_neighbors.
        ctx: ToolContext for logging and data access.

    Returns:
        Dictionary containing:
            - bb: Number of Black-Black joins
            - ww: Number of White-White joins
            - bw: Number of Black-White joins
            - J: Total number of joins
            - p_value: One-sided permutation p-value for positive spatial
              autocorrelation, esda's ``p_sim_autocorr_pos``: the share of
              permutations with at least as many like-with-like joins
              (BB + WW) as observed, (count + 1) / (permutations + 1). It does
              not depend on which label is coded 1.
            - p_value_bb: esda's ``p_sim_bb``, upper tail of the BB joins alone
            - p_value_bw: esda's ``p_sim_bw``, upper tail of the BW joins, a
              test of negative autocorrelation (dispersion)

    Raises:
        ParameterError: If cluster_key has more or less than 2 categories.
        ProcessingError: If Join Count analysis fails.

    References:
        Cliff, A.D. & Ord, J.K. (1981). Spatial Processes. Pion, London.

    See Also:
        _analyze_local_join_count: For multi-category data (>2 categories).
    """
    cluster_key = params.cluster_key

    # Validate binary data before loading optional spatial-statistics packages.
    observed = adata.obs[cluster_key].cat.remove_unused_categories()
    n_categories = len(observed.cat.categories)
    if n_categories != 2:
        raise ParameterError(
            f"Join Count requires binary data (exactly 2 categories). "
            f"'{cluster_key}' has {n_categories} categories. "
            f"Use 'local_join_count' for multi-category data."
        )

    join_counts = require_module(
        "esda", "esda.join_counts", feature="Join Count analysis"
    )
    weights = require_module(
        "libpysal", "libpysal.weights", feature="Join Count analysis"
    )

    try:
        coords = require_spatial_coords(adata)

        # Codes of the observed categories: 0/1. The column's own codes number
        # every declared category, so an unused one (left behind by subsetting)
        # turns the second label into 2, and a missing label is -1; Join_Counts
        # needs a 0/1 indicator. Unlabelled spots have no colour to join, so
        # the weights are built over the labelled spots only.
        labelled = observed.notna().to_numpy()
        y = observed.cat.codes.to_numpy()[labelled]
        if not labelled.all():
            coords = coords[labelled]
        w = weights.KNN.from_array(coords, k=params.n_neighbors)

        # Compute join counts
        # Join_Counts draws its permutations from NumPy's global RNG and
        # takes no seed argument.
        with _seeded_numpy_global_rng(_ANALYSIS_SEEDS["join_count"]):
            jc = join_counts.Join_Counts(y, w)

        result: dict[str, Any] = {
            "bb": float(jc.bb),  # Black-Black joins
            "ww": float(jc.ww),  # White-White joins
            "bw": float(jc.bw),  # Black-White joins
            "J": float(jc.J),  # Total joins
            # esda names its permutation p-values per statistic; it has no
            # p_sim, so this field used to be None. Clustering of like labels
            # is the upper tail of BB + WW joins (p_sim_autocorr_pos).
            "p_value": float(jc.p_sim_autocorr_pos),
            "p_value_bb": float(jc.p_sim_bb),
            "p_value_bw": float(jc.p_sim_bw),
        }
        n_unlabelled = int((~labelled).sum())
        if n_unlabelled:
            result["n_unlabelled_excluded"] = n_unlabelled
            result["warnings"] = [
                f"Join Count excluded {n_unlabelled} spots with no label in "
                f"'{cluster_key}'."
            ]
        return result

    except ChatSpatialError:
        raise
    except Exception as e:
        raise ProcessingError(f"Join Count analysis failed: {e}") from e


def _analyze_local_join_count(
    adata: ad.AnnData,
    params: SpatialStatisticsParameters,
    ctx: "ToolContext",
) -> dict[str, Any]:
    """Compute Local Join Count statistics for MULTI-CATEGORY categorical spatial data.

    This method extends traditional Join Count statistics to handle data with more than
    2 categories by using Local Join Count Statistics (Anselin & Li 2019). Each category
    is converted to a binary indicator variable, and local statistics are computed to
    identify spatial clusters of each category.

    WHEN TO USE:
        - Data has MORE THAN 2 categories (e.g., cell types, tissue domains)
        - Want to identify WHERE each category spatially clusters
        - Need category-specific clustering patterns

    For binary data (exactly 2 categories), use 'join_count' instead for traditional
    global statistics.

    METHOD:
        1. One-hot encode: Convert multi-category variable to binary indicators
        2. For each category: Compute local join count (# of same-category neighbors)
        3. Permutation test: Assess statistical significance
        4. Store results: Local statistics in adata.obs, summary in return value

    Args:
        adata: Annotated data object with spatial coordinates in .obsm['spatial'].
        params: Analysis parameters including cluster_key (can have any number of
            categories) and n_neighbors.
        ctx: ToolContext for logging and data access.

    Returns:
        Dictionary containing:
            - method: Method name and reference
            - n_categories: Number of categories analyzed
            - categories: List of category names
            - per_category_stats: Statistics for each category
                - total_joins: Sum of local join counts across all locations
                - mean_local_joins: Average local join count per location
                - n_significant: Number of locations with significant clustering (p < 0.05)
                - n_hotspots: Number of locations with positive significant clustering
            - interpretation: How to interpret the results

    Raises:
        ProcessingError: If Local Join Count analysis fails.

    Note:
        Results are stored in adata.obs as:
            - 'ljc_{category}': Local join count values for each category
            - 'ljc_{category}_pvalue': Significance levels (from permutation test)

        High local join count values indicate locations where category members cluster
        together. P-values < 0.05 indicate statistically significant local clustering.

    References:
        Anselin, L., & Li, X. (2019). Operational Local Join Count Statistics for
        Cluster Detection. Journal of geographical systems, 21(2), 189-210.
        https://doi.org/10.1007/s10109-019-00299-x

    See Also:
        _analyze_join_count: For binary data (2 categories) using traditional Join Count.

    Example:
        For a dataset with 7 cell type categories::

            result = await _analyze_local_join_count(adata, params, ctx)
            # Check which cell types show significant clustering
            for cat, stats in result['per_category_stats'].items():
                print(f"{cat}: {stats['n_hotspots']} significant hotspots")
    """
    cluster_key = params.cluster_key
    join_counts_local = require_module(
        "esda",
        "esda.join_counts_local",
        feature="Local Join Count analysis",
    )
    weights = require_module(
        "libpysal", "libpysal.weights", feature="Local Join Count analysis"
    )

    try:
        coords = require_spatial_coords(adata)

        # Create PySAL W object directly from coordinates using KNN
        # This ensures compatibility with Join_Counts_Local
        w = weights.KNN.from_array(coords, k=params.n_neighbors)

        # Get unique categories, excluding NaN/None
        categories = adata.obs[cluster_key].dropna().unique()
        n_categories = len(categories)

        results = {}
        obs_updates = {}  # Collect all obs updates for batch assignment

        # Analyze each category separately
        for category in categories:
            # Create binary indicator: 1 if cell is this category, 0 otherwise
            y = (adata.obs[cluster_key] == category).astype(int).values

            # Compute Local Join Count statistics (also seed NumPy global RNG for esda < 2.10)
            with _seeded_numpy_global_rng(_ANALYSIS_SEEDS["local_join_count"]):
                ljc = join_counts_local.Join_Counts_Local(
                    connectivity=w, seed=_ANALYSIS_SEEDS["local_join_count"]
                ).fit(y)

            # Collect results (don't assign to obs yet - avoids fragmentation)
            obs_updates[f"ljc_{category}"] = ljc.LJC
            obs_updates[f"ljc_{category}_pvalue"] = ljc.p_sim

            # Compute summary statistics
            results[str(category)] = {
                "total_joins": float(ljc.LJC.sum()),
                "mean_local_joins": float(ljc.LJC.mean()),
                "std_local_joins": float(ljc.LJC.std()),
                "n_significant": int((ljc.p_sim < params.local_join_count_alpha).sum()),
                "n_hotspots": int(
                    ((ljc.LJC > 0) & (ljc.p_sim < params.local_join_count_alpha)).sum()
                ),
            }

        # Batch update adata.obs (avoids DataFrame fragmentation)
        import pandas as pd

        new_cols_df = pd.DataFrame(obs_updates, index=adata.obs.index)
        for col in new_cols_df.columns:
            adata.obs[col] = new_cols_df[col]

        # Store summary in adata.uns
        adata.uns["local_join_count"] = {
            "method": "Local Join Count Statistics (Anselin & Li 2019)",
            "cluster_key": cluster_key,
            "n_categories": n_categories,
            "categories": [str(c) for c in categories],
            "n_neighbors": params.n_neighbors,
            "per_category_stats": results,
        }

        alpha = params.local_join_count_alpha
        return {
            "method": "Local Join Count Statistics (Anselin & Li 2019)",
            "n_categories": n_categories,
            "categories": [str(c) for c in categories],
            "per_category_stats": results,
            "alpha": alpha,
            "interpretation": (
                "Local Join Count statistics identify spatial clusters for each category. "
                "High LJC values indicate locations where category members cluster together. "
                f"P-values < {alpha} indicate statistically significant local clustering. "
                "Results stored in adata.obs as 'ljc_{category}' and 'ljc_{category}_pvalue'."
            ),
        }

    except ChatSpatialError:
        raise
    except Exception as e:
        raise ProcessingError(f"Local Join Count analysis failed: {e}") from e


def _analyze_network_properties(
    adata: ad.AnnData,
    params: SpatialStatisticsParameters,
    ctx: "ToolContext",
) -> dict[str, Any]:
    """Analyze network properties of spatial graph."""
    nx = require("networkx", feature="spatial network properties analysis")

    try:
        # Get or create spatial connectivity
        if "spatial_connectivities" in adata.obsp:
            conn_matrix = adata.obsp["spatial_connectivities"]
        else:
            # Create connectivity matrix
            from sklearn.neighbors import kneighbors_graph

            coords = require_spatial_coords(adata)
            conn_matrix = kneighbors_graph(
                coords, n_neighbors=params.n_neighbors, mode="connectivity"
            )

        # Convert to networkx graph
        G = nx.from_scipy_sparse_array(conn_matrix)

        # Compute properties
        properties = {
            "n_nodes": G.number_of_nodes(),
            "n_edges": G.number_of_edges(),
            "density": float(nx.density(G)),
            "is_connected": nx.is_connected(G),
            "n_components": nx.number_connected_components(G),
        }

        # Additional metrics for connected graphs
        if properties["is_connected"]:
            # usebounds computes the same exact values from a few BFS sweeps
            # instead of one BFS from every spot.
            properties["diameter"] = nx.diameter(G, usebounds=True)
            properties["radius"] = nx.radius(G, usebounds=True)
        else:
            # Analyze largest component
            largest_cc = max(nx.connected_components(G), key=len)
            properties["largest_component_size"] = len(largest_cc)
            properties["largest_component_fraction"] = (
                len(largest_cc) / G.number_of_nodes()
            )

        # Clustering coefficient
        try:
            properties["avg_clustering"] = float(nx.average_clustering(G))
        except Exception:
            properties["avg_clustering"] = None

        # Degree statistics
        degrees = dict(G.degree())
        degree_values = list(degrees.values())
        properties["degree_mean"] = float(np.mean(degree_values))
        properties["degree_std"] = float(np.std(degree_values))

        # Store results in adata.uns for persistence and export
        adata.uns["network_properties"] = properties

        return properties

    except ChatSpatialError:
        raise
    except Exception as e:
        raise ProcessingError(f"Network properties analysis failed: {e}") from e


def _graph_centralities(
    connectivities: Any,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Degree, closeness and betweenness centrality of every spot, in spot order.

    The values are networkx's (degree_centrality, closeness_centrality with
    the Wasserman-Faust correction for disconnected graphs, and
    betweenness_centrality normalized without endpoints), all unweighted.
    They are computed with igraph's C implementation and converted to those
    conventions: igraph's closeness averages over the reachable spots only, so
    it is scaled by (component size - 1) / (n - 1), and isolated spots get 0;
    igraph counts each unordered pair once, so betweenness is scaled by
    2 / ((n - 1)(n - 2)). Without igraph, networkx computes them directly.
    """
    try:
        import igraph
    except ImportError:
        return _networkx_centralities(connectivities)

    from scipy import sparse

    matrix = sparse.csr_matrix(connectivities)
    n = matrix.shape[0]
    # networkx reads the matrix as an undirected graph: an edge wherever
    # either direction is nonzero, self-loops included.
    structure = (matrix != 0).astype(np.int8)
    structure = sparse.triu(structure.maximum(structure.T), k=0).tocoo()
    graph = igraph.Graph(
        n=n,
        edges=np.column_stack([structure.row, structure.col]).tolist(),
        directed=False,
    )

    if n <= 1:
        return np.ones(n), np.zeros(n), np.zeros(n)
    degree = np.asarray(graph.degree(), dtype=float) / (n - 1)

    closeness = np.asarray(graph.closeness(normalized=True), dtype=float)
    components = graph.connected_components()
    component_size = np.asarray(components.sizes())[np.asarray(components.membership)]
    closeness = np.where(
        np.isnan(closeness), 0.0, closeness * (component_size - 1) / (n - 1)
    )

    betweenness = np.asarray(graph.betweenness(directed=False), dtype=float)
    if n > 2:
        betweenness = betweenness * 2.0 / ((n - 1) * (n - 2))
    return degree, closeness, betweenness


def _networkx_centralities(
    connectivities: Any,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """The networkx computation :func:`_graph_centralities` reproduces."""
    nx = require("networkx", feature="spatial centrality analysis")
    G = nx.from_scipy_sparse_array(connectivities)
    degree_centrality = nx.degree_centrality(G)
    closeness_centrality = nx.closeness_centrality(G)
    betweenness_centrality = nx.betweenness_centrality(G)

    # networkx keys nodes by integer position, not by obs name.
    n_nodes = connectivities.shape[0]
    expected_keys = set(range(n_nodes))
    missing_degree = expected_keys - set(degree_centrality.keys())
    missing_closeness = expected_keys - set(closeness_centrality.keys())
    missing_betweenness = expected_keys - set(betweenness_centrality.keys())
    if missing_degree or missing_closeness or missing_betweenness:
        warnings.warn(
            f"Centrality computation incomplete: "
            f"missing degree={len(missing_degree)}, "
            f"closeness={len(missing_closeness)}, "
            f"betweenness={len(missing_betweenness)} nodes. "
            f"Graph may have disconnected components.",
            stacklevel=3,
        )

    def _ordered(values: dict) -> np.ndarray:
        return np.array([values.get(i, 0.0) for i in range(n_nodes)], dtype=float)

    return (
        _ordered(degree_centrality),
        _ordered(closeness_centrality),
        _ordered(betweenness_centrality),
    )


def _analyze_spatial_centrality(
    adata: ad.AnnData,
    params: SpatialStatisticsParameters,
    ctx: "ToolContext",
) -> dict[str, Any]:
    """Compute various centrality measures for spatial network."""
    cluster_key = params.cluster_key

    try:
        # Get connectivity matrix
        if "spatial_connectivities" in adata.obsp:
            conn_matrix = adata.obsp["spatial_connectivities"]
        else:
            from sklearn.neighbors import kneighbors_graph

            coords = require_spatial_coords(adata)
            conn_matrix = kneighbors_graph(
                coords, n_neighbors=params.n_neighbors, mode="connectivity"
            )

        degree_vals, closeness_vals, betweenness_vals = _graph_centralities(conn_matrix)

        # Store in adata.obs (directly as numpy array)
        adata.obs["degree_centrality"] = degree_vals
        adata.obs["closeness_centrality"] = closeness_vals
        adata.obs["betweenness_centrality"] = betweenness_vals

        # Compute statistics by cluster
        centrality_stats = {}
        for cluster in adata.obs[cluster_key].unique():
            mask = adata.obs[cluster_key] == cluster
            centrality_stats[str(cluster)] = {
                "mean_degree": float(adata.obs.loc[mask, "degree_centrality"].mean()),
                "mean_closeness": float(
                    adata.obs.loc[mask, "closeness_centrality"].mean()
                ),
                "mean_betweenness": float(
                    adata.obs.loc[mask, "betweenness_centrality"].mean()
                ),
            }

        result = {
            "analysis_key": "spatial_centrality",
            "centrality_computed": True,
            "cluster_centrality": centrality_stats,
            "global_stats": {
                "mean_degree": float(np.mean(degree_vals)),
                "mean_closeness": float(np.mean(closeness_vals)),
                "mean_betweenness": float(np.mean(betweenness_vals)),
            },
        }
        adata.uns["spatial_centrality"] = result
        return result

    except ChatSpatialError:
        raise
    except Exception as e:
        raise ProcessingError(f"Spatial centrality analysis failed: {e}") from e


def _exact_permutation_pvalues(p_values: Any, permutations: int) -> np.ndarray:
    """Restore permutation p-values to the exact float64 multiples they are.

    A permutation p-value is (count + 1) / (permutations + 1), a multiple of
    1 / (permutations + 1). esda returns it in float32 when the simulations are
    not kept, about 1e-8 off the float64 value it computes when they are.
    Rounding to the nearest multiple recovers that value bit for bit. If the
    values are not on that grid (another esda p-value definition), they are
    returned unchanged in float64.
    """
    values = np.asarray(p_values, dtype=np.float64)
    if not permutations:
        return values
    scaled = values * (permutations + 1)
    finite = np.isfinite(scaled)
    if not np.allclose(scaled[finite], np.round(scaled[finite]), rtol=0, atol=1e-3):
        return values
    exact = values.copy()
    exact[finite] = np.round(scaled[finite]) / (permutations + 1)
    return exact


def _analyze_local_moran(
    adata: ad.AnnData,
    params: SpatialStatisticsParameters,
    ctx: "ToolContext",
) -> dict[str, Any]:
    """Calculate Local Moran's I (LISA) for spatial clustering detection.

    Local Moran's I identifies spatial clusters and outliers by measuring
    the local spatial autocorrelation for each observation.

    Args:
        adata: Annotated data object with spatial coordinates.
        params: Analysis parameters including genes to analyze.
        ctx: ToolContext for logging and data access.

    Returns:
        Results including Local Moran's I values and statistics for each gene.

    Raises:
        ProcessingError: If Local Moran's I analysis fails.

    Note:
        This implementation uses PySAL's esda.Moran_Local with permutation-based
        significance testing, following best practices from:
            - GeoDa Center: https://geodacenter.github.io/workbook/6a_local_auto/lab6a.html
            - PySAL documentation: https://pysal.org/esda/generated/esda.Moran_Local.html

        The permutation approach holds each observation fixed while randomly permuting
        the remaining n-1 values to generate a reference distribution for significance
        testing. This is more robust than parametric approaches as it makes fewer
        distributional assumptions.

        Quadrant classification (LISA clusters):
            - HH (High-High): Hot spots - high values surrounded by high values
            - LL (Low-Low): Cold spots - low values surrounded by low values
            - HL (High-Low): High outliers - high values surrounded by low values
            - LH (Low-High): Low outliers - low values surrounded by high values
    """
    moran = require_module("esda", "esda.moran", feature="Local Moran's I analysis")
    weights = require_module(
        "libpysal", "libpysal.weights", feature="Local Moran's I analysis"
    )

    try:
        # Note: spatial neighbors already ensured by analyze_spatial_statistics()
        # Per-spot permutation tests are costly, so the automatic selection
        # defaults to 5 genes; an explicit n_top_genes is honoured as given.
        n_genes = (
            params.n_top_genes
            if params.genes is not None or "n_top_genes" in params.model_fields_set
            else min(_LOCAL_MORAN_DEFAULT_N_GENES, params.n_top_genes)
        )
        valid_genes = select_genes_for_analysis(
            adata,
            genes=params.genes,
            n_genes=n_genes,
            analysis_name="Local Moran's I (LISA)",
        )

        # Convert spatial connectivity matrix to PySAL weights format
        W_sparse = adata.obsp["spatial_connectivities"]

        # Create PySAL weights from sparse matrix using optimized CSR access
        # Direct CSR array access avoids per-row object creation (15x faster)
        from scipy.sparse import csr_matrix

        if not isinstance(W_sparse, csr_matrix):
            W_sparse = csr_matrix(W_sparse)

        neighbors_dict = {}
        weights_dict = {}
        n_obs = W_sparse.shape[0]

        # Direct access to CSR internal arrays
        indptr = W_sparse.indptr
        indices = W_sparse.indices
        data = W_sparse.data

        for i in range(n_obs):
            start, end = indptr[i], indptr[i + 1]
            neighbors_dict[i] = indices[start:end].tolist()
            weights_dict[i] = data[start:end].tolist()

        w = weights.W(neighbors_dict, weights_dict)

        # Get analysis parameters
        permutations = params.local_moran_permutations
        alpha = params.local_moran_alpha
        use_fdr = params.local_moran_fdr_correction
        # Memory-efficient streaming: extract one gene at a time
        # This reduces memory from O(n_spots × n_genes) to O(n_spots)
        # Critical for large datasets (Visium HD: 50K+ spots × 500 genes = 200MB+)
        results = {}
        for gene in valid_genes:
            # Extract single gene column - memory efficient for sparse matrices
            gene_idx = adata.var_names.get_loc(gene)
            expr = to_dense(adata.X[:, gene_idx]).flatten()

            # CRITICAL: Convert to float64 for PySAL/numba compatibility
            # PySAL's Moran_Local uses numba JIT compilation which requires
            # consistent dtypes (float64) for matrix operations
            expr = expr.astype(np.float64, copy=False)

            # Run PySAL Local Moran's I with permutation testing. Not keeping
            # the simulations saves an n_spots x permutations float64 array
            # per gene; esda then returns p_sim in float32, restored below.
            lisa = moran.Moran_Local(
                expr,
                w,
                permutations=permutations,
                seed=_ANALYSIS_SEEDS["local_moran"],
                keep_simulations=False,
            )

            # Store local I values in adata.obs
            adata.obs[f"{gene}_local_morans"] = lisa.Is

            # Get p-values from permutation test
            p_values = _exact_permutation_pvalues(lisa.p_sim, permutations)

            # Apply FDR correction if requested
            if use_fdr and permutations > 0:
                _, p_corrected = adjust_pvalues(
                    p_values,
                    alpha=alpha,
                    method="fdr_bh",
                    ctx=ctx,
                    feature="Local Moran's I spot-level p-value correction",
                )
                significant = np.where(
                    np.isfinite(p_values), p_corrected < alpha, False
                )
            else:
                significant = p_values < alpha

            # Classify by quadrant AND significance
            # PySAL quadrant codes: 1=HH, 2=LH, 3=LL, 4=HL
            q = lisa.q

            # Hot spots: High-High clusters (significant positive spatial autocorrelation)
            hotspots = np.where((q == 1) & significant)[0].tolist()
            # Cold spots: Low-Low clusters (significant positive spatial autocorrelation)
            coldspots = np.where((q == 3) & significant)[0].tolist()
            # High outliers: High values surrounded by low values
            high_outliers = np.where((q == 4) & significant)[0].tolist()
            # Low outliers: Low values surrounded by high values
            low_outliers = np.where((q == 2) & significant)[0].tolist()

            # Store quadrant classification in adata.obs
            quadrant_labels = np.array(["Not Significant"] * n_obs)
            quadrant_labels[(q == 1) & significant] = "HH (Hot Spot)"
            quadrant_labels[(q == 3) & significant] = "LL (Cold Spot)"
            quadrant_labels[(q == 4) & significant] = "HL (High Outlier)"
            quadrant_labels[(q == 2) & significant] = "LH (Low Outlier)"
            adata.obs[f"{gene}_lisa_cluster"] = pd.Categorical(quadrant_labels)

            # Store p-values
            adata.obs[f"{gene}_lisa_pvalue"] = p_values

            results[gene] = {
                "mean_I": float(np.mean(lisa.Is)),
                "std_I": float(np.std(lisa.Is)),
                "min_I": float(np.min(lisa.Is)),
                "max_I": float(np.max(lisa.Is)),
                "n_significant": int(np.sum(significant)),
                "n_hotspots": len(hotspots),  # HH clusters
                "n_coldspots": len(coldspots),  # LL clusters
                "n_high_outliers": len(high_outliers),  # HL
                "n_low_outliers": len(low_outliers),  # LH
                "permutations": permutations,
                "alpha": alpha,
                "fdr_corrected": use_fdr,
            }

        # Store summary in uns
        adata.uns["local_moran"] = {
            "genes_analyzed": valid_genes,
            "n_neighbors": params.n_neighbors,
            "permutations": permutations,
            "alpha": alpha,
            "fdr_corrected": use_fdr,
            "results": results,
            "method": "PySAL esda.Moran_Local",
            "reference": "Anselin, L. (1995). Local Indicators of Spatial Association - LISA",
        }

        return {
            "analysis_type": "local_moran",
            "genes_analyzed": valid_genes,
            "results": results,
            "parameters": {
                "permutations": permutations,
                "alpha": alpha,
                "fdr_corrected": use_fdr,
                "n_neighbors": params.n_neighbors,
            },
            "interpretation": (
                "LISA (Local Indicators of Spatial Association) identifies statistically "
                "significant spatial clusters and outliers using permutation-based testing. "
                "HH (Hot Spots): high values clustered together. "
                "LL (Cold Spots): low values clustered together. "
                "HL/LH (Outliers): values significantly different from neighbors. "
                f"Significance determined by {permutations} permutations "
                f"with alpha={alpha}{' and FDR correction' if use_fdr else ''}."
            ),
        }

    except ChatSpatialError:
        raise
    except Exception as e:
        raise ProcessingError(f"Local Moran's I analysis failed: {e}") from e


# ============================================================================
# ANALYSIS REGISTRY - Single Source of Truth
# ============================================================================
#
# Each analysis type maps to an _AnalysisConfig with:
#   - handler: Direct function reference (no string lookup)
#   - needs_cluster: Whether cluster_key is required
#   - metadata_keys: Keys stored in adata after analysis

_ANALYSIS_REGISTRY: dict[str, _AnalysisConfig] = {
    # Gene-based analyses (no cluster_key required)
    "moran": _AnalysisConfig(
        handler=_analyze_morans_i,
        needs_cluster=False,
        metadata_keys={"uns": ["moranI"]},
    ),
    "local_moran": _AnalysisConfig(
        handler=_analyze_local_moran,
        needs_cluster=False,
        metadata_keys={"obs": []},  # Dynamic: {gene}_local_moran
    ),
    "geary": _AnalysisConfig(
        handler=_analyze_gearys_c,
        needs_cluster=False,
        metadata_keys={"uns": ["gearyC"]},
    ),
    "getis_ord": _AnalysisConfig(
        handler=_analyze_getis_ord,
        needs_cluster=False,
        metadata_keys={"obs": []},  # Dynamic: {gene}_getis_ord_z/p
        needs_nonnegative_expression=True,
        builds_own_knn=True,
    ),
    "bivariate_moran": _AnalysisConfig(
        handler=_analyze_bivariate_moran,
        needs_cluster=False,
        metadata_keys={"uns": ["bivariate_moran"]},
        builds_own_knn=True,
    ),
    # Cluster-based analyses
    "neighborhood": _AnalysisConfig(
        handler=_analyze_neighborhood_enrichment,
        needs_cluster=True,
        metadata_keys={"uns": ["neighborhood"]},
    ),
    "co_occurrence": _AnalysisConfig(
        handler=_analyze_co_occurrence,
        needs_cluster=True,
        metadata_keys={"uns": ["co_occurrence"]},
    ),
    "ripley": _AnalysisConfig(
        handler=_analyze_ripleys_k,
        needs_cluster=True,
        metadata_keys={"uns": ["ripley"]},
    ),
    "centrality": _AnalysisConfig(
        handler=_analyze_centrality,
        needs_cluster=True,
        metadata_keys={"uns": ["centrality_scores"]},
    ),
    # Hybrid analyses (cluster + params)
    "join_count": _AnalysisConfig(
        handler=_analyze_join_count,
        needs_cluster=True,
        metadata_keys={"uns": ["join_count"]},
        builds_own_knn=True,
    ),
    "local_join_count": _AnalysisConfig(
        handler=_analyze_local_join_count,
        needs_cluster=True,
        metadata_keys={"obs": [], "uns": ["local_join_count"]},
        builds_own_knn=True,
    ),
    "network_properties": _AnalysisConfig(
        handler=_analyze_network_properties,
        needs_cluster=True,
        metadata_keys={"uns": ["network_properties"]},
    ),
    "spatial_centrality": _AnalysisConfig(
        handler=_analyze_spatial_centrality,
        needs_cluster=True,
        metadata_keys={
            "obs": [
                "degree_centrality",
                "closeness_centrality",
                "betweenness_centrality",
            ],
            "uns": ["spatial_centrality"],
        },
    ),
}

# Derived constants (computed once at module load)
_CLUSTER_REQUIRED_ANALYSES = frozenset(
    name for name, cfg in _ANALYSIS_REGISTRY.items() if cfg.needs_cluster
)

# ---------------------------------------------------------------------------
# Structural consistency: registry keys must equal Literal values in the
# parameter model.  Any mismatch crashes at import time, preventing silent
# drift between the two sources.
# ---------------------------------------------------------------------------
_literal_types = set(
    get_args(SpatialStatisticsParameters.model_fields["analysis_type"].annotation)
)
assert set(_ANALYSIS_REGISTRY) == _literal_types, (
    f"_ANALYSIS_REGISTRY keys and SpatialStatisticsParameters.analysis_type "
    f"Literal are out of sync.  "
    f"Registry-only: {set(_ANALYSIS_REGISTRY) - _literal_types}  "
    f"Literal-only: {_literal_types - set(_ANALYSIS_REGISTRY)}"
)
del _literal_types
