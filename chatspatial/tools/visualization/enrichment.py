"""
Enrichment analysis visualization functions.

This module contains:
- Pathway enrichment barplots and dotplots
- GSEA enrichment score plots
- Spatial enrichment score visualization
- EnrichMap spatial autocorrelation plots
"""

import logging
from typing import TYPE_CHECKING, Optional

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

if TYPE_CHECKING:
    import anndata as ad

    from ...spatial_mcp_adapter import ToolContext

from ...models.data import VisualizationParameters
from ...utils.adata_utils import (
    get_analysis_metadata_field,
    validate_obs_column,
)
from ...utils.dependency_manager import require
from ...utils.exceptions import (
    ChatSpatialError,
    DataNotFoundError,
    ParameterError,
    ProcessingError,
)
from .core import (
    add_colorbar,
    create_figure,
    get_categorical_columns,
    plot_spatial_feature,
    plot_view,
    resolve_figure_size,
    safe_tight_layout,
    setup_multi_panel_figure,
)

logger = logging.getLogger(__name__)

_LATEST_ENRICHMENT_RESULTS_KEY = "enrichment_latest_results_key"
_LATEST_ENRICHMENT_SCORE_KEY = "enrichment_latest_score_key"
# Threshold the pathway plots label their terms against; the same 5% the
# enrichment backends count significance at.
_PLOT_SIGNIFICANCE_ALPHA = 0.05
_DEFAULT_ENRICHMENT_RESULTS_KEY = "gsea_results"
_FALLBACK_ENRICHMENT_RESULTS_KEYS = (
    "enrichr_results",
    "ora_results",
    "gsea_results",
    "rank_genes_groups",
    "de_results",
    "pathway_enrichment",
)


# =============================================================================
# Helper Functions
# =============================================================================


def _resolve_enrichmap_library_id(adata: "ad.AnnData") -> str:
    """Resolve the library_id EnrichMap should use for spatial metadata."""
    spatial = adata.uns.get("spatial")
    spatial_keys = list(spatial.keys()) if isinstance(spatial, dict) else []
    if len(spatial_keys) == 1:
        return str(spatial_keys[0])

    obs_library_ids: list[str] = []
    if "library_id" in adata.obs.columns:
        obs_library_ids = [
            str(library_id)
            for library_id in pd.unique(adata.obs["library_id"].dropna())
        ]

    if spatial_keys:
        spatial_key_set = {str(key) for key in spatial_keys}
        for library_id in obs_library_ids:
            if library_id in spatial_key_set:
                return library_id
        logger.warning(
            "No observed library_id matches spatial metadata keys (%s). Using '%s'.",
            [str(key) for key in spatial_keys],
            spatial_keys[0],
        )
        return str(spatial_keys[0])

    if obs_library_ids:
        return obs_library_ids[0]

    return "sample_1"


def _ensure_enrichmap_compatibility(adata: "ad.AnnData") -> "ad.AnnData":
    """Return a shallow copy of *adata* with EnrichMap-required metadata.

    EnrichMap and squidpy require:
    1. adata.obs['library_id'] - sample identifier column
    2. adata.uns['spatial'] - spatial metadata dictionary

    Returns a shallow copy so the original AnnData is never mutated.
    """
    library_id = _resolve_enrichmap_library_id(adata)
    adata = plot_view(adata)

    if "library_id" not in adata.obs.columns:
        adata.obs["library_id"] = library_id

    if "spatial" not in adata.uns:
        library_ids = adata.obs["library_id"].unique()
        adata.uns["spatial"] = {}
        for lib_id in library_ids:
            adata.uns["spatial"][lib_id] = {
                "images": {},
                "scalefactors": {
                    "spot_diameter_fullres": 1.0,
                    "tissue_hires_scalef": 1.0,
                    "fiducial_diameter_fullres": 1.0,
                    "tissue_lowres_scalef": 1.0,
                },
            }

    return adata


def _collect_metadata_score_columns(
    adata: "ad.AnnData", analysis_names: list[str]
) -> list[str]:
    score_cols = []
    for analysis_name in analysis_names:
        obs_cols = get_analysis_metadata_field(adata, analysis_name, "results_keys")
        if obs_cols and isinstance(obs_cols, dict) and "obs" in obs_cols:
            for col in obs_cols["obs"]:
                if col in adata.obs.columns and col not in score_cols:
                    score_cols.append(col)
    return score_cols


def _get_metadata_score_columns(adata: "ad.AnnData") -> list[str]:
    """Get enrichment score columns recorded by ChatSpatial metadata."""
    prefixes = ("enrichment_spatial", "enrichment_ssgsea")
    analysis_names = [
        uns_key.removesuffix("_metadata")
        for uns_key in adata.uns
        if uns_key.endswith("_metadata")
        and uns_key.removesuffix("_metadata").startswith(prefixes)
    ]

    latest_score_key = adata.uns.get(_LATEST_ENRICHMENT_SCORE_KEY)
    if (
        isinstance(latest_score_key, str)
        and f"{latest_score_key}_metadata" in adata.uns
    ):
        analysis_names = [latest_score_key] + [
            name for name in analysis_names if name != latest_score_key
        ]

    return _collect_metadata_score_columns(adata, analysis_names)


def _get_score_columns(adata: "ad.AnnData") -> list[str]:
    """Get all enrichment score columns from adata.obs."""
    score_cols = _get_metadata_score_columns(adata)
    if not score_cols:
        score_cols = [col for col in adata.obs.columns if col.endswith("_score")]
    return score_cols


def _resolve_score_column(
    adata: "ad.AnnData",
    feature: Optional[str],
    score_cols: list[str],
) -> str:
    """Resolve feature name to actual score column name."""
    if feature:
        if feature in adata.obs.columns:
            return feature
        if f"{feature}_score" in adata.obs.columns:
            return f"{feature}_score"
        raise DataNotFoundError(
            f"Score column '{feature}' not found. Available: {score_cols}"
        )
    if score_cols:
        return score_cols[0]
    raise DataNotFoundError("No enrichment scores found in adata.obs")


def _resolve_enrichment_results_key(
    adata: "ad.AnnData", requested_key: str
) -> str | None:
    if requested_key != _DEFAULT_ENRICHMENT_RESULTS_KEY:
        return requested_key if requested_key in adata.uns else None

    latest_key = adata.uns.get(_LATEST_ENRICHMENT_RESULTS_KEY)
    if isinstance(latest_key, str) and latest_key in adata.uns:
        return latest_key

    for key in _FALLBACK_ENRICHMENT_RESULTS_KEYS:
        if key in adata.uns:
            return key
    return None


# =============================================================================
# Main Routers
# =============================================================================


async def _create_enrichment_visualization(
    adata: "ad.AnnData",
    params: VisualizationParameters,
    context: Optional["ToolContext"] = None,
) -> plt.Figure:
    """Internal router for enrichment score visualization.

    Routes to appropriate visualization based on params:
    - violin: Enrichment scores violin plot by cluster
    - spatial_*: EnrichMap spatial visualizations
    - Default: Standard spatial scatter plot

    Note: This is an internal function called by create_pathway_enrichment_visualization.

    Args:
        adata: AnnData object with enrichment scores
        params: Visualization parameters
        context: MCP context for logging

    Returns:
        Matplotlib figure
    """
    if context:
        await context.info("Creating enrichment visualization")

    score_cols = _get_score_columns(adata)
    if not score_cols:
        raise DataNotFoundError(
            "No enrichment scores found. Run 'analyze_enrichment' first."
        )

    # Route based on subtype
    subtype = params.subtype or "spatial"

    if subtype == "violin":
        return _create_enrichment_violin(adata, params, score_cols, context)

    if subtype.startswith("spatial_"):
        return _create_enrichmap_spatial(adata, params, score_cols, context)

    # Default: spatial scatter plot
    return await _create_enrichment_spatial(adata, params, score_cols, context)


def _has_enrichment_score_columns(adata: "ad.AnnData") -> bool:
    """Return whether ChatSpatial enrichment score columns are available."""
    return bool(_get_metadata_score_columns(adata))


async def create_pathway_enrichment_visualization(
    adata: "ad.AnnData",
    params: VisualizationParameters,
    context: Optional["ToolContext"] = None,
) -> plt.Figure:
    """Create pathway enrichment visualization (GSEA/ORA results).

    Supports multiple visualization types:
    Traditional:
    - barplot: Top enriched pathways barplot
    - dotplot: Multi-cluster enrichment dotplot
    - enrichment_plot: Classic GSEA running score plot

    Spatial EnrichMap:
    - spatial_score, spatial_correlogram, etc.

    Args:
        adata: AnnData object with enrichment results
        params: Visualization parameters
        context: MCP context for logging

    Returns:
        Matplotlib figure
    """
    if context:
        await context.info("Creating pathway enrichment visualization")

    plot_type = params.subtype or "barplot"

    requested_key = getattr(params, "gsea_results_key", _DEFAULT_ENRICHMENT_RESULTS_KEY)
    resolved_results_key = _resolve_enrichment_results_key(adata, requested_key)

    # Spatial enrichment stores scores in obs, not p-value tables in uns.
    if (
        plot_type == "barplot"
        and _has_enrichment_score_columns(adata)
        and resolved_results_key is None
    ):
        spatial_params = params.model_copy(update={"subtype": "spatial"})
        return await _create_enrichment_visualization(adata, spatial_params, context)

    # Route score-based subtypes to enrichment score visualization.
    if plot_type.startswith("spatial_") or plot_type in {"spatial", "violin"}:
        return await _create_enrichment_visualization(adata, params, context)

    # Get tabular enrichment results from adata.uns.
    if resolved_results_key is None:
        raise DataNotFoundError(
            f"Enrichment results not found. Expected key: {requested_key}. "
            "Run GSEA, ORA, or Enrichr analysis first."
        )

    gsea_results = adata.uns[resolved_results_key]

    if plot_type == "enrichment_plot":
        return _create_gsea_enrichment_plot(gsea_results, params)
    elif plot_type == "dotplot":
        return _create_gsea_dotplot(gsea_results, params)
    elif plot_type == "barplot":
        return _create_gsea_barplot(gsea_results, params)
    else:
        raise ParameterError(
            f"Unknown enrichment visualization type: {plot_type}. "
            f"Available: barplot, dotplot"
        )


# =============================================================================
# Enrichment Score Visualizations
# =============================================================================


def _create_enrichment_violin(
    adata: "ad.AnnData",
    params: VisualizationParameters,
    score_cols: list[str],
    context: Optional["ToolContext"] = None,
) -> plt.Figure:
    """Create violin plot of enrichment scores grouped by cluster."""
    if not params.cluster_key:
        categorical_cols = get_categorical_columns(adata, limit=15)
        raise ParameterError(
            "Enrichment violin plot requires 'cluster_key' parameter.\n"
            f"Available categorical columns: {', '.join(categorical_cols)}"
        )

    validate_obs_column(adata, params.cluster_key, "Cluster")

    # Determine scores to plot; accept "pathway" and "pathway_score" as the
    # spatial views do.
    scores_to_plot = [
        _resolve_score_column(adata, feature, score_cols)
        for feature in _resolve_feature_list(
            params.feature, adata.obs.columns, score_cols
        )
    ]
    if not scores_to_plot:
        scores_to_plot = score_cols[:3]

    n_scores = len(scores_to_plot)
    # Use centralized figure size resolution for multi-panel layout
    figsize = resolve_figure_size(
        params, n_panels=n_scores, panel_width=5, panel_height=6
    )
    fig, axes = plt.subplots(1, n_scores, figsize=figsize)
    if n_scores == 1:
        axes = [axes]

    for i, score in enumerate(scores_to_plot):
        ax = axes[i]
        data = pd.DataFrame(
            {
                params.cluster_key: adata.obs[params.cluster_key],
                "Score": adata.obs[score],
            }
        )
        sns.violinplot(data=data, x=params.cluster_key, y="Score", ax=ax)

        sig_name = score.replace("_score", "")
        ax.set_title(f"{sig_name} by {params.cluster_key}")
        ax.set_xlabel(params.cluster_key)
        ax.set_ylabel("Enrichment Score")
        ax.tick_params(axis="x", rotation=45)
        for label in ax.get_xticklabels():
            label.set_horizontalalignment("right")

    safe_tight_layout()
    return fig


# Colormaps whose middle color reads as "zero": signed scores drawn with them
# must be centred, or white lands on an arbitrary positive or negative value.
_DIVERGING_CMAPS = frozenset(
    {
        "coolwarm",
        "bwr",
        "seismic",
        "RdBu",
        "RdGy",
        "RdYlBu",
        "RdYlGn",
        "PiYG",
        "PRGn",
        "BrBG",
        "PuOr",
        "Spectral",
        "vlag",
        "icefire",
    }
)


def _score_color_params(
    params: VisualizationParameters, values: pd.Series
) -> VisualizationParameters:
    """Centre a diverging colormap at zero for scores of both signs."""
    cmap = (params.colormap or "").removesuffix("_r")
    if (
        cmap not in _DIVERGING_CMAPS
        or params.vmin is not None
        or params.vmax is not None
    ):
        return params
    finite = pd.to_numeric(values, errors="coerce").to_numpy(dtype=float)
    finite = finite[np.isfinite(finite)]
    if not finite.size or finite.min() >= 0 or finite.max() <= 0:
        return params
    bound = float(np.abs(finite).max())
    return params.model_copy(update={"vmin": -bound, "vmax": bound})


async def _create_enrichment_spatial(
    adata: "ad.AnnData",
    params: VisualizationParameters,
    score_cols: list[str],
    context: Optional["ToolContext"] = None,
) -> plt.Figure:
    """Create spatial scatter plot of enrichment scores."""
    feature_list = _resolve_feature_list(params.feature, adata.obs.columns, score_cols)

    if feature_list and len(feature_list) > 1:
        # Multi-score visualization
        scores_to_plot = []
        for feat in feature_list:
            if feat in adata.obs.columns:
                scores_to_plot.append(feat)
            elif f"{feat}_score" in adata.obs.columns:
                scores_to_plot.append(f"{feat}_score")

        if not scores_to_plot:
            raise DataNotFoundError(
                f"None of the specified scores found: {feature_list}"
            )

        fig, axes = setup_multi_panel_figure(
            n_panels=len(scores_to_plot),
            params=params,
            default_title="Enrichment Scores",
        )

        for i, score in enumerate(scores_to_plot):
            if i < len(axes):
                ax = axes[i]
                mappable = plot_spatial_feature(
                    adata,
                    feature=score,
                    ax=ax,
                    params=_score_color_params(params, adata.obs[score]),
                )
                sig_name = score.replace("_score", "")
                ax.set_title(f"{sig_name} Enrichment")
                if params.show_colorbar and mappable is not None:
                    add_colorbar(fig, ax, mappable, params, label="Enrichment Score")
    else:
        # Single score visualization (normalize list to single feature)
        feature_single: str | None = None
        if params.feature is not None:
            feature_single = (
                params.feature[0]
                if isinstance(params.feature, list)
                else params.feature
            )
        score_col = _resolve_score_column(adata, feature_single, score_cols)
        if context:
            await context.info(f"Using score column: {score_col}")

        fig, ax = create_figure(figsize=resolve_figure_size(params, "spatial"))
        plot_spatial_feature(
            adata,
            feature=score_col,
            ax=ax,
            params=_score_color_params(params, adata.obs[score_col]),
        )

        sig_name = score_col.replace("_score", "")
        ax.set_title(f"{sig_name} Enrichment Score", fontsize=14)

        if params.show_colorbar and hasattr(ax, "collections") and ax.collections:
            cbar = plt.colorbar(ax.collections[0], ax=ax)
            cbar.set_label("Enrichment Score", fontsize=12)

    safe_tight_layout()
    return fig


def _create_enrichmap_spatial(
    adata: "ad.AnnData",
    params: VisualizationParameters,
    score_cols: list[str],
    context: Optional["ToolContext"] = None,
) -> plt.Figure:
    """Create EnrichMap spatial autocorrelation visualizations."""
    em = require(
        "enrichmap",
        feature=f"spatial enrichment visualization '{params.subtype}'",
    )

    adata = _ensure_enrichmap_compatibility(adata)
    library_id = _resolve_enrichmap_library_id(adata)
    library_ids = adata.obs["library_id"].dropna().unique()
    if len(library_ids) > 1:
        logger.warning(
            "Multiple library_ids found (%s). Using '%s'. "
            "For multi-sample EnrichMap, run per-sample separately.",
            list(library_ids),
            library_id,
        )

    try:
        if params.subtype == "spatial_cross_correlation":
            return _create_enrichmap_cross_correlation(adata, params, library_id, em)
        else:
            return _create_enrichmap_single_score(
                adata, params, library_id, em, context
            )
    except ChatSpatialError:
        raise
    except Exception as e:
        raise ProcessingError(
            f"EnrichMap {params.subtype} visualization failed: {e}\n\n"
            "Solutions:\n"
            "1. Verify the enrichment analysis completed successfully\n"
            "2. Check that spatial neighbors graph exists\n"
            "3. Ensure enrichment scores are stored in adata.obs"
        ) from e


def _create_enrichmap_cross_correlation(
    adata: "ad.AnnData",
    params: VisualizationParameters,
    library_id: str,
    em,
) -> plt.Figure:
    """Create EnrichMap cross-correlation visualization."""
    # Only spatial enrichment produces {pathway}_score obs columns.
    gene_sets_key = None

    # If analysis_method hints at a specific database, look for that per-run key
    if params.analysis_method:
        hint = params.analysis_method
        for uns_key in adata.uns:
            if uns_key.startswith("enrichment_spatial_gene_sets_") and hint in uns_key:
                gene_sets_key = uns_key
                break

    # Default to shared key (always the latest spatial enrichment result)
    if gene_sets_key is None and "enrichment_spatial_gene_sets" in adata.uns:
        gene_sets_key = "enrichment_spatial_gene_sets"

    if gene_sets_key is None:
        # Last resort: find any per-run spatial key
        for uns_key in adata.uns:
            if uns_key.startswith("enrichment_spatial_gene_sets_"):
                gene_sets_key = uns_key
                break

    if gene_sets_key is None:
        raise DataNotFoundError(
            "Spatial enrichment gene sets not found in adata.uns. "
            "Run spatial enrichment analysis first (method='spatial')."
        )

    pathways = list(adata.uns[gene_sets_key].keys())
    if len(pathways) < 2:
        raise DataNotFoundError("Need at least 2 pathways for cross-correlation")

    score_x = f"{pathways[0]}_score"
    score_y = f"{pathways[1]}_score"

    em.pl.cross_moran_scatter(
        adata, score_x=score_x, score_y=score_y, library_id=library_id
    )

    fig = plt.gcf()
    if params.figure_size:
        width, height = params.figure_size
        fig.set_size_inches(width, height)
    if params.dpi:
        fig.set_dpi(params.dpi)

    return fig


def _create_enrichmap_single_score(
    adata: "ad.AnnData",
    params: VisualizationParameters,
    library_id: str,
    em,
    context: Optional["ToolContext"] = None,
) -> plt.Figure:
    """Create single-score EnrichMap visualization."""
    if not params.feature:
        raise DataNotFoundError(
            "Feature parameter required for spatial enrichment visualization"
        )

    # Normalize feature to a single string
    raw_feature = params.feature
    feature = (
        raw_feature[0]
        if isinstance(raw_feature, list) and raw_feature
        else raw_feature if isinstance(raw_feature, str) else None
    )
    if not feature:
        raise DataNotFoundError(
            "Feature parameter required for spatial enrichment visualization"
        )

    # Accept both "pathway" and "pathway_score" forms
    score_col = feature if feature.endswith("_score") else f"{feature}_score"
    validate_obs_column(adata, score_col, "Score")

    if params.subtype == "spatial_correlogram":
        em.pl.morans_correlogram(adata, score_key=score_col, library_id=library_id)
    elif params.subtype == "spatial_variogram":
        em.pl.variogram(adata, score_keys=[score_col])
    elif params.subtype == "spatial_score":
        spot_size = params.spot_size if params.spot_size is not None else 0.5
        em.pl.spatial_enrichmap(
            adata,
            score_key=score_col,
            library_id=library_id,
            cmap="seismic",
            vcenter=0,
            size=spot_size,
            img=False,
        )

    fig = plt.gcf()
    if params.figure_size:
        width, height = params.figure_size
        fig.set_size_inches(width, height)
    if params.dpi:
        fig.set_dpi(params.dpi)

    return fig


# =============================================================================
# GSEA/ORA Pathway Visualizations
# =============================================================================


def _create_gsea_enrichment_plot(
    gsea_results,
    params: VisualizationParameters,
) -> plt.Figure:
    """Create classic GSEA running enrichment score plot.

    Requires full gseapy result object with RES and hits data.
    """
    pathway = params.feature if params.feature else None

    if isinstance(gsea_results, pd.DataFrame):
        raise DataNotFoundError(
            "Enrichment plot requires running enrichment scores (RES) data.\n"
            "The stored results contain only summary statistics.\n\n"
            "Solutions:\n"
            "1. Use subtype='barplot' or subtype='dotplot' instead\n"
            "2. Re-run GSEA analysis and store the full result object"
        )

    if isinstance(gsea_results, dict):
        if pathway and pathway in gsea_results:
            result = gsea_results[pathway]
        else:
            pathway = next(iter(gsea_results))
            result = gsea_results[pathway]

        if not isinstance(result, dict) or "RES" not in result:
            raise DataNotFoundError(
                "Enrichment plot requires 'RES' (running enrichment scores) data.\n"
                "Use subtype='barplot' or subtype='dotplot' instead."
            )

        gp = require("gseapy", feature="GSEA enrichment plot")

        # Use centralized figure size with enrichment default
        figsize = resolve_figure_size(params, "enrichment")
        fig = gp.gseaplot(
            term=pathway,
            hits=result.get("hits", result.get("hit_indices", [])),
            nes=result.get("NES", result.get("nes", 0)),
            pval=result.get("pval", result.get("NOM p-val", 0)),
            fdr=result.get("fdr", result.get("FDR q-val", 0)),
            RES=result["RES"],
            rank_metric=result.get("rank_metric"),
            figsize=figsize,
            ofname=None,
        )
        return fig

    raise ParameterError(f"Unsupported GSEA results format: {type(gsea_results)}")


def _require_pvalue_column(df: pd.DataFrame, plot_name: str) -> str:
    """Return a p-value column or raise a plot-specific enrichment error."""
    pval_col = _find_pvalue_column(df)
    if pval_col not in df.columns:
        raise DataNotFoundError(
            f"Enrichment {plot_name} requires tabular GSEA/ORA results with a p-value column. "
            "Available columns: "
            f"{list(df.columns)}. For spatial enrichment scores, use subtype='spatial' "
            "or subtype='spatial_score'."
        )
    return pval_col


def _plot_title(
    df: pd.DataFrame,
    pval_col: str,
    params: VisualizationParameters,
    default: str,
    alpha: float = _PLOT_SIGNIFICANCE_ALPHA,
) -> str:
    """Return the plot title, saying so when nothing reached significance.

    Both pathway plots draw the best-ranked terms whether or not any of them
    passed multiple-testing correction, which is useful for exploration and
    misleading unlabelled: equal-length bars for q-values near 1 read as
    findings.
    """
    if params.title:
        return params.title
    n_significant = int((pd.to_numeric(df[pval_col], errors="coerce") < alpha).sum())
    if n_significant:
        return default
    return f"{default} (none reached {pval_col} < {alpha:g})"


def _create_gsea_barplot(
    gsea_results,
    params: VisualizationParameters,
) -> plt.Figure:
    """Create barplot of top enriched pathways."""
    n_top = getattr(params, "n_top_pathways", 10)
    df = _gsea_results_to_dataframe(gsea_results)

    if df.empty:
        raise DataNotFoundError("No enrichment results found")

    _ensure_term_column(df)
    pval_col = _require_pvalue_column(df, "barplot")
    gp = require("gseapy", feature="GSEA enrichment barplot")

    # Barplot-specific figure size: width for long pathway names, height for pathway count
    # (do NOT use resolve_figure_size with n_panels - barplot is not a grid layout)
    figsize: tuple[float, float]
    if params.figure_size:
        figsize = (float(params.figure_size[0]), float(params.figure_size[1]))
    else:
        # Width: 10 inches for long pathway names (e.g., GO terms)
        # Height: 0.5 inches per pathway, minimum 4 inches
        figsize = (10.0, max(n_top * 0.5, 4.0))
    color = params.colormap if params.colormap != "coolwarm" else "salmon"

    try:
        ax = gp.barplot(
            df=df,
            column=pval_col,
            title=_plot_title(df, pval_col, params, "Top Enriched Pathways"),
            cutoff=1.0,
            top_term=n_top,
            figsize=figsize,
            color=color,
            ofname=None,
        )
        fig = ax.get_figure()
        safe_tight_layout()
        return fig
    except Exception as e:
        raise ProcessingError(
            f"gseapy.barplot failed: {e}\nAvailable columns: {list(df.columns)}"
        ) from e


def _create_gsea_dotplot(
    gsea_results,
    params: VisualizationParameters,
) -> plt.Figure:
    """Create dotplot of pathway enrichment."""
    n_top = getattr(params, "n_top_pathways", 10)

    # Handle nested dict (multi-condition): {condition: {pathway: {stats}}}
    # vs standard dict: {pathway: {NES, pval, ...}}
    # Distinguish by checking if inner values are themselves dicts-of-dicts
    is_nested = (
        isinstance(gsea_results, dict)
        and len(gsea_results) > 0
        and all(isinstance(v, dict) for v in gsea_results.values())
        and all(
            all(isinstance(vv, dict) for vv in v.values())
            for v in gsea_results.values()
            if v  # skip empty inner dicts
        )
    )
    if is_nested:
        df, x_col = _nested_dict_to_dataframe(gsea_results)
    else:
        df = _gsea_results_to_dataframe(gsea_results)
        x_col = None

    if df.empty:
        raise DataNotFoundError("No enrichment results found")

    _ensure_term_column(df)
    pval_col = _require_pvalue_column(df, "dotplot")
    gp = require("gseapy", feature="GSEA enrichment dotplot")

    figsize = tuple(params.figure_size) if params.figure_size else (6, 8)
    cmap = params.colormap if params.colormap != "coolwarm" else "viridis_r"

    try:
        ax = gp.dotplot(
            df=df,
            column=pval_col,
            x=x_col,
            y="Term",
            title=_plot_title(df, pval_col, params, "Pathway Enrichment"),
            cutoff=1.0,
            top_term=n_top,
            figsize=figsize,
            cmap=cmap,
            size=5,
            ofname=None,
        )
        fig = ax.get_figure()
        safe_tight_layout()
        return fig
    except Exception as e:
        raise ProcessingError(
            f"gseapy.dotplot failed: {e}\nAvailable columns: {list(df.columns)}"
        ) from e


# =============================================================================
# Utility Functions
# =============================================================================


def _resolve_feature_list(
    feature,
    obs_columns: pd.Index,
    score_cols: list[str],
) -> list[str]:
    """Resolve feature parameter to list of valid score columns."""
    if feature is None:
        return []
    if isinstance(feature, list):
        return feature
    return [feature]


def _gsea_results_to_dataframe(gsea_results) -> pd.DataFrame:
    """Convert GSEA results to DataFrame."""
    if isinstance(gsea_results, pd.DataFrame):
        df = gsea_results.copy()
        for column in df.columns:
            numeric = pd.to_numeric(df[column], errors="coerce")
            non_null = df[column].notna()
            if non_null.any() and numeric[non_null].notna().all():
                df[column] = numeric
        return df
    if isinstance(gsea_results, dict):
        rows = []
        for pathway, data in gsea_results.items():
            if isinstance(data, dict):
                row = {"Term": pathway}
                row.update(data)
                rows.append(row)
        return pd.DataFrame(rows)
    raise ParameterError("Unsupported GSEA results format")


def _nested_dict_to_dataframe(gsea_results: dict):
    """Convert nested dict (multi-condition) to DataFrame with Group column."""
    rows = []
    for condition, pathways in gsea_results.items():
        for pathway, data in pathways.items():
            if isinstance(data, dict):
                row = {"Term": pathway, "Group": condition}
                row.update(data)
                rows.append(row)
    return pd.DataFrame(rows), "Group"


def _find_pvalue_column(df: pd.DataFrame) -> str:
    """Find the p-value column in GSEA results DataFrame.

    Handles multiple naming conventions from different enrichment methods.
    """
    # Check common p-value column names (order by preference)
    candidates = [
        "Adjusted P-value",  # gseapy standard
        "adjusted_pvalue",  # ChatSpatial internal format
        "FDR q-val",  # GSEA standard
        "fdr",
        "P-value",
        "pvalue",
        "NOM p-val",
        "pval",
    ]
    for col in candidates:
        if col in df.columns:
            return col
    return "Adjusted P-value"


def _ensure_term_column(df: pd.DataFrame) -> None:
    """Ensure DataFrame has a 'Term' column."""
    if "Term" in df.columns:
        return
    if "pathway" in df.columns:
        df["Term"] = df["pathway"]
    elif df.index.name or not df.index.equals(pd.RangeIndex(len(df))):
        df["Term"] = df.index
    else:
        raise DataNotFoundError(
            "No pathway/term column found. Expected 'Term' or 'pathway' column."
        )
