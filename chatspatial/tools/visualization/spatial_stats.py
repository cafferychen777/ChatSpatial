"""
Spatial statistics visualization functions for spatial transcriptomics.

This module contains:
- Neighborhood enrichment heatmaps
- Co-occurrence plots
- Ripley's function visualizations
- Moran's I barplots (standard spatial transcriptomics format)
- Centrality scores
- Getis-Ord Gi* hotspot maps
"""

from typing import TYPE_CHECKING, Optional

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

if TYPE_CHECKING:
    import anndata as ad

    from ...spatial_mcp_adapter import ToolContext

from ...models.data import VisualizationParameters
from ...utils.adata_utils import (
    get_analysis_parameter,
    require_spatial_coords,
    validate_obs_column,
)
from ...utils.dependency_manager import require
from ...utils.exceptions import DataNotFoundError, ParameterError
from .core import (
    auto_spot_size,
    create_figure_from_params,
    get_categorical_columns,
    safe_tight_layout,
    setup_multi_panel_figure,
)


def _resolve_cluster_key(
    adata: "ad.AnnData",
    analysis_type: str,
    params_cluster_key: Optional[str],
) -> str:
    """Resolve cluster_key from params or stored metadata.

    Priority:
        1. User-provided cluster_key (params_cluster_key)
        2. cluster_key from analysis metadata

    Args:
        adata: AnnData object
        analysis_type: Analysis type (e.g., "neighborhood", "co_occurrence")
        params_cluster_key: User-provided cluster_key

    Returns:
        Resolved cluster_key

    Raises:
        ParameterError: If no cluster_key can be determined
    """
    cluster_key = params_cluster_key or get_analysis_parameter(
        adata, f"spatial_stats_{analysis_type}", "cluster_key"
    )
    if not cluster_key:
        categorical_cols = get_categorical_columns(adata, limit=10)
        raise ParameterError(
            f"cluster_key required for {analysis_type} visualization. "
            f"Available categorical columns: {', '.join(categorical_cols)}"
        )
    validate_obs_column(adata, cluster_key, "Cluster key")

    return cluster_key


# =============================================================================
# Main Router
# =============================================================================


async def create_spatial_statistics_visualization(
    adata: "ad.AnnData",
    params: VisualizationParameters,
    context: Optional["ToolContext"] = None,
) -> plt.Figure:
    """Create spatial statistics visualization based on subtype.

    Args:
        adata: AnnData object with spatial statistics results
        params: Visualization parameters including subtype
        context: MCP context

    Returns:
        Matplotlib figure with spatial statistics visualization

    Subtypes:
        - neighborhood: Neighborhood enrichment heatmap
        - co_occurrence: Co-occurrence analysis plot
        - ripley: Ripley's K/L function curves
        - moran: Moran's I barplot (top spatially variable genes)
        - centrality: Graph centrality scores
        - getis_ord: Getis-Ord Gi* hotspot/coldspot maps
    """
    subtype = params.subtype or "neighborhood"

    if context:
        await context.info(f"Creating {subtype} spatial statistics visualization")

    if subtype == "neighborhood":
        return await _create_neighborhood_enrichment_visualization(
            adata, params, context
        )
    elif subtype == "co_occurrence":
        return await _create_co_occurrence_visualization(adata, params, context)
    elif subtype == "ripley":
        return await _create_ripley_visualization(adata, params, context)
    elif subtype == "moran":
        return _create_moran_visualization(adata, params, context)
    elif subtype == "centrality":
        return await _create_centrality_visualization(adata, params, context)
    elif subtype == "getis_ord":
        return await _create_getis_ord_visualization(adata, params, context)
    else:
        raise ParameterError(
            f"Unsupported subtype for spatial_statistics: '{subtype}'. "
            f"Available subtypes: neighborhood, co_occurrence, ripley, moran, "
            f"centrality, getis_ord"
        )


# =============================================================================
# Visualization Functions
# =============================================================================


def _normalize_feature_list(feature: str | list[str] | None) -> list[str]:
    if feature is None:
        return []
    if isinstance(feature, str):
        return [feature]
    return [str(item) for item in feature]


async def _create_neighborhood_enrichment_visualization(
    adata: "ad.AnnData",
    params: VisualizationParameters,
    context: Optional["ToolContext"] = None,
) -> plt.Figure:
    """Create neighborhood enrichment visualization using squidpy.

    Data requirements:
        - adata.uns['{cluster_key}_nhood_enrichment']: Enrichment results
        - adata.obs[cluster_key]: Cluster labels
    """
    sq = require("squidpy", feature="neighborhood enrichment visualization")

    cluster_key = _resolve_cluster_key(adata, "neighborhood", params.cluster_key)

    enrichment_key = f"{cluster_key}_nhood_enrichment"
    if enrichment_key not in adata.uns:
        raise DataNotFoundError(
            f"Neighborhood enrichment not found. Run analyze_spatial_statistics "
            f"with cluster_key='{cluster_key}' first."
        )

    fig, axes = create_figure_from_params(params, "spatial")
    ax = axes[0]

    sq.pl.nhood_enrichment(
        adata,
        cluster_key=cluster_key,
        cmap=params.colormap or "coolwarm",
        ax=ax,
        title=params.title or f"Neighborhood Enrichment ({cluster_key})",
    )

    safe_tight_layout()
    return fig


async def _create_co_occurrence_visualization(
    adata: "ad.AnnData",
    params: VisualizationParameters,
    context: Optional["ToolContext"] = None,
) -> plt.Figure:
    """Create co-occurrence analysis visualization using squidpy.

    Data requirements:
        - adata.uns['{cluster_key}_co_occurrence']: Co-occurrence results
        - adata.obs[cluster_key]: Cluster labels
    """
    sq = require("squidpy", feature="co-occurrence visualization")

    cluster_key = _resolve_cluster_key(adata, "co_occurrence", params.cluster_key)

    co_occurrence_key = f"{cluster_key}_co_occurrence"
    if co_occurrence_key not in adata.uns:
        raise DataNotFoundError(
            f"Co-occurrence not found. Run analyze_spatial_statistics "
            f"with cluster_key='{cluster_key}' first."
        )

    col = adata.obs[cluster_key]
    if isinstance(col.dtype, pd.CategoricalDtype):
        categories = col.cat.categories.tolist()
    else:
        # Cast to str to handle mixed-type labels (e.g. str + int)
        # that would otherwise fail on sorted().
        categories = sorted(str(v) for v in col.dropna().unique())
    max_clusters = 4
    requested = (
        [params.feature] if isinstance(params.feature, str) else params.feature
    ) or []
    if requested:
        # params.feature selects which clusters' co-occurrence curves to draw.
        missing = [c for c in requested if str(c) not in map(str, categories)]
        if missing:
            raise ParameterError(
                f"Clusters {missing} not found in '{cluster_key}'. "
                f"Available: {categories[:20]}"
            )
        by_name = {str(c): c for c in categories}
        clusters_to_show = [by_name[str(c)] for c in requested]
    else:
        clusters_to_show = categories[:max_clusters]

    if not requested and len(categories) > max_clusters and context:
        await context.warning(
            f"Showing {max_clusters} of {len(categories)} clusters "
            f"in co-occurrence plot. Specify feature parameter to select "
            f"specific clusters."
        )

    # Calculate appropriate figsize based on number of clusters
    # squidpy default: (5 * n_clusters, 5) with constrained_layout=True
    # Only override if user explicitly provides figure_size
    figsize: tuple[float, float] | None
    if params.figure_size:
        width, height = params.figure_size
        figsize = float(width), float(height)
    else:
        # Let squidpy use its default sizing (5 inches per cluster, 5 height)
        figsize = None

    sq.pl.co_occurrence(
        adata,
        cluster_key=cluster_key,
        clusters=clusters_to_show,
        figsize=figsize,
        dpi=params.dpi,
    )

    fig = plt.gcf()
    if params.title:
        fig.suptitle(params.title, y=1.02)

    # Don't call tight_layout - squidpy uses constrained_layout=True internally
    return fig


async def _create_ripley_visualization(
    adata: "ad.AnnData",
    params: VisualizationParameters,
    context: Optional["ToolContext"] = None,
) -> plt.Figure:
    """Create Ripley's function visualization using squidpy.

    Data requirements:
        - adata.uns['{cluster_key}_ripley_L']: Ripley's L function results
        - adata.obs[cluster_key]: Cluster labels
    """
    sq = require("squidpy", feature="Ripley visualization")

    cluster_key = _resolve_cluster_key(adata, "ripley", params.cluster_key)

    ripley_key = f"{cluster_key}_ripley_L"
    if ripley_key not in adata.uns:
        raise DataNotFoundError(
            f"Ripley results not found. Run analyze_spatial_statistics "
            f"with cluster_key='{cluster_key}' and analysis_type='ripley' first."
        )

    fig, axes = create_figure_from_params(params, "spatial")
    ax = axes[0]

    sq.pl.ripley(adata, cluster_key=cluster_key, mode="L", plot_sims=True, ax=ax)

    if params.title:
        ax.set_title(params.title)

    safe_tight_layout()
    return fig


def _create_moran_visualization(
    adata: "ad.AnnData",
    params: VisualizationParameters,
    context: Optional["ToolContext"] = None,
) -> plt.Figure:
    """Create Moran's I barplot visualization (standard format).

    Shows top spatially variable genes ranked by Moran's I value.
    Color indicates statistical significance (-log10 p-value).
    This is the standard visualization format in spatial transcriptomics.

    Data requirements:
        - adata.uns['moranI']: DataFrame with I, pval_norm columns
    """

    if "moranI" not in adata.uns:
        raise DataNotFoundError("Moran's I results not found. Expected key: moranI")

    moran_data = adata.uns["moranI"].copy()

    # Prepare data for visualization
    moran_data["gene"] = moran_data.index
    pvals = moran_data["pval_norm"].values

    # Handle zero/negative p-values for log transform
    # Use data-driven minimum to avoid extreme values
    min_pval = max(1e-50, np.min(pvals[pvals > 0]) if np.any(pvals > 0) else 1e-50)
    pvals_safe = np.clip(pvals, min_pval, 1.0)
    moran_data["neg_log_pval"] = -np.log10(pvals_safe)

    # Mark significance using FDR-corrected p-values when available
    if "pval_norm_fdr" in moran_data.columns:
        moran_data["significant"] = moran_data["pval_norm_fdr"].values < 0.05
    else:
        moran_data["significant"] = pvals < 0.05

    feature_list = _normalize_feature_list(params.feature)
    if feature_list:
        missing_genes = [gene for gene in feature_list if gene not in moran_data.index]
        if missing_genes:
            raise DataNotFoundError(
                "Requested Moran's I genes not found: " + ", ".join(missing_genes)
            )
        top_genes = moran_data.loc[feature_list]
    else:
        n_top = min(20, len(moran_data))
        top_genes = moran_data.nlargest(n_top, "I")
    n_actual = len(top_genes)

    # Create figure with appropriate size based on actual gene count
    # Width: 8 inches for gene names, Height: 0.4 per gene + margins
    moran_figsize: tuple[float, float]
    if params.figure_size:
        width, height = params.figure_size
        moran_figsize = float(width), float(height)
    else:
        # Minimum height of 3 for small gene counts, scale with actual genes
        moran_figsize = (8, max(n_actual * 0.4 + 1.5, 3))

    fig, ax = plt.subplots(figsize=moran_figsize)

    # Create horizontal barplot (easier to read gene names)
    # Color by -log10(p-value) to show significance
    color_min = float(top_genes["neg_log_pval"].min())
    color_max = float(top_genes["neg_log_pval"].max())
    # A colour scale should encode variation that actually exists. Once every
    # gene clears significance by a wide margin its p-value underflows to the
    # same floating-point floor, and shading across that spread would advertise
    # differences that are numerical noise. One decade of p-value is the least
    # that is worth distinguishing.
    has_pvalue_gradient = (color_max - color_min) >= 1.0
    cmap = plt.colormaps.get_cmap(params.colormap or "viridis")
    if has_pvalue_gradient:
        norm = plt.Normalize(vmin=color_min, vmax=color_max)
        colors = [cmap(norm(v)) for v in top_genes["neg_log_pval"].values]
    else:
        norm = None
        colors = [cmap(0.6)] * len(top_genes)

    # Plot bars
    y_pos = np.arange(len(top_genes))
    ax.barh(
        y_pos,
        top_genes["I"].values,
        color=colors,
        alpha=params.alpha,
        edgecolor="black",
        linewidth=0.5,
    )

    # Set y-axis labels (gene names)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(top_genes["gene"].values)

    # Invert y-axis so highest Moran's I is at top
    ax.invert_yaxis()

    # Add significance markers
    for i, (_, row) in enumerate(top_genes.iterrows()):
        if row["significant"]:
            ax.text(
                row["I"] + 0.01,
                i,
                "*",
                va="center",
                ha="left",
                fontsize=12,
                fontweight="bold",
            )

    # Labels and title
    if params.title:
        title = params.title
    elif len(feature_list) == 1:
        title = f"Moran's I for {feature_list[0]}"
    elif feature_list:
        title = "Moran's I for Selected Genes"
    else:
        title = "Top Spatially Variable Genes (Moran's I)"
    ax.set_title(title, fontsize=14, fontweight="bold")
    ax.set_xlabel("Moran's I (spatial autocorrelation)", fontsize=12)
    ax.set_ylabel("Gene", fontsize=12)

    # Add colorbar for significance, but only when it encodes something.
    if params.show_colorbar and norm is not None:
        sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
        sm.set_array([])
        cbar = plt.colorbar(sm, ax=ax, pad=0.02)
        cbar.set_label("-log10(p-value)", fontsize=10)

    # Add vertical line at I=0 for reference
    ax.axvline(x=0, color="gray", linestyle="--", alpha=0.5, linewidth=1)

    # Add annotation for significance (match the actual criterion used)
    n_significant = top_genes["significant"].sum()
    sig_label = "FDR < 0.05" if "pval_norm_fdr" in moran_data.columns else "p < 0.05"
    ax.text(
        0.98,
        0.02,
        f"* {sig_label} ({n_significant}/{n_actual} significant)",
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=9,
        style="italic",
        color="gray",
    )

    safe_tight_layout()
    return fig


async def _create_centrality_visualization(
    adata: "ad.AnnData",
    params: VisualizationParameters,
    context: Optional["ToolContext"] = None,
) -> plt.Figure:
    """Create centrality scores visualization using squidpy.

    Data requirements:
        - adata.uns['{cluster_key}_centrality_scores']: Centrality scores
        - adata.obs[cluster_key]: Cluster labels
    """
    sq = require("squidpy", feature="centrality visualization")

    cluster_key = _resolve_cluster_key(adata, "centrality", params.cluster_key)

    centrality_key = f"{cluster_key}_centrality_scores"
    if centrality_key not in adata.uns:
        raise DataNotFoundError(
            f"Centrality scores not found. Run analyze_spatial_statistics "
            f"with cluster_key='{cluster_key}' first."
        )

    # Calculate appropriate figsize based on number of metrics (typically 3)
    # squidpy centrality_scores doesn't have smart default like co_occurrence
    if params.figure_size:
        figsize = tuple(params.figure_size)
    else:
        # Standard metrics: average_clustering, closeness_centrality, degree_centrality
        n_metrics = len(adata.uns[centrality_key].columns)
        figsize = (5 * n_metrics, 5)

    sq.pl.centrality_scores(
        adata,
        cluster_key=cluster_key,
        figsize=figsize,
        dpi=params.dpi,
    )

    fig = plt.gcf()
    if params.title:
        fig.suptitle(params.title)

    safe_tight_layout()
    return fig


async def _create_getis_ord_visualization(
    adata: "ad.AnnData",
    params: VisualizationParameters,
    context: Optional["ToolContext"] = None,
) -> plt.Figure:
    """Create Getis-Ord Gi* hotspot/coldspot visualization.

    Data requirements:
        - adata.obs['{gene}_getis_ord_z']: Z-scores for each gene
        - adata.obs['{gene}_getis_ord_p']: P-values for each gene
        - adata.obsm['spatial']: Spatial coordinates
    """
    # Find genes with Getis-Ord results
    getis_ord_genes = []
    for col in adata.obs.columns:
        if col.endswith("_getis_ord_z"):
            gene = col.replace("_getis_ord_z", "")
            if f"{gene}_getis_ord_p" in adata.obs.columns:
                getis_ord_genes.append(gene)

    if not getis_ord_genes:
        raise DataNotFoundError("No Getis-Ord results found in adata.obs")

    # Get genes to plot
    feature_list = _normalize_feature_list(params.feature)
    if feature_list:
        missing_genes = [gene for gene in feature_list if gene not in getis_ord_genes]
        if missing_genes:
            raise DataNotFoundError(
                "Requested Getis-Ord genes not found: " + ", ".join(missing_genes)
            )
        genes_to_plot = feature_list
    else:
        genes_to_plot = getis_ord_genes[:6]

    if not genes_to_plot:
        raise DataNotFoundError(
            f"None of the specified genes have Getis-Ord results: {feature_list}"
        )

    if context:
        await context.info(
            f"Plotting Getis-Ord results for {len(genes_to_plot)} genes: {genes_to_plot}"
        )

    fig, axes = setup_multi_panel_figure(
        n_panels=len(genes_to_plot),
        params=params,
        default_title=(
            "Getis-Ord Gi* Hotspots/Coldspots" if len(genes_to_plot) > 1 else ""
        ),
        show_suptitle=len(genes_to_plot) > 1,
    )

    coords = require_spatial_coords(adata)

    # Calculate spot size (auto or user-specified)
    spot_size = auto_spot_size(adata, params.spot_size, basis="spatial")

    sig_alpha = get_analysis_parameter(
        adata, "spatial_stats_getis_ord", "alpha", default=0.05
    )
    correction = get_analysis_parameter(
        adata, "spatial_stats_getis_ord", "correction", default="none"
    )
    z_threshold_stored = get_analysis_parameter(
        adata, "spatial_stats_getis_ord", "z_threshold", default=None
    )
    if z_threshold_stored is not None:
        z_thresh = float(z_threshold_stored)
    else:
        from scipy.stats import norm as _norm

        z_thresh = _norm.ppf(1 - sig_alpha / 2)

    for i, gene in enumerate(genes_to_plot):
        if i < len(axes):
            ax = axes[i]
            z_key = f"{gene}_getis_ord_z"
            p_key = f"{gene}_getis_ord_p"

            if z_key not in adata.obs or p_key not in adata.obs:
                ax.text(
                    0.5,
                    0.5,
                    f"No Getis-Ord data for {gene}",
                    ha="center",
                    va="center",
                    transform=ax.transAxes,
                )
                ax.set_title(f"{gene} (No Data)")
                continue

            z_scores = adata.obs[z_key].values

            # Use corrected p-values when available (matches analysis口径)
            p_corr_key = f"{gene}_getis_ord_p_corrected"
            if correction != "none" and p_corr_key in adata.obs:
                p_vals = adata.obs[p_corr_key].values
            else:
                p_vals = adata.obs[p_key].values

            scatter = ax.scatter(
                coords[:, 0],
                coords[:, 1],
                c=z_scores,
                cmap="RdBu_r",
                s=spot_size,
                alpha=params.alpha,
                vmin=-3,
                vmax=3,
            )

            if params.show_colorbar:
                plt.colorbar(scatter, ax=ax, label="Gi* Z-score")

            # Count significant hot/cold spots with the analysis-time criteria.
            # Under Bonferroni the analysis also raises the z threshold to the
            # corrected alpha; the stored z_threshold is the uncorrected one.
            gene_z_thresh = z_thresh
            if correction == "bonferroni" and p_corr_key in adata.obs:
                from scipy.stats import norm as _norm

                gene_z_thresh = _norm.ppf(1 - sig_alpha / len(p_vals) / 2)
            significant = p_vals < sig_alpha
            hot_spots = np.sum((z_scores > gene_z_thresh) & significant)
            cold_spots = np.sum((z_scores < -gene_z_thresh) & significant)

            if len(genes_to_plot) == 1:
                ax.set_title(params.title or f"{gene} Getis-Ord Gi*")
                ax.text(
                    0.02,
                    0.98,
                    f"Hot: {hot_spots}\nCold: {cold_spots}",
                    transform=ax.transAxes,
                    ha="left",
                    va="top",
                    fontsize=9,
                    bbox={"boxstyle": "round", "facecolor": "white", "alpha": 0.75},
                )
            elif params.add_gene_labels:
                ax.set_title(f"{gene}\nHot: {hot_spots}, Cold: {cold_spots}")
            else:
                ax.set_title(f"{gene}")

            ax.set_xlabel("Spatial X")
            ax.set_ylabel("Spatial Y")
            ax.set_aspect("equal")
            ax.invert_yaxis()

    safe_tight_layout(rect=(0, 0, 1, 0.95))
    return fig
