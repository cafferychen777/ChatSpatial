"""
CNV (Copy Number Variation) visualization functions.

This module provides unified CNV visualization with subtypes:
- heatmap: CNV heatmap by chromosome/genomic position
- spatial: Spatial CNV projection
"""

import warnings
from typing import TYPE_CHECKING, Any, Optional

import matplotlib.pyplot as plt
import numpy as np

from ...models.data import VisualizationParameters
from ...utils.adata_utils import (
    is_categorical_or_string,
    require_spatial_coords,
    validate_obs_column,
)
from ...utils.dependency_manager import require
from ...utils.exceptions import DataNotFoundError, ParameterError
from .core import (
    create_figure_from_params,
    plot_spatial_feature,
    plot_view,
    resolve_figure_size,
)

if TYPE_CHECKING:
    import anndata as ad

    from ...spatial_mcp_adapter import ToolContext


# =============================================================================
# Unified CNV Visualization
# =============================================================================


async def create_cnv_visualization(
    adata: "ad.AnnData",
    params: VisualizationParameters,
    context: Optional["ToolContext"] = None,
) -> plt.Figure:
    """Create CNV visualization.

    Routes to appropriate visualization based on params.subtype:
    - heatmap (default): CNV heatmap by chromosome/genomic position
    - spatial: Spatial CNV projection

    Args:
        adata: AnnData object with CNV analysis results
        params: Visualization parameters
        context: MCP context for logging

    Returns:
        matplotlib Figure object
    """
    subtype = params.subtype or "heatmap"

    if subtype == "heatmap":
        return await _create_cnv_heatmap(adata, params, context)
    elif subtype == "spatial":
        return await _create_spatial_cnv(adata, params, context)
    else:
        raise ParameterError(
            f"Unknown CNV visualization subtype: {subtype}. "
            "Available: 'heatmap', 'spatial'"
        )


# =============================================================================
# Spatial CNV Visualization (subtype="spatial")
# =============================================================================


async def _create_spatial_cnv(
    adata: "ad.AnnData",
    params: VisualizationParameters,
    context: Optional["ToolContext"] = None,
) -> plt.Figure:
    """Create spatial CNV projection visualization.

    Uses the unified plot_spatial_feature() helper for cleaner code
    and consistent parameter handling.

    Args:
        adata: AnnData object
        params: Visualization parameters
        context: MCP context for logging

    Returns:
        matplotlib Figure object

    Raises:
        DataNotFoundError: If spatial coordinates or CNV features not found
    """
    if context:
        await context.info("Creating spatial CNV projection visualization")

    # Validate spatial coordinates
    require_spatial_coords(adata)

    # Determine feature to visualize (normalize list to single feature)
    feature_to_plot: str | None = None
    if params.feature is not None:
        feature_to_plot = (
            params.feature[0] if isinstance(params.feature, list) else params.feature
        )

    # Auto-detect CNV-related features if none specified
    if not feature_to_plot:
        if "numbat_clone" in adata.obs:
            feature_to_plot = "numbat_clone"
            if context:
                await context.info(
                    "No feature specified, using 'numbat_clone' (Numbat clone assignment)"
                )
        elif "cnv_score" in adata.obs:
            feature_to_plot = "cnv_score"
            if context:
                await context.info(
                    "No feature specified, using 'cnv_score' (CNV score)"
                )
        elif "numbat_p_cnv" in adata.obs:
            feature_to_plot = "numbat_p_cnv"
            if context:
                await context.info(
                    "No feature specified, using 'numbat_p_cnv' (Numbat CNV probability)"
                )
        else:
            error_msg = "No CNV features found. Run analyze_cnv() first."
            if context:
                await context.warning(error_msg)
            raise DataNotFoundError(error_msg)

    # Validate feature exists
    validate_obs_column(adata, feature_to_plot, "CNV feature")

    if context:
        await context.info(f"Visualizing {feature_to_plot} on spatial coordinates")

    # Choose colormap default for CNV data without mutating the shared params
    colormap = params.colormap
    if not colormap:
        colormap = (
            "RdBu_r"
            if not is_categorical_or_string(adata.obs[feature_to_plot])
            else "tab20"
        )

    # Work on a shallow copy so the caller's params object stays untouched
    local_params = params.model_copy(update={"colormap": colormap})

    # Use centralized figure creation
    fig, axes = create_figure_from_params(local_params, "spatial")
    ax = axes[0]

    # Use the enhanced plot_spatial_feature helper
    plot_spatial_feature(adata, ax, feature=feature_to_plot, params=local_params)

    if context:
        await context.info(f"Spatial CNV projection created for {feature_to_plot}")

    return fig


# =============================================================================
# CNV Heatmap Visualization (subtype="heatmap")
# =============================================================================


_CNV_HEATMAP_GROUPBY_CANDIDATES = (
    "cnv_clusters",
    "numbat_clone",
    "cell_type",
    "celltype.l1",
    "cluster",
    "leiden",
    "group",
)


def _resolve_cnv_heatmap_groupby(
    adata: "ad.AnnData",
    params: VisualizationParameters,
) -> str:
    if params.cluster_key:
        validate_obs_column(adata, params.cluster_key, "CNV heatmap groupby")
        return params.cluster_key

    for key in _CNV_HEATMAP_GROUPBY_CANDIDATES:
        if key in adata.obs:
            return key

    raise ParameterError(
        "CNV heatmap requires a grouping column. Provide cluster_key, or add one of: "
        f"{', '.join(_CNV_HEATMAP_GROUPBY_CANDIDATES)}."
    )


async def _create_cnv_heatmap(
    adata: "ad.AnnData",
    params: VisualizationParameters,
    context: Optional["ToolContext"] = None,
) -> plt.Figure:
    """Create CNV heatmap visualization.

    Note: This is now called via cnv with subtype="heatmap".

    Args:
        adata: AnnData object
        params: Visualization parameters
        context: MCP context for logging

    Returns:
        matplotlib Figure object

    Raises:
        DataNotFoundError: If CNV data not found
        DataCompatibilityError: If infercnvpy not installed
    """
    if context:
        await context.info("Creating CNV heatmap visualization")

    # Auto-detect CNV data source (infercnvpy or Numbat)
    cnv_method = None

    if "X_cnv" in adata.obsm:
        cnv_method = "infercnvpy"
    elif "X_cnv_numbat" in adata.obsm:
        cnv_method = "numbat"
    else:
        error_msg = "CNV data not found in obsm. Run analyze_cnv() first."
        if context:
            await context.warning(error_msg)
        raise DataNotFoundError(error_msg)

    if context:
        await context.info(f"Detected CNV data from {cnv_method} method")

    # For Numbat data, create a working copy with X_cnv mapped from numbat key
    # so infercnvpy can consume it without polluting the original adata.
    if cnv_method == "numbat":
        if context:
            await context.info(
                "Converting Numbat CNV data to infercnvpy format for visualization"
            )
        adata = plot_view(adata)
        adata.obsm["X_cnv"] = adata.obsm["X_cnv_numbat"]
        if "cnv" not in adata.uns:
            adata.uns["cnv"] = {
                "genomic_positions": False,
            }
            if context:
                await context.info(
                    "Note: Chromosome labels not available for Numbat heatmap. "
                    "Install R packages for full chromosome annotation."
                )

    # Check if CNV metadata exists
    if "cnv" not in adata.uns:
        error_msg = (
            "CNV metadata not found in adata.uns['cnv']. "
            "The CNV analysis may not have completed properly. "
            "Please re-run analyze_cnv()."
        )
        if context:
            await context.warning(error_msg)
        raise DataNotFoundError(error_msg)

    # Create CNV heatmap
    if context:
        await context.info("Generating CNV heatmap...")

    # Use centralized figure size resolution
    figsize = resolve_figure_size(params, "cnv")

    # Numbat output without infercnvpy chromosome positions cannot go through
    # chromosome_heatmap (it needs uns['cnv']['chr_pos']), whatever var holds.
    if cnv_method == "numbat" and "chr_pos" not in adata.uns.get("cnv", {}):
        if context:
            await context.info(
                "Creating aggregated CNV heatmap by group (chromosome positions not available)"
            )

        cnv_matrix = np.asarray(adata.obsm["X_cnv"], dtype=float)

        # Group by feature, else by an explicit cluster_key.
        feature = params.feature
        if isinstance(feature, list):
            feature = feature[0] if feature else None
        group_key = feature if feature and feature in adata.obs.columns else None
        if group_key is None and params.cluster_key:
            validate_obs_column(adata, params.cluster_key, "CNV heatmap groupby")
            group_key = params.cluster_key

        if group_key is not None:
            feature_values = adata.obs[group_key]
            unique_groups = sorted(feature_values.dropna().unique(), key=str)
            # Cells Numbat did not analyse are NaN rows; a plain mean would
            # blank every group that contains one.
            analysed = np.isfinite(cnv_matrix).any(axis=1)

            aggregated_cnv_list: list[Any] = []
            group_labels: list[str] = []
            group_sizes: list[Any] = []

            for group in unique_groups:
                group_mask = (feature_values == group).to_numpy()
                group_rows = cnv_matrix[group_mask & analysed, :]
                if group_rows.shape[0]:
                    with np.errstate(invalid="ignore"), warnings.catch_warnings():
                        warnings.simplefilter("ignore", RuntimeWarning)
                        group_cnv = np.nanmean(group_rows, axis=0)
                else:
                    group_cnv = np.full(cnv_matrix.shape[1], np.nan)
                aggregated_cnv_list.append(group_cnv)
                group_labels.append(str(group))
                group_sizes.append(int(group_rows.shape[0]))

            aggregated_cnv = np.array(aggregated_cnv_list)

            # Calculate appropriate figure width based on number of bins
            n_bins = aggregated_cnv.shape[1]
            fig_width = min(max(6, n_bins * 0.004), 12)
            fig_height = max(4, len(unique_groups) * 1.2)

            fig, ax = plt.subplots(
                figsize=(
                    tuple(params.figure_size)
                    if params.figure_size
                    else (fig_width, fig_height)
                )
            )

            # Plot aggregated heatmap with fixed aspect ratio
            im = ax.imshow(
                aggregated_cnv,
                cmap="RdBu_r",
                aspect="auto",
                vmin=-1,
                vmax=1,
                interpolation="nearest",
            )

            # Add colorbar
            plt.colorbar(im, ax=ax, label="Mean CNV state")

            # Group names with the number of analysed cells behind each mean
            ax.set_yticks(range(len(group_labels)))
            ax.set_yticklabels(
                [
                    f"{label} (n={size})"
                    for label, size in zip(group_labels, group_sizes, strict=True)
                ]
            )
            ax.set_ylabel(group_key, fontsize=12, fontweight="bold")

            # Set x-axis
            ax.set_xlabel("Genomic position (binned)", fontsize=12)
            ax.set_xticks([])  # Hide x-axis ticks for cleaner look

            # Add title
            ax.set_title(
                f"CNV Profile by {group_key}\n(Numbat analysis, aggregated by group)",
                fontsize=14,
                fontweight="bold",
            )

            # Add gridlines between groups
            for i in range(len(group_labels) + 1):
                ax.axhline(i - 0.5, color="white", linewidth=2)

        else:
            # No grouping column: one row per cell. imshow draws the matrix as
            # one image; seaborn's heatmap built a mesh cell per value.
            fig, ax = plt.subplots(figsize=figsize)
            im = ax.imshow(
                cnv_matrix,
                cmap="RdBu_r",
                aspect="auto",
                vmin=-1,
                vmax=1,
                interpolation="nearest",
            )
            plt.colorbar(im, ax=ax, label="CNV state")
            ax.set_xticks([])
            ax.set_yticks([])

            ax.set_xlabel("Genomic position (binned)")
            ax.set_ylabel("Cells")
            ax.set_title("CNV Heatmap (Numbat)\nAll cells (ungrouped)")

        plt.tight_layout()

    else:
        # Use infercnvpy chromosome_heatmap for infercnvpy data or Numbat with chr info
        groupby = _resolve_cnv_heatmap_groupby(adata, params)
        cnv = require("infercnvpy", feature="CNV heatmap visualization")

        if context:
            await context.info("Creating chromosome-organized CNV heatmap...")

        if context:
            await context.info(f"Grouping CNV heatmap by '{groupby}'")

        cnv.pl.chromosome_heatmap(
            adata,
            groupby=groupby,
            dendrogram=True,
            show=False,
            figsize=figsize,
        )
        # Get current figure
        fig = plt.gcf()

    if context:
        await context.info("CNV heatmap created successfully")

    return fig
