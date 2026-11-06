"""
RNA velocity visualization functions for spatial transcriptomics.

This module contains:
- Velocity stream plots
- Phase plots (spliced vs unspliced)
- Proportions plots (pie charts)
- Velocity heatmaps
- PAGA with velocity arrows
"""

from typing import TYPE_CHECKING, Optional

import matplotlib.pyplot as plt
import numpy as np

if TYPE_CHECKING:
    import anndata as ad

    from ...spatial_mcp_adapter import ToolContext

from ...models.data import VisualizationParameters
from ...utils.adata_utils import validate_obs_column
from ...utils.dependency_manager import require
from ...utils.exceptions import (
    DataCompatibilityError,
    DataNotFoundError,
    ParameterError,
)
from .core import (
    create_figure_from_params,
    get_categorical_columns,
    infer_basis,
    plot_view,
    resolve_figure_size,
)


def _default_velocity_genes(adata: "ad.AnnData", n_genes: int) -> list[str]:
    """Genes to show when none are requested: ones scVelo actually fitted.

    Prefer scVelo's velocity_genes; otherwise the genes that carry moments
    (velocity layers are NaN on the others); then highly variable genes.
    """
    if "velocity_genes" in adata.var.columns:
        flagged = adata.var["velocity_genes"].fillna(False).astype(bool)
        if flagged.any():
            return list(adata.var_names[flagged.to_numpy()][:n_genes])
    if "velocity_moment_genes" in adata.var.columns:
        flagged = adata.var["velocity_moment_genes"].fillna(False).astype(bool)
        if flagged.any():
            return list(adata.var_names[flagged.to_numpy()][:n_genes])
    if "highly_variable" in adata.var.columns:
        return list(adata.var_names[adata.var["highly_variable"].to_numpy()][:n_genes])
    return list(adata.var_names[:n_genes])


# =============================================================================
# Main Router
# =============================================================================


async def create_rna_velocity_visualization(
    adata: "ad.AnnData",
    params: VisualizationParameters,
    context: Optional["ToolContext"] = None,
) -> plt.Figure:
    """Create RNA velocity visualization based on subtype.

    Dispatcher function that routes to appropriate scVelo visualization.

    Args:
        adata: AnnData object with computed RNA velocity
        params: Visualization parameters including subtype
        context: MCP context

    Returns:
        Matplotlib figure with RNA velocity visualization

    Subtypes:
        - stream (default): Velocity embedding stream plot
        - phase: Phase plot showing spliced vs unspliced
        - proportions: Pie chart of spliced/unspliced ratios
        - heatmap: Gene expression ordered by latent_time
        - paga: PAGA with velocity arrows
    """
    subtype = params.subtype or "stream"

    # scVelo plots read velocity, Ms and Mu as layers; they are stored
    # compactly over the moment genes. Proportions needs every gene's
    # spliced/unspliced counts and PAGA only the graphs, so they keep the
    # full dataset.
    if subtype in {"stream", "phase", "heatmap"}:
        from ..velocity import scvelo_moment_view

        adata = scvelo_moment_view(adata)

    if context:
        await context.info(f"Creating RNA velocity visualization (subtype: {subtype})")

    if subtype == "stream":
        return await _create_velocity_stream_plot(adata, params, context)
    elif subtype == "phase":
        return await _create_velocity_phase_plot(adata, params, context)
    elif subtype == "proportions":
        return await _create_velocity_proportions_plot(adata, params, context)
    elif subtype == "heatmap":
        return await _create_velocity_heatmap(adata, params, context)
    elif subtype == "paga":
        return await _create_velocity_paga_plot(adata, params, context)
    else:
        raise ParameterError(
            f"Unsupported subtype for rna_velocity: '{subtype}'. "
            f"Available subtypes: stream, phase, proportions, heatmap, paga"
        )


# =============================================================================
# Visualization Functions
# =============================================================================


async def _create_velocity_stream_plot(
    adata: "ad.AnnData",
    params: VisualizationParameters,
    context: Optional["ToolContext"] = None,
) -> plt.Figure:
    """Create RNA velocity stream plot using scv.pl.velocity_embedding_stream.

    Data requirements:
        - adata.uns['velocity_graph']: Velocity transition graph (sparse matrix)
        - adata.obsm['X_umap'] or 'spatial': Embedding for visualization
    """
    scv = require("scvelo", feature="RNA velocity visualization")

    if "velocity_graph" not in adata.uns:
        raise DataNotFoundError(
            "RNA velocity not computed. Run analyze_velocity_data first."
        )

    # Guard against non-graph placeholders (e.g. VELOVI sets True, not a matrix)
    import scipy.sparse

    vg = adata.uns["velocity_graph"]
    if not scipy.sparse.issparse(vg) and not isinstance(vg, np.ndarray):
        method = adata.uns.get("velocity_method", "unknown")
        raise DataCompatibilityError(
            f"velocity_graph is not a valid transition matrix "
            f"(got {type(vg).__name__}). "
            f"The '{method}' method does not produce a scVelo-compatible "
            f"velocity graph. Use a different visualization type."
        )

    # Determine basis for plotting
    basis = infer_basis(adata, preferred=params.basis)
    if not basis:
        raise DataCompatibilityError(
            f"No valid embedding basis found. "
            f"Available keys: {list(adata.obsm.keys())}"
        )
    if context and basis != params.basis:
        await context.info(f"Using '{basis}' as basis")

    # Prepare feature for coloring
    feature = params.feature
    if not feature:
        categorical_cols = get_categorical_columns(adata)
        feature = categorical_cols[0] if categorical_cols else None
        if feature and context:
            await context.info(f"Using '{feature}' for coloring")

    fig, axes = create_figure_from_params(params, "velocity")
    ax = axes[0]

    scv.pl.velocity_embedding_stream(
        adata,
        basis=basis,
        color=feature,
        ax=ax,
        show=False,
        alpha=params.alpha,
        legend_loc="right margin" if feature and feature in adata.obs.columns else None,
        frameon=params.show_axes,
        title="",
    )

    title = params.title or f"RNA Velocity Stream on {basis.capitalize()}"
    ax.set_title(title, fontsize=14)

    if basis == "spatial":
        ax.invert_yaxis()

    plt.tight_layout()
    return fig


async def _create_velocity_phase_plot(
    adata: "ad.AnnData",
    params: VisualizationParameters,
    context: Optional["ToolContext"] = None,
) -> plt.Figure:
    """Create velocity phase plot using scv.pl.velocity.

    Shows spliced vs unspliced counts with fitted velocity model for specified genes.

    Data requirements:
        - adata.layers['velocity']: Velocity vectors
        - adata.layers['Ms']: Smoothed spliced counts
        - adata.layers['Mu']: Smoothed unspliced counts
    """
    scv = require("scvelo", feature="velocity phase plots")

    required_layers = ["velocity", "Ms", "Mu"]
    missing_layers = [layer for layer in required_layers if layer not in adata.layers]
    if missing_layers:
        raise DataNotFoundError(
            f"Missing layers for phase plot: {missing_layers}. Run velocity analysis first."
        )

    if params.feature:
        if isinstance(params.feature, str):
            var_names = [params.feature]
        else:
            var_names = list(params.feature)
    else:
        var_names = _default_velocity_genes(adata, 4)

    valid_genes = [g for g in var_names if g in adata.var_names]
    if not valid_genes:
        raise DataNotFoundError(
            f"None of the specified genes found in data: {var_names}. "
            f"Available genes (first 10): {list(adata.var_names[:10])}"
        )

    if context:
        await context.info(f"Creating phase plot for genes: {valid_genes}")

    basis = infer_basis(adata, preferred=params.basis, priority=["umap", "spatial"])
    figsize = resolve_figure_size(
        params, n_panels=len(valid_genes), panel_width=4, panel_height=4
    )
    color = params.cluster_key if params.cluster_key else None
    if color:
        validate_obs_column(adata, color, "Cluster")

    scv.pl.velocity(
        adata,
        var_names=valid_genes,
        basis=basis,
        color=color,
        figsize=figsize,
        dpi=params.dpi,
        show=False,
        ncols=len(valid_genes),
    )

    fig = plt.gcf()
    # Only add suptitle if explicitly provided to avoid overlap with scvelo's subplot titles
    if params.title:
        fig.suptitle(params.title, fontsize=14, y=1.02)
    plt.tight_layout()
    return fig


async def _create_velocity_proportions_plot(
    adata: "ad.AnnData",
    params: VisualizationParameters,
    context: Optional["ToolContext"] = None,
) -> plt.Figure:
    """Create velocity proportions plot using scv.pl.proportions.

    Shows pie chart of spliced/unspliced RNA proportions per cluster.

    Data requirements:
        - adata.layers['spliced']: Spliced counts
        - adata.layers['unspliced']: Unspliced counts
        - adata.obs[cluster_key]: Cluster labels for grouping
    """
    scv = require("scvelo", feature="proportions plot")

    if "spliced" not in adata.layers or "unspliced" not in adata.layers:
        raise DataNotFoundError(
            "Spliced and unspliced layers are required for proportions plot. "
            "Your data may not contain RNA velocity information."
        )

    cluster_key = params.cluster_key
    if not cluster_key:
        categorical_cols = get_categorical_columns(adata)
        if categorical_cols:
            cluster_key = categorical_cols[0]
            if context:
                await context.info(f"Using cluster_key: '{cluster_key}'")
        else:
            raise ParameterError(
                "cluster_key is required for proportions plot. "
                f"Available columns: {list(adata.obs.columns)[:10]}"
            )

    validate_obs_column(adata, cluster_key, "Cluster")

    if context:
        await context.info(f"Creating proportions plot grouped by '{cluster_key}'")

    figsize = resolve_figure_size(params, "violin")

    scv.pl.proportions(
        adata,
        groupby=cluster_key,
        figsize=figsize,
        dpi=params.dpi,
        show=False,
    )

    fig = plt.gcf()
    # Only add suptitle if explicitly provided to avoid overlap with scvelo's title
    if params.title:
        fig.suptitle(params.title, fontsize=14, y=1.02)
    plt.tight_layout()
    return fig


async def _create_velocity_heatmap(
    adata: "ad.AnnData",
    params: VisualizationParameters,
    context: Optional["ToolContext"] = None,
) -> plt.Figure:
    """Create velocity heatmap using scv.pl.heatmap.

    Shows gene expression patterns ordered by pseudotime/latent time.

    Data requirements:
        - adata.obs with one of: 'latent_time', 'velocity_pseudotime', 'dpt_pseudotime'
        - adata.var['velocity_genes']: Velocity genes (optional)
    """
    scv = require("scvelo", feature="velocity heatmap")

    # Find available time ordering column
    time_columns = ["latent_time", "velocity_pseudotime", "dpt_pseudotime"]
    sortby = None
    for col in time_columns:
        if col in adata.obs.columns:
            sortby = col
            break

    # If no time column found, compute velocity_pseudotime (requires real graph)
    if sortby is None:
        import scipy.sparse

        vg = adata.uns.get("velocity_graph")
        if vg is not None and (scipy.sparse.issparse(vg) or isinstance(vg, np.ndarray)):
            if context:
                await context.info("Computing velocity_pseudotime for heatmap ordering")
            scv.tl.velocity_pseudotime(adata)
            sortby = "velocity_pseudotime"
        else:
            raise DataNotFoundError(
                "No time ordering available. Need one of: latent_time, "
                "velocity_pseudotime, dpt_pseudotime. Run velocity or trajectory analysis first."
            )

    if context:
        await context.info(f"Using '{sortby}' for heatmap ordering")

    if params.feature:
        if isinstance(params.feature, str):
            var_names = [params.feature]
        else:
            var_names = list(params.feature)
        valid_genes = [g for g in var_names if g in adata.var_names]
        if not valid_genes:
            raise DataNotFoundError(f"None of the specified genes found: {var_names}")
        var_names = valid_genes
    else:
        var_names = _default_velocity_genes(adata, 50)

    if params.cluster_key:
        validate_obs_column(adata, params.cluster_key, "Cluster")

    if context:
        await context.info(f"Creating velocity heatmap with {len(var_names)} genes")

    figsize = resolve_figure_size(params, "heatmap")

    scv.pl.heatmap(
        adata,
        var_names=var_names,
        sortby=sortby,
        col_color=params.cluster_key,
        n_convolve=30,
        show=False,
        figsize=figsize,
    )

    fig = plt.gcf()
    fig.set_dpi(params.dpi)

    if params.title:
        fig.suptitle(params.title, fontsize=14, y=1.02)
    plt.tight_layout()
    return fig


async def _create_velocity_paga_plot(
    adata: "ad.AnnData",
    params: VisualizationParameters,
    context: Optional["ToolContext"] = None,
) -> plt.Figure:
    """Create PAGA plot using scanpy.

    Shows partition-based graph abstraction for cluster relationships.
    Uses scanpy's stable PAGA implementation instead of scvelo's
    (which has compatibility issues with newer scipy versions).

    Data requirements:
        - adata.uns['velocity_graph']: Velocity transition graph (optional)
        - adata.obs[cluster_key]: Cluster labels used for PAGA
    """
    import scanpy as sc
    import scipy.sparse

    cluster_key = params.cluster_key
    if not cluster_key:
        if "paga" in adata.uns and "groups" in adata.uns.get("paga", {}):
            cluster_key = adata.uns["paga"].get("groups")
        else:
            categorical_cols = get_categorical_columns(adata)
            if categorical_cols:
                cluster_key = categorical_cols[0]

    if not cluster_key or cluster_key not in adata.obs.columns:
        raise ParameterError(
            f"cluster_key is required for PAGA plot. "
            f"Available columns: {list(adata.obs.columns)[:10]}"
        )

    # PAGA writes into uns['paga'] (and, through sanitize_anndata, into obs),
    # so it runs on a plot copy. The copy must keep the neighbor graph in obsp:
    # without it scanpy's PAGA has no distances to aggregate.
    paga_needs_recompute = (
        "paga" not in adata.uns
        or adata.uns.get("paga", {}).get("groups") != cluster_key
    )
    adata_plot = plot_view(adata)
    if paga_needs_recompute:
        if context:
            await context.info(f"Computing PAGA for cluster_key='{cluster_key}'")
        adata_plot.uns.pop("paga", None)
        sc.tl.paga(adata_plot, groups=cluster_key)

    # With a velocity graph, PAGA's directed transitions are what this plot is
    # for; without them it only shows undirected cluster connectivity.
    vg = adata.uns.get("velocity_graph")
    has_velocity_graph = (
        scipy.sparse.issparse(vg) or isinstance(vg, np.ndarray)
    ) and vg.shape == (adata.n_obs, adata.n_obs)
    transitions = None
    if has_velocity_graph:
        if "transitions_confidence" not in adata_plot.uns["paga"]:
            sc.tl.paga(adata_plot, groups=cluster_key, use_rna_velocity=True)
        transitions = "transitions_confidence"
    elif context:
        await context.info(
            "No velocity graph found, so PAGA shows undirected cluster "
            "connectivity without velocity arrows."
        )

    if context:
        await context.info(f"Creating PAGA plot for '{cluster_key}'")

    fig, axes = create_figure_from_params(params, "velocity")
    ax = axes[0]

    # Use scanpy's stable paga plotting
    sc.pl.paga(
        adata_plot,
        color=cluster_key,
        transitions=transitions,
        edge_width_scale=0.5,
        ax=ax,
        show=False,
        frameon=params.show_axes,
    )

    title = params.title or f"PAGA - {cluster_key}"
    ax.set_title(title, fontsize=14)

    plt.tight_layout()
    return fig
