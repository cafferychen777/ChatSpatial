"""
Core visualization utilities and shared functions.

This module contains:
- Figure setup and utility functions
- Shared data structures
- Common visualization helpers
"""

import warnings
from collections.abc import Iterator, Sequence
from contextlib import contextmanager
from typing import TYPE_CHECKING, Any, NamedTuple, Optional

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.colors import to_rgba_array
from mpl_toolkits.axes_grid1 import make_axes_locatable

from ...models.data import VisualizationParameters
from ...utils.adata_utils import (
    get_gene_expression,
    is_categorical_or_string,
    require_spatial_coords,
)
from ...utils.exceptions import DataNotFoundError, ParameterError

if TYPE_CHECKING:
    from ...spatial_mcp_adapter import ToolContext


# =============================================================================
# Figure Creation Utilities
# =============================================================================


# Default figure sizes by plot type for consistency
FIGURE_DEFAULTS = {
    "spatial": (10, 8),
    "umap": (10, 8),
    "heatmap": (12, 10),
    "violin": (12, 6),
    "dotplot": (10, 8),
    "trajectory": (10, 10),
    "gene_trends": (12, 6),
    "velocity": (10, 8),
    "deconvolution": (10, 8),
    "cell_communication": (10, 10),
    "enrichment": (6, 8),
    "cnv": (12, 8),
    "integration": (16, 12),
    "default": (10, 8),
}


# Plot types that colour, aggregate or compare gene expression read from X.
EXPRESSION_PLOT_TYPES = frozenset({"feature", "expression", "interaction"})


def expression_view_for_plotting(
    adata: ad.AnnData,
) -> tuple[ad.AnnData, Optional[str]]:
    """Return a dataset whose ``X`` holds expression levels a plot can show.

    After the default ``pearson_residuals`` normalization (or scaling) ``X``
    holds signed deviations from an expected count. Plotted as expression they
    mislead: a dot plot counts a cell as expressing a gene when its residual
    is positive, a log or sqrt colour scale clamps every below-expectation spot
    to zero, and a violin of residuals is labelled as expression. The plots
    then read log1p-normalized counts instead, the matrix
    ``normalization='log'`` would have left in ``X``. The view shares
    everything else with ``adata``; ``adata`` itself is not modified.

    Returns:
        The dataset to plot, and a message for the user when the plotted
        values are not ``adata.X`` or are not expression levels (None when
        ``X`` has no negative values).
    """
    from scipy import sparse

    from ...utils.adata_utils import log_normalized_counts

    X = getattr(adata, "X", None)
    if X is None:  # AnnData allows X=None; there is nothing to replace.
        return adata, None
    values = X.data if sparse.issparse(X) else np.asarray(X)
    if not (values.size and np.nanmin(values) < 0):
        return adata, None

    lent = log_normalized_counts(adata)
    if lent is None:
        return adata, (
            "adata.X holds negative values (Pearson residuals or scaled data) "
            "and no counts are stored, so the plot shows those values, which "
            "are deviations from an expected level rather than expression."
        )

    matrix, source = lent
    view = plot_view(adata)
    view.X = matrix
    return view, (
        "Gene expression is shown as log1p-normalized counts from "
        f"{source}; adata.X holds signed residuals, which are not expression "
        "levels."
    )


def _copy_mapping_containers(value: Any) -> Any:
    """Copy nested dicts so writes into them stay local; share every leaf."""
    if isinstance(value, dict):
        return {key: _copy_mapping_containers(item) for key, item in value.items()}
    return value


def plot_view(adata: ad.AnnData) -> ad.AnnData:
    """Return a working copy of ``adata`` that one plot may freely modify.

    Scanpy, scVelo, CellRank, squidpy and infercnvpy plotting functions write
    into the object they draw: they convert string ``obs`` columns to
    categoricals, store ``uns['<key>_colors']``, cache embeddings such as
    ``obsm['velocity_umap']`` and recompute ``uns['pca']`` or
    ``uns['dendrogram_*']``. On the managed dataset those writes persist and
    later analyses read them back as results (a cached velocity embedding
    outlives a re-run of velocity). The copy owns ``obs``, ``var``, ``uns``
    (including nested dicts) and the key sets of the axis mappings, and shares
    every matrix, so it costs no more than the annotations.
    """
    from ...utils.adata_utils import shallow_copy_adata

    view = shallow_copy_adata(adata)
    view.uns = _copy_mapping_containers(dict(adata.uns))
    for key in adata.obsp:
        view.obsp[key] = adata.obsp[key]
    for key in adata.varp:
        view.varp[key] = adata.varp[key]
    return view


@contextmanager
def temporary_obs_column(
    adata: ad.AnnData,
    preferred_key: str,
    values: Any,
) -> Iterator[str]:
    """Expose plotting values through a collision-free temporary obs column."""
    key = preferred_key
    suffix = 1
    while key in adata.obs.columns:
        key = f"{preferred_key}_{suffix}"
        suffix += 1

    adata.obs[key] = values
    try:
        yield key
    finally:
        if key in adata.obs.columns:
            del adata.obs[key]


def resolve_figure_size(
    params: VisualizationParameters,
    plot_type: str = "default",
    n_panels: Optional[int] = None,
    panel_width: float = 5.0,
    panel_height: float = 4.0,
) -> tuple[int, int]:
    """Resolve figure size from params with smart defaults.

    This centralizes figure size resolution logic to ensure consistency
    across all visualization modules.

    Args:
        params: VisualizationParameters with optional figure_size
        plot_type: Type of plot for default selection (e.g., "spatial", "heatmap")
        n_panels: Number of panels for multi-panel figures
        panel_width: Width per panel for multi-panel figures
        panel_height: Height per panel for multi-panel figures

    Returns:
        Tuple of (width, height) in inches

    Examples:
        >>> resolve_figure_size(params, "spatial")  # User override or (10, 8)
        >>> resolve_figure_size(params, n_panels=4)  # Compute from panel count
    """
    # User-specified size always takes precedence
    if params.figure_size:
        requested_width, requested_height = params.figure_size
        return requested_width, requested_height

    # Multi-panel figure: compute from panel dimensions
    if n_panels is not None and n_panels > 1:
        n_cols = min(3, n_panels)
        n_rows = (n_panels + n_cols - 1) // n_cols
        resolved_width = min(panel_width * n_cols, 15)
        resolved_height = min(panel_height * n_rows, 16)
        return (int(resolved_width), int(resolved_height))

    # Use plot-type specific default
    return FIGURE_DEFAULTS.get(plot_type, FIGURE_DEFAULTS["default"])


def create_figure(figsize: tuple[int, int] = (10, 8)) -> tuple[plt.Figure, plt.Axes]:
    """Create a matplotlib figure with the right size and style."""
    fig, ax = plt.subplots(figsize=figsize)
    return fig, ax


def create_figure_from_params(
    params: VisualizationParameters,
    plot_type: str = "default",
    n_panels: Optional[int] = None,
    n_rows: int = 1,
    n_cols: int = 1,
    squeeze: bool = True,
) -> tuple[plt.Figure, np.ndarray]:
    """Create a figure with axes from visualization parameters.

    This is the preferred way to create figures in visualization modules.
    It centralizes figure size resolution and applies consistent settings.

    Args:
        params: VisualizationParameters
        plot_type: Type of plot for default size selection
        n_panels: Number of panels (for auto-layout calculation)
        n_rows: Number of subplot rows
        n_cols: Number of subplot columns
        squeeze: Whether to squeeze single-element arrays

    Returns:
        Tuple of (Figure, array of Axes)

    Examples:
        >>> fig, axes = create_figure_from_params(params, "spatial")
        >>> fig, axes = create_figure_from_params(params, n_rows=2, n_cols=3)
    """
    figsize = resolve_figure_size(params, plot_type, n_panels)

    fig, axes = plt.subplots(
        n_rows,
        n_cols,
        figsize=figsize,
        dpi=params.dpi,
        squeeze=squeeze,
    )
    # Interactive HiDPI backends may scale the canvas DPI while constructing
    # its manager. Keep the public factory contract backend-independent.
    fig.set_dpi(params.dpi)

    # Ensure axes is always an array for consistent handling
    if squeeze and n_rows == 1 and n_cols == 1:
        axes = np.array([axes])
    elif squeeze and (n_rows == 1 or n_cols == 1):
        axes = np.atleast_1d(axes)

    return fig, axes


def setup_multi_panel_figure(
    n_panels: int,
    params: VisualizationParameters,
    default_title: str,
    use_tight_layout: bool = False,
    show_suptitle: bool = True,
) -> tuple[plt.Figure, np.ndarray]:
    """Sets up a multi-panel matplotlib figure.

    Args:
        n_panels: The total number of panels required.
        params: VisualizationParameters object with GridSpec spacing parameters.
        default_title: Default title for the figure if not provided in params.
        use_tight_layout: If True, skip gridspec_kw and use tight_layout.
        show_suptitle: If False, suppress the figure-level title.

    Returns:
        A tuple of (matplotlib.Figure, flattened numpy.ndarray of Axes).
    """
    if params.panel_layout:
        n_rows, n_cols = params.panel_layout
    else:
        n_cols = min(3, n_panels)
        n_rows = (n_panels + n_cols - 1) // n_cols

    if params.figure_size:
        figsize = tuple(params.figure_size)
    else:
        figsize = (min(5 * n_cols, 15), min(4 * n_rows, 16))

    if not use_tight_layout:
        fig, axes = plt.subplots(
            n_rows,
            n_cols,
            figsize=figsize,
            dpi=params.dpi,
            squeeze=False,
            gridspec_kw={
                "wspace": params.subplot_wspace,
                "hspace": params.subplot_hspace,
            },
        )
    else:
        fig, axes = plt.subplots(
            n_rows, n_cols, figsize=figsize, dpi=params.dpi, squeeze=False
        )
    fig.set_dpi(params.dpi)

    axes = axes.flatten()

    # Only set suptitle if title is explicitly provided and non-empty
    # y=1.02 places title above figure to avoid overlap with subplot titles
    title = params.title or default_title
    if show_suptitle and title:
        fig.suptitle(title, fontsize=16, y=1.02)

    for i in range(n_panels, len(axes)):
        axes[i].axis("off")

    return fig, axes


def safe_tight_layout(fig: Optional[plt.Figure] = None, **kwargs: Any) -> None:
    """Apply tight_layout while ignoring known matplotlib compatibility warnings.

    Some composite figures (e.g. mixed axes/colorbar layouts) are not fully
    compatible with tight_layout, which triggers a noisy UserWarning in tests.
    We suppress only that specific warning and keep all other warnings/errors.
    """
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore",
            message=".*Axes that are not compatible with tight_layout.*",
            category=UserWarning,
        )
        if fig is not None:
            fig.tight_layout(**kwargs)
        else:
            plt.tight_layout(**kwargs)


def apply_panel_spacing(fig: plt.Figure, params: VisualizationParameters) -> None:
    """Apply the caller's requested spacing to a multi-panel figure.

    Panel spacing is a user-facing parameter, so every multi-panel layout has to
    read it. Hardcoding the value silently makes ``subplot_wspace`` do nothing
    for whichever plots forgot, which shows up as tick labels overlapping the
    panel to their left.
    """
    fig.subplots_adjust(
        top=0.92,
        wspace=params.subplot_wspace,
        hspace=params.subplot_hspace,
        right=0.98,
    )


def add_colorbar(
    fig: plt.Figure,
    ax: plt.Axes,
    mappable,
    params: VisualizationParameters,
    label: str = "",
) -> None:
    """Add a colorbar to an axis with consistent styling.

    Args:
        fig: The figure object
        ax: The axes object to attach colorbar to
        mappable: The mappable object (from scatter, imshow, etc.)
        params: Visualization parameters for styling
        label: Colorbar label
    """
    divider = make_axes_locatable(ax)
    cax = divider.append_axes(
        "right", size=params.colorbar_size, pad=params.colorbar_pad
    )
    cbar = fig.colorbar(mappable, cax=cax)
    if label:
        cbar.set_label(label, fontsize=10)


# =============================================================================
# Data Structures for Unified Data Access
# =============================================================================


class DeconvolutionData(NamedTuple):
    """Unified representation of deconvolution results.

    Attributes:
        proportions: DataFrame with cell type proportions (n_spots x n_cell_types)
        method: Deconvolution method name (e.g., "cell2location", "rctd")
        cell_types: List of cell type names
        proportions_key: Key in adata.obsm where proportions are stored
        dominant_type_key: Key in adata.obs for dominant cell type (if exists)
    """

    proportions: pd.DataFrame
    method: str
    cell_types: list[str]
    proportions_key: str
    dominant_type_key: Optional[str] = None


class CellCommunicationData(NamedTuple):
    """Unified representation of cell communication analysis results.

    All visualization data comes from CCCStorage (single source of truth).
    Visualization functions should only read from this object, never from adata.uns directly.

    Attributes:
        results: Main results DataFrame (format varies by method)
        method: Analysis method ("liana", "cellphonedb", "fastccc", "cellchat_r")
        analysis_type: Type of analysis ("cluster" or "spatial")
        lr_pairs: List of ligand-receptor pair names (standardized: LIGAND^RECEPTOR)
        top_lr_pairs: Top LR pairs ranked by analysis (pre-computed at analysis time)
        pvalues: P-values DataFrame/array (method-specific format)
        spatial_scores: Spatial communication scores array (n_spots x n_pairs)
        spatial_pvals: P-values for spatial scores (LIANA spatial only)
        source_labels: List of source cell type labels
        target_labels: List of target cell type labels
        method_data: Method-specific additional data (e.g., deconvoluted for CellPhoneDB)
    """

    results: pd.DataFrame
    method: str
    analysis_type: str  # "cluster" or "spatial"
    lr_pairs: Sequence[str]
    top_lr_pairs: Sequence[str] = ()
    pvalues: Optional[pd.DataFrame] = None
    spatial_scores: Optional[np.ndarray] = None
    spatial_pvals: Optional[np.ndarray] = None
    source_labels: Optional[list[str]] = None
    target_labels: Optional[list[str]] = None
    method_data: Optional[dict[str, Any]] = None


# =============================================================================
# Feature Validation and Preparation
# =============================================================================


async def get_validated_features(
    adata: ad.AnnData,
    params: VisualizationParameters,
    context: Optional["ToolContext"] = None,
    max_features: Optional[int] = None,
    genes_only: bool = False,
    features: Optional[list[str]] = None,
) -> list[str]:
    """Validate and return features for visualization.

    Args:
        adata: AnnData object
        params: Visualization parameters containing feature specification
        context: Optional tool context for logging
        max_features: Maximum number of features to return (truncates if exceeded)
        genes_only: If True, only validate against var_names (genes).
                   If False, also check obs columns.
        features: Pre-resolved feature list. When provided, this is used
                 instead of reading from ``params.feature``, so callers
                 that have already applied defaults (e.g. cluster key
                 fallback) can pass them through without losing context.

    Returns:
        List of validated feature names
    """
    if features is None:
        if params.feature is None:
            features = []
        elif isinstance(params.feature, list):
            features = params.feature
        else:
            features = [params.feature]

    validated: list[str] = []

    for feat in features:
        if feat in adata.var_names or (not genes_only and feat in adata.obs.columns):
            validated.append(feat)
        else:
            where = "var_names" if genes_only else "genes or obs"
            if context:
                await context.warning(f"Feature '{feat}' not found in {where}")

    # Truncate if max_features specified
    if max_features is not None and len(validated) > max_features:
        if context:
            await context.warning(
                f"Too many features ({len(validated)}), limiting to {max_features}"
            )
        validated = validated[:max_features]

    return validated


def validate_and_prepare_feature(
    adata: ad.AnnData,
    feature: str,
    context: Optional["ToolContext"] = None,
) -> tuple[np.ndarray, str, bool]:
    """Validate a single feature and prepare its data for visualization.

    Args:
        adata: AnnData object
        feature: Feature name to validate
        context: Optional tool context for logging

    Returns:
        Tuple of (data array, display name, is_categorical)
    """
    # Gene expression - use unified utility
    if feature in adata.var_names:
        data = get_gene_expression(adata, feature)
        return data, feature, False

    # Observation column
    if feature in adata.obs.columns:
        data = adata.obs[feature]
        is_cat = is_categorical_or_string(data)
        return np.asarray(data), feature, is_cat

    raise DataNotFoundError(f"Feature '{feature}' not found in data")


# =============================================================================
# Colormap Utilities
# =============================================================================

# Categorical colormaps by size threshold
_CATEGORICAL_CMAPS = {
    10: "tab10",
    20: "tab20",
}

_QUALITATIVE_CMAPS = frozenset(
    {
        "tab10",
        "tab20",
        "tab20b",
        "tab20c",
        "Set1",
        "Set2",
        "Set3",
        "Paired",
        "Accent",
        "Dark2",
        "Pastel1",
        "Pastel2",
        "husl",
    }
)


def get_categorical_cmap(n_categories: int, user_cmap: Optional[str] = None) -> str:
    """Select the best categorical colormap based on number of categories.

    This centralizes the categorical colormap selection logic that was
    previously scattered across visualization modules.

    Args:
        n_categories: Number of distinct categories to color
        user_cmap: User-specified colormap (takes precedence if provided
                  and is a known categorical palette)

    Returns:
        Colormap name suitable for categorical data

    Examples:
        >>> get_categorical_cmap(5)   # Returns "tab10"
        >>> get_categorical_cmap(15)  # Returns "tab20"
        >>> get_categorical_cmap(8, user_cmap="Set2")  # Returns "Set2"
    """
    # A user override is honored only when it preserves categorical semantics.
    if user_cmap and user_cmap in _QUALITATIVE_CMAPS:
        return user_cmap

    # Auto-select based on category count
    for threshold, cmap in sorted(_CATEGORICAL_CMAPS.items()):
        if n_categories <= threshold:
            return cmap

    # Fixed-size Matplotlib palettes repeat beyond 20 colors. HUSL can produce
    # any requested number of distinct hues, which is a safer large-cardinality
    # fallback even though very large legends remain inherently hard to read.
    return "husl"


def get_category_colors(
    n_categories: int,
    cmap_name: Optional[str] = None,
) -> list[Any]:
    """Get a list of colors for categorical data.

    This is the primary function for obtaining colors for categorical
    visualizations. It handles colormap selection and color extraction.

    Args:
        n_categories: Number of categories to color
        cmap_name: Requested qualitative palette. Sequential and diverging
            colormaps are ignored because they imply an ordering that
            categorical values do not have.

    Returns:
        List of colors (can be used with matplotlib scatter, legend, etc.)

    Examples:
        >>> colors = get_category_colors(5)  # 5 distinct colors
        >>> colors = get_category_colors(15, "tab20")  # 15 colors from tab20
    """
    cmap_name = get_categorical_cmap(n_categories, cmap_name)

    if cmap_name == "tab20":
        # Put the ten distinct base hues before their lighter companions. This
        # preserves tab10 assignments and avoids adjacent same-hue pairs.
        palette = sns.color_palette("tab20", n_colors=20)
        palette = palette[::2] + palette[1::2]
        return palette[:n_categories]

    if cmap_name == "husl":
        # HUSL walks the hue wheel in order, so consecutive categories land on
        # neighbouring hues — with 20+ categories those are barely
        # distinguishable side by side in a legend. Interleaving the two halves
        # puts roughly opposite hues next to each other, for the same reason
        # tab20 is reordered above.
        palette = sns.color_palette("husl", n_colors=n_categories)
        half = (n_categories + 1) // 2
        interleaved = []
        for i in range(half):
            interleaved.append(palette[i])
            if i + half < n_categories:
                interleaved.append(palette[i + half])
        return interleaved

    if cmap_name in _QUALITATIVE_CMAPS:
        return sns.color_palette(cmap_name, n_colors=n_categories)

    raise ValueError(f"Unsupported categorical palette: {cmap_name}")


def get_colormap(name: str, n_colors: Optional[int] = None) -> Any:
    """Get a matplotlib colormap by name.

    For categorical data, prefer using get_category_colors() instead.
    This function is for backward compatibility and continuous colormaps.

    Args:
        name: Colormap name (supports matplotlib and seaborn palettes)
        n_colors: Number of discrete colors (for categorical data)

    Returns:
        If n_colors is specified: List of colors (always indexable)
        Otherwise: Colormap object (for continuous data)
    """
    # For categorical with n_colors, delegate to specialized function
    if n_colors:
        return get_category_colors(n_colors, name)

    # Check if it's a seaborn palette (return as palette for consistency)
    if name in ["tab10", "tab20", "Set1", "Set2", "Set3", "Paired", "husl"]:
        return sns.color_palette(name)

    # For matplotlib colormaps, return the colormap object
    return plt.get_cmap(name)


def get_diverging_colormap() -> str:
    """Get an appropriate diverging colormap for symmetric data."""
    return "RdBu_r"


# =============================================================================
# Spatial Plot Utilities
# =============================================================================


def auto_spot_size(
    adata: ad.AnnData,
    user_spot_size: Optional[float] = None,
    basis: str = "spatial",
) -> float:
    """Calculate optimal spot size for visualization.

    Follows scanpy/squidpy conventions with a priority-based approach:
    1. User-specified value takes highest priority
    2. For spatial data with metadata: use spot_diameter_fullres * scale_factor
    3. Fallback: adaptive formula 120000 / n_cells (clamped to 5-200)

    Args:
        adata: AnnData object
        user_spot_size: User-specified spot size (takes priority if provided)
        basis: Embedding basis ("spatial", "umap", etc.)

    Returns:
        Calculated spot size for matplotlib scatter's s parameter

    Examples:
        >>> auto_spot_size(adata)  # Auto-calculate
        44.3
        >>> auto_spot_size(adata, user_spot_size=100)  # User override
        100.0
        >>> auto_spot_size(adata, basis="umap")  # UMAP uses formula only
        41.0
    """
    # Priority 1: User-specified value
    if user_spot_size is not None:
        return user_spot_size

    # Priority 2: For spatial basis, try to get from metadata
    if basis == "spatial" and "spatial" in adata.uns:
        spatial_data = adata.uns["spatial"]
        if spatial_data and isinstance(spatial_data, dict):
            # Collect calculated sizes from all library_ids, use median
            # to avoid bias from a single slice in multi-sample data
            calculated_sizes: list[float] = []
            for lib_data in spatial_data.values():
                if isinstance(lib_data, dict) and "scalefactors" in lib_data:
                    scalefactors = lib_data["scalefactors"]
                    spot_diameter = scalefactors.get("spot_diameter_fullres")
                    if spot_diameter and spot_diameter > 0:
                        scale_factor = scalefactors.get(
                            "tissue_hires_scalef",
                            scalefactors.get("tissue_lowres_scalef", 1.0),
                        )
                        size = (spot_diameter * scale_factor * 0.5) ** 2
                        calculated_sizes.append(max(size, 5.0))

            if calculated_sizes:
                return float(np.median(calculated_sizes))

    # Priority 3: Adaptive formula based on cell count
    n_cells = adata.n_obs
    adaptive_size = 120000 / n_cells

    # Clamp to reasonable range [5, 200]
    return max(min(adaptive_size, 200.0), 5.0)


def draw_tissue_image(
    adata: ad.AnnData,
    ax: plt.Axes,
    params: VisualizationParameters,
    spatial_key: str = "spatial",
) -> bool:
    """Draw the tissue image under spatial coordinates when one is available.

    The image is drawn only when ``params.show_tissue_image`` is set, the
    coordinates are the raw ``obsm['spatial']`` pixels the image was registered
    to, and ``adata.uns['spatial']`` holds exactly one library. Pooled or
    multi-library objects have no single image that all spots sit on, so they
    keep the plain coordinate view. Spots are full-resolution pixels; the image
    is placed with the matching ``tissue_<hires|lowres>_scalef`` so both share
    one coordinate frame.

    Returns:
        True when an image was drawn.
    """
    if not params.show_tissue_image or spatial_key != "spatial":
        return False
    spatial = adata.uns.get("spatial")
    if not isinstance(spatial, dict) or len(spatial) != 1:
        return False
    library = next(iter(spatial.values()))
    if not isinstance(library, dict):
        return False
    images = library.get("images")
    scalefactors = library.get("scalefactors") or {}
    if not isinstance(images, dict):
        return False

    for img_key in ("hires", "lowres"):
        image = images.get(img_key)
        scale = scalefactors.get(f"tissue_{img_key}_scalef")
        if image is None or not scale or scale <= 0:
            continue
        image = np.asarray(image)
        height, width = image.shape[:2]
        ax.imshow(
            image,
            extent=(0, width / scale, height / scale, 0),
            alpha=params.alpha_img,
            zorder=0,
        )
        return True
    return False


def plot_spatial_feature(
    adata: ad.AnnData,
    ax: plt.Axes,
    feature: Optional[str] = None,
    values: Optional[np.ndarray] = None,
    params: Optional[VisualizationParameters] = None,
    spatial_key: Optional[str] = None,
    show_colorbar: bool = True,
    title: Optional[str] = None,
) -> Optional[plt.cm.ScalarMappable]:
    """Plot a feature on spatial coordinates.

    Args:
        adata: AnnData object with spatial coordinates
        ax: Matplotlib axes to plot on
        feature: Feature name (gene or obs column)
        values: Pre-computed values to plot (overrides feature)
        params: Visualization parameters
        spatial_key: Key for spatial coordinates in obsm
        show_colorbar: Whether to add a colorbar
        title: Plot title

    Returns:
        ScalarMappable for colorbar creation, or None for categorical data
    """
    if params is None:
        params = VisualizationParameters()

    # Auto-detect spatial key if not specified (supports X_spatial, etc.)
    if spatial_key is None:
        from ...utils.adata_utils import get_spatial_key

        spatial_key = get_spatial_key(adata) or "spatial"

    # Calculate spot size (auto or user-specified)
    spot_size = auto_spot_size(adata, params.spot_size, basis=spatial_key)

    # Get spatial coordinates
    coords = require_spatial_coords(adata, spatial_key=spatial_key)

    # Get values to plot
    if values is not None:
        plot_values = values
        is_categorical = is_categorical_or_string(values)
    elif feature is not None:
        if feature in adata.var_names:
            # Use unified utility for gene expression extraction
            plot_values = get_gene_expression(adata, feature)
            is_categorical = False
        elif feature in adata.obs.columns:
            col = adata.obs[feature]
            plot_values = col.values
            # Treat both Categorical and object/string dtypes as categorical
            is_categorical = is_categorical_or_string(col)
        else:
            raise DataNotFoundError(f"Feature '{feature}' not found")
    else:
        raise ParameterError("Either feature or values must be provided")

    draw_tissue_image(adata, ax, params, spatial_key=spatial_key)

    # Handle categorical data
    if is_categorical:
        cat_series = pd.Categorical(plot_values)
        categories = cat_series.categories
        n_cats = len(categories)
        colors = get_category_colors(max(n_cats, 1), params.colormap)

        # Missing values (code -1) take the extra grey entry after the
        # category colors. Indexing one RGBA table by the category codes
        # replaces a per-point Python lookup.
        na_idx = n_cats  # sentinel beyond valid range
        color_indices = np.where(cat_series.codes >= 0, cat_series.codes, na_idx)
        na_color = (0.8, 0.8, 0.8, 0.3)
        color_table = to_rgba_array(list(colors[:n_cats]) + [na_color])

        scatter = ax.scatter(
            coords[:, 0],
            coords[:, 1],
            c=color_table[color_indices],
            s=spot_size,
            alpha=params.alpha,
        )

        # Add legend for categorical
        if params.show_legend:
            handles = [
                plt.Line2D(
                    [0],
                    [0],
                    marker="o",
                    color="w",
                    markerfacecolor=colors[i],
                    markersize=8,
                )
                for i in range(n_cats)
            ]
            ax.legend(
                handles,
                categories,
                loc="center left",
                bbox_to_anchor=(1, 0.5),
                fontsize=8,
            )
        mappable = None
    else:
        # Continuous data
        cmap = get_colormap(params.colormap)
        scatter = ax.scatter(
            coords[:, 0],
            coords[:, 1],
            c=plot_values,
            cmap=cmap,
            s=spot_size,
            alpha=params.alpha,
            vmin=params.vmin,
            vmax=params.vmax,
        )
        mappable = scatter

    ax.set_aspect("equal")
    ax.set_xlabel("")
    ax.set_ylabel("")
    # Spatial coordinates are image pixels, whose origin is top-left. This
    # function always draws them, so the flip belongs here — leaving it to each
    # caller is how enrichment, CNV and cell-communication maps ended up
    # mirrored against every other view. invert_yaxis() toggles, so express the
    # intended state instead: drawing twice on one axis must not flip it back.
    if not ax.yaxis_inverted():
        ax.invert_yaxis()

    if not params.show_axes:
        ax.axis("off")

    if title:
        ax.set_title(title, fontsize=12)

    return mappable


# =============================================================================
# Data Inference Utilities
# =============================================================================


def get_categorical_columns(
    adata: ad.AnnData,
    limit: Optional[int] = None,
) -> list[str]:
    """Get categorical column names from adata.obs.

    Args:
        adata: AnnData object
        limit: Maximum number of columns to return (None for all)

    Returns:
        List of categorical column names
    """
    categorical_cols = [
        col for col in adata.obs.columns if is_categorical_or_string(adata.obs[col])
    ]
    if limit is not None:
        return categorical_cols[:limit]
    return categorical_cols


def infer_basis(
    adata: ad.AnnData,
    preferred: Optional[str] = None,
    priority: Optional[list[str]] = None,
) -> Optional[str]:
    """Infer the best embedding basis from available options.

    Args:
        adata: AnnData object
        preferred: User-specified preferred basis (returned if valid)
        priority: Priority order for basis selection.
                  Default: ["spatial", "umap", "pca"]

    Returns:
        Best available basis name (without X_ prefix), or None if none found

    Examples:
        >>> infer_basis(adata)  # Auto-detect: spatial > umap > pca
        'umap'
        >>> infer_basis(adata, preferred='tsne')  # Use if valid
        'tsne'
        >>> infer_basis(adata, priority=['umap', 'spatial'])  # Custom order
        'umap'
    """
    if priority is None:
        priority = ["spatial", "umap", "pca"]

    # Check preferred basis first
    if preferred:
        key = preferred if preferred == "spatial" else f"X_{preferred}"
        if key in adata.obsm:
            return preferred

    # Check priority list
    for basis in priority:
        key = basis if basis == "spatial" else f"X_{basis}"
        if key in adata.obsm:
            return basis

    # Fallback: return first available X_* key
    for key in adata.obsm:
        if key.startswith("X_"):
            return key[2:]  # Strip X_ prefix

    return None
