"""
Spatial ligand-receptor interaction visualization (plot_type='interaction').

Multi-gene, ligand-receptor pair and gene-correlation panels are drawn by
feature.py and expression.py.
"""

from typing import TYPE_CHECKING, Optional

import matplotlib.pyplot as plt
import numpy as np

from ...models.data import VisualizationParameters
from ...utils.adata_utils import get_gene_expression, require_spatial_coords
from ...utils.exceptions import ParameterError, ProcessingError
from .core import create_figure

if TYPE_CHECKING:
    import anndata as ad

    from ...spatial_mcp_adapter import ToolContext


# =============================================================================
# Spatial Interaction Visualization
# =============================================================================


def _nearest_lr_links(
    coords: np.ndarray,
    ligand_idx: np.ndarray,
    receptor_idx: np.ndarray,
    max_links: int,
) -> list[tuple[int, int]]:
    """Pair each ligand cell with its nearest other receptor cell.

    Returns the ``max_links`` shortest (ligand, receptor) index pairs into
    ``coords``. A cell expressing both genes is not linked to itself.
    """
    from scipy.spatial import cKDTree

    if len(ligand_idx) == 0 or len(receptor_idx) == 0:
        return []
    k = min(2, len(receptor_idx))
    distances, positions = cKDTree(coords[receptor_idx]).query(coords[ligand_idx], k=k)
    distances = np.asarray(distances).reshape(len(ligand_idx), k)
    partners = receptor_idx[np.asarray(positions).reshape(len(ligand_idx), k)]
    # Skip the self match a dual-expressing cell finds first.
    use_second = partners[:, 0] == ligand_idx
    if k == 1:
        valid = ~use_second
        chosen = partners[:, 0]
        chosen_distance = distances[:, 0]
    else:
        valid = np.ones(len(ligand_idx), dtype=bool)
        chosen = np.where(use_second, partners[:, 1], partners[:, 0])
        chosen_distance = np.where(use_second, distances[:, 1], distances[:, 0])
        valid &= chosen != ligand_idx
    order = np.argsort(chosen_distance[valid], kind="stable")[:max_links]
    return list(zip(ligand_idx[valid][order].tolist(), chosen[valid][order].tolist()))


async def create_spatial_interaction_visualization(
    adata: "ad.AnnData",
    params: VisualizationParameters,
    context: Optional["ToolContext"] = None,
) -> plt.Figure:
    """Create spatial visualization showing ligand-receptor interactions.

    Args:
        adata: AnnData object
        params: Visualization parameters
        context: MCP context for logging

    Returns:
        matplotlib Figure with spatial interaction visualization
    """
    if context:
        await context.info("Creating spatial interaction plot")

    try:
        # Get spatial coordinates
        spatial_coords = require_spatial_coords(adata)

        # Validate lr_pairs
        if not params.lr_pairs or len(params.lr_pairs) == 0:
            raise ParameterError(
                "No ligand-receptor pairs provided for spatial interaction visualization"
            )

        # Create figure
        fig, ax = create_figure(
            figsize=(
                (params.figure_size[0], params.figure_size[1])
                if params.figure_size
                else (12, 10)
            )
        )

        # Plot all cells as background
        ax.scatter(
            spatial_coords[:, 0],
            spatial_coords[:, 1],
            c="lightgray",
            s=10,
            alpha=0.5,
            label="All cells",
        )

        # Color mapping for different LR pairs
        colors = plt.get_cmap("Set3")(np.linspace(0, 1, len(params.lr_pairs)))

        interaction_count = 0
        for i, (ligand, receptor) in enumerate(params.lr_pairs):
            color = colors[i]

            # Check if genes exist
            if ligand in adata.var_names and receptor in adata.var_names:
                # Get expression using unified utility
                ligand_expr = get_gene_expression(adata, ligand)
                receptor_expr = get_gene_expression(adata, receptor)

                # Define expression threshold
                ligand_threshold = (
                    np.median(ligand_expr[ligand_expr > 0])
                    if np.any(ligand_expr > 0)
                    else 0
                )
                receptor_threshold = (
                    np.median(receptor_expr[receptor_expr > 0])
                    if np.any(receptor_expr > 0)
                    else 0
                )

                # Find expressing cells
                ligand_cells = ligand_expr > ligand_threshold
                receptor_cells = receptor_expr > receptor_threshold

                if np.any(ligand_cells) and np.any(receptor_cells):
                    # Plot ligand-expressing cells
                    ligand_coords = spatial_coords[ligand_cells]
                    ax.scatter(
                        ligand_coords[:, 0],
                        ligand_coords[:, 1],
                        c=[color],
                        s=50,
                        alpha=0.7,
                        marker="o",
                        label=f"{ligand}+ (Ligand)",
                    )

                    # Plot receptor-expressing cells
                    receptor_coords = spatial_coords[receptor_cells]
                    ax.scatter(
                        receptor_coords[:, 0],
                        receptor_coords[:, 1],
                        c=[color],
                        s=50,
                        alpha=0.7,
                        marker="^",
                        label=f"{receptor}+ (Receptor)",
                    )

                    # Draw connections: each ligand cell to its nearest other
                    # receptor cell, keeping the 50 shortest links. A KD-tree
                    # keeps this O(n log n); the full ligand x receptor
                    # distance matrix grows with the product of the two.
                    for li, ri in _nearest_lr_links(
                        spatial_coords,
                        np.flatnonzero(ligand_cells),
                        np.flatnonzero(receptor_cells),
                        max_links=50,
                    ):
                        ax.plot(
                            [spatial_coords[li, 0], spatial_coords[ri, 0]],
                            [spatial_coords[li, 1], spatial_coords[ri, 1]],
                            color=color,
                            alpha=0.3,
                            linewidth=0.5,
                        )
                        interaction_count += 1

            elif context:
                await context.warning(
                    f"Genes {ligand} or {receptor} not found in expression data"
                )

        ax.set_xlabel("Spatial X")
        ax.set_ylabel("Spatial Y")
        ax.set_title(
            "Spatial Ligand-Receptor Co-expression (Exploratory)\n"
            f"({interaction_count} proximity connections shown)",
            fontsize=14,
            fontweight="bold",
        )
        ax.set_aspect("equal")
        # Image-pixel coordinates grow downward, as in every other spatial view.
        if not ax.yaxis_inverted():
            ax.invert_yaxis()

        # Add method note so users don't interpret proximity lines as
        # statistically validated interactions
        ax.text(
            0.01,
            0.01,
            "Lines = spatial proximity, not statistical significance.\n"
            "Use cell communication analysis for formal testing.",
            transform=ax.transAxes,
            fontsize=7,
            verticalalignment="bottom",
            fontstyle="italic",
            alpha=0.6,
        )
        ax.legend(bbox_to_anchor=(1.05, 1), loc="upper left")

        plt.tight_layout()
        return fig

    except ValueError:
        raise
    except Exception as e:
        raise ProcessingError(
            f"Spatial ligand-receptor interaction visualization failed: {e}\n\n"
            f"Check gene names exist and spatial coordinates are available."
        ) from e
