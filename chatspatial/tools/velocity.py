"""
RNA velocity analysis for spatial transcriptomics.

This module computes RNA velocity to infer the direction of cellular state changes
by analyzing the balance of spliced and unspliced mRNA counts.

Key functionality:
- `analyze_rna_velocity`: Main MCP entry point for velocity analysis
- Supports scVelo (standard) and VELOVI (deep learning) methods
"""

from typing import TYPE_CHECKING, Any, Optional

import numpy as np
import pandas as pd
from scipy import sparse

if TYPE_CHECKING:
    import anndata as ad

    from ..spatial_mcp_adapter import ToolContext

from ..models.analysis import RNAVelocityResult
from ..models.data import RNAVelocityParameters
from ..utils.adata_utils import (
    get_raw_data_source,
    store_analysis_metadata,
    store_velovi_essential_data,
    validate_adata,
)
from ..utils.compute import ensure_highly_variable_genes
from ..utils.dependency_manager import require, require_module
from ..utils.device_utils import get_accelerator
from ..utils.exceptions import (
    ChatSpatialError,
    DataCompatibilityError,
    DataError,
    DataNotFoundError,
    ParameterError,
    ProcessingError,
)
from ..utils.mcp_utils import suppress_output
from ..utils.results_export import export_analysis_result
from .model_seeds import SCVI_RANDOM_SEED, scvi_seed

# Preprocessing settings that only act when scVelo has to compute moments.
_VELOCITY_PREPROCESSING_FIELDS = frozenset(
    {"min_shared_counts", "n_top_genes", "n_pcs", "n_neighbors"}
)


def _build_velocity_key(params: "RNAVelocityParameters") -> str:
    """Build a parametric analysis key for RNA velocity results.

    Encodes method + mode so that different scvelo modes (stochastic,
    dynamical) or scvelo vs velovi coexist in metadata/export/cache.
    """
    if params.method == "scvelo":
        return f"velocity_scvelo_{params.scvelo_mode}"
    return f"velocity_{params.method}"


def _velocity_parameters_for_metadata(
    params: "RNAVelocityParameters",
) -> dict[str, Any]:
    """Return exactly the parameters that affect the selected velocity method."""
    metadata: dict[str, Any] = {
        "n_top_genes": params.n_top_genes,
        "n_pcs": params.n_pcs,
        "n_neighbors": params.n_neighbors,
        "min_shared_counts": params.min_shared_counts,
    }
    if params.method == "scvelo":
        metadata["mode"] = params.scvelo_mode
    else:
        metadata.update(
            {
                "n_epochs": params.velovi_n_epochs,
                "n_hidden": params.velovi_n_hidden,
                "n_latent": params.velovi_n_latent,
                "n_layers": params.velovi_n_layers,
                "dropout_rate": params.velovi_dropout_rate,
                "learning_rate": params.velovi_learning_rate,
                "use_gpu": params.velovi_use_gpu,
                "random_seed": SCVI_RANDOM_SEED,
            }
        )
    return metadata


def _copy_matrix_data(data: Any) -> Any:
    """Return an independent copy of dense/sparse matrix-like data."""
    if hasattr(data, "copy"):
        return data.copy()
    return np.array(data, copy=True)


# scVelo outputs copied back to the managed dataset. Everything else scVelo
# touches (X, var subset, neighbors, PCA, normalized spliced/unspliced) stays
# on the working copy.
_VELOCITY_RESULT_LAYERS = (
    "velocity",
    "variance_velocity",
    "velocity_u",
    "Ms",
    "Mu",
    "fit_t",
    "fit_tau",
    "fit_tau_",
)
_VELOCITY_RESULT_UNS = (
    "velocity_graph",
    "velocity_graph_neg",
    "velocity_params",
    "recover_dynamics",
)
# Per-gene scVelo outputs are stored compactly, over the genes that carry
# moments only: obsm['scvelo_<layer>'] is n_obs x n_moment_genes, its
# columns are uns['scvelo_moment_genes'], and var['velocity_moment_genes']
# marks the same genes. scvelo_moment_view() turns them back into layers.
# (obsm 'velocity_<basis>' is scVelo's embedding-velocity namespace, hence the
# scvelo_ prefix.)
SCVELO_OBSM_PREFIX = "scvelo_"
SCVELO_MOMENT_GENE_NAMES_KEY = "scvelo_moment_genes"
VELOCITY_MOMENT_GENES_KEY = "velocity_moment_genes"
# The neighbour graph scVelo averaged moments over, kept apart from the
# dataset's own graph so CellRank can reuse it without replacing that graph.
VELOCITY_NEIGHBORS_KEY = "velocity_neighbors"
VELOCITY_CONNECTIVITIES_KEY = "velocity_connectivities"
VELOCITY_DISTANCES_KEY = "velocity_distances"


def has_compact_scvelo_results(adata: "ad.AnnData") -> bool:
    """Whether ``adata`` holds compactly stored scVelo moments."""
    return (
        SCVELO_MOMENT_GENE_NAMES_KEY in adata.uns
        and f"{SCVELO_OBSM_PREFIX}Ms" in adata.obsm
        and f"{SCVELO_OBSM_PREFIX}Mu" in adata.obsm
    )


def has_scvelo_moments(adata: "ad.AnnData") -> bool:
    """Ms/Mu moments are available, as layers or compactly stored."""
    return ("Ms" in adata.layers and "Mu" in adata.layers) or (
        has_compact_scvelo_results(adata)
    )


def scvelo_moment_view(adata: "ad.AnnData") -> "ad.AnnData":
    """The moment genes as an AnnData with scVelo's layers attached.

    scVelo plots and CellRank's VelocityKernel read velocity, Ms and Mu as
    layers. They are rebuilt here from the compact obsm arrays on a new object
    restricted to the moment genes; obs, var and uns are its own, embeddings,
    graphs and the velocity graph are shared. Returns ``adata`` itself when
    nothing is stored compactly.
    """
    import anndata as ad

    if not has_compact_scvelo_results(adata):
        return adata
    genes = pd.Index(list(map(str, adata.uns[SCVELO_MOMENT_GENE_NAMES_KEY])))
    positions = adata.var_names.get_indexer(genes)
    if np.any(positions < 0):
        raise DataCompatibilityError(
            "Stored scVelo moment genes are no longer in the dataset; re-run "
            "analyze_velocity_data."
        )
    layers = {}
    for key in ("spliced", "unspliced"):
        if key in adata.layers:
            layers[key] = adata.layers[key][:, positions]
    for key in _VELOCITY_RESULT_LAYERS:
        stored = adata.obsm.get(f"{SCVELO_OBSM_PREFIX}{key}")
        if stored is not None:
            layers[key] = np.asarray(stored)
    view = ad.AnnData(
        X=adata.X[:, positions] if adata.X is not None else None,
        obs=adata.obs.copy(),
        var=adata.var.iloc[positions].copy(),
        uns=dict(adata.uns),
        obsm={
            key: value
            for key, value in adata.obsm.items()
            if not key.startswith(SCVELO_OBSM_PREFIX)
        },
        obsp=dict(adata.obsp),
        layers=layers,
    )
    return view


def _velocity_workspace(adata: "ad.AnnData") -> "ad.AnnData":
    """Working copy that scVelo may filter, normalize and re-graph freely.

    It owns obs, var and uns, and its own spliced/unspliced when moments must
    be computed (scVelo normalizes them in place; X is replaced by a copy of
    the counts before normalizing). Every other matrix is shared.
    When ``adata`` holds moments from an earlier run, the workspace is the
    moment-gene view with that run's neighbour graph, exactly the state the
    earlier run left scVelo in.
    """
    from ..utils.adata_utils import shallow_copy_adata

    if has_compact_scvelo_results(adata):
        work = scvelo_moment_view(adata)
        neighbors = adata.uns.get(VELOCITY_NEIGHBORS_KEY)
        if (
            isinstance(neighbors, dict)
            and VELOCITY_CONNECTIVITIES_KEY in adata.obsp
            and VELOCITY_DISTANCES_KEY in adata.obsp
        ):
            work.obsp["connectivities"] = adata.obsp[VELOCITY_CONNECTIVITIES_KEY]
            work.obsp["distances"] = adata.obsp[VELOCITY_DISTANCES_KEY]
            work.uns["neighbors"] = {
                **neighbors,
                "connectivities_key": "connectivities",
                "distances_key": "distances",
            }
        return work

    work = shallow_copy_adata(adata)
    for key in adata.obsp:
        work.obsp[key] = adata.obsp[key]
    if not ("Ms" in adata.layers and "Mu" in adata.layers):
        # Preprocessing will normalize these in place.
        for key in ("spliced", "unspliced"):
            work.layers[key] = _copy_matrix_data(adata.layers[key])
    return work


def _transfer_velocity_results(
    target: "ad.AnnData", work: "ad.AnnData", *, moments_recomputed: bool
) -> None:
    """Copy scVelo's outputs from the workspace onto the managed dataset.

    Per-gene matrices are stored compactly over the workspace genes (see
    SCVELO_OBSM_PREFIX), so no value is invented for genes scVelo filtered
    out and no n_obs x n_vars array is allocated. var columns are reindexed
    to the dataset's genes, with velocity gene flags False outside the
    workspace.
    """
    from ..utils.adata_utils import to_dense

    positions = target.var_names.get_indexer(work.var_names)
    if np.any(positions < 0):
        raise ProcessingError("scVelo returned genes that are not in the dataset.")

    for key in _VELOCITY_RESULT_LAYERS:
        target.obsm.pop(f"{SCVELO_OBSM_PREFIX}{key}", None)
        if key in work.layers:
            target.obsm[f"{SCVELO_OBSM_PREFIX}{key}"] = to_dense(work.layers[key])
    target.uns[SCVELO_MOMENT_GENE_NAMES_KEY] = list(map(str, work.var_names))

    for column in work.var.columns:
        if not (column.startswith("velocity") or column.startswith("fit_")):
            continue
        if column == VELOCITY_MOMENT_GENES_KEY:
            continue
        series = work.var[column].reindex(target.var_names)
        if pd.api.types.is_bool_dtype(work.var[column].dtype):
            series = series.fillna(False).astype(bool)
        target.var[column] = series
    target.var[VELOCITY_MOMENT_GENES_KEY] = target.var_names.isin(work.var_names)

    for key in _VELOCITY_RESULT_UNS:
        if key in work.uns:
            target.uns[key] = work.uns[key]
    for key in work.obsp:
        if key.startswith("velocity_graph"):
            target.obsp[key] = work.obsp[key]
    for column in work.obs.columns:
        if column.startswith("velocity") or column == "latent_time":
            target.obs[column] = work.obs[column].to_numpy()

    if moments_recomputed and "neighbors" in work.uns:
        target.obsp[VELOCITY_CONNECTIVITIES_KEY] = work.obsp["connectivities"]
        target.obsp[VELOCITY_DISTANCES_KEY] = work.obsp["distances"]
        target.uns[VELOCITY_NEIGHBORS_KEY] = {
            **work.uns["neighbors"],
            "connectivities_key": VELOCITY_CONNECTIVITIES_KEY,
            "distances_key": VELOCITY_DISTANCES_KEY,
        }


def _filter_and_normalize_for_velocity(
    adata: "ad.AnnData",
    *,
    min_shared_counts: int,
    n_top_genes: int,
    scv: Any,
) -> None:
    """Filter, normalize and reduce a dataset to velocity-ready genes.

    scVelo's own ``filter_and_normalize`` wrapper is not stable across
    releases: since 0.3 it forwards unrecognized keywords to
    ``normalize_per_cell`` -- so ``n_top_genes`` raises a TypeError -- and it no
    longer selects variable genes or log-transforms at all. Spelling the four
    steps out keeps one behaviour across supported scVelo versions and reuses
    the package-wide variable gene selection, degenerate-input fallback
    included.
    """
    import scanpy as sc

    scv.pp.filter_genes(adata, min_shared_counts=min_shared_counts)
    # enforce=True normalizes even when an earlier preprocessing step already
    # left the matrix looking normalized.
    scv.pp.normalize_per_cell(adata, enforce=True)
    sc.pp.log1p(adata)
    ensure_highly_variable_genes(adata, min(n_top_genes, adata.n_vars), subset=True)
    # A PCA carried in from earlier analysis describes another gene set and
    # normalization. Scanpy's neighbor search would reuse it, so n_pcs would
    # only slice it, and fail outright when it holds fewer components.
    adata.obsm.pop("X_pca", None)
    adata.uns.pop("pca", None)
    adata.varm.pop("PCs", None)


def _use_counts_as_velocity_x(adata: "ad.AnnData") -> str:
    """Put counts in ``X`` before scVelo normalizes it.

    ``_filter_and_normalize_for_velocity`` divides ``X`` by its per-cell total
    and log-transforms it, and the result chooses the velocity genes and,
    without a stored PCA, the neighbor graph the moments average over. That is
    the scVelo workflow for counts. After the default preprocessing ``X`` holds
    Pearson residuals, whose per-cell totals sit near zero or below it, so the
    division flips signs and ``log1p`` returns NaN; after
    ``normalization='log'`` it would log-transform a second time. The counts
    preserved by preprocessing (``layers['counts']``, aligned with the current
    genes) are what the workflow expects; the spliced counts, which scVelo
    itself treats as ``X``, stand in when no other counts exist.

    Returns:
        The name of the matrix placed in ``X``.
    """
    try:
        source = get_raw_data_source(
            adata, prefer_complete_genes=False, require_integer_counts=True
        )
    except DataError:
        source = None

    if source is not None:
        if source.source == "current":
            # Normalized in place next; never on a matrix shared with the
            # managed dataset.
            adata.X = _copy_matrix_data(adata.X)
            return "X"
        adata.X = _copy_matrix_data(source.X)
        return source.source

    adata.X = _copy_matrix_data(adata.layers["spliced"])
    return "spliced"


def _compute_velocity_moments(
    adata: "ad.AnnData",
    *,
    n_pcs: int,
    n_neighbors: int,
    scv: Any | None = None,
) -> None:
    """Compute an explicit Scanpy neighbor graph and scVelo moments."""
    import scanpy as sc

    if scv is None:
        scv = require("scvelo", feature="scVelo moment computation")

    sc.pp.neighbors(adata, n_pcs=n_pcs, n_neighbors=n_neighbors)
    # Passing None makes scVelo consume the graph above instead of invoking its
    # deprecated implicit neighbor calculation.
    scv.pp.moments(adata, n_pcs=None, n_neighbors=None)
    if "Ms" not in adata.layers or "Mu" not in adata.layers:
        raise ProcessingError("scVelo did not produce the required Ms and Mu moments.")


def _coerce_velovi_numeric_array(result: Any, output_name: str) -> np.ndarray:
    """Convert a VELOVI output to a finite real-valued float array."""
    raw_values = np.asarray(result)
    if np.iscomplexobj(raw_values):
        raise DataCompatibilityError(f"VELOVI {output_name} contains complex values.")
    try:
        values = np.asarray(raw_values, dtype=np.float32)
    except (TypeError, ValueError) as exc:
        raise DataCompatibilityError(f"VELOVI {output_name} must be numeric.") from exc
    if not np.isfinite(values).all():
        raise DataCompatibilityError(
            f"VELOVI {output_name} contains non-finite values."
        )
    return values


def _normalize_velovi_cell_gene_output(
    result: Any,
    adata: "ad.AnnData",
    output_name: str,
    *,
    require_nonnegative: bool = False,
) -> np.ndarray:
    """Validate a VELOVI cell-by-gene output and restore canonical axis order."""
    expected_cells = pd.Index(adata.obs_names.map(str), name="cell")
    expected_genes = pd.Index(adata.var_names.map(str), name="gene")
    if not expected_cells.is_unique:
        raise DataCompatibilityError(
            "VELOVI workspace contains duplicate observation IDs."
        )
    if not expected_genes.is_unique:
        raise DataCompatibilityError("VELOVI workspace contains duplicate gene IDs.")

    expected_shape = (adata.n_obs, adata.n_vars)
    if isinstance(result, pd.DataFrame):
        normalized = result.copy()
        normalized.index = normalized.index.map(str)
        normalized.columns = normalized.columns.map(str)
        if not normalized.index.is_unique:
            raise DataCompatibilityError(
                f"VELOVI {output_name} contains duplicate observation IDs."
            )
        if not normalized.columns.is_unique:
            raise DataCompatibilityError(
                f"VELOVI {output_name} contains duplicate gene IDs."
            )

        missing_cells = expected_cells.difference(normalized.index)
        unexpected_cells = normalized.index.difference(expected_cells)
        missing_genes = expected_genes.difference(normalized.columns)
        unexpected_genes = normalized.columns.difference(expected_genes)
        if any(
            len(labels)
            for labels in (
                missing_cells,
                unexpected_cells,
                missing_genes,
                unexpected_genes,
            )
        ):
            raise DataCompatibilityError(
                f"VELOVI {output_name} axes do not match the model workspace: "
                f"{len(missing_cells)} missing and {len(unexpected_cells)} "
                "unexpected observations; "
                f"{len(missing_genes)} missing and {len(unexpected_genes)} "
                "unexpected genes."
            )
        raw_values = normalized.reindex(
            index=expected_cells, columns=expected_genes
        ).to_numpy()
    else:
        raw_values = np.asarray(result)
        if raw_values.ndim != 2 or raw_values.shape != expected_shape:
            raise DataCompatibilityError(
                f"VELOVI {output_name} has shape {raw_values.shape}; "
                f"expected {expected_shape}."
            )

    values = _coerce_velovi_numeric_array(raw_values, output_name)
    if values.shape != expected_shape:
        raise DataCompatibilityError(
            f"VELOVI {output_name} has shape {values.shape}; expected {expected_shape}."
        )
    if require_nonnegative and np.any(values < 0):
        raise DataCompatibilityError(f"VELOVI {output_name} contains negative values.")
    return values


def _normalize_velovi_latent_representation(
    result: Any, adata: "ad.AnnData"
) -> np.ndarray:
    """Validate the positional cell-by-latent output from VELOVI."""
    values = _coerce_velovi_numeric_array(result, "latent representation")
    if values.ndim != 2 or values.shape[0] != adata.n_obs or values.shape[1] == 0:
        raise DataCompatibilityError(
            "VELOVI latent representation has shape "
            f"{values.shape}; expected ({adata.n_obs}, n_latent) with n_latent > 0."
        )
    return values


def _validate_velovi_workspace_axis(
    original: "ad.AnnData", prepared: "ad.AnnData"
) -> None:
    """Ensure preprocessing preserved the cell axis used by stored graph matrices."""
    original_cells = pd.Index(original.obs_names.map(str))
    prepared_cells = pd.Index(prepared.obs_names.map(str))
    if not original_cells.is_unique or not prepared_cells.is_unique:
        raise DataCompatibilityError(
            "VELOVI requires unique observation IDs before preprocessing."
        )
    if not prepared_cells.equals(original_cells):
        raise DataCompatibilityError(
            "VELOVI preprocessing changed the observation identities or order."
        )
    prepared_genes = pd.Index(prepared.var_names.map(str))
    if len(prepared_genes) == 0:
        raise DataCompatibilityError("VELOVI preprocessing retained no genes.")
    if not prepared_genes.is_unique:
        raise DataCompatibilityError(
            "VELOVI preprocessing produced duplicate gene IDs."
        )


def preprocess_for_velocity(
    adata: "ad.AnnData",
    min_shared_counts: int = 30,
    n_top_genes: int = 2000,
    n_pcs: int = 30,
    n_neighbors: int = 30,
    params: Optional[RNAVelocityParameters] = None,
    *,
    scv: Any | None = None,
) -> "ad.AnnData":
    """Prepare AnnData for RNA velocity analysis using scVelo pipeline.

    Performs the standard scVelo preprocessing workflow:
    1. Filtering genes based on minimum shared counts between spliced/unspliced layers
    2. Normalizing the data
    3. Selecting highly variable genes
    4. Computing first and second-order moments across nearest neighbors

    Args:
        adata: Annotated data matrix with 'spliced' and 'unspliced' layers.
        min_shared_counts: Minimum counts shared between spliced and unspliced layers.
        n_top_genes: Number of highly variable genes to use.
        n_pcs: Number of principal components to compute.
        n_neighbors: Number of nearest neighbors for moment computation.
        params: If provided, overrides the individual parameters.

    Returns:
        Preprocessed AnnData with velocity-ready layers and moments.
    """
    # If params object is provided, use its values
    if params is not None:
        min_shared_counts = params.min_shared_counts
        n_top_genes = params.n_top_genes
        n_pcs = params.n_pcs
        n_neighbors = params.n_neighbors

    # Validate velocity data
    try:
        validate_adata(adata, {}, check_velocity=True)
    except DataNotFoundError as e:
        raise DataError(f"Invalid velocity data: {e}") from e

    if scv is None:
        scv = require("scvelo", feature="scVelo preprocessing")

    _use_counts_as_velocity_x(adata)
    _filter_and_normalize_for_velocity(
        adata,
        min_shared_counts=min_shared_counts,
        n_top_genes=n_top_genes,
        scv=scv,
    )
    _compute_velocity_moments(
        adata,
        n_pcs=n_pcs,
        n_neighbors=n_neighbors,
        scv=scv,
    )

    return adata


def compute_rna_velocity(
    adata: "ad.AnnData",
    mode: str = "stochastic",
    params: Optional[RNAVelocityParameters] = None,
    *,
    scv: Any | None = None,
) -> "ad.AnnData":
    """Compute RNA velocity to infer cellular differentiation direction.

    Executes the core RNA velocity workflow:
    1. Ensures preprocessing (moment computation) is complete
    2. Estimates RNA velocity using the specified model
    3. Constructs a velocity graph for cell-to-cell transitions

    Args:
        adata: Annotated data matrix with 'spliced' and 'unspliced' layers.
        mode: Model for velocity estimation:
            - 'stochastic': Likelihood-based model accounting for noise
            - 'deterministic': Simpler steady-state model
            - 'dynamical': Full transcriptional dynamics with ODE fitting
        params: Parameter object (mode extracted from params.scvelo_mode).

    Returns:
        AnnData updated with velocity vectors and graph.
    """
    # Use params for mode if provided
    if params is not None:
        mode = params.scvelo_mode

    valid_modes = {"deterministic", "stochastic", "dynamical"}
    if mode not in valid_modes:
        raise ParameterError(
            f"Unsupported scVelo mode '{mode}'. Expected one of: "
            f"{', '.join(sorted(valid_modes))}."
        )

    if scv is None:
        scv = require("scvelo", feature="scVelo RNA velocity analysis")

    # Check if preprocessing is needed. Pass the resolved module so one caller
    # owns the dependency for the complete scVelo workflow.
    if "Ms" not in adata.layers or "Mu" not in adata.layers:
        adata = preprocess_for_velocity(adata, params=params, scv=scv)

    # Compute velocity based on mode
    if mode == "dynamical":
        scv.tl.recover_dynamics(adata)
        scv.tl.velocity(adata, mode="dynamical")
        # Compute latent time (required for gene_trends visualization)
        scv.tl.latent_time(adata)
    else:
        scv.tl.velocity(adata, mode=mode)

    # Compute velocity graph
    # MCP has no notebook progress UI. Disabling it also keeps presentation-only
    # multiprocessing infrastructure out of the numerical execution path.
    scv.tl.velocity_graph(adata, show_progress_bar=False)

    return adata


async def _prepare_velovi_data(
    adata: "ad.AnnData",
    ctx: Optional["ToolContext"],
    params: Optional["RNAVelocityParameters"] = None,
    *,
    scv: Any | None = None,
) -> "ad.AnnData":
    """Prepare data for VELOVI according to official standards.

    Args:
        adata: Input AnnData with spliced/unspliced layers.
        ctx: ToolContext for logging warnings.
        params: Velocity parameters for preprocessing settings.

    Returns:
        Preprocessed AnnData copy ready for VELOVI.
    """
    import anndata as ad

    if "spliced" not in adata.layers or "unspliced" not in adata.layers:
        raise DataNotFoundError("Missing required 'spliced' and 'unspliced' layers")

    if scv is None:
        scv = require("scvelo", ctx, feature="VELOVI preprocessing")

    # Build a minimal working AnnData to avoid copying unrelated layers/obsm/uns.
    spliced = _copy_matrix_data(adata.layers["spliced"])
    unspliced = _copy_matrix_data(adata.layers["unspliced"])
    adata_velovi = ad.AnnData(
        X=spliced,
        obs=adata.obs.copy(),
        var=adata.var.copy(),
    )
    adata_velovi.obs_names = adata.obs_names.copy()
    adata_velovi.var_names = adata.var_names.copy()
    adata_velovi.layers["spliced"] = spliced
    adata_velovi.layers["unspliced"] = unspliced

    # Convert layer names to VELOVI standards.
    adata_velovi.layers["Ms"] = adata_velovi.layers["spliced"]
    adata_velovi.layers["Mu"] = adata_velovi.layers["unspliced"]

    # Resolve preprocessing parameters from params (same defaults as scvelo path)
    min_shared_counts = 30
    n_top_genes = 2000
    n_pcs = 30
    n_neighbors = 30
    if params is not None:
        min_shared_counts = params.min_shared_counts
        n_top_genes = params.n_top_genes
        n_pcs = params.n_pcs
        n_neighbors = params.n_neighbors

    try:
        _filter_and_normalize_for_velocity(
            adata_velovi,
            min_shared_counts=min_shared_counts,
            n_top_genes=n_top_genes,
            scv=scv,
        )
    except Exception as e:
        raise ProcessingError(
            f"VELOVI preprocessing failed: {e}. "
            "Check that spliced/unspliced layers exist "
            "and contain valid data."
        ) from e

    # Compute moments
    try:
        _compute_velocity_moments(
            adata_velovi,
            n_pcs=n_pcs,
            n_neighbors=n_neighbors,
            scv=scv,
        )
    except Exception as e:
        raise ProcessingError(
            f"Moments computation failed: {e}. "
            "This may indicate insufficient cells or genes "
            "after filtering."
        ) from e

    return adata_velovi


def _validate_velovi_data(adata: "ad.AnnData") -> None:
    """Validate data for VELOVI requirements.

    Args:
        adata: AnnData to validate for VELOVI compatibility.

    Raises:
        DataNotFoundError: If required layers are missing.
        DataError: If layer shapes are incompatible.
    """
    if "Ms" not in adata.layers or "Mu" not in adata.layers:
        raise DataNotFoundError("Missing required layers 'Ms' and 'Mu' for VELOVI")

    ms_data = adata.layers["Ms"]
    mu_data = adata.layers["Mu"]

    if ms_data.shape != mu_data.shape:
        raise DataError(f"Shape mismatch: Ms {ms_data.shape} vs Mu {mu_data.shape}")

    if ms_data.ndim != 2 or mu_data.ndim != 2:
        raise DataError(
            f"Expected 2D arrays, got Ms:{ms_data.ndim}D, Mu:{mu_data.ndim}D"
        )

    for layer_name, layer_data in (("Ms", ms_data), ("Mu", mu_data)):
        raw_values = layer_data.data if sparse.issparse(layer_data) else layer_data
        values = _coerce_velovi_numeric_array(raw_values, f"{layer_name} layer")
        if np.any(values < 0):
            raise DataError(f"VELOVI {layer_name} layer contains negative values.")
        if not np.any(values > 0):
            raise DataError(f"VELOVI {layer_name} layer contains no positive values.")


async def analyze_velocity_with_velovi(
    adata: "ad.AnnData",
    params: Optional["RNAVelocityParameters"] = None,
    *,
    n_epochs: int = 1000,
    n_hidden: int = 128,
    n_latent: int = 10,
    n_layers: int = 1,
    dropout_rate: float = 0.1,
    learning_rate: float = 1e-3,
    use_gpu: bool = False,
    ctx: Optional["ToolContext"] = None,
) -> dict[str, Any]:
    """
    Analyzes RNA velocity using the deep learning model VELOVI.

    VELOVI (Velocity Variational Inference) is a probabilistic deep generative model
    that estimates transcriptional dynamics from spliced and unspliced mRNA counts.
    It provides velocity vectors with uncertainty quantification.

    Args:
        adata: AnnData with 'spliced' and 'unspliced' layers.
        params: Full parameter object (preprocessing params forwarded to data prep).
        n_epochs: Number of training epochs.
        n_hidden: Number of hidden units in neural network layers.
        n_latent: Dimensionality of the latent space.
        n_layers: Number of hidden layers in encoder/decoder.
        dropout_rate: Dropout rate for regularization.
        learning_rate: Learning rate for Adam optimizer.
        use_gpu: If True, use GPU for training.
        ctx: ToolContext for logging.

    Returns:
        Dictionary with VELOVI results and metadata.
    """
    try:
        if "spliced" not in adata.layers or "unspliced" not in adata.layers:
            raise DataNotFoundError("Missing required 'spliced' and 'unspliced' layers")

        scv = require("scvelo", ctx, feature="VELOVI preprocessing")
        scvi_external = require_module(
            "scvi",
            "scvi.external",
            ctx,
            feature="VELOVI velocity analysis",
        )
        VELOVI = scvi_external.VELOVI

        # Data preprocessing (forward params so user's preprocessing settings apply)
        adata_prepared = await _prepare_velovi_data(adata, ctx, params=params, scv=scv)
        _validate_velovi_workspace_axis(adata, adata_prepared)

        # Data validation
        _validate_velovi_data(adata_prepared)

        if use_gpu and get_accelerator(prefer_gpu=use_gpu) == "cpu" and ctx is not None:
            await ctx.warning("GPU requested but unavailable; VELOVI is using CPU.")

        # Initial weights, minibatch order and the posterior samples of latent
        # time and velocity come from scvi-tools' seed, which is unset by
        # default; training and sampling run under a fixed one.
        with scvi_seed():
            # VELOVI setup
            VELOVI.setup_anndata(
                adata_prepared,
                spliced_layer="Ms",
                unspliced_layer="Mu",
            )

            # Model creation (all architecture params forwarded)
            velovi_model = VELOVI(
                adata_prepared,
                n_hidden=n_hidden,
                n_latent=n_latent,
                n_layers=n_layers,
                dropout_rate=dropout_rate,
            )

            # Model training
            accelerator = get_accelerator(prefer_gpu=use_gpu)
            velovi_model.train(
                max_epochs=n_epochs,
                accelerator=accelerator,
                lr=learning_rate,
            )

            # Result extraction
            latent_time_result = velovi_model.get_latent_time(
                n_samples=25, return_numpy=False
            )
            velocity_result = velovi_model.get_velocity(
                n_samples=25,
                velo_statistic="mean",
                return_numpy=False,
            )
            latent_repr_result = velovi_model.get_latent_representation()

        latent_time = _normalize_velovi_cell_gene_output(
            latent_time_result,
            adata_prepared,
            "latent time",
            require_nonnegative=True,
        )
        velocities = _normalize_velovi_cell_gene_output(
            velocity_result,
            adata_prepared,
            "velocity",
        )
        latent_repr = _normalize_velovi_latent_representation(
            latent_repr_result, adata_prepared
        )

        # Match the official per-gene scaling while retaining a defined value
        # for genes whose inferred latent time is identically zero.
        t_max = latent_time.max(axis=0).astype(np.float64, copy=False)
        scaling = np.ones_like(t_max)
        positive_time = t_max > 0
        scaling[positive_time] = 20.0 / t_max[positive_time]
        scaled_velocities = np.asarray(
            velocities / scaling[np.newaxis, :], dtype=np.float32
        )
        if not np.isfinite(scaled_velocities).all():
            raise DataCompatibilityError(
                "VELOVI scaled velocity contains non-finite values."
            )

        # Store results in preprocessed data object.
        adata_prepared.layers["velocity_velovi"] = scaled_velocities
        adata_prepared.layers["latent_time_velovi"] = latent_time
        adata_prepared.obsm["X_velovi_latent"] = latent_repr

        # Calculate velocity statistics
        velocity_norm = np.linalg.norm(scaled_velocities, axis=1)
        adata_prepared.obs["velocity_velovi_norm"] = velocity_norm

        # Validate and persist the complete CellRank payload before publishing
        # user-facing result keys on the original object.
        store_velovi_essential_data(adata, adata_prepared)

        # Transfer key information back to original adata
        adata.obs["velocity_velovi_norm"] = velocity_norm
        adata.obsm["X_velovi_latent"] = latent_repr
        adata.obsm["velovi_latent_time"] = pd.DataFrame(
            latent_time,
            index=adata.obs_names.copy(),
            columns=adata_prepared.var_names.copy(),
        )

        return {
            "method": "VELOVI",
            "velocity_computed": True,
            "n_epochs": n_epochs,
            "n_hidden": n_hidden,
            "n_latent": n_latent,
            "velocity_shape": scaled_velocities.shape,
            "latent_time_shape": latent_time.shape,
            "latent_repr_shape": latent_repr.shape,
            "velocity_mean_norm": float(velocity_norm.mean()),
            "velocity_std_norm": float(velocity_norm.std()),
            "n_genes_analyzed": adata_prepared.n_vars,
            "original_n_genes": adata.n_vars,
            "training_completed": True,
            "device": accelerator.upper(),
        }

    except ChatSpatialError:
        raise
    except Exception as e:
        raise ProcessingError(f"VELOVI velocity analysis failed: {e}") from e


async def analyze_rna_velocity(
    data_id: str,
    ctx: "ToolContext",
    params: RNAVelocityParameters | None = None,
) -> RNAVelocityResult:
    """
    Computes RNA velocity for spatial transcriptomics data.

    This is the main MCP entry point for velocity analysis. It requires
    'spliced' and 'unspliced' count layers in the input dataset.

    Args:
        data_id: Dataset identifier.
        ctx: ToolContext for data access and logging.
        params: RNA velocity parameters.

    Returns:
        RNAVelocityResult with computation metadata.

    Raises:
        DataNotFoundError: If data lacks required layers.
        ProcessingError: If velocity computation fails.
    """
    if params is None:
        params = RNAVelocityParameters()

    # Work on an isolated candidate. scVelo and VELOVI mutate AnnData in place,
    # often across several steps, so a late failure must not leak partial layers,
    # embeddings, or metadata into the managed dataset.
    source_adata = await ctx.get_adata(data_id)

    # Validate data for velocity analysis
    try:
        validate_adata(source_adata, {}, check_velocity=True)
    except DataNotFoundError as e:
        raise DataNotFoundError(
            f"Missing velocity data: {e}. Requires 'spliced' and 'unspliced' layers."
        ) from e

    adata = source_adata.copy()

    velocity_computed = False
    # Dispatch based on method
    if params.method == "scvelo":
        scv = require("scvelo", ctx, feature="scVelo RNA velocity analysis")
        ignored = sorted(_VELOCITY_PREPROCESSING_FIELDS & params.model_fields_set)
        if ignored and has_scvelo_moments(adata):
            await ctx.warning(
                "The dataset already holds Ms/Mu moments, so scVelo reused them "
                f"and {', '.join(ignored)} had no effect. Reload the data "
                "without Ms/Mu layers to recompute them."
            )
        with suppress_output():
            try:
                # scVelo filters genes, rewrites X, normalizes spliced and
                # unspliced and rebuilds the neighbour graph and PCA. That
                # happens on a workspace; only its velocity outputs come back.
                work = _velocity_workspace(adata)
                moments_recomputed = not ("Ms" in work.layers and "Mu" in work.layers)
                work = compute_rna_velocity(
                    work,
                    mode=params.scvelo_mode,
                    params=params,
                    scv=scv,
                )
                _transfer_velocity_results(
                    adata, work, moments_recomputed=moments_recomputed
                )
                del work
                velocity_computed = True
                adata.uns["velocity_method"] = f"scvelo_{params.scvelo_mode}"
            except ChatSpatialError:
                raise
            except Exception as e:
                raise ProcessingError(
                    f"scVelo RNA velocity analysis failed: {e}"
                ) from e

    elif params.method == "velovi":
        try:
            velovi_results = await analyze_velocity_with_velovi(
                adata,
                params=params,
                n_epochs=params.velovi_n_epochs,
                n_hidden=params.velovi_n_hidden,
                n_latent=params.velovi_n_latent,
                n_layers=params.velovi_n_layers,
                dropout_rate=params.velovi_dropout_rate,
                learning_rate=params.velovi_learning_rate,
                use_gpu=params.velovi_use_gpu,
                ctx=ctx,
            )

            if velovi_results.get("velocity_computed", False):
                velocity_computed = True
                # Note: do NOT set adata.uns["velocity_graph"] here.
                # VELOVI does not produce a scVelo-compatible transition graph;
                # setting a boolean placeholder would mislead downstream tools
                # (scv.pl.velocity_embedding_stream, scv.tl.velocity_pseudotime)
                # that expect a sparse matrix.
                adata.uns["velocity_method"] = "velovi"
            else:
                raise ProcessingError("VELOVI failed to compute velocity")

        except ChatSpatialError:
            raise
        except Exception as e:
            raise ProcessingError(f"VELOVI velocity analysis failed: {e}") from e

    else:
        raise ParameterError(f"Unknown velocity method: {params.method}")

    # Build results keys based on what was computed
    # Note: velocity layers NOT exported (too large for CSV)
    results_keys: dict[str, list[str]] = {
        "uns": [],
        "obs": [],
        "obsm": [],
    }

    # Claim only results produced by the selected method in this run.
    if params.method == "velovi":
        if "velocity_velovi_norm" in adata.obs:
            results_keys["obs"].append("velocity_velovi_norm")
        if "X_velovi_latent" in adata.obsm:
            results_keys["obsm"].append("X_velovi_latent")
        if "velovi_latent_time" in adata.obsm:
            results_keys["obsm"].append("velovi_latent_time")

    # Only claim latent_time if THIS run computed it (scvelo dynamical only)
    if (
        params.method == "scvelo"
        and params.scvelo_mode == "dynamical"
        and "latent_time" in adata.obs
    ):
        results_keys["obs"].append("latent_time")

    # Store metadata for scientific provenance tracking
    analysis_key = _build_velocity_key(params)
    statistics: dict[str, Any] = {"velocity_computed": velocity_computed}
    if params.method == "velovi":
        for key in (
            "n_genes_analyzed",
            "original_n_genes",
            "velocity_mean_norm",
            "velocity_std_norm",
            "device",
        ):
            if key in velovi_results:
                statistics[key] = velovi_results[key]
    store_analysis_metadata(
        adata,
        analysis_name=analysis_key,
        method=params.method,
        parameters=_velocity_parameters_for_metadata(params),
        results_keys=results_keys,
        statistics=statistics,
    )

    # Export results for reproducibility
    export_analysis_result(adata, data_id, analysis_key)

    result = RNAVelocityResult(
        data_id=data_id,
        velocity_computed=velocity_computed,
        velocity_graph_key=(
            "velocity_graph"
            if params.method == "scvelo" and "velocity_graph" in adata.uns
            else None
        ),
        mode=params.scvelo_mode if params.method == "scvelo" else params.method,
        random_seed=SCVI_RANDOM_SEED if params.method == "velovi" else None,
    )
    await ctx.set_adata(data_id, adata)
    return result
