"""
Cell2location deconvolution method.

Cell2location uses a two-stage training process:
1. Reference model (NB regression) learns cell type gene expression signatures
2. Cell2location model performs spatial mapping using these signatures
"""

import gc
import warnings
from typing import TYPE_CHECKING, Any, Optional

import numpy as np
import pandas as pd

if TYPE_CHECKING:
    import anndata as ad

    from ...spatial_mcp_adapter import ToolContext

from ...utils.dependency_manager import is_available, require_module
from ...utils.device_utils import get_accelerator, get_device
from ...utils.exceptions import ChatSpatialError, ProcessingError
from ...utils.image_utils import non_interactive_plotting, serialized_figure_scope
from ...utils.mcp_utils import suppress_output
from ..model_seeds import SCVI_RANDOM_SEED, scvi_seed
from .base import (
    PreparedDeconvolutionData,
    check_model_convergence,
    create_deconvolution_stats,
)

# The cell2location tutorial trains the reference model in minibatches of 2500
# cells (RegressionModel.train default) and the spatial model on all locations
# at once (batch_size=None). Minibatching the spatial model returns the same
# composition for every spot: on 714 ABC MERFISH pseudo-spots, batch_size=2500
# gave spot-to-spot SD 0.0007 (truth 0.086) against 0.051 with None.
_REFERENCE_BATCH_SIZE = 2500
_SPATIAL_BATCH_SIZE = None

# Median per-spot total-variation distance from the uniform composition below
# which the posterior is reported as not having left the symmetric prior.
_NEAR_UNIFORM_DISTANCE = 0.05


def median_distance_from_uniform(proportions: pd.DataFrame) -> float:
    """Median over spots of the total-variation distance from 1/K per type.

    Cell2location's prior on cell abundance is symmetric across cell types, so
    an under-trained model returns proportions near 1/K everywhere. The distance
    is 0 for a uniform composition and approaches 1 for a single-type spot.
    """
    values = proportions.to_numpy(dtype=float)
    if values.size == 0:
        return 0.0
    uniform = 1.0 / values.shape[1]
    return float(np.median(0.5 * np.abs(values - uniform).sum(axis=1)))


async def apply_gene_filtering(
    adata: "ad.AnnData",
    ctx: "ToolContext",
    cell_count_cutoff: int = 5,
    cell_percentage_cutoff2: float = 0.03,
    nonz_mean_cutoff: float = 1.12,
) -> "ad.AnnData":
    """Apply cell2location's official gene filtering.

    Reference: cell2location tutorial - "very permissive gene selection"

    This function is called by the preprocess hook in __init__.py before
    common gene identification.

    Note: The original filter_genes function creates a matplotlib figure.
    We suppress this by using Agg backend and closing the figure immediately.
    """
    if not is_available("cell2location"):
        await ctx.warning(
            "cell2location.utils.filtering not available. "
            "Skipping gene filtering (may degrade results)."
        )
        return adata.copy()

    filtering = require_module(
        "cell2location",
        "cell2location.utils.filtering",
        ctx,
        feature="cell2location gene filtering",
    )
    async with serialized_figure_scope():
        with non_interactive_plotting():
            selected = filtering.filter_genes(
                adata,
                cell_count_cutoff=cell_count_cutoff,
                cell_percentage_cutoff2=cell_percentage_cutoff2,
                nonz_mean_cutoff=nonz_mean_cutoff,
            )

    return adata[:, selected].copy()


def deconvolve(
    data: PreparedDeconvolutionData,
    ref_model_epochs: int = 250,
    n_epochs: int = 30000,
    n_cells_per_spot: int = 30,
    detection_alpha: float = 20.0,
    use_gpu: bool = False,
    batch_key: Optional[str] = None,
    categorical_covariate_keys: Optional[list[str]] = None,
    ref_model_lr: float = 0.002,
    cell2location_lr: float = 0.002,
    ref_model_train_size: float = 1.0,
    cell2location_train_size: float = 1.0,
    early_stopping: bool = False,
    early_stopping_patience: int = 45,
    early_stopping_threshold: float = 0.0,
    use_aggressive_training: bool = False,
    validation_size: float = 0.1,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Deconvolve spatial data using Cell2location.

    Note: Gene filtering is handled by the preprocess hook in __init__.py.
    The data parameter contains already filtered and subset data.

    Args:
        data: Prepared deconvolution data (immutable, already filtered)
        ref_model_epochs: Epochs for reference model (default: 250)
        n_epochs: Epochs for Cell2location model (default: 30000)
        n_cells_per_spot: Expected cells per location (default: 30)
        detection_alpha: RNA detection sensitivity (default: 20, NEW 2024)
        use_gpu: Use GPU acceleration
        batch_key: Column for batch correction
        categorical_covariate_keys: Technical covariates
        ref_model_lr: Reference model learning rate (default: 0.002)
        cell2location_lr: Cell2location learning rate (default: 0.002, the
            Cell2location.train default the cell2location tutorial uses)
        *_train_size: Training data fractions
        early_stopping*: Early stopping parameters
        use_aggressive_training: Use train_aggressive() method
        validation_size: Validation set size

    Returns:
        Tuple of (proportions DataFrame, statistics dictionary)
    """
    models = require_module(
        "cell2location",
        "cell2location.models",
        feature="cell2location deconvolution",
    )
    cell2location_model = models.Cell2location
    regression_model = models.RegressionModel

    cell_type_key = data.cell_type_key

    try:
        device = get_device(prefer_gpu=use_gpu)
        accelerator = get_accelerator(prefer_gpu=use_gpu)

        # Data already copied in prepare_deconvolution
        ref = data.reference
        sp = data.spatial

        # Ensure float32 for scvi-tools compatibility
        if ref.X.dtype != np.float32:
            ref.X = ref.X.astype(np.float32)
        if sp.X.dtype != np.float32:
            sp.X = sp.X.astype(np.float32)

        # Handle NaN in cell types
        if ref.obs[cell_type_key].isna().any():
            warnings.warn(
                f"Reference has NaN in {cell_type_key}. Excluding.",
                UserWarning,
                stacklevel=2,
            )
            ref = ref[~ref.obs[cell_type_key].isna()].copy()

        # Weights, minibatches, splits and the posterior samples come from
        # scvi-tools' seed (pyro samples from torch's generator).
        with scvi_seed():
            # ===== Stage 1: Train Reference Model =====
            regression_model.setup_anndata(
                adata=ref,
                labels_key=cell_type_key,
                batch_key=batch_key,
                categorical_covariate_keys=categorical_covariate_keys,
            )

            ref_model = regression_model(ref)
            with suppress_output():
                train_kwargs = _build_train_kwargs(
                    epochs=ref_model_epochs,
                    lr=ref_model_lr,
                    train_size=ref_model_train_size,
                    accelerator=accelerator,
                    early_stopping=early_stopping,
                    early_stopping_patience=early_stopping_patience,
                    early_stopping_threshold=early_stopping_threshold,
                    validation_size=validation_size,
                    # RegressionModel has no train_aggressive(); the flag applies to
                    # the spatial mapping model only.
                    use_aggressive=False,
                    batch_size=_REFERENCE_BATCH_SIZE,
                )
                ref_model.train(**train_kwargs)

            # Check convergence
            ctx_warnings: list[str] = []
            converged, warning_msg = check_model_convergence(
                ref_model, "ReferenceModel"
            )
            if not converged and warning_msg:
                warnings.warn(warning_msg, UserWarning, stacklevel=2)
                ctx_warnings.append(warning_msg)

            # Export reference signatures
            ref = ref_model.export_posterior(
                ref, sample_kwargs={"num_samples": 1000, "batch_size": 2500}
            )
            ref_signatures = _extract_reference_signatures(ref)

            # ===== Stage 2: Train Cell2location Model =====
            cell2location_model.setup_anndata(
                adata=sp,
                batch_key=batch_key,
                categorical_covariate_keys=categorical_covariate_keys,
            )

            cell2loc_model = cell2location_model(
                sp,
                cell_state_df=ref_signatures,
                N_cells_per_location=n_cells_per_spot,
                detection_alpha=detection_alpha,
            )

            with suppress_output():
                train_kwargs = _build_train_kwargs(
                    epochs=n_epochs,
                    lr=cell2location_lr,
                    train_size=cell2location_train_size,
                    accelerator=accelerator,
                    early_stopping=early_stopping,
                    early_stopping_patience=early_stopping_patience,
                    early_stopping_threshold=early_stopping_threshold,
                    validation_size=validation_size,
                    use_aggressive=use_aggressive_training,
                    batch_size=_SPATIAL_BATCH_SIZE,
                )
                if use_aggressive_training:
                    cell2loc_model.train_aggressive(**train_kwargs)
                else:
                    cell2loc_model.train(**train_kwargs)

            # Check convergence
            converged, warning_msg = check_model_convergence(
                cell2loc_model, "Cell2location"
            )
            if not converged and warning_msg:
                warnings.warn(warning_msg, UserWarning, stacklevel=2)
                ctx_warnings.append(warning_msg)

            # Export results; the tutorial samples all locations in one batch.
            sp = cell2loc_model.export_posterior(
                sp, sample_kwargs={"num_samples": 1000, "batch_size": sp.n_obs}
            )

        # Extract cell abundance and normalize to proportions
        cell_abundance = _extract_cell_abundance(sp, ref_signatures.columns)

        # Cell2location outputs absolute abundance (not 0-1 proportions).
        # Normalize each spot's abundances to sum to 1 for consistent
        # downstream interpretation as cell type proportions.
        row_sums = cell_abundance.sum(axis=1)
        row_sums = row_sums.mask(row_sums == 0, 1.0)
        proportions = cell_abundance.div(row_sums, axis=0)

        # Create statistics
        stats = create_deconvolution_stats(
            proportions,
            data.common_genes,
            method="Cell2location",
            device=device,
            n_epochs=n_epochs,
            n_cells_per_spot=n_cells_per_spot,
            detection_alpha=detection_alpha,
            random_seed=SCVI_RANDOM_SEED,
        )

        # Add model performance metrics
        if hasattr(cell2loc_model, "history") and cell2loc_model.history is not None:
            history = cell2loc_model.history
            if "elbo_train" in history and not history["elbo_train"].empty:
                stats["final_elbo"] = float(history["elbo_train"].iloc[-1])

        distance = median_distance_from_uniform(proportions)
        stats["median_distance_from_uniform"] = distance
        if distance < _NEAR_UNIFORM_DISTANCE:
            ctx_warnings.append(
                "Cell2location proportions are almost uniform across cell types "
                f"(median total-variation distance from 1/{proportions.shape[1]} "
                f"per type = {distance:.3f}), so the spatial model barely moved "
                "from its symmetric prior. Train longer (cell2location_n_epochs="
                f"{n_epochs}; the cell2location default is 30000) and check that "
                "the reference and spatial data share informative genes."
            )
        if ctx_warnings:
            stats["_ctx_warnings"] = ctx_warnings

        # Memory cleanup
        del cell2loc_model, ref_model
        del ref, sp, ref_signatures
        gc.collect()

        return proportions, stats

    except ChatSpatialError:
        raise
    except Exception as e:
        raise ProcessingError(f"Cell2location deconvolution failed: {e}") from e


def _build_train_kwargs(
    epochs: int,
    lr: float,
    train_size: float,
    accelerator: str,
    early_stopping: bool,
    early_stopping_patience: int,
    early_stopping_threshold: float,
    validation_size: float,
    use_aggressive: bool,
    batch_size: int | None,
) -> dict[str, Any]:
    """Build training kwargs for cell2location models.

    Args:
        accelerator: Lightning accelerator from get_accelerator()
            ("gpu" or "cpu")
        use_aggressive: Build kwargs for ``Cell2location.train_aggressive``
            (max_epochs, accelerator, train_size, validation_size, batch_size,
            early_stopping, lr, plus Trainer kwargs) instead of ``train``.
        batch_size: Minibatch size; ``None`` trains on all observations at once.
            The spatial model must use ``None`` (see ``_SPATIAL_BATCH_SIZE``).
    """
    kwargs: dict[str, Any]  # Heterogeneous value types
    if use_aggressive:
        # train_aggressive defaults to accelerator="auto", which would take a
        # GPU the caller did not ask for, so the resolved accelerator is always
        # passed.
        kwargs = {
            "max_epochs": epochs,
            "lr": lr,
            "accelerator": accelerator,
            "batch_size": batch_size,
        }
    else:
        kwargs = {"max_epochs": epochs, "batch_size": batch_size, "lr": lr}
        if accelerator == "gpu":
            kwargs["accelerator"] = accelerator
    # Both train() (via scvi's PyroSviTrainMixin) and train_aggressive() accept
    # early_stopping and forward the remaining keys to the Lightning Trainer.
    if early_stopping:
        kwargs["early_stopping"] = True
        kwargs["early_stopping_patience"] = early_stopping_patience
        kwargs["early_stopping_min_delta"] = early_stopping_threshold
        kwargs["check_val_every_n_epoch"] = 1
        kwargs["train_size"] = 1.0 - validation_size
        kwargs["validation_size"] = validation_size
    else:
        kwargs["train_size"] = train_size
    return kwargs


def _extract_reference_signatures(ref: "ad.AnnData") -> pd.DataFrame:
    """Extract reference signatures from trained RegressionModel."""
    factor_names = ref.uns["mod"]["factor_names"]
    cols = [f"means_per_cluster_mu_fg_{i}" for i in factor_names]

    if "means_per_cluster_mu_fg" in ref.varm:
        signatures = ref.varm["means_per_cluster_mu_fg"][cols].copy()
    else:
        signatures = ref.var[cols].copy()

    signatures.columns = factor_names
    return signatures


def _extract_cell_abundance(
    sp: "ad.AnnData", factor_names: pd.Index | list[object]
) -> pd.DataFrame:
    """Extract and validate cell abundance without discarding factor identities.

    Cell2location stores results as DataFrames with prefixed column names like
    'q05cell_abundance_w_sf_CellType'. Array outputs from older versions use
    the model factor order supplied by ``factor_names``.
    """
    expected_factors = pd.Index([str(name) for name in factor_names])
    if len(expected_factors) == 0 or not expected_factors.is_unique:
        raise ProcessingError(
            "Cell2location reference factors must be non-empty and unique."
        )

    model_metadata = sp.uns.get("mod")
    if (
        isinstance(model_metadata, dict)
        and model_metadata.get("factor_names") is not None
    ):
        exported_factors = [str(name) for name in model_metadata["factor_names"]]
        if exported_factors != expected_factors.tolist():
            raise ProcessingError(
                "Cell2location exported factor names do not match the reference "
                "signature columns."
            )

    # Prefer posterior mean (unbiased), then median, then lower quantile
    possible_keys = [
        "means_cell_abundance_w_sf",
        "q50_cell_abundance_w_sf",
        "q05_cell_abundance_w_sf",
    ]

    for key in possible_keys:
        if key in sp.obsm:
            result = sp.obsm[key]
            if isinstance(result, pd.DataFrame):
                normalized = result.copy()
                normalized.index = normalized.index.map(str)
                normalized.columns = normalized.columns.map(str)
                expected_index = pd.Index(sp.obs_names.map(str))
                if not expected_index.is_unique or not normalized.index.is_unique:
                    raise ProcessingError(
                        "Cell2location abundance output contains duplicate spot IDs."
                    )
                if not normalized.columns.is_unique:
                    raise ProcessingError(
                        "Cell2location abundance output contains duplicate factor labels."
                    )
                missing_spots = expected_index.difference(normalized.index)
                unexpected_spots = normalized.index.difference(expected_index)
                if len(missing_spots) or len(unexpected_spots):
                    raise ProcessingError(
                        "Cell2location abundance spots do not match the spatial dataset."
                    )

                summary_name = key.split("_", 1)[0]
                prefixed_columns = pd.Index(
                    [
                        f"{summary_name}cell_abundance_w_sf_{factor}"
                        for factor in expected_factors
                    ]
                )
                if normalized.columns.equals(expected_factors):
                    abundance = normalized.reindex(
                        index=expected_index, columns=expected_factors
                    )
                elif set(normalized.columns) == set(prefixed_columns):
                    abundance = normalized.reindex(
                        index=expected_index, columns=prefixed_columns
                    )
                    abundance.columns = expected_factors
                else:
                    raise ProcessingError(
                        "Cell2location abundance columns do not match the exported "
                        "reference factors."
                    )
            else:
                try:
                    values = np.asarray(result, dtype=float)
                except (TypeError, ValueError) as exc:
                    raise ProcessingError(
                        "Cell2location abundance output must be numeric."
                    ) from exc
                expected_shape = (sp.n_obs, len(expected_factors))
                if values.ndim != 2 or values.shape != expected_shape:
                    raise ProcessingError(
                        "Cell2location abundance output has shape "
                        f"{values.shape}; expected {expected_shape}."
                    )
                abundance = pd.DataFrame(
                    values, index=sp.obs_names.map(str), columns=expected_factors
                )

            try:
                abundance_values = abundance.to_numpy(dtype=float)
            except (TypeError, ValueError) as exc:
                raise ProcessingError(
                    "Cell2location abundance output must be numeric."
                ) from exc
            if not np.isfinite(abundance_values).all():
                raise ProcessingError(
                    "Cell2location abundance output contains non-finite values."
                )
            if (abundance_values < 0).any():
                raise ProcessingError(
                    "Cell2location abundance output contains negative values."
                )
            return pd.DataFrame(
                abundance_values,
                index=sp.obs_names.map(str),
                columns=expected_factors,
            )

    raise ProcessingError(
        f"Cell2location did not produce expected output. "
        f"Available keys: {list(sp.obsm.keys())}"
    )
