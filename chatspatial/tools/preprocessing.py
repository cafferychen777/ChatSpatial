"""
Preprocessing tools for spatial transcriptomics data.
"""

import json
from typing import Any

import numpy as np
import scanpy as sc
import scipy.sparse

from ..models.analysis import PreprocessingResult
from ..models.data import PreprocessingParameters
from ..spatial_mcp_adapter import ToolContext
from ..utils.adata_utils import (
    annotation_candidate,
    check_is_integer_counts,
    ensure_unique_var_names_async,
    sample_expression_values,
    standardize_adata,
)
from ..utils.compute import (
    ensure_highly_variable_genes,
    select_hvgs_by_variance,
)
from ..utils.dependency_manager import require, validate_r_environment
from ..utils.exceptions import (
    ChatSpatialError,
    DataError,
    DependencyError,
    ParameterError,
    ProcessingError,
)
from ..utils.gene_annotations import mitochondrial_mask
from .model_seeds import SCVI_RANDOM_SEED, scvi_seed


def _compute_safe_percent_top(n_genes: int) -> list[int] | None:
    """Compute valid percent_top values for scanpy QC metrics.

    scanpy's calculate_qc_metrics requires all percent_top values < n_genes,
    otherwise raises IndexError. This function adapts the standard defaults
    [50, 100, 200, 500] to work with any dataset size.
    """
    if n_genes <= 1:
        return None

    # Standard scanpy defaults, filtered to valid range
    result = [p for p in [50, 100, 200, 500] if p < n_genes]

    # For small datasets (< 50 genes), use proportional values instead
    if not result:
        result = [
            max(1, int(n_genes * f))
            for f in [0.1, 0.25, 0.5]
            if int(n_genes * f) < n_genes
        ]

    # Include n_genes - 1 as maximum coverage point
    result.append(n_genes - 1)

    return sorted(set(result)) or None


def _counts_beside_x(adata) -> tuple[Any, str] | None:
    """Integer counts for the current genes when ``X`` does not hold them.

    Data loaded already log-normalized keeps its counts in
    ``layers['counts']`` or ``adata.raw``. Library sizes, mitochondrial
    fractions and doublet simulation are statistics of counts, so they read
    those counts. The sources are tried in the order ``_preserve_raw_counts``
    uses: ``layers['counts']``, then ``adata.raw`` by gene name.

    Returns:
        ``(counts, source)``, or None when ``X`` is integer counts itself or no
        integer counts cover the current genes.
    """
    if _holds_integer_counts(adata.X):
        return None
    if "counts" in adata.layers and _holds_integer_counts(adata.layers["counts"]):
        return adata.layers["counts"], "layers['counts']"
    if (
        adata.raw is not None
        and adata.var_names.isin(adata.raw.var_names).all()
        and _holds_integer_counts(adata.raw.X)
    ):
        return adata.raw[:, adata.var_names].X, "raw"
    return None


_QC_COUNTS_LAYER = "_qc_counts"


_MITO_SUMMARY_THRESHOLDS = (10, 20, 30, 50)


def _calculate_qc_metrics(
    adata,
) -> tuple[str | None, dict[str, int | float | bool | str]]:
    """Annotate gene classes and return pre-filtering QC statistics."""
    adata.var["mt"], mito_source = mitochondrial_mask(adata)
    n_mt_genes = int(adata.var["mt"].sum())
    adata.var["ribo"] = adata.var_names.str.startswith(("RPS", "RPL", "Rps", "Rpl"))
    counts = _counts_beside_x(adata)
    qc_kwargs: dict[str, Any] = {}
    if counts is not None:
        # Totals and mitochondrial percentages of log values are not library
        # sizes or fractions of RNA; compute them on the counts.
        adata.layers[_QC_COUNTS_LAYER] = counts[0]
        qc_kwargs["layer"] = _QC_COUNTS_LAYER
    try:
        sc.pp.calculate_qc_metrics(
            adata,
            qc_vars=["mt", "ribo"],
            percent_top=_compute_safe_percent_top(adata.n_vars),
            inplace=True,
            **qc_kwargs,
        )
    except Exception as exc:
        raise ProcessingError(
            f"QC metrics failed: {exc}. "
            f"Data: {adata.n_obs}×{adata.n_vars}, type: {type(adata.X).__name__}"
        ) from exc
    finally:
        if _QC_COUNTS_LAYER in adata.layers:
            del adata.layers[_QC_COUNTS_LAYER]

    mito_pct_col = (
        "pct_counts_mt" if n_mt_genes and "pct_counts_mt" in adata.obs else None
    )
    if not n_mt_genes:
        # An empty identified gene set is not evidence of zero mitochondrial RNA.
        for column in ("total_counts_mt", "log1p_total_counts_mt", "pct_counts_mt"):
            if column in adata.obs:
                adata.obs[column] = np.nan
    metrics: dict[str, int | float | bool | str] = {
        "n_mt_genes": n_mt_genes,
        "mito_annotation_source": mito_source,
        "mito_qc_available": mito_pct_col is not None,
        "n_cells_before_filtering": int(adata.n_obs),
        "n_genes_before_filtering": int(adata.n_vars),
        "median_genes_per_cell": float(np.median(adata.obs.n_genes_by_counts)),
        "median_umi_per_cell": float(np.median(adata.obs.total_counts)),
        "qc_counts_source": counts[1] if counts is not None else "X",
    }
    # Spots with zero counts have an undefined mitochondrial percentage (0/0).
    # They are removed by the later filters, so they must not decide the summary.
    mito_pct = (
        adata.obs[mito_pct_col].to_numpy(dtype=float, na_value=np.nan)
        if mito_pct_col
        else np.array([])
    )
    mito_pct = mito_pct[np.isfinite(mito_pct)]
    if mito_pct_col and mito_pct.size:
        metrics.update(
            {
                "median_mito_pct": float(np.median(mito_pct)),
                "p90_mito_pct": float(np.percentile(mito_pct, 90)),
                "max_mito_pct": float(np.max(mito_pct)),
                "n_mt_genes": int(adata.var["mt"].sum()),
            }
        )
        # How many spots common thresholds would remove, so a threshold can
        # be chosen from the distribution (filter_mito_pct defaults to None).
        for threshold in _MITO_SUMMARY_THRESHOLDS:
            metrics[f"n_spots_mito_pct_above_{threshold}"] = int(
                np.count_nonzero(mito_pct > threshold)
            )
    return mito_pct_col, metrics


async def _filter_and_subsample(
    adata,
    params: PreprocessingParameters,
    ctx: ToolContext,
    qc_metrics: dict[str, int | float | bool | str],
    mito_pct_col: str | None,
):
    """Apply filtering and spot subsampling without mutating the source object."""
    if params.filter_genes_min_cells is not None and params.filter_genes_min_cells > 0:
        sc.pp.filter_genes(adata, min_cells=params.filter_genes_min_cells)
    if params.filter_cells_min_genes is not None and params.filter_cells_min_genes > 0:
        sc.pp.filter_cells(adata, min_genes=params.filter_cells_min_genes)

    qc_metrics["mito_filter_applied"] = False
    if params.filter_mito_pct is not None and mito_pct_col:
        qc_metrics["mito_filter_applied"] = True
        high_mito_mask = adata.obs[mito_pct_col] > params.filter_mito_pct
        n_high_mito = int(high_mito_mask.sum())
        if n_high_mito:
            adata = adata[~high_mito_mask].copy()
            qc_metrics["n_spots_filtered_mito"] = n_high_mito
    elif params.filter_mito_pct is not None:
        from ..utils.gene_annotations import ENSEMBL_NAMES_HINT, looks_like_ensembl_ids

        ensembl_hint = (
            f" {ENSEMBL_NAMES_HINT}" if looks_like_ensembl_ids(adata.var_names) else ""
        )
        await ctx.warning(
            "Mitochondrial filtering requested but mitochondrial QC is unavailable. "
            "Filtering was skipped; an unidentified gene set does not mean 0% "
            "mitochondrial expression. Supply a boolean adata.var['mt'] annotation "
            "for non-standard identifiers, or disable filter_mito_pct for panels "
            f"that do not measure mitochondrial genes.{ensembl_hint}"
        )
    elif mito_pct_col is None:
        from ..utils.gene_annotations import ENSEMBL_NAMES_HINT, looks_like_ensembl_ids

        if looks_like_ensembl_ids(adata.var_names):
            await ctx.warning(f"Mitochondrial QC is unavailable. {ENSEMBL_NAMES_HINT}")

    if adata.n_obs == 0 or adata.n_vars == 0:
        raise DataError(
            f"No data remaining after filtering: {adata.n_obs} cells, "
            f"{adata.n_vars} genes. Relax filtering parameters "
            "(filter_genes_min_cells, filter_cells_min_genes, filter_mito_pct)."
        )
    if params.subsample_spots is not None and params.subsample_spots < adata.n_obs:
        sc.pp.subsample(
            adata,
            n_obs=params.subsample_spots,
            random_state=params.subsample_random_seed,
        )
        # The gene filter ran against every spot, so genes it kept can hold no
        # counts at all once the subsample is drawn. They are not lowly
        # expressed here, they are absent, and a variance-stabilizing
        # normalization has nothing to divide by: on a lymph node subsampled to
        # 900 spots, 773 such genes came out of Pearson residuals as entire
        # columns of NaN.
        if (
            params.filter_genes_min_cells is not None
            and params.filter_genes_min_cells > 0
        ):
            n_genes_before = adata.n_vars
            sc.pp.filter_genes(adata, min_cells=params.filter_genes_min_cells)
            n_dropped = n_genes_before - adata.n_vars
            if n_dropped:
                await ctx.warning(
                    f"Subsampling to {adata.n_obs} spots left {n_dropped} genes "
                    f"below filter_genes_min_cells={params.filter_genes_min_cells}; "
                    "they were dropped, so this gene set is smaller than the one "
                    "the full dataset produces."
                )
    return adata


def _scrublet_gene_counts(counts_adata, batch_key: str | None) -> list[int]:
    """Genes left for Scrublet's PCA, per batch, selected as sc.pp.scrublet does.

    Scrublet keeps genes in at least 3 cells, cells with at least 3 genes,
    then the highly variable genes of the normalized, log1p-transformed counts
    (scanpy's ``_run_scrublet``), separately per batch. Its PCA needs fewer
    components than genes, a bound ``n_vars`` alone does not give on small
    panels.
    """
    import anndata as ad_module

    groups = (
        [np.ones(counts_adata.n_obs, dtype=bool)]
        if batch_key is None
        else [
            (counts_adata.obs[batch_key] == batch).to_numpy()
            for batch in np.unique(counts_adata.obs[batch_key])
        ]
    )
    n_genes = []
    for mask in groups:
        ad_obs = ad_module.AnnData(X=counts_adata.X[mask].copy())
        sc.pp.filter_genes(ad_obs, min_cells=3)
        sc.pp.filter_cells(ad_obs, min_genes=3)
        sc.pp.normalize_total(ad_obs)
        # Scrublet log-transforms a layer copy and ranks that; ranking a
        # log-transformed X reads the same values.
        sc.pp.log1p(ad_obs)
        sc.pp.highly_variable_genes(ad_obs)
        n_genes.append(int(ad_obs.var["highly_variable"].sum()))
    return n_genes


async def _run_scrublet(
    adata,
    params: PreprocessingParameters,
    ctx: ToolContext,
    qc_metrics: dict[str, int | float | bool | str],
):
    """Run optional doublet detection and return the accepted workspace."""
    qc_metrics["scrublet_requested"] = params.use_scrublet
    qc_metrics["use_scrublet"] = False
    if not params.use_scrublet:
        return adata

    try:
        min_cells_for_scrublet = 100
        if adata.n_obs < min_cells_for_scrublet:
            await ctx.warning(
                f"Scrublet requires at least {min_cells_for_scrublet} cells, "
                f"but only {adata.n_obs} present. Skipping doublet detection."
            )
            qc_metrics["scrublet_skip_reason"] = "insufficient_cells"
            return adata

        # Scrublet adds obs columns and uns['scrublet'] and reads X, which is
        # swapped below, so the candidate needs no copy of raw or layers.
        candidate = annotation_candidate(adata)
        # Scrublet simulates doublets by summing two cells' counts and
        # normalizes them itself, so it reads counts, not log values.
        counts = _counts_beside_x(candidate)
        expression = candidate.X
        if counts is not None:
            candidate.X = counts[0].copy()
        batch_key = (
            params.batch_key if params.batch_key in candidate.obs.columns else None
        )
        try:
            # Scrublet's PCA runs on the genes it selects itself, which on a
            # small panel can be fewer than scrublet_n_prin_comps; without this
            # bound it failed and doublet detection was skipped.
            n_selected = min(_scrublet_gene_counts(candidate, batch_key))
            if n_selected < 2:
                raise DataError(
                    f"Scrublet keeps {n_selected} variable gene(s) on this "
                    "data, too few for its PCA."
                )
            n_prin_comps = min(
                params.scrublet_n_prin_comps, adata.n_vars - 1, n_selected - 1
            )
            qc_metrics["scrublet_n_prin_comps"] = n_prin_comps
            if n_prin_comps < params.scrublet_n_prin_comps:
                await ctx.warning(
                    f"Scrublet keeps {n_selected} variable genes on this panel, "
                    f"so it used {n_prin_comps} principal components instead of "
                    f"scrublet_n_prin_comps={params.scrublet_n_prin_comps}."
                )
            sc.pp.scrublet(
                candidate,
                expected_doublet_rate=params.scrublet_expected_doublet_rate,
                threshold=params.scrublet_threshold,
                sim_doublet_ratio=params.scrublet_sim_doublet_ratio,
                n_prin_comps=n_prin_comps,
                batch_key=batch_key,
            )
        finally:
            candidate.X = expression
        n_doublets = int(candidate.obs["predicted_doublet"].sum())
        doublet_rate = n_doublets / candidate.n_obs
        qc_metrics.update(
            {
                "use_scrublet": True,
                "n_doublets_detected": n_doublets,
                "doublet_rate": float(doublet_rate),
                "scrublet_threshold": float(
                    params.scrublet_threshold
                    if params.scrublet_threshold is not None
                    else candidate.uns.get("scrublet", {}).get("threshold", 0.0)
                ),
                "median_doublet_score": float(
                    np.median(candidate.obs["doublet_score"])
                ),
            }
        )
        action = "kept in dataset"
        if params.scrublet_filter_doublets and n_doublets > 0:
            candidate = candidate[~candidate.obs["predicted_doublet"]].copy()
            qc_metrics["n_cells_after_doublet_filter"] = int(candidate.n_obs)
            action = "removed from dataset"
        await ctx.info(
            f"Scrublet: Detected {n_doublets} doublets "
            f"({doublet_rate:.1%}), {action}."
        )
        return candidate
    except Exception as exc:
        await ctx.warning(
            f"Scrublet doublet detection failed: {exc}. "
            "Continuing without doublet filtering."
        )
        qc_metrics["scrublet_error"] = str(exc)
        return adata


# Rows of the residual matrix computed at once; bounds the dense temporaries.
_PEARSON_BLOCK_BYTES = 64 * 2**20


def _normalize_pearson_residuals_in_blocks(
    adata, theta: float = 100, clip: float | None = None
) -> None:
    """``sc.experimental.pp.normalize_pearson_residuals``, a block of cells at a time.

    Scanpy evaluates the residuals on the whole matrix at once, holding the
    dense expected counts, differences, variance and clipped copy side by
    side: about four dense matrices beyond the result (Xenium, 527,000 cells x
    380 genes: 3.1 GB before, 7.1 GB peak, 4.7 GB after). The arithmetic here
    is scanpy's (``_pearson_residuals``) applied to blocks of rows; every
    operation is elementwise or a single product per entry, so the residuals
    are bitwise identical, and only the result plus one block are held.
    """
    x = adata.X
    if theta <= 0:
        raise ValueError("Pearson residuals require theta > 0")
    clip_value = np.sqrt(x.shape[0]) if clip is None else clip
    if clip_value < 0:
        raise ValueError("Pearson residuals require `clip>=0` or `clip=None`.")
    try:
        from scanpy._utils import check_nonnegative_integers
    except ImportError:  # pragma: no cover - scanpy internals moved
        check_nonnegative_integers = None
    if check_nonnegative_integers is not None and not check_nonnegative_integers(x):
        import warnings

        warnings.warn(
            "`normalize_pearson_residuals()` expects raw count data, but "
            "non-integers were found.",
            UserWarning,
            stacklevel=2,
        )

    if scipy.sparse.issparse(x):
        sums_genes = np.sum(x, axis=0)
        sums_cells = np.sum(x, axis=1)
        sum_total = np.sum(sums_genes).squeeze()
    else:
        sums_genes = np.sum(x, axis=0, keepdims=True)
        sums_cells = np.sum(x, axis=1, keepdims=True)
        sum_total = np.sum(sums_genes)

    n_obs, n_vars = x.shape
    step = max(1, _PEARSON_BLOCK_BYTES // (8 * max(n_vars, 1)))
    residuals = None
    for start in range(0, n_obs, step):
        rows = slice(start, min(start + step, n_obs))
        mu = np.array(sums_cells[rows] @ sums_genes / sum_total)
        diff = np.array(x[rows] - mu)
        block = diff / np.sqrt(mu + mu**2 / theta)
        block = np.clip(block, a_min=-clip_value, a_max=clip_value)
        if step >= n_obs:
            residuals = block  # one block is the whole matrix
            break
        if residuals is None:
            residuals = np.empty((n_obs, n_vars), dtype=block.dtype)
        residuals[rows] = block
        del mu, diff, block
    if residuals is None:
        residuals = np.empty((n_obs, n_vars), dtype=np.float64)

    adata.X = residuals
    adata.uns["pearson_residuals_normalization"] = {
        "theta": theta,
        "clip": clip,
        "computed_on": "adata.X",
    }


def _zero_non_finite_residuals(adata) -> int:
    """Replace undefined residuals with zero and report how many genes had them.

    Returns:
        The number of genes that carried a non-finite residual.
    """
    matrix = adata.X

    if scipy.sparse.issparse(matrix):
        if np.isfinite(matrix.data).all():
            return 0
        by_column = matrix.tocsc()
        affected = sum(
            1
            for column in range(by_column.shape[1])
            if not np.isfinite(
                by_column.data[by_column.indptr[column] : by_column.indptr[column + 1]]
            ).all()
        )
        by_column.data[~np.isfinite(by_column.data)] = 0.0
        by_column.eliminate_zeros()
        adata.X = by_column.tocsr()
        return affected

    dense = np.asarray(matrix)
    non_finite = ~np.isfinite(dense)
    if not non_finite.any():
        return 0
    affected = int(non_finite.any(axis=0).sum())
    dense[non_finite] = 0.0
    adata.X = dense
    return affected


def _holds_integer_counts(matrix: Any) -> bool:
    """Whether ``matrix`` holds non-negative integer counts."""
    if matrix is None:
        return False
    is_int, has_negatives, _ = check_is_integer_counts(matrix)
    return bool(is_int and not has_negatives)


async def _preserve_raw_counts(
    adata, params: PreprocessingParameters, ctx: ToolContext
) -> tuple[str, bool, bool]:
    """Freeze raw counts and record the preprocessing input contract.

    ``adata.raw`` and ``layers['counts']`` are where count-based methods
    (SpaGCN, deconvolution, scVI, pseudobulk tests) read counts after
    normalization rewrites ``X``. Data that arrives already log-transformed
    often keeps its counts in ``layers['counts']`` without ``adata.raw``, so
    ``X`` is not copied over integer counts that already exist: when ``X`` is
    not counts, an integer ``layers['counts']`` is the source for both.

    Returns:
        ``(counts_source, counts_are_integer, x_is_counts)``: where
        ``layers['counts']`` came from, whether it holds integer counts, and
        whether ``X`` itself does.
    """
    import anndata as ad_module

    existing_layer = adata.layers["counts"] if "counts" in adata.layers else None
    layer_is_counts = _holds_integer_counts(existing_layer)
    x_is_counts = _holds_integer_counts(adata.X)

    if adata.raw is None:
        raw_source = (
            existing_layer
            if existing_layer is not None and layer_is_counts and not x_is_counts
            else adata.X
        )
        assert raw_source is not None
        adata.raw = ad_module.AnnData(
            X=raw_source.copy(),
            var=adata.var,
            obs=adata.obs.copy(),
            uns={},
        )
    raw_is_counts = _holds_integer_counts(adata.raw.X)

    if layer_is_counts:
        counts_source = "layers['counts']"
    elif adata.raw.shape == adata.shape and (raw_is_counts or not x_is_counts):
        adata.layers["counts"] = adata.raw.X
        counts_source = "raw"
    elif (
        raw_is_counts
        and not x_is_counts
        and adata.var_names.isin(adata.raw.var_names).all()
    ):
        # adata.raw keeps more genes than X; take the current genes by name.
        adata.layers["counts"] = adata.raw[:, adata.var_names].X.copy()
        counts_source = "raw"
    else:
        adata.layers["counts"] = adata.X.copy()
        counts_source = "X"
    counts_are_integer = {
        "layers['counts']": layer_is_counts,
        "raw": raw_is_counts,
        "X": x_is_counts,
    }[counts_source]

    if not (layer_is_counts or raw_is_counts or x_is_counts):
        await ctx.warning(
            "No integer counts were found in adata.X, adata.raw or "
            "adata.layers['counts'], so adata.raw and layers['counts'] hold the "
            "input expression, which is not counts. Methods that model counts "
            "(SpaGCN, deconvolution, scVI, pseudobulk tests) will reject it or "
            "misread it. Load the raw counts to use them."
        )

    adata.uns["preprocessing"] = {
        # The full parameter set, so analyses that re-run this recipe on
        # resampled counts (spatial-domain parameter selection) can replay it.
        "parameters": json.dumps(params.model_dump(mode="json")),
        "normalization": params.normalization,
        "raw_preserved": True,
        "counts_layer": True,
        "counts_source": counts_source,
        "n_genes_before_norm": adata.n_vars,
        "gene_annotations": {
            "mt_column": "mt" if "mt" in adata.var.columns else None,
            "ribo_column": "ribo" if "ribo" in adata.var.columns else None,
            "n_mt_genes": (
                int(adata.var["mt"].sum()) if "mt" in adata.var.columns else 0
            ),
            "n_ribo_genes": (
                int(adata.var["ribo"].sum()) if "ribo" in adata.var.columns else 0
            ),
        },
    }
    return counts_source, counts_are_integer, x_is_counts


# Normalizations whose model starts from counts. scVI reads layers['counts']
# itself; 'none' leaves X as it is.
_COUNT_BASED_NORMALIZATIONS = frozenset({"log", "pearson_residuals", "sct"})

# log1p of library-size-normalized expression stays far below this
# (log1p(1e6) = 13.8 even for CPM), while counts or normalized but untransformed
# values reach it in any real dataset.
_LOG1P_MAX_VALUE = 20.0


def _looks_log_transformed(adata) -> bool:
    """Whether non-count ``X`` looks log1p-transformed already.

    Scanpy's ``log1p`` records itself in ``uns['log1p']``; data transformed
    elsewhere is recognized by its value range.
    """
    if "log1p" in adata.uns:
        return True
    X = adata.X
    if scipy.sparse.issparse(X):
        max_value = float(X.max()) if X.nnz else 0.0
    else:
        max_value = float(np.nanmax(X)) if np.size(X) else 0.0
    return max_value <= _LOG1P_MAX_VALUE


async def _select_normalization_input(
    adata,
    params: PreprocessingParameters,
    ctx: ToolContext,
    counts_source: str,
    counts_are_integer: bool,
    x_is_counts: bool,
) -> str:
    """Put counts in ``X`` before a count-based normalization reads it.

    Data loaded already log-normalized keeps its counts beside ``X``. Log
    normalization, Pearson residuals and SCTransform all model counts, so they
    start from those counts. Without counts anywhere, log normalization of data
    that is already log-transformed would transform it a second time, so it is
    refused.

    Returns:
        The matrix the normalization starts from: ``"X"``, ``"raw"`` or
        ``"layers['counts']"``.
    """
    if params.normalization not in _COUNT_BASED_NORMALIZATIONS or x_is_counts:
        return "X"
    if counts_are_integer:
        counts = adata.layers["counts"]
        # Normalization rewrites X in place; an integer dtype would truncate.
        adata.X = (
            counts.copy()
            if np.issubdtype(counts.dtype, np.floating)
            else counts.astype(np.float32)
        )
        # X no longer holds the log1p values scanpy may have recorded.
        adata.uns.pop("log1p", None)
        source_label = (
            "adata.raw" if counts_source == "raw" else "adata.layers['counts']"
        )
        await ctx.warning(
            f"adata.X is not integer counts, so normalization="
            f"'{params.normalization}' started from the integer counts in "
            f"{source_label}."
        )
        return counts_source
    if params.normalization == "log" and _looks_log_transformed(adata):
        raise DataError(
            "normalization='log' would log-transform adata.X a second time: it is "
            "not integer counts and looks log-normalized already (adata.uns"
            f"['log1p'] is set or no value exceeds {_LOG1P_MAX_VALUE:g}), and no integer "
            "counts were found in adata.raw or adata.layers['counts']. Use "
            "normalization='none' to keep the existing normalization, or load "
            "the raw counts (in adata.X, adata.raw or adata.layers['counts'])."
        )
    return "X"


# Representations derived from the expression matrix: a PCA of one matrix
# does not describe another, and everything built on it inherits that. The
# spatial graph (spatial_connectivities/distances, uns['spatial_neighbors']),
# obsm['spatial'] and histology are built from coordinates and are kept.
_EXPRESSION_DERIVED_OBSM = ("X_pca", "X_umap", "X_tsne", "X_diffmap")
_EXPRESSION_DERIVED_UNS = ("neighbors", "pca", "umap", "tsne", "diffmap_evals")
_EXPRESSION_DERIVED_OBSP = ("connectivities", "distances")
# Clusterings of the expression graph that compute_embeddings reuses by key.
_GRAPH_CLUSTERINGS = ("leiden", "louvain")


def _graph_clustering_keys(adata: Any) -> tuple[list[str], list[str]]:
    """obs columns holding clusterings of the expression neighbour graph.

    Returns:
        ``(recorded, unrecorded)``. ``recorded`` are the columns
        compute_embeddings wrote, as listed in
        ``uns['embeddings_<method>_metadata']``. ``unrecorded`` are columns
        under the default keys ``leiden`` and ``louvain`` with no such record:
        compute_embeddings would reuse them by name, but they may be a
        user's curated labels.
    """
    recorded: list[str] = []
    for method in _GRAPH_CLUSTERINGS:
        metadata = adata.uns.get(f"embeddings_{method}_metadata")
        if isinstance(metadata, dict):
            for key in metadata.get("results_keys", {}).get("obs", []):
                if key in adata.obs and key not in recorded:
                    recorded.append(key)
    unrecorded = [
        key for key in _GRAPH_CLUSTERINGS if key in adata.obs and key not in recorded
    ]
    return recorded, unrecorded


async def _discard_stale_embeddings(
    adata: Any, ctx: ToolContext, reason: str
) -> tuple[list[str], list[str]]:
    """Drop embeddings, graphs and graph clusterings of the previous expression.

    AnnData only checks that ``obsm`` matches the number of observations, so a
    PCA of 19,000 genes, or of the expression before normalization, stays
    attached — and usable — after preprocessing rewrites X. compute_embeddings
    would report it as already existing, and every neighbour graph, UMAP and
    clustering built on it would describe a matrix the dataset no longer holds.

    Clusterings compute_embeddings recorded are dropped with their metadata.
    A ``leiden``/``louvain`` column without that record is kept, since it may
    be curated, and returned as stale: compute_embeddings recomputes the key
    and keeps the old labels under ``<key>_before_preprocess``.

    Returns:
        The dropped entries, as ``"obsm['X_pca']"``-style names, and the
        obs keys kept but flagged as stale.
    """
    dropped: list[str] = []
    recorded, stale = _graph_clustering_keys(adata)
    for key in recorded:
        del adata.obs[key]
        dropped.append(f"obs['{key}']")
    for key in _EXPRESSION_DERIVED_OBSM:
        if key in adata.obsm:
            del adata.obsm[key]
            dropped.append(f"obsm['{key}']")
    for key in _EXPRESSION_DERIVED_OBSP:
        if key in adata.obsp:
            del adata.obsp[key]
            dropped.append(f"obsp['{key}']")
    # scanpy's record of a clustering goes with its column.
    uns_keys = (
        list(_EXPRESSION_DERIVED_UNS)
        + [f"embeddings_{method}_metadata" for method in _GRAPH_CLUSTERINGS]
        + [method for method in _GRAPH_CLUSTERINGS if method not in stale]
    )
    for key in uns_keys:
        if key in adata.uns:
            del adata.uns[key]
            dropped.append(f"uns['{key}']")

    if dropped:
        await ctx.warning(
            f"Discarded {', '.join(dropped)} because {reason}, so they no "
            "longer describe the expression matrix. Run compute_embeddings "
            "again before clustering or spatial analysis."
        )
    if stale:
        names = ", ".join(f"obs['{key}']" for key in stale)
        await ctx.warning(
            f"Kept {names} although {reason}: nothing records how it was made, "
            "so it may be curated labels, but if it is a clustering of the old "
            "neighbour graph it is out of date. It is listed in "
            "uns['preprocessing']['stale_clusterings']; compute_embeddings "
            "recomputes it and keeps the old labels as obs['<key>_before_"
            "preprocess']."
        )
    return dropped, stale


async def _select_and_subsample_genes(
    adata,
    params: PreprocessingParameters,
    ctx: ToolContext,
):
    """Select HVGs, apply exclusions, and honor explicit gene subsampling."""
    requested_gene_count = params.subsample_genes
    use_sct_hvgs = (
        params.normalization == "sct" and "highly_variable" in adata.var.columns
    )
    if use_sct_hvgs:
        current_mask = adata.var["highly_variable"].to_numpy(dtype=bool)
        current_count = int(current_mask.sum())
        n_hvgs = (
            min(requested_gene_count, current_count)
            if requested_gene_count is not None
            else current_count
        )
        if 0 < n_hvgs < current_count:
            selected_idx = np.flatnonzero(current_mask)
            if "sct_residual_variance" in adata.var.columns:
                residual_var = adata.var["sct_residual_variance"].to_numpy()
                selected_scores = residual_var[selected_idx]
                top_local = np.argpartition(selected_scores, -n_hvgs)[-n_hvgs:]
                selected_idx = selected_idx[top_local]
            else:
                selected_idx = selected_idx[:n_hvgs]
            new_mask = np.zeros(adata.n_vars, dtype=bool)
            new_mask[selected_idx] = True
            adata.var["highly_variable"] = new_mask
    else:
        n_hvgs = (
            min(requested_gene_count, adata.n_vars - 1, params.n_hvgs)
            if requested_gene_count is not None
            else min(params.n_hvgs, adata.n_vars - 1)
        )
        # subsample_genes selects from the highly variable set, so it cannot
        # exceed it. Asking for 3000 genes with the default n_hvgs=2000 quietly
        # returned 1988; the count was reported, but not the reason it was not
        # the one requested.
        if requested_gene_count is not None and n_hvgs < requested_gene_count:
            await ctx.warning(
                f"subsample_genes={requested_gene_count} exceeds the "
                f"{n_hvgs} genes available to select from, so {n_hvgs} were "
                "kept. Genes are chosen out of the highly variable set: raise "
                "n_hvgs to make a larger subsample possible."
            )

    if n_hvgs <= 0:
        n_hvgs = 1
        await ctx.warning(
            "Computed n_hvgs=0; forcing to 1 to avoid selecting all genes."
        )

    if not use_sct_hvgs:
        if adata.n_vars < 100:
            if requested_gene_count is not None and n_hvgs < adata.n_vars:
                select_hvgs_by_variance(adata, n_hvgs)
            else:
                adata.var["highly_variable"] = True
                if "n_hvgs" in params.model_fields_set and params.n_hvgs < adata.n_vars:
                    await ctx.warning(
                        f"n_hvgs={params.n_hvgs} was not applied: panels under "
                        f"100 genes keep all {adata.n_vars} genes as highly "
                        "variable. Set subsample_genes to select a subset."
                    )
        else:
            # Scanpy's default mean-dispersion binning reads adata.X as
            # log-normalized expression. Pearson residuals are neither: they
            # are signed, centred near zero, and their mean carries no
            # expression level, so the binning ranks noise. Residual variance
            # computed from the counts is the variability measure that belongs
            # to this normalization (Lause et al. 2021).
            hvg_kwargs: dict[str, Any] = {}
            if params.normalization == "pearson_residuals" and "counts" in adata.layers:
                hvg_kwargs = {"flavor": "pearson_residuals", "layer": "counts"}
            try:
                used_variance_fallback = ensure_highly_variable_genes(
                    adata, n_hvgs, **hvg_kwargs
                )
            except Exception as exc:
                raise ProcessingError(
                    f"HVG selection failed: {exc}. "
                    f"Data: {adata.n_obs}×{adata.n_vars}, requested: {n_hvgs} HVGs."
                ) from exc
            if used_variance_fallback:
                await ctx.warning(
                    "Scanpy HVG binning was unusable on this data; "
                    "selected HVGs by finite variance instead."
                )

    if params.remove_mito_genes and "mt" in adata.var.columns:
        adata.var.loc[adata.var["mt"], "highly_variable"] = False
    if params.remove_ribo_genes and "ribo" in adata.var.columns:
        adata.var.loc[adata.var["ribo"], "highly_variable"] = False
    if "highly_variable" not in adata.var:
        raise ProcessingError(
            "HVG selection failed: no highly_variable annotations were produced."
        )

    selected_count = int(adata.var["highly_variable"].sum())
    if selected_count == 0:
        raise DataError(
            "HVG selection produced no usable genes. Check the normalization, "
            "HVG, and mitochondrial/ribosomal exclusion parameters."
        )
    if selected_count < adata.n_vars and adata.n_vars < 500:
        await ctx.warning(
            f"Using {selected_count} of {adata.n_vars} available genes in a small panel.\n"
            "   • Small panels are already curated and often benefit from retaining all genes\n"
            "   • Consider increasing n_hvgs or removing subsample_genes\n"
            f"   • Current dataset: {adata.n_obs} cells × {adata.n_vars} total genes"
        )
    elif adata.n_vars >= 500 and selected_count < 500:
        await ctx.warning(
            f"Using only {selected_count} HVGs is below the recommended minimum of 500 genes.\n"
            "   • Literature consensus: 500-5000 genes (typical: 1000-2000)\n"
            "   • Low gene counts may lead to unstable clustering results\n"
            "   • Recommended: Use n_hvgs=1000-2000 for most analyses\n"
            f"   • Current dataset: {adata.n_obs} cells × {adata.n_vars} total genes"
        )
    if requested_gene_count is not None and requested_gene_count < adata.n_vars:
        adata = adata[:, adata.var["highly_variable"]].copy()
    return adata


async def _scale_preprocessed_data(
    adata,
    params: PreprocessingParameters,
    ctx: ToolContext,
) -> tuple[Any, bool, str | None]:
    """Apply scaling transactionally so failure leaves expression unchanged."""
    if not params.scale:
        return adata, False, None
    try:
        # Scaling rewrites X and adds var['mean'] and var['std'], so only X
        # needs its own copy; raw and layers stay shared.
        candidate = annotation_candidate(adata)
        candidate.X = adata.X.copy()
        sc.pp.scale(candidate, max_value=params.scale_max_value)
        values = (
            candidate.X.data
            if scipy.sparse.issparse(candidate.X)
            else np.asarray(candidate.X)
        )
        if not np.isfinite(values).all():
            raise ProcessingError("Scaling produced non-finite expression values")
        return candidate, True, None
    except Exception as exc:
        await ctx.warning(f"Scaling failed: {exc}. Continuing without scaling.")
        return adata, False, str(exc)


async def _warn_inapplicable_parameters(
    params: PreprocessingParameters,
    ctx: ToolContext,
) -> None:
    """Warn when an explicitly set parameter cannot affect this normalization."""
    explicit = params.model_fields_set
    if (
        "normalize_target_sum" in explicit
        and params.normalize_target_sum is not None
        and params.normalization != "log"
    ):
        await ctx.warning(
            f"normalize_target_sum={params.normalize_target_sum:g} applies only to "
            f"normalization='log' and was ignored for '{params.normalization}'."
        )
    if "n_hvgs" in explicit and params.normalization == "sct":
        await ctx.warning(
            f"n_hvgs={params.n_hvgs} was ignored: with normalization='sct' the "
            "highly variable genes are the top sct_var_features_n="
            f"{params.sct_var_features_n} genes by residual variance."
        )
    if (
        params.normalization == "sct"
        and params.sct_method == "fix-slope"
        and not params.sct_exclude_poisson
    ):
        await ctx.warning(
            "sct_exclude_poisson=False has no effect with sct_method='fix-slope': "
            "sctransform's v2 model always excludes Poisson genes. Use "
            "sct_method='offset' to keep them in the regularization."
        )


async def preprocess_data(
    data_id: str,
    ctx: ToolContext,
    params: PreprocessingParameters | None = None,
) -> PreprocessingResult:
    """Preprocess spatial transcriptomics data

    Args:
        data_id: Dataset ID
        ctx: Tool context for data access and logging
        params: Preprocessing parameters

    Returns:
        Preprocessing result summary
    """
    if params is None:
        params = PreprocessingParameters()
    await _warn_inapplicable_parameters(params, ctx)

    # Work on a copy and commit via ctx.set_adata only after all steps succeed.
    source_adata = await ctx.get_adata(data_id)

    # Standardize data format at the entry point
    try:
        adata = standardize_adata(source_adata, copy=True)
    except Exception as e:
        await ctx.warning(
            f"Data standardization failed: {e}. Proceeding with original data."
        )
        adata = source_adata.copy()

    # Validate input data
    if adata.n_obs == 0 or adata.n_vars == 0:
        raise DataError(
            f"Dataset {data_id} is empty: {adata.n_obs} cells, {adata.n_vars} genes"
        )

    # Handle duplicate gene names (must be done before gene-based operations)
    await ensure_unique_var_names_async(adata, ctx, "data")
    input_genes = adata.var_names.copy()

    mito_pct_col, base_qc_metrics = _calculate_qc_metrics(adata)
    qc_metrics: dict[str, int | float | bool | str] = dict(base_qc_metrics)
    adata = await _filter_and_subsample(
        adata,
        params,
        ctx,
        qc_metrics,
        mito_pct_col,
    )
    adata = await _run_scrublet(adata, params, ctx, qc_metrics)
    counts_source, counts_are_integer, x_is_counts = await _preserve_raw_counts(
        adata, params, ctx
    )
    adata.uns["preprocessing"]["normalization_input"] = (
        await _select_normalization_input(
            adata, params, ctx, counts_source, counts_are_integer, x_is_counts
        )
    )

    # Update QC metrics after filtering
    qc_metrics.update(
        {
            "n_cells_after_filtering": int(adata.n_obs),
            "n_genes_after_filtering": int(adata.n_vars),
        }
    )

    # 3. Normalize data
    # Log normalization configuration (developer log)
    norm_config = {
        "Method": params.normalization,
        "Target sum": (
            f"{params.normalize_target_sum:.0f}"
            if params.normalize_target_sum is not None
            else "ADAPTIVE (using median counts)"
        ),
    }
    if params.scale:
        norm_config["Scale clipping"] = (
            f"±{params.scale_max_value} SD"
            if params.scale_max_value is not None
            else "NONE (preserving all outliers)"
        )
    ctx.log_config("Normalization Configuration", norm_config)

    if params.normalization == "log":
        # Standard log normalization
        # Check if data appears to be already normalized
        X_sample = sample_expression_values(adata)

        # Check for negative values (indicates already log-normalized data)
        if np.any(X_sample < 0):
            error_msg = (
                "Log normalization requires non-negative data (raw or normalized counts). "
                "Data contains negative values, suggesting it has already been log-normalized. "
                "Options:\n"
                "• Use normalization='none' if data is already pre-processed\n"
                "• Load raw count data instead of processed data\n"
                "• Remove the log transformation from your data before re-processing"
            )
            raise DataError(error_msg)

        if params.normalize_target_sum is not None:
            sc.pp.normalize_total(adata, target_sum=params.normalize_target_sum)
        else:
            # Calculate median for adaptive normalization
            calculated_median = np.median(np.array(adata.X.sum(axis=1)).flatten())
            sc.pp.normalize_total(adata, target_sum=calculated_median)
        sc.pp.log1p(adata)
    elif params.normalization == "sct":
        # SCTransform v2 variance-stabilizing normalization via R's sctransform
        # Validate the count contract before loading the optional R runtime.
        X_sample = sample_expression_values(adata)
        if np.any((X_sample % 1) != 0):
            raise DataError(
                "SCTransform requires raw count data (integers). "
                "Use normalization='log' for normalized data."
            )

        try:
            r_env = validate_r_environment(
                ctx, required_packages=["sctransform", "Matrix"]
            )
        except DependencyError as e:
            full_error = (
                f"SCTransform requires R and the sctransform package.\n\n"
                f"ERROR: {e}\n\n"
                "INSTALLATION:\n"
                "  1. Install R 4.5+ (https://cran.r-project.org/)\n"
                "  2. In R: install.packages('sctransform')\n"
                "  3. pip install 'chatspatial[r-backends]'\n\n"
                "ALTERNATIVES:\n"
                "• Use normalization='pearson_residuals' (built-in, similar results)\n"
                "• Use normalization='log' (standard method)"
            )
            raise DependencyError(full_error) from e

        # Map method parameter to vst.flavor
        vst_flavor = "v2" if params.sct_method == "fix-slope" else "v1"

        try:
            # Note: counts layer is already created earlier in this preprocessing workflow.
            # It will be properly subsetted if SCT filters genes
            # Convert to sparse CSC matrix (genes × cells) for R's dgCMatrix
            counts_sparse = scipy.sparse.csc_matrix(adata.X.T)
            # sctransform models log(total UMI) per cell and stops with
            # 'cell attribute "log_umi" contains NA, NaN, or infinite value'
            # on a cell without counts.
            n_empty_cells = int(
                np.count_nonzero(np.asarray(counts_sparse.sum(axis=0)).ravel() <= 0)
            )
            if n_empty_cells:
                raise DataError(
                    f"SCTransform cannot model {n_empty_cells} observations with "
                    "zero total counts. Remove them first, e.g. with "
                    "filter_cells_min_genes."
                )

            # Keep the complete R session under one lock and conversion context.
            with r_env.local_context(numpy=True) as r_context:
                ro = r_env.robjects
                r_context["sp_data"] = counts_sparse.data.astype(np.float64)
                r_context["sp_indices"] = counts_sparse.indices.astype(np.int32)
                r_context["sp_indptr"] = counts_sparse.indptr.astype(np.int32)
                r_context["n_genes"] = counts_sparse.shape[0]
                r_context["n_cells"] = counts_sparse.shape[1]
                r_context["gene_names"] = ro.StrVector(adata.var_names.tolist())
                r_context["cell_names"] = ro.StrVector(adata.obs_names.tolist())
                r_context["vst_flavor"] = vst_flavor
                # sctransform's v2 flavor replaces n_cells=NULL with 2000, so
                # "None = all cells" has to be spelled out as the cell count.
                r_context["n_cells_param"] = (
                    params.sct_n_cells
                    if params.sct_n_cells is not None
                    else int(counts_sparse.shape[1])
                )
                r_context["exclude_poisson_param"] = bool(params.sct_exclude_poisson)

                # Reconstruct sparse matrix and run SCTransform in R.
                ro.r(
                    """
                # Create dgCMatrix from components
                umi_matrix <- new(
                    "dgCMatrix",
                    x = as.numeric(sp_data),
                    i = as.integer(sp_indices),
                    p = as.integer(sp_indptr),
                    Dim = as.integer(c(n_genes, n_cells)),
                    Dimnames = list(gene_names, cell_names)
                )

                # Run SCTransform
                suppressWarnings({
                    vst_result <- sctransform::vst(
                        umi = umi_matrix,
                        vst.flavor = vst_flavor,
                        return_gene_attr = TRUE,
                        return_cell_attr = TRUE,
                        n_cells = n_cells_param,
                        exclude_poisson = exclude_poisson_param,
                        verbosity = 0
                    )
                })

                # Convert output to dense matrix for transfer
                pearson_residuals <- as.matrix(vst_result$y)
                residual_variance <- vst_result$gene_attr$residual_variance
                # Extract gene names that survived SCTransform filtering
                kept_genes <- rownames(vst_result$y)
            """
                )

                pearson_residuals = np.array(ro.r("pearson_residuals"))
                residual_variance = np.array(ro.r("residual_variance"))
                kept_genes = list(ro.r("kept_genes"))

            # CRITICAL FIX: Subset adata to match genes returned by SCTransform
            # R's sctransform internally filters genes, so we need to subset
            n_genes_before_sct = adata.n_vars
            if len(kept_genes) != adata.n_vars:
                n_filtered = adata.n_vars - len(kept_genes)
                # Subset adata to keep only genes returned by SCTransform
                adata = adata[:, kept_genes].copy()
                await ctx.warning(
                    f"SCTransform removed {n_filtered} of {n_genes_before_sct} "
                    "genes detected in fewer than 5 cells (sctransform's "
                    "min_cells); they are absent from the normalized data."
                )
            else:
                n_filtered = 0

            # Transpose back to cells × genes for AnnData format
            adata.X = pearson_residuals.T

            # Store SCTransform metadata
            adata.uns["sctransform"] = {
                "method": params.sct_method,
                "vst_flavor": vst_flavor,
                "var_features_n": params.sct_var_features_n,
                "exclude_poisson": params.sct_exclude_poisson,
                "n_cells": params.sct_n_cells,
                "n_genes_before": n_genes_before_sct,
                "n_genes_after": len(kept_genes),
                "n_genes_filtered_by_sct": n_filtered,
            }

            # Mark highly variable genes based on residual variance
            # Now adata has been subset, so residual_variance should match adata.n_vars
            if len(residual_variance) != adata.n_vars:
                error_msg = (
                    f"Dimension mismatch after SCTransform: "
                    f"residual_variance has {len(residual_variance)} values "
                    f"but adata has {adata.n_vars} genes"
                )
                raise ProcessingError(error_msg)

            adata.var["sct_residual_variance"] = residual_variance

            # Select top N genes by residual variance
            n_hvg = min(params.sct_var_features_n, len(residual_variance))
            adata.var["highly_variable"] = False
            if n_hvg >= len(residual_variance):
                adata.var["highly_variable"] = True
            elif n_hvg > 0:
                top_hvg_indices = np.argpartition(residual_variance, -n_hvg)[-n_hvg:]
                adata.var.iloc[
                    top_hvg_indices, adata.var.columns.get_loc("highly_variable")
                ] = True

        except MemoryError as e:
            raise MemoryError(
                f"Memory error for SCTransform on {adata.n_obs}×{adata.n_vars} matrix. "
                f"Use normalization='log' or subsample data."
            ) from e
        except ChatSpatialError:
            raise
        except Exception as e:
            raise ProcessingError(f"SCTransform failed: {e}") from e
    elif params.normalization == "pearson_residuals":
        # Modern Pearson residuals normalization (recommended for UMI data)

        # Check if method is available
        if not hasattr(sc.experimental.pp, "normalize_pearson_residuals"):
            error_msg = (
                "Pearson residuals normalization not available (requires scanpy>=1.9.0).\n"
                "Options:\n"
                "• Install newer scanpy: pip install 'scanpy>=1.9.0'\n"
                "• Use log normalization instead: params.normalization='log'\n"
                "• Skip normalization if data is pre-processed: params.normalization='none'"
            )
            raise DependencyError(error_msg)

        # Check if data appears to be raw counts
        X_sample = sample_expression_values(adata)

        # Check for non-integer values (indicates normalized data)
        if np.any((X_sample % 1) != 0):
            raise DataError(
                "Pearson residuals requires raw count data (integers). "
                "adata.X contains non-integer values and no integer counts were "
                "found in adata.raw or adata.layers['counts']. Use "
                "normalization='none' if the data is already normalized, or "
                "load the raw counts (in adata.X, adata.raw or "
                "adata.layers['counts'])."
            )

        # Execute normalization
        try:
            # Apply Pearson residuals normalization (to all genes)
            # Note: High variable gene selection happens later in the pipeline
            _normalize_pearson_residuals_in_blocks(adata)

            # A gene with no counts in the analyzed cells has an expected count
            # of zero, so its residual is 0/0 and comes back NaN. The value the
            # statistic is reaching for is defined: nothing was observed and
            # nothing was expected, which is no deviation at all. Gene
            # filtering normally removes such genes, so this is the guard for
            # the configurations where it does not.
            n_undefined = _zero_non_finite_residuals(adata)
            if n_undefined:
                await ctx.warning(
                    f"{n_undefined} gene(s) have no counts in the analyzed "
                    "cells, so their Pearson residuals were undefined (0/0) and "
                    "are reported as 0. Raise filter_genes_min_cells to drop "
                    "them instead."
                )
        except MemoryError as e:
            raise MemoryError(
                f"Insufficient memory for Pearson residuals on {adata.n_obs}×{adata.n_vars} matrix. "
                "Try reducing n_hvgs or use 'log' normalization."
            ) from e
        except Exception as e:
            raise ProcessingError(
                f"Pearson residuals normalization failed: {e}. "
                "Consider using 'log' normalization instead."
            ) from e
    elif params.normalization == "none":
        # Explicitly skip normalization

        # CRITICAL: Raw integer counts MUST NOT go through standard HVG selection.
        # Use check_is_integer_counts (same validator as scVI) instead of
        # ad-hoc heuristic — low-depth platforms (MERFISH, Xenium) have
        # max values well below 100 but are still raw counts.
        is_int, _, _ = check_is_integer_counts(adata.X)
        if is_int:
            raise DataError(
                "STATISTICAL ERROR: Cannot perform HVG selection on raw counts "
                "with normalization='none'.\n\n"
                "Your data contains integer counts, indicating raw (unnormalized) "
                "data. HVG selection on raw counts is statistically invalid "
                "because count variance scales non-linearly with expression "
                "level.\n\n"
                "REQUIRED ACTIONS:\n"
                "Option 1 (Recommended): Use normalization='log' for standard "
                "log-normalization\n"
                "Option 2: Use normalization='pearson_residuals' for "
                "variance-stabilizing normalization\n"
                "Option 3: Pre-normalize your data externally, then reload"
            )
    elif params.normalization == "scvi":
        # scVI deep learning-based normalization
        # Uses variational autoencoder to learn latent representation
        # Validate counts layer (created earlier) for scVI's count-based model
        is_int, has_neg, _ = check_is_integer_counts(adata.layers["counts"])
        if has_neg:
            raise DataError(
                "scVI requires non-negative count data. "
                "The counts layer contains negative values, "
                "indicating already-normalized data."
            )
        if not is_int:
            import logging

            logging.getLogger(__name__).warning(
                "scVI expects integer count data but the counts layer "
                "contains non-integer values. This may indicate "
                "pre-normalized data; results may be suboptimal."
            )

        scvi = require("scvi", ctx, feature="scVI normalization")

        try:
            # Note: counts layer is already created earlier in this preprocessing workflow.
            # scVI requires this layer for proper count-based modeling

            # scvi-tools refuses to early-stop on the validation ELBO without
            # a validation set, so train_size=1.0 has to switch it off.
            early_stopping = params.scvi_early_stopping
            if early_stopping and params.scvi_train_size >= 1.0:
                early_stopping = False
                await ctx.warning(
                    "scvi_train_size=1.0 leaves no validation cells, so early "
                    f"stopping was disabled and scVI trains for all "
                    f"{params.scvi_max_epochs} epochs."
                )

            # Initial weights, the train/validation split, minibatch order and
            # the latent samples behind the normalized expression come from
            # scvi-tools' seed, which is unset by default; they run under a
            # fixed one.
            with scvi_seed(scvi):
                # Setup AnnData for scVI using the pre-saved counts layer
                scvi.model.SCVI.setup_anndata(
                    adata,
                    layer="counts",
                    batch_key=(
                        params.batch_key
                        if params.batch_key in adata.obs.columns
                        else None
                    ),
                )

                # Create scVI model with user-specified parameters
                scvi_model = scvi.model.SCVI(
                    adata,
                    n_hidden=params.scvi_n_hidden,
                    n_latent=params.scvi_n_latent,
                    n_layers=params.scvi_n_layers,
                    dropout_rate=params.scvi_dropout_rate,
                    gene_likelihood=params.scvi_gene_likelihood,
                )

                # Train the model with user-configurable parameters
                scvi_model.train(
                    max_epochs=params.scvi_max_epochs,
                    early_stopping=early_stopping,
                    early_stopping_patience=params.scvi_early_stopping_patience,
                    early_stopping_monitor="elbo_validation",
                    train_size=params.scvi_train_size,
                )

                # Get latent representation (replaces PCA)
                adata.obsm["X_scvi"] = scvi_model.get_latent_representation()

                # Get normalized expression for downstream analysis
                # This is the denoised, batch-corrected expression
                normalized_expr = scvi_model.get_normalized_expression(
                    library_size=1e4  # Normalize to 10k counts
                )
            # Store as dense array (normalized expression is typically dense)
            if hasattr(normalized_expr, "values"):
                adata.X = normalized_expr.values
            else:
                adata.X = np.array(normalized_expr)

            # Apply log1p for downstream compatibility
            adata.X = np.log1p(adata.X)

            # Store scVI metadata
            adata.uns["scvi"] = {
                "n_hidden": params.scvi_n_hidden,
                "n_latent": params.scvi_n_latent,
                "n_layers": params.scvi_n_layers,
                "dropout_rate": params.scvi_dropout_rate,
                "gene_likelihood": params.scvi_gene_likelihood,
                "training_completed": True,
                "random_seed": SCVI_RANDOM_SEED,
            }
            qc_metrics["scvi_random_seed"] = SCVI_RANDOM_SEED

        except Exception as e:
            raise ProcessingError(f"scVI normalization failed: {e}") from e
    else:
        # Catch unknown normalization methods
        valid_methods = ["log", "sct", "pearson_residuals", "none", "scvi"]
        raise ParameterError(
            f"Unknown normalization method: '{params.normalization}'. "
            f"Valid options are: {', '.join(valid_methods)}"
        )

    adata = await _select_and_subsample_genes(adata, params, ctx)
    adata, scale_applied, scale_error = await _scale_preprocessed_data(
        adata,
        params,
        ctx,
    )

    qc_metrics["scale_requested"] = params.scale
    qc_metrics["scale_applied"] = scale_applied
    if scale_error is not None:
        qc_metrics["scale_error"] = scale_error

    # Store only metadata describing work completed by preprocessing.
    # Embedding and clustering parameters belong to compute_embeddings.
    # Embeddings that arrived with the data (or an earlier run) describe X as
    # it was. They stay valid only if X was left as it is: no normalization,
    # no scaling and the same genes.
    stale_reasons = []
    if params.normalization != "none":
        stale_reasons.append(f"normalization='{params.normalization}' rewrote X")
    if scale_applied:
        stale_reasons.append("scaling rewrote X")
    if not adata.var_names.equals(input_genes):
        stale_reasons.append("gene filtering or selection changed the genes of X")
    discarded, stale_clusterings = (
        await _discard_stale_embeddings(adata, ctx, " and ".join(stale_reasons))
        if stale_reasons
        else ([], [])
    )
    adata.uns["preprocessing"]["discarded_embeddings"] = discarded
    adata.uns["preprocessing"]["stale_clusterings"] = stale_clusterings
    adata.uns["preprocessing"]["completed"] = True
    adata.uns["preprocessing"]["scale_requested"] = params.scale
    adata.uns["preprocessing"]["scale_applied"] = scale_applied
    if scale_error is not None:
        adata.uns["preprocessing"]["scale_error"] = scale_error

    # clusters=0 indicates that compute_embeddings has not run yet.
    result = PreprocessingResult(
        data_id=data_id,
        n_cells=adata.n_obs,
        n_genes=adata.n_vars,
        n_hvgs=(
            int(sum(adata.var.highly_variable)) if "highly_variable" in adata.var else 0
        ),
        clusters=0,
        qc_metrics=qc_metrics,
    )
    await ctx.set_adata(data_id, adata)
    return result
