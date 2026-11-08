"""
RCTD (Robust Cell Type Decomposition) deconvolution method.

RCTD performs robust decomposition of cell type mixtures using either
the original spacexr R package or the rctd-py PyTorch implementation.
"""

import os
import re
import socket
import subprocess
import tempfile
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from ...utils.dependency_manager import validate_r_environment
from ...utils.exceptions import (
    ChatSpatialError,
    DataError,
    ParameterError,
    ProcessingError,
)
from .base import (
    R_RANDOM_SEED,
    PreparedDeconvolutionData,
    create_deconvolution_stats,
    seeded_r_code,
)

_VALID_MODES = frozenset({"full", "doublet", "multi"})
# Which spacexr result each mode's proportions are read from. Doublet-mode
# spots classified "reject" have no confident one- or two-type fit, so they
# take the full fit that spacexr also computes for every spot.
_RCTD_WEIGHT_SOURCES = {
    "full": "results$weights (unconstrained full fit)",
    "doublet": (
        "results$weights_doublet for singlet/doublet spots; "
        "results$weights (full fit) for spots classified 'reject' or whose "
        "first/second type is unresolved"
    ),
    "multi": "results[[i]]$sub_weights",
}
# spacexr::check_cell_types rejects cell-type names containing these characters.
_SPACEXR_PROHIBITED_CHARACTERS = ("/",)
# Doublet-mode proportions, built with index lookups that tolerate unresolved
# labels: a spot whose first or second type does not name a reference cell type
# (NA in results_df) takes the full fit instead of failing the whole run.
_RCTD_DOUBLET_EXTRACTION_CODE = r"""
results <- myRCTD@results
if (!all(c("weights_doublet", "results_df", "weights") %in% names(results))) {
    stop("Official doublet mode structures not found")
}
results_df <- results$results_df
weights_doublet <- as.matrix(results$weights_doublet)
full_weights <- as.matrix(results$weights)
cell_type_names <- myRCTD@cell_type_info$renorm[[2]]
spot_names <- rownames(results_df)
# spacexr builds whose gather_results uses sapply() name the second-type
# column "scond_type" (sic); older builds name it "second_type".
second_column <- intersect(c("second_type", "scond_type"), names(results_df))
required <- c("spot_class", "first_type")
if (!all(required %in% names(results_df)) || length(second_column) == 0L) {
    stop(
        "RCTD doublet results_df lacks spot_class/first_type/second_type ",
        "columns; found: ", paste(names(results_df), collapse = ", ")
    )
}
if (!all(c("first_type", "second_type") %in% colnames(weights_doublet))) {
    stop("RCTD weights_doublet lacks first_type/second_type columns")
}
weights_matrix <- matrix(
    0,
    nrow = length(spot_names),
    ncol = length(cell_type_names),
    dimnames = list(spot_names, cell_type_names)
)
spot_class <- as.character(results_df[["spot_class"]])
first_idx <- match(as.character(results_df[["first_type"]]), cell_type_names)
second_idx <- match(
    as.character(results_df[[second_column[[1L]]]]), cell_type_names
)
n_spots <- length(spot_names)
if (length(spot_class) != n_spots || length(first_idx) != n_spots ||
        length(second_idx) != n_spots || nrow(weights_doublet) != n_spots) {
    stop("RCTD doublet results have inconsistent lengths across spots")
}
is_doublet <- !is.na(spot_class) &
    spot_class %in% c("doublet_certain", "doublet_uncertain") &
    !is.na(first_idx) & !is.na(second_idx)
is_singlet <- !is.na(spot_class) & spot_class == "singlet" & !is.na(first_idx)
doublet_rows <- which(is_doublet)
weights_matrix[cbind(doublet_rows, first_idx[doublet_rows])] <-
    weights_doublet[doublet_rows, "first_type"]
second_rows <- doublet_rows[second_idx[doublet_rows] != first_idx[doublet_rows]]
weights_matrix[cbind(second_rows, second_idx[second_rows])] <-
    weights_doublet[second_rows, "second_type"]
singlet_rows <- which(is_singlet)
weights_matrix[cbind(singlet_rows, first_idx[singlet_rows])] <- 1.0
full_rows <- which(!is_doublet & !is_singlet)
if (length(full_rows) > 0L) {
    weights_matrix[full_rows, ] <- full_weights[
        spot_names[full_rows], cell_type_names, drop = FALSE
    ]
}
"""
# Multi-mode proportions: each spot's sub_weights on its selected types.
_RCTD_MULTI_EXTRACTION_CODE = r"""
results_list <- myRCTD@results
spot_names <- colnames(myRCTD@spatialRNA@counts)
cell_type_names <- myRCTD@cell_type_info$renorm[[2]]
n_spots <- length(spot_names)
n_cell_types <- length(cell_type_names)
weights_matrix <- matrix(0, nrow = n_spots, ncol = n_cell_types)
rownames(weights_matrix) <- spot_names
colnames(weights_matrix) <- cell_type_names
for(i in 1:n_spots) {
    spot_result <- results_list[[i]]
    predicted_types <- spot_result$cell_type_list
    proportions <- spot_result$sub_weights
    for(j in seq_along(predicted_types)) {
        cell_type <- predicted_types[j]
        if(cell_type %in% cell_type_names) {
            col_idx <- which(cell_type_names == cell_type)
            weights_matrix[i, col_idx] <- proportions[j]
        }
    }
}
"""
_RCTD_SUBPROCESS_CODE = r"""
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L) {
    stop("Expected input path, output path, and RCTD mode")
}
if (length(args) > 3L) {
    .libPaths(unique(c(args[4:length(args)], .libPaths())))
}
suppressPackageStartupMessages(library(spacexr))

input_bundle <- readRDS(args[[1L]])
if (!is.null(input_bundle$random_seed)) {
    assign(".Random.seed", input_bundle$random_seed, envir = .GlobalEnv)
}

myRCTD <- run.RCTD(input_bundle$rctd, doublet_mode = args[[3L]])
random_seed <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
saveRDS(list(rctd = myRCTD, random_seed = random_seed), args[[2L]])
"""


def normalize_rctd_weights(
    weights: pd.DataFrame,
    *,
    source: str,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Rescale RCTD weights to per-spot proportions, as spacexr's normalize_weights.

    RCTD fits non-negative weights without a sum-to-one constraint (full mode
    and the full fit inside doublet/multi mode use ``constrain = FALSE``), so the
    raw weights of a spot sum to the fraction of its counts the fitted profiles
    explain rather than to one. spacexr provides ``normalize_weights`` (divide
    each row by its sum) to turn them into cell-type proportions; this applies
    the same rule. Rows that sum to zero carry no composition and are left at
    zero (they mark spots the backend did not analyze).

    Args:
        weights: Spots x cell types non-negative weights.
        source: Which RCTD output the weights come from, recorded verbatim.

    Returns:
        Tuple of (row-normalized proportions, provenance record).
    """
    values = weights.to_numpy(dtype=float, copy=True)
    row_sums = values.sum(axis=1)
    positive = np.isfinite(row_sums) & (row_sums > 0)
    values[positive] = values[positive] / row_sums[positive, None]
    analyzed_sums = row_sums[positive]
    record: dict[str, Any] = {
        "rule": "per-spot sum-to-one (spacexr::normalize_weights)",
        "source": source,
        "n_spots_normalized": int(positive.sum()),
        "n_zero_weight_spots": int((np.isfinite(row_sums) & (row_sums <= 0)).sum()),
    }
    if analyzed_sums.size:
        record.update(
            raw_row_sum_min=float(analyzed_sums.min()),
            raw_row_sum_median=float(np.median(analyzed_sums)),
            raw_row_sum_max=float(analyzed_sums.max()),
        )
    normalized = pd.DataFrame(values, index=weights.index, columns=weights.columns)
    return normalized, record


def sanitize_rctd_cell_types(
    labels: pd.Series,
) -> tuple[pd.Series, dict[str, str]]:
    """Rename cell types that spacexr's ``check_cell_types`` would reject.

    spacexr refuses cell-type names containing ``/`` (common in atlas labels
    such as ``"L2/3 IT"``). Each such name is replaced by a unique name with
    ``_`` in place of ``/``; all other names pass through unchanged.

    Args:
        labels: Per-cell cell-type labels (strings).

    Returns:
        Tuple of (labels to hand to spacexr, mapping from the spacexr name back
        to the original name for every cell type).
    """
    originals = list(dict.fromkeys(str(label) for label in labels))
    taken = set(originals)
    to_r: dict[str, str] = {}
    for name in originals:
        if not any(char in name for char in _SPACEXR_PROHIBITED_CHARACTERS):
            to_r[name] = name
            continue
        base = name
        for char in _SPACEXR_PROHIBITED_CHARACTERS:
            base = base.replace(char, "_")
        candidate, suffix = base, 2
        while candidate in taken:
            candidate = f"{base}_{suffix}"
            suffix += 1
        taken.add(candidate)
        to_r[name] = candidate
    r_labels = pd.Series(
        [to_r[str(label)] for label in labels], index=labels.index, name=labels.name
    )
    return r_labels, {r_name: name for name, r_name in to_r.items()}


def align_rctd_weights_to_spots(
    weights: pd.DataFrame,
    obs_names: pd.Index,
) -> tuple[pd.DataFrame, np.ndarray]:
    """Expand RCTD weights to every input spot.

    ``create.RCTD`` drops spots below ``UMI_min`` (100 counts by default) before
    fitting, so spacexr returns weights only for the spots it kept. Dropped spots
    are restored as all-zero rows, matching the rctd-py backend, so one low-count
    spot no longer fails the run.

    Args:
        weights: Spots x cell types weights for the spots spacexr analyzed.
        obs_names: All spatial observation IDs passed to RCTD.

    Returns:
        Tuple of (weights for every spot in ``obs_names`` order, boolean mask of
        the spots spacexr analyzed).
    """
    expected = pd.Index(obs_names.map(str))
    aligned = weights.copy()
    aligned.index = aligned.index.map(str)
    if not aligned.index.is_unique:
        raise ProcessingError("RCTD returned duplicate spatial observation IDs.")
    unexpected = aligned.index.difference(expected)
    if len(unexpected):
        raise ProcessingError(
            f"RCTD returned {len(unexpected)} spot IDs that are not in the "
            "spatial dataset."
        )
    analyzed = np.asarray(expected.isin(aligned.index), dtype=bool)
    return aligned.reindex(expected, fill_value=0.0), analyzed


# spacexr runs its fits on PSOCK clusters (parallel::makeCluster). R fixes one
# port per process when the parallel package loads: 11000-11999, drawn from a
# fresh process's time-and-PID RNG state. Every cluster of that process reuses
# it, so two RCTD runs on one node collide with probability about 1/1000 per
# pair (on a 12-task array, about 6%), and the run whose cluster starts second
# fails with "port ... cannot be opened". Each worker therefore receives a port
# the operating system reports free, through R_PARALLEL_PORT, from the far
# larger ephemeral range. A port taken between that check and R's bind is
# retried with a new port: the worker replays the same seeded input bundle, so
# the retry reproduces the run exactly.
_RCTD_PORT_ATTEMPTS = 3
# R reports a taken port this way from both socketConnection (sequential
# cluster setup, as a warning) and serverSocket (parallel setup, in the error).
_R_PORT_CLASH = re.compile(r"port \d+ cannot be opened")


def free_tcp_port() -> int:
    """Return a TCP port that no socket on this host is bound to right now.

    The port is chosen by the operating system (bind to port 0) on every
    interface, as R's serverSocket binds, and released before returning.
    """
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as sock:
        sock.bind(("", 0))
        return int(sock.getsockname()[1])


def _run_rctd_subprocess(
    robjects: Any,
    input_path: Path,
    output_path: Path,
    log_path: Path,
    mode: str,
) -> None:
    """Run noisy RCTD workers without redirecting process-global file descriptors."""
    rscript = Path(
        str(
            robjects.r(
                'file.path(R.home("bin"), '
                'if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")'
            )[0]
        )
    )
    if not rscript.is_file():
        raise ProcessingError(f"Rscript executable not found: {rscript}")

    library_paths = [str(path) for path in robjects.r(".libPaths()")]
    command = [
        str(rscript),
        "--vanilla",
        "-e",
        _RCTD_SUBPROCESS_CODE,
        str(input_path),
        str(output_path),
        mode,
        *library_paths,
    ]

    for attempt in range(1, _RCTD_PORT_ATTEMPTS + 1):
        env = {**os.environ, "R_PARALLEL_PORT": str(free_tcp_port())}
        try:
            with log_path.open("w", encoding="utf-8") as log_file:
                completed = subprocess.run(
                    command,
                    stdin=subprocess.DEVNULL,
                    stdout=log_file,
                    stderr=subprocess.STDOUT,
                    check=False,
                    env=env,
                )
        except OSError as exc:
            raise ProcessingError(
                f"Could not start the RCTD R subprocess: {exc}"
            ) from exc
        if completed.returncode == 0:
            break
        try:
            details = log_path.read_text(encoding="utf-8", errors="replace")
        except OSError:
            details = ""
        if attempt < _RCTD_PORT_ATTEMPTS and _R_PORT_CLASH.search(details):
            continue
        details = details[-4000:]
        message = f"RCTD R subprocess exited with status {completed.returncode}"
        if details := details.strip():
            message = f"{message}:\n{details}"
        raise ProcessingError(message)

    if not output_path.is_file():
        raise ProcessingError("RCTD R subprocess completed without producing a result")


def _deconvolve_r(
    data: PreparedDeconvolutionData,
    mode: str = "full",
    max_cores: int = 4,
    confidence_threshold: float = 10.0,
    doublet_threshold: float = 25.0,
    max_multi_types: int = 4,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Deconvolve spatial data using RCTD from spacexr R package.

    Args:
        data: Prepared deconvolution data (immutable, includes spatial coordinates)
        mode: RCTD mode - 'full', 'doublet', or 'multi'
        max_cores: Maximum CPU cores
        confidence_threshold: Confidence threshold
        doublet_threshold: Doublet detection threshold
        max_multi_types: Max cell types per spot in multi mode

    Returns:
        Tuple of (proportions DataFrame, statistics dictionary)
    """
    ctx = data.ctx

    if mode not in _VALID_MODES:
        choices = ", ".join(sorted(_VALID_MODES))
        raise ParameterError(f"Invalid RCTD mode '{mode}'. Expected one of: {choices}.")

    # Validate mode-specific parameters
    if mode == "multi" and max_multi_types >= data.n_cell_types:
        raise ParameterError(
            f"MAX_MULTI_TYPES ({max_multi_types}) must be less than "
            f"total cell types ({data.n_cell_types})."
        )

    try:
        # Data already copied in prepare_deconvolution
        spatial_data = data.spatial
        reference_data = data.reference

        # Get spatial coordinates from prepared data
        if data.spatial_coords is None:
            raise DataError(
                "RCTD requires real spatial coordinates for spatially-informed "
                "deconvolution. No spatial coordinates found. "
                "Use a non-spatial method (e.g., NNLS, DestVI) instead."
            )
        coords = pd.DataFrame(
            data.spatial_coords[:, :2],
            index=spatial_data.obs_names,
            columns=["x", "y"],
        )

        # Prepare cell type information
        cell_types = reference_data.obs[data.cell_type_key].astype(str)

        # RCTD requires minimum 25 cells per cell type
        MIN_CELLS_PER_TYPE = 25
        cell_type_counts = cell_types.value_counts()
        rare_types = cell_type_counts[
            cell_type_counts < MIN_CELLS_PER_TYPE
        ].index.tolist()

        ctx_warnings: list[str] = []
        if rare_types:
            message = (
                f"RCTD requires ≥{MIN_CELLS_PER_TYPE} cells per cell type. "
                f"Filtering {len(rare_types)} rare types: {rare_types}"
            )
            warnings.warn(message, UserWarning, stacklevel=2)
            ctx_warnings.append(
                f"{message}. They have no proportion column in the result."
            )
            keep_mask = ~cell_types.isin(rare_types)
            reference_data = reference_data[keep_mask].copy()
            cell_types = cell_types[keep_mask]

            remaining_types = cell_types.unique()
            if len(remaining_types) < 2:
                raise DataError(
                    f"After filtering rare cell types, only {len(remaining_types)} "
                    f"cell type(s) remain. RCTD requires at least 2 cell types."
                )

        # spacexr rejects names containing "/"; fit under safe names and
        # report the user's labels.
        r_cell_types, labels_from_r = sanitize_rctd_cell_types(cell_types)
        renamed_cell_types = {
            original: r_name
            for r_name, original in labels_from_r.items()
            if r_name != original
        }
        cell_types_series = pd.Series(
            r_cell_types.values, index=reference_data.obs_names, name="cell_type"
        )

        # Calculate nUMI
        spatial_numi = pd.Series(
            np.asarray(spatial_data.X.sum(axis=1)).ravel(),
            index=spatial_data.obs_names,
            name="nUMI",
        )
        reference_numi = pd.Series(
            np.asarray(reference_data.X.sum(axis=1)).ravel(),
            index=reference_data.obs_names,
            name="nUMI",
        )

        r_env = validate_r_environment(
            ctx,
            required_packages=["spacexr"],
            require_anndata2ri=True,
            package_install_commands={
                "spacexr": (
                    "devtools::install_github('dmcable/spacexr', "
                    "build_vignettes = FALSE)"
                )
            },
        )
        ro = r_env.robjects

        # spacexr starts PSOCK workers with outfile="", so their output bypasses
        # rpy2 callbacks. A request-private R subprocess contains those file
        # descriptors without mutating stdout or stderr for concurrent MCP work.
        with tempfile.TemporaryDirectory(prefix="chatspatial-rctd-") as temp_dir:
            temp_root = Path(temp_dir)
            input_path = temp_root / "input.rds"
            output_path = temp_root / "output.rds"
            log_path = temp_root / "rctd.log"

            with r_env.local_context(
                anndata=True, pandas=True, numpy=True
            ) as r_context:
                r_context["spatial_counts"] = spatial_data.X.T
                r_context["reference_counts"] = reference_data.X.T

                r_context["gene_names_spatial"] = ro.StrVector(spatial_data.var_names)
                r_context["spot_names"] = ro.StrVector(spatial_data.obs_names)
                r_context["gene_names_ref"] = ro.StrVector(reference_data.var_names)
                r_context["cell_names"] = ro.StrVector(reference_data.obs_names)
                r_context["coords"] = ro.conversion.py2rpy(coords)
                r_context["numi_spatial"] = ro.conversion.py2rpy(spatial_numi)
                r_context["cell_types_vec"] = ro.conversion.py2rpy(cell_types_series)
                r_context["numi_ref"] = ro.conversion.py2rpy(reference_numi)
                r_context["max_cores_val"] = max_cores
                r_context["conf_thresh"] = confidence_threshold
                r_context["doub_thresh"] = doublet_threshold
                r_context["max_multi_types_val"] = max_multi_types
                r_context["rctd_input_path"] = str(input_path)

                # Reference() downsampling and run.RCTD's sigma fit draw from
                # R's RNG. Seeding here and carrying the state into the worker
                # makes the run equal to one R session started with
                # set.seed(R_RANDOM_SEED), and replayable.
                ro.r(
                    seeded_r_code(
                        """
                    invisible(suppressMessages(suppressWarnings(capture.output({
                        rownames(spatial_counts) <- gene_names_spatial
                        colnames(spatial_counts) <- spot_names
                        rownames(reference_counts) <- gene_names_ref
                        colnames(reference_counts) <- cell_names
                        puck <- SpatialRNA(coords, spatial_counts, numi_spatial)
                        cell_types_factor <- as.factor(cell_types_vec)
                        names(cell_types_factor) <- names(cell_types_vec)
                        reference <- Reference(
                            reference_counts,
                            cell_types_factor,
                            numi_ref,
                            min_UMI = 5
                        )
                        myRCTD <- create.RCTD(
                            puck,
                            reference,
                            max_cores = max_cores_val,
                            MAX_MULTI_TYPES = max_multi_types_val,
                            UMI_min_sigma = 10
                        )
                        myRCTD@config$CONFIDENCE_THRESHOLD <- conf_thresh
                        myRCTD@config$DOUBLET_THRESHOLD <- doub_thresh
                        # run.RCTD samples spots to fit sigma. Transfer the
                        # seeded RNG state so process isolation preserves it.
                        random_seed <- get0(
                            ".Random.seed",
                            envir = .GlobalEnv,
                            inherits = FALSE
                        )
                        saveRDS(
                            list(rctd = myRCTD, random_seed = random_seed),
                            rctd_input_path
                        )
                    }))))
                """
                    )
                )

                _run_rctd_subprocess(
                    ro,
                    input_path,
                    output_path,
                    log_path,
                    mode,
                )

                r_context["rctd_output_path"] = str(output_path)
                # The worker's final RNG state is not copied back: the shared
                # session keeps the state it had before this request.
                ro.r(
                    """
                    rctd_bundle <- readRDS(rctd_output_path)
                    myRCTD <- rctd_bundle$rctd
                """
                )
                proportions = _extract_rctd_results(mode, ro)

        # Validate results
        if proportions.isna().any().any():
            nan_count = proportions.isna().sum().sum()
            warnings.warn(
                f"RCTD produced {nan_count} NaN values", UserWarning, stacklevel=2
            )

        if (proportions < 0).any().any():
            neg_count = (proportions < 0).sum().sum()
            raise ProcessingError(f"RCTD error: {neg_count} negative values")

        proportions.columns = [
            labels_from_r.get(str(name), str(name)) for name in proportions.columns
        ]
        proportions, analyzed = align_rctd_weights_to_spots(
            proportions, spatial_data.obs_names
        )
        proportions, normalization = normalize_rctd_weights(
            proportions, source=_RCTD_WEIGHT_SOURCES[mode]
        )

        # Create statistics
        stats = create_deconvolution_stats(
            proportions,
            data.common_genes,
            method=f"RCTD-{mode}",
            device="CPU",
            mode=mode,
            backend="r",
            backend_package="spacexr",
            max_cores=max_cores,
            confidence_threshold=confidence_threshold,
            doublet_threshold=doublet_threshold,
            weights_normalization=normalization,
            n_filtered_spots=int((~analyzed).sum()),
            r_random_seed=R_RANDOM_SEED,
            _backend_outputs={
                "obs": {"rctd_status": np.where(analyzed, "analyzed", "filtered")},
                "obsm": {},
            },
        )
        if renamed_cell_types:
            stats["cell_types_renamed_for_spacexr"] = renamed_cell_types
        if ctx_warnings:
            stats["_ctx_warnings"] = ctx_warnings

        return proportions, stats

    except ChatSpatialError:
        raise
    except Exception as e:
        raise ProcessingError(f"RCTD deconvolution failed: {e}") from e


def _extract_rctd_results(mode: str, robjects: Any) -> pd.DataFrame:
    """Extract RCTD results; caller must hold the R lock/converter context."""
    ro = robjects

    if mode == "full":
        ro.r(
            """
            weights_matrix <- myRCTD@results$weights
            cell_type_names <- myRCTD@cell_type_info$renorm[[2]]
            spot_names <- rownames(weights_matrix)
        """
        )
    elif mode == "doublet":
        ro.r(_RCTD_DOUBLET_EXTRACTION_CODE)
    else:  # multi mode
        ro.r(_RCTD_MULTI_EXTRACTION_CODE)

    weights_r = ro.r("as.matrix(weights_matrix)")
    cell_type_names_r = ro.r("cell_type_names")
    spot_names_r = ro.r("spot_names")

    weights_array = ro.conversion.rpy2py(weights_r)
    cell_type_names = ro.conversion.rpy2py(cell_type_names_r)
    spot_names = ro.conversion.rpy2py(spot_names_r)

    return pd.DataFrame(weights_array, index=spot_names, columns=cell_type_names)


def deconvolve(
    data: PreparedDeconvolutionData,
    backend: str = "r",
    mode: str = "full",
    max_cores: int = 4,
    confidence_threshold: float = 10.0,
    doublet_threshold: float = 25.0,
    max_multi_types: int = 4,
    device: str = "auto",
    batch_size: int | str = "auto",
    dtype: str = "float64",
    sigma_override: int | None = None,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Dispatch RCTD to the selected implementation."""
    if backend == "r":
        return _deconvolve_r(
            data,
            mode=mode,
            max_cores=max_cores,
            confidence_threshold=confidence_threshold,
            doublet_threshold=doublet_threshold,
            max_multi_types=max_multi_types,
        )
    if backend == "python":
        from .rctd_python import deconvolve as deconvolve_python

        return deconvolve_python(
            data,
            mode=mode,
            confidence_threshold=confidence_threshold,
            doublet_threshold=doublet_threshold,
            max_multi_types=max_multi_types,
            device=device,
            batch_size=batch_size,
            dtype=dtype,
            sigma_override=sigma_override,
        )
    raise ParameterError(
        f"Invalid RCTD backend '{backend}'. Expected one of: python, r."
    )
