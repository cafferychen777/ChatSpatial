"""
Data persistence utilities for spatial transcriptomics data.

Provides a fixed active directory for MCP-script data sharing:
~/.chatspatial/active/{data_id}.h5ad

Design Principles:
- Convention over configuration: Fixed path, no environment variables
- Predictable: Users always know where data is
- Symmetric: export_data and reload_data use same paths
"""

import logging
from pathlib import Path
from threading import RLock
from typing import TYPE_CHECKING, Any

import pandas as pd
from pandas.api.types import is_object_dtype

from .exceptions import DataError
from .path_utils import atomic_output_path, validate_path_component

logger = logging.getLogger(__name__)

# AnnData's settings override is process-global; serialize our scoped writes.
_H5AD_WRITE_LOCK = RLock()


def _coerce_object_series_for_h5ad(series: pd.Series) -> pd.Series:
    # Text identifiers such as "001" must not become numbers on export.
    if (
        series.dropna().map(lambda value: isinstance(value, str)).any()
        or series.isna().all()
    ):
        return series.astype("string")
    numeric = pd.to_numeric(series, errors="coerce")
    non_null = series.notna()
    if non_null.any() and numeric[non_null].notna().all():
        return numeric
    return series.map(str).where(non_null, pd.NA).astype("string")


if TYPE_CHECKING:
    from anndata import AnnData


def get_active_dir() -> Path:
    """
    Get the fixed active directory for MCP-script data sharing.

    Returns:
        Path to ~/.chatspatial/active/
    """
    active_dir = Path.home() / ".chatspatial" / "active"
    active_dir.mkdir(parents=True, exist_ok=True)
    return active_dir


def get_active_path(data_id: str) -> Path:
    """
    Get the active file path for a dataset.

    Args:
        data_id: Dataset identifier

    Returns:
        Path to ~/.chatspatial/active/{data_id}.h5ad
    """
    safe_data_id = validate_path_component(data_id, name="data_id")
    return get_active_dir() / f"{safe_data_id}.h5ad"


def _sanitize_dataframe_for_h5ad(df: pd.DataFrame) -> pd.DataFrame:
    sanitized = df.copy()
    sanitized.index = sanitized.index.map(str)
    sanitized.columns = sanitized.columns.map(str)
    for column in sanitized.columns:
        series = sanitized[column]
        if is_object_dtype(series.dtype):
            sanitized[column] = _coerce_object_series_for_h5ad(series)
    return sanitized


def _sanitize_value_for_h5ad(value: Any) -> Any:
    if isinstance(value, pd.DataFrame):
        return _sanitize_dataframe_for_h5ad(value)
    if isinstance(value, dict):
        return {str(key): _sanitize_value_for_h5ad(item) for key, item in value.items()}
    if isinstance(value, list):
        return [_sanitize_value_for_h5ad(item) for item in value]
    if isinstance(value, tuple):
        # The h5ad format has no tuple encoding; anndata refuses to write one.
        return [_sanitize_value_for_h5ad(item) for item in value]
    return value


def _sanitize_annotation_columns(
    frame: pd.DataFrame, label: str, messages: list[str] | None
) -> pd.DataFrame:
    """Make object columns of an export copy writable, naming what changed.

    ``write_h5ad`` stores an object column only when every value is a string
    (as a categorical) and rejects any other object column: strings mixed
    with numbers, booleans with missing values, or nothing but missing
    values. Only those columns are converted; booleans with missing values
    become nullable booleans, the rest get the ``uns`` table coercion
    (nullable strings, or numbers when every value is numeric). Columns that
    already write keep their stored type. ``frame`` must be a copy.
    """
    from pandas.api.types import infer_dtype

    changed = []
    for column in frame.columns:
        series = frame[column]
        if not is_object_dtype(series.dtype):
            continue
        kind = infer_dtype(series, skipna=True)
        if kind == "string":
            continue
        if kind == "boolean":
            frame[column] = series.astype("boolean")
        else:
            frame[column] = _coerce_object_series_for_h5ad(series)
        changed.append(str(column))
    if changed and messages is not None:
        messages.append(
            f"Exported {label} columns {changed} held mixed or non-string "
            "values; they were written as nullable booleans, numbers or "
            "strings (missing values kept). The loaded dataset is unchanged."
        )
    return frame


def _writable_obsm_value(value: Any, key: str, messages: list[str] | None) -> Any:
    """Sanitized copy of an obsm DataFrame with unwritable columns, else value."""
    if isinstance(value, pd.DataFrame) and any(
        is_object_dtype(dtype) for dtype in value.dtypes
    ):
        return _sanitize_annotation_columns(value.copy(), f"obsm['{key}']", messages)
    return value


def _prepare_export_adata(
    adata: "AnnData", messages: list[str] | None = None
) -> "AnnData":
    """Build the object to write without duplicating the expression matrices.

    ``write_h5ad`` mutates only ``obs``, ``var`` and ``raw.var`` of the object
    it writes (string columns become categoricals), and the uns entries are
    replaced by sanitized copies. Those containers are therefore copied, while
    X, layers, obsm, varm, obsp, varp and raw.X are shared read-only: a full
    ``adata.copy()`` would double peak memory during every export.
    """
    import anndata as ad

    if adata.is_view or adata.isbacked:
        export_adata_obj = adata.copy()
        for key in list(export_adata_obj.uns.keys()):
            export_adata_obj.uns[key] = _sanitize_value_for_h5ad(
                export_adata_obj.uns[key]
            )
        _sanitize_annotation_columns(export_adata_obj.obs, "obs", messages)
        _sanitize_annotation_columns(export_adata_obj.var, "var", messages)
        if export_adata_obj.raw is not None:
            _sanitize_annotation_columns(export_adata_obj.raw.var, "raw.var", messages)
        for key in list(export_adata_obj.obsm.keys()):
            export_adata_obj.obsm[key] = _writable_obsm_value(
                export_adata_obj.obsm[key], key, messages
            )
        return export_adata_obj

    export_adata_obj = ad.AnnData(
        X=adata.X,
        obs=_sanitize_annotation_columns(adata.obs.copy(), "obs", messages),
        var=_sanitize_annotation_columns(adata.var.copy(), "var", messages),
        uns={key: _sanitize_value_for_h5ad(value) for key, value in adata.uns.items()},
    )
    for key in adata.obsm:
        export_adata_obj.obsm[key] = _writable_obsm_value(
            adata.obsm[key], key, messages
        )
    for target, source in (
        (export_adata_obj.layers, adata.layers),
        (export_adata_obj.varm, adata.varm),
        (export_adata_obj.obsp, adata.obsp),
        (export_adata_obj.varp, adata.varp),
    ):
        for key in source:
            if key is not None:
                target[key] = source[key]
    if adata.raw is not None:
        export_adata_obj.raw = ad.AnnData(
            X=adata.raw.X,
            var=_sanitize_annotation_columns(adata.raw.var.copy(), "raw.var", messages),
            varm={key: adata.raw.varm[key] for key in adata.raw.varm},
        )
    return export_adata_obj


def export_adata(
    data_id: str,
    adata: "AnnData",
    path: Path | None = None,
    *,
    messages: list[str] | None = None,
) -> Path:
    """
    Export AnnData object to disk.

    Args:
        data_id: Dataset identifier
        adata: AnnData object to export
        path: Optional custom path. If None, uses active directory.
        messages: Optional list that receives a note for every conversion
            applied to the exported copy (the in-memory object is unchanged).

    Returns:
        Path where data was exported

    Raises:
        DataError: If export fails
    """
    import anndata

    export_path = get_active_path(data_id) if path is None else Path(path).expanduser()

    try:
        notes: list[str] = []
        export_adata_obj = _prepare_export_adata(adata, notes)
        for note in notes:
            logger.warning(note)
        if messages is not None:
            messages.extend(notes)
        # Nullable strings have been supported since our minimum AnnData 0.11.
        # Older releases require opt-in even when reading this encoding works.
        with (
            _H5AD_WRITE_LOCK,
            anndata.settings.override(allow_write_nullable_strings=True),
            atomic_output_path(export_path) as staging_path,
        ):
            export_adata_obj.write_h5ad(
                staging_path,
                compression="gzip",
                compression_opts=4,
            )
        return export_path
    except Exception as e:
        raise DataError(
            f"Failed to export data to {export_path}: {type(e).__name__}: {e}"
        ) from e


def check_reload_identity(
    current: "AnnData",
    reloaded: "AnnData",
    data_id: str,
    load_path: Path,
) -> str | None:
    """Verify a reload target really is the dataset it claims to be.

    The active directory is keyed by ``data_id`` alone, and IDs restart at
    ``data_1`` in every server process, so a file left behind by an earlier
    session sits exactly where the current dataset's file belongs. Reload is
    meant to pick up edits to *this* dataset, and edits keep cell identity, so
    a file that shares no observation names is a different dataset.

    Returns a warning message when the overlap is partial, or None when the
    file matches. Raises DataError when nothing matches at all.
    """
    from .exceptions import DataError

    current_cells = set(map(str, current.obs_names))
    reloaded_cells = set(map(str, reloaded.obs_names))
    if not current_cells or not reloaded_cells:
        return None

    shared = len(current_cells & reloaded_cells)
    if shared == 0:
        raise DataError(
            f"'{load_path}' holds a different dataset than '{data_id}': none of "
            f"its {len(reloaded_cells)} cells appear in the {len(current_cells)} "
            "cells currently loaded. The active directory is keyed by dataset ID "
            "alone, so this file is most likely left over from an earlier "
            "session. Export the dataset first, or pass the path of the file you "
            "actually edited."
        )

    if shared < len(current_cells):
        dropped = len(current_cells) - shared
        return (
            f"Reloaded '{data_id}' keeps {shared} of {len(current_cells)} cells; "
            f"{dropped} are absent from '{load_path}'."
        )
    return None


def load_adata_from_active(data_id: str, path: Path | None = None) -> "AnnData":
    """
    Load AnnData object from active directory or custom path.

    Args:
        data_id: Dataset identifier
        path: Optional custom path. If None, uses active directory.

    Returns:
        Loaded AnnData object

    Raises:
        FileNotFoundError: If file doesn't exist
        DataError: If load fails
    """
    import anndata

    load_path = get_active_path(data_id) if path is None else Path(path).expanduser()

    if not load_path.exists():
        raise FileNotFoundError(f"Data file not found: {load_path}")

    try:
        return anndata.read_h5ad(load_path)
    except Exception as e:
        raise DataError(
            f"Failed to load data from {load_path}: {type(e).__name__}: {e}"
        ) from e
