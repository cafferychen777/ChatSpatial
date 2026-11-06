"""
Data persistence utilities for spatial transcriptomics data.

Provides a fixed active directory for MCP-script data sharing:
~/.chatspatial/active/{data_id}.h5ad

Design Principles:
- Convention over configuration: Fixed path, no environment variables
- Predictable: Users always know where data is
- Symmetric: export_data and reload_data use same paths
"""

from pathlib import Path
from threading import RLock
from typing import TYPE_CHECKING, Any

import numpy as np
import pandas as pd
from pandas.api.types import is_object_dtype

from .exceptions import DataError
from .path_utils import atomic_output_path, validate_path_component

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
        return tuple(_sanitize_value_for_h5ad(item) for item in value)
    return value


def _writable_annotation_frame(df: pd.DataFrame) -> pd.DataFrame:
    """Coerce the object columns AnnData cannot write; keep every other column.

    AnnData writes an object column only when all its values are strings (it
    stores those as categoricals). A column mixing strings with numbers, or
    booleans with missing values, aborts the whole export. Those columns get
    the same coercion as ``uns`` tables (booleans become nullable booleans);
    columns that already write are returned untouched, so their stored type
    does not change.
    """
    replacements = {}
    for column in df.columns:
        series = df[column]
        if not is_object_dtype(series.dtype):
            continue
        values = series.dropna()
        if values.map(lambda value: isinstance(value, str)).all():
            continue
        if (
            len(values)
            and values.map(lambda value: isinstance(value, (bool, np.bool_))).all()
        ):
            replacements[column] = series.astype("boolean")
        else:
            replacements[column] = _coerce_object_series_for_h5ad(series)
    if not replacements:
        return df
    coerced = df.copy()
    for column, series in replacements.items():
        coerced[column] = series
    return coerced


def _prepare_export_adata(adata: "AnnData") -> "AnnData":
    """Assemble the object to write without duplicating its matrices.

    Writing converts string columns of ``obs``, ``var`` and ``raw.var`` to
    categoricals in place, and ``uns`` and unwritable object columns are
    sanitized for HDF5, so those are copied. X, layers, raw.X and the
    obsm/varm/obsp/varp arrays are only read by the writer and are shared: a
    full ``adata.copy()`` doubled peak memory for the length of the export.
    """
    import anndata as ad
    from anndata import Raw

    export_adata_obj = ad.AnnData(
        X=adata.X,
        obs=_writable_annotation_frame(adata.obs).copy(),
        var=_writable_annotation_frame(adata.var).copy(),
        uns={key: _sanitize_value_for_h5ad(value) for key, value in adata.uns.items()},
        obsm={
            key: (
                _writable_annotation_frame(value)
                if isinstance(value, pd.DataFrame)
                else value
            )
            for key, value in adata.obsm.items()
        },
        varm=dict(adata.varm),
        layers=dict(adata.layers),
        obsp=dict(adata.obsp),
        varp=dict(adata.varp),
    )
    if adata.raw is not None:
        export_adata_obj._raw = Raw(
            export_adata_obj,
            X=adata.raw.X,
            var=_writable_annotation_frame(adata.raw.var).copy(),
            varm=dict(adata.raw.varm),
        )
    return export_adata_obj


def export_adata(data_id: str, adata: "AnnData", path: Path | None = None) -> Path:
    """
    Export AnnData object to disk.

    Args:
        data_id: Dataset identifier
        adata: AnnData object to export
        path: Optional custom path. If None, uses active directory.

    Returns:
        Path where data was exported

    Raises:
        DataError: If export fails
    """
    import anndata

    export_path = get_active_path(data_id) if path is None else Path(path).expanduser()

    try:
        export_adata_obj = _prepare_export_adata(adata)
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
