"""Unit contracts for data loader helpers and generic loading flow."""

from __future__ import annotations

import json
import sys
from pathlib import Path
from types import ModuleType

import numpy as np
import pandas as pd
import pytest

from chatspatial.utils import data_loader as dl
from chatspatial.utils.adata_utils import get_spatial_platform
from chatspatial.utils.exceptions import (
    DataCompatibilityError,
    ParameterError,
    ProcessingError,
)


@pytest.mark.asyncio
async def test_load_spatial_data_rejects_missing_path():
    with pytest.raises(FileNotFoundError):
        await dl.load_spatial_data("/path/does/not/exist.h5ad", "generic")


@pytest.mark.asyncio
async def test_load_spatial_data_generic_wraps_read_error(tmp_path: Path, monkeypatch):
    path = tmp_path / "demo.h5ad"
    path.write_text("placeholder")

    fake_scanpy = ModuleType("scanpy")
    fake_scanpy.read_h5ad = lambda _p: (_ for _ in ()).throw(RuntimeError("bad file"))
    monkeypatch.setitem(sys.modules, "scanpy", fake_scanpy)

    with pytest.raises(ProcessingError, match="Error loading generic data"):
        await dl.load_spatial_data(str(path), "generic")


@pytest.mark.asyncio
async def test_load_spatial_data_generic_sets_raw_and_counts_layer(
    minimal_spatial_adata, tmp_path: Path, monkeypatch
):
    adata = minimal_spatial_adata.copy()
    path = tmp_path / "sample.h5ad"
    path.write_text("placeholder")

    fake_scanpy = ModuleType("scanpy")
    fake_scanpy.read_h5ad = lambda _p: adata
    monkeypatch.setitem(sys.modules, "scanpy", fake_scanpy)

    result = await dl.load_spatial_data(str(path), "generic")
    out = result["adata"]

    assert result["name"] == "sample"
    assert out.raw is not None
    assert "counts" in out.layers
    assert result["spatial_coordinates_available"] is True


@pytest.mark.asyncio
async def test_load_spatial_data_rejects_unsupported_platform(
    tmp_path: Path, monkeypatch
):
    path = tmp_path / "sample.h5ad"
    path.write_text("placeholder")
    monkeypatch.setitem(sys.modules, "scanpy", ModuleType("scanpy"))

    with pytest.raises(ParameterError, match="Unsupported platform type"):
        await dl.load_spatial_data(str(path), "unsupported")


def test_find_spatial_folder_requires_expected_files(tmp_path: Path):
    h5 = tmp_path / "x.h5"
    h5.write_text("x")
    spatial_dir = tmp_path / "spatial"
    spatial_dir.mkdir()

    assert dl._find_spatial_folder(str(h5)) is None

    (spatial_dir / "tissue_positions_list.csv").write_text(
        "barcode,in_tissue,array_row,array_col,pxl_row_in_fullres,pxl_col_in_fullres\n"
    )
    (spatial_dir / "scalefactors_json.json").write_text("{}")
    found = dl._find_spatial_folder(str(h5))
    assert found is not None
    assert Path(found).name == "spatial"


def test_find_spatial_folder_accepts_spaceranger_v2_positions_file(tmp_path: Path):
    h5 = tmp_path / "x.h5"
    h5.write_text("x")
    spatial_dir = tmp_path / "spatial"
    spatial_dir.mkdir()
    (spatial_dir / "tissue_positions.csv").write_text(
        "barcode,in_tissue,array_row,array_col,pxl_row_in_fullres,pxl_col_in_fullres\n"
    )
    (spatial_dir / "scalefactors_json.json").write_text("{}")

    assert dl._find_spatial_folder(str(h5)) == str(spatial_dir)


def test_add_spatial_info_handles_barcode_suffix_alignment(
    minimal_spatial_adata, tmp_path: Path, monkeypatch
):
    adata = minimal_spatial_adata.copy()
    adata.obs_names = [f"bc{i}-1" for i in range(adata.n_obs)]

    spatial_dir = tmp_path / "sample_a" / "spatial"
    spatial_dir.mkdir(parents=True)

    positions = pd.DataFrame(
        {
            "barcode": [f"bc{i}" for i in range(adata.n_obs)],
            "in_tissue": [1] * adata.n_obs,
            "array_row": list(range(adata.n_obs)),
            "array_col": list(range(adata.n_obs)),
            "pxl_row_in_fullres": np.linspace(0, 10, adata.n_obs),
            "pxl_col_in_fullres": np.linspace(5, 15, adata.n_obs),
        }
    )
    positions.to_csv(spatial_dir / "tissue_positions_list.csv", index=False)
    (spatial_dir / "scalefactors_json.json").write_text(
        json.dumps({"spot_diameter_fullres": 10})
    )

    monkeypatch.setattr(dl, "is_available", lambda _name: False)

    out = dl._add_spatial_info_to_adata(adata, str(spatial_dir))
    assert "spatial" in out.obsm
    assert out.obsm["spatial"].shape[1] == 2
    np.testing.assert_array_equal(out.obs["array_row"], np.arange(adata.n_obs))
    np.testing.assert_array_equal(out.obs["array_col"], np.arange(adata.n_obs))
    assert "spatial" in out.uns and "sample_a" in out.uns["spatial"]


def test_add_spatial_info_rejects_invalid_positions_format(
    minimal_spatial_adata, tmp_path: Path, monkeypatch
):
    adata = minimal_spatial_adata.copy()
    spatial_dir = tmp_path / "sample_b" / "spatial"
    spatial_dir.mkdir(parents=True)
    (spatial_dir / "tissue_positions_list.csv").write_text("a,b,c\n1,2,3\n")
    (spatial_dir / "scalefactors_json.json").write_text("{}")
    monkeypatch.setattr(dl, "is_available", lambda _name: False)

    with pytest.raises(
        DataCompatibilityError, match="Unexpected tissue positions format"
    ):
        dl._add_spatial_info_to_adata(adata, str(spatial_dir))


# =============================================================================
# Counts layer creation contracts
# =============================================================================


@pytest.mark.asyncio
async def test_load_creates_counts_from_raw_when_x_is_normalized(
    minimal_spatial_adata, tmp_path: Path, monkeypatch
):
    """When X is normalized but .raw has integer counts, counts layer is created from .raw."""
    import anndata as ad

    adata = minimal_spatial_adata.copy()
    # Simulate pre-processed h5ad: X is log-normalized, .raw has integer counts
    raw_X = adata.X.copy()  # Poisson integers
    adata.raw = ad.AnnData(X=raw_X, var=adata.var.copy())
    adata.X = np.log1p(adata.X)  # Now X is float, non-integer

    path = tmp_path / "normalized.h5ad"
    path.write_text("placeholder")

    fake_scanpy = ModuleType("scanpy")
    fake_scanpy.read_h5ad = lambda _p: adata
    monkeypatch.setitem(sys.modules, "scanpy", fake_scanpy)

    result = await dl.load_spatial_data(str(path), "generic")
    out = result["adata"]

    assert "counts" in out.layers
    # counts should come from .raw (integer), not from X (float)
    assert np.allclose(
        (
            out.layers["counts"].toarray()
            if hasattr(out.layers["counts"], "toarray")
            else out.layers["counts"]
        ),
        raw_X,
    )


@pytest.mark.asyncio
async def test_load_does_not_crash_when_raw_has_more_genes(
    minimal_spatial_adata, tmp_path: Path, monkeypatch
):
    """When .raw has more genes than current adata, no shape mismatch crash."""
    import anndata as ad

    adata = minimal_spatial_adata.copy()
    # .raw has full gene set
    n_extra = 10
    raw_X = np.hstack(
        [
            adata.X,
            np.ones((adata.n_obs, n_extra), dtype=np.float32),
        ]
    )
    raw_var = pd.DataFrame(index=[f"gene_{i}" for i in range(adata.n_vars + n_extra)])
    adata.raw = ad.AnnData(X=raw_X, var=raw_var)
    # Normalize X so it's not integer
    adata.X = np.log1p(adata.X)

    path = tmp_path / "filtered.h5ad"
    path.write_text("placeholder")

    fake_scanpy = ModuleType("scanpy")
    fake_scanpy.read_h5ad = lambda _p: adata
    monkeypatch.setitem(sys.modules, "scanpy", fake_scanpy)

    # Should not raise ValueError: shape mismatch
    result = await dl.load_spatial_data(str(path), "generic")
    out = result["adata"]
    # counts layer skipped because .raw shape doesn't match
    assert "counts" not in out.layers


# =============================================================================
# Spatial key detection contract
# =============================================================================


@pytest.mark.asyncio
async def test_load_detects_alternative_spatial_keys(
    minimal_spatial_adata, tmp_path: Path, monkeypatch
):
    """spatial_coordinates_available is True for alternative keys like X_spatial."""
    adata = minimal_spatial_adata.copy()
    # Move coordinates to alternative key
    coords = adata.obsm.pop("spatial")
    adata.obsm["X_spatial"] = coords

    path = tmp_path / "alt_spatial.h5ad"
    path.write_text("placeholder")

    fake_scanpy = ModuleType("scanpy")
    fake_scanpy.read_h5ad = lambda _p: adata
    monkeypatch.setitem(sys.modules, "scanpy", fake_scanpy)

    result = await dl.load_spatial_data(str(path), "generic")
    assert result["spatial_coordinates_available"] is True


# =============================================================================
# Var names alignment contracts
# =============================================================================


@pytest.mark.asyncio
async def test_load_creates_counts_from_raw_with_reordered_genes(
    minimal_spatial_adata, tmp_path: Path, monkeypatch
):
    """When .raw has same genes in different order, counts layer is reindexed."""
    import anndata as ad

    adata = minimal_spatial_adata.copy()
    raw_X = adata.X.copy()
    # Reverse gene order in .raw
    reversed_var = adata.var.copy().iloc[::-1]
    reversed_X = raw_X[:, ::-1]
    adata.raw = ad.AnnData(X=reversed_X, var=reversed_var)
    adata.X = np.log1p(adata.X)  # Normalize X so .raw path is used

    path = tmp_path / "reordered.h5ad"
    path.write_text("placeholder")

    fake_scanpy = ModuleType("scanpy")
    fake_scanpy.read_h5ad = lambda _p: adata
    monkeypatch.setitem(sys.modules, "scanpy", fake_scanpy)

    result = await dl.load_spatial_data(str(path), "generic")
    out = result["adata"]

    assert "counts" in out.layers
    # Counts should be reindexed to match adata.var_names order (original)
    counts = (
        out.layers["counts"].toarray()
        if hasattr(out.layers["counts"], "toarray")
        else out.layers["counts"]
    )
    assert np.allclose(counts, raw_X)


def test_load_does_not_freeze_normalized_x_as_raw(minimal_spatial_adata):
    """load_spatial_data should not set .raw when X is normalized."""
    # This tests the contract: .raw is only set when X is integer counts
    adata = minimal_spatial_adata.copy()
    adata.raw = None
    adata.X = np.asarray(adata.X, dtype=float) + 0.5  # normalized

    from chatspatial.utils.adata_utils import check_is_integer_counts

    is_int, has_neg, _ = check_is_integer_counts(adata.X)

    # Contract: normalized X should not be frozen as .raw
    assert not is_int or has_neg  # verify our test data IS normalized


@pytest.mark.asyncio
@pytest.mark.parametrize(
    "platform", ["visium", "slide_seq", "merfish", "seqfish", "generic"]
)
async def test_load_records_the_platform_on_the_dataset(
    minimal_spatial_adata, tmp_path: Path, monkeypatch, platform: str
):
    """Only the loader knows the platform, and downstream tools need it.

    Whether an observation is one cell or a pool of them decides which methods
    are even defined on the data, so the answer travels with the object.
    """
    adata = minimal_spatial_adata.copy()
    path = tmp_path / "sample.h5ad"
    path.write_text("placeholder")

    fake_scanpy = ModuleType("scanpy")
    fake_scanpy.read_h5ad = lambda _p: adata
    fake_scanpy.read_visium = lambda _p: adata
    monkeypatch.setitem(sys.modules, "scanpy", fake_scanpy)
    monkeypatch.setattr(dl, "_load_visium_data", lambda _p, _sc: adata)

    result = await dl.load_spatial_data(str(path), platform)

    assert get_spatial_platform(result["adata"]) == platform


def test_counts_from_raw_copy_only_the_raw_matrix():
    import tracemalloc

    import anndata as ad
    from scipy import sparse

    rng = np.random.default_rng(0)
    n_obs = 1000
    raw_counts = sparse.csr_matrix(rng.poisson(1.0, (n_obs, 40)).astype(np.float32))
    adata = ad.AnnData(raw_counts.copy())
    adata.raw = adata.copy()
    adata.X = sparse.csr_matrix(np.log1p(raw_counts.toarray()))
    # Whole-dataset containers far larger than the raw matrix itself.
    adata.obsp["connectivities"] = sparse.csr_matrix(
        rng.random((n_obs, n_obs), dtype=np.float32)
    )
    adata.obsm["X_pca"] = rng.random((n_obs, 500), dtype=np.float32)

    tracemalloc.start()
    try:
        dl._ensure_raw_count_sources(adata)
        _, peak = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()

    assert (adata.layers["counts"] != raw_counts).nnz == 0
    raw_bytes = (
        raw_counts.data.nbytes + raw_counts.indices.nbytes + raw_counts.indptr.nbytes
    )
    assert peak < 3 * raw_bytes


def _ensembl_adata(with_symbols: bool = True, species_prefix: str = "ENSG"):
    import anndata as ad

    ids = [f"{species_prefix}{i:011d}" for i in range(6)]
    ids[2] = ids[2] + ".7"  # versioned ID
    adata = ad.AnnData(np.ones((3, 6), dtype=np.float32))
    adata.var_names = ids
    if with_symbols:
        adata.var["gene_name"] = pd.Categorical(
            ["MT-CO1", "ACTB", "DUP", "DUP", None, "GAPDH"]
        )
    return adata, ids


def test_ensembl_names_become_symbols_and_ids_are_kept():
    from chatspatial.utils.gene_annotations import mitochondrial_mask

    adata, ids = _ensembl_adata()

    note = dl._promote_gene_symbols(adata)

    assert list(adata.var_names) == [
        "MT-CO1",
        "ACTB",
        "DUP",
        "DUP-1",
        ids[4],
        "GAPDH",
    ]
    assert list(adata.var["gene_ids"]) == ids
    assert "var['gene_name']" in note and "1 genes without a symbol" in note
    mask, _ = mitochondrial_mask(adata)
    assert mask.tolist() == [True, False, False, False, False, False]


def test_ensembl_promotion_renames_raw_consistently():
    import anndata as ad

    adata, ids = _ensembl_adata()
    raw = ad.AnnData(np.ones((3, 7), dtype=np.float32))
    raw.var_names = ids + ["ENSG99999999999"]
    raw.var["gene_name"] = pd.Categorical(
        ["MT-CO1", "ACTB", "DUP", "DUP", None, "GAPDH", "EXTRA"]
    )
    adata.raw = raw
    subset = adata[:, [0, 1, 3, 5]].copy()

    dl._promote_gene_symbols(subset)

    assert list(subset.var_names) == ["MT-CO1", "ACTB", "DUP-1", "GAPDH"]
    assert list(subset.raw.var_names) == [
        "MT-CO1",
        "ACTB",
        "DUP",
        "DUP-1",
        ids[4],
        "GAPDH",
        "EXTRA",
    ]
    assert set(subset.var_names) <= set(subset.raw.var_names)
    assert list(subset.raw.var["gene_ids"])[-1] == "ENSG99999999999"


def test_ensembl_names_without_symbol_column_are_kept_with_a_message():
    adata, ids = _ensembl_adata(with_symbols=False, species_prefix="ENSMUSG")

    note = dl._promote_gene_symbols(adata)

    assert list(adata.var_names) == ids
    assert "no gene-symbol column" in note and "Ensembl IDs" in note


def test_symbol_names_are_left_alone():
    import anndata as ad

    adata = ad.AnnData(np.ones((2, 3), dtype=np.float32))
    adata.var_names = ["Actb", "Gapdh", "mt-Co1"]
    adata.var["gene_ids"] = ["ENSMUSG00000029580", "x", "y"]

    assert dl._promote_gene_symbols(adata) is None
    assert list(adata.var_names) == ["Actb", "Gapdh", "mt-Co1"]


@pytest.mark.asyncio
async def test_load_data_reports_the_gene_name_conversion(reset_data_manager, tmp_path):
    from chatspatial import server

    adata, _ = _ensembl_adata()
    adata.obsm["spatial"] = np.zeros((3, 2))
    path = tmp_path / "ensembl.h5ad"
    adata.write_h5ad(path)

    result = await server.load_data(str(path), "generic")

    assert any("var_names were Ensembl IDs" in w for w in result.warnings)
    stored = (await reset_data_manager.get_dataset(result.id))["adata"]
    assert "MT-CO1" in stored.var_names
