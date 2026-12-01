"""Unit tests for persistence utilities."""

from __future__ import annotations

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from chatspatial.utils import persistence
from chatspatial.utils.exceptions import DataError, ParameterError


def _make_adata(n_obs: int = 8, n_vars: int = 5):
    X = np.arange(n_obs * n_vars, dtype=np.float32).reshape(n_obs, n_vars)
    adata = ad.AnnData(X)
    adata.obs_names = [f"cell_{i}" for i in range(n_obs)]
    adata.var_names = [f"gene_{i}" for i in range(n_vars)]
    return adata


def test_get_active_path_uses_home(monkeypatch: pytest.MonkeyPatch, tmp_path: Path):
    monkeypatch.setattr(Path, "home", lambda: tmp_path)

    p = persistence.get_active_path("demo")
    assert p == tmp_path / ".chatspatial" / "active" / "demo.h5ad"


def test_get_active_path_rejects_path_traversal(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    monkeypatch.setattr(Path, "home", lambda: tmp_path)

    with pytest.raises(ParameterError, match="filesystem-safe"):
        persistence.get_active_path("../outside")

    assert not (tmp_path / ".chatspatial" / "outside.h5ad").exists()


def test_export_and_load_roundtrip_with_custom_path(tmp_path: Path):
    adata = _make_adata()
    out = tmp_path / "exported" / "roundtrip.h5ad"

    exported = persistence.export_adata("d1", adata, out)
    loaded = persistence.load_adata_from_active("d1", out)

    assert exported == out
    assert exported.exists()
    assert loaded.shape == adata.shape


def test_export_sanitizes_uns_dataframe_object_columns(tmp_path: Path):
    adata = _make_adata()
    results = pd.DataFrame(
        {
            "gene_a": ["CXCL12", None, np.nan, 123],
            "gene_b": ["CXCR4", "CCR7", None, "CD74"],
            "T|T": [0.1, 0.2, 0.3, 0.4],
        },
        index=[10, 11, 12, 13],
    )
    adata.uns["ccc"] = {
        "method": "cellphonedb",
        "results": results,
        "method_data": {"significant_means": results.copy()},
    }
    adata.uns["ccc_cellphonedb"] = {
        "method": "cellphonedb",
        "results": results.copy(),
    }
    adata.uns["gsea_results"] = pd.DataFrame(
        {
            "Term": ["Pathway A", "Pathway B"],
            "ES": [None, {"unexpected": "object"}],
            "NES": [1.2, -0.4],
            "FDR q-val": pd.Series(["0.05", "0.20"], dtype=object),
        }
    )
    out = tmp_path / "exported" / "uns_roundtrip.h5ad"

    exported = persistence.export_adata("d1", adata, out)
    loaded = persistence.load_adata_from_active("d1", exported)

    loaded_results = loaded.uns["ccc"]["results"]
    assert "ccc_cellphonedb" in loaded.uns
    assert list(loaded_results.columns) == ["gene_a", "gene_b", "T|T"]
    assert list(loaded_results.index) == ["10", "11", "12", "13"]
    assert loaded_results["gene_a"].iloc[[0, 3]].tolist() == ["CXCL12", "123"]
    assert loaded_results["gene_a"].iloc[[1, 2]].isna().all()
    assert np.issubdtype(loaded_results["T|T"].dtype, np.number)
    loaded_gsea = loaded.uns["gsea_results"]
    assert pd.isna(loaded_gsea["ES"].iloc[0])
    assert loaded_gsea["ES"].iloc[1] == "{'unexpected': 'object'}"
    assert np.issubdtype(loaded_gsea["NES"].dtype, np.number)
    assert loaded_gsea["FDR q-val"].tolist() == ["0.05", "0.20"]
    assert adata.uns["ccc"]["results"].index.tolist() == [10, 11, 12, 13]


def test_load_adata_missing_file_raises_file_not_found(tmp_path: Path):
    with pytest.raises(FileNotFoundError, match="Data file not found"):
        persistence.load_adata_from_active("missing", tmp_path / "missing.h5ad")


def test_export_uses_active_path_when_custom_path_not_provided(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
):
    monkeypatch.setattr(Path, "home", lambda: tmp_path)
    adata = _make_adata()

    exported = persistence.export_adata("active_ds", adata)

    assert exported == tmp_path / ".chatspatial" / "active" / "active_ds.h5ad"
    assert exported.exists()


def test_export_wraps_underlying_write_errors(tmp_path: Path):
    class _BrokenAnnData:
        def write_h5ad(self, *_args, **_kwargs):
            raise RuntimeError("disk full")

    with pytest.raises(DataError, match="Failed to export data"):
        persistence.export_adata(
            "broken", _BrokenAnnData(), tmp_path / "x" / "broken.h5ad"
        )


def test_export_failure_preserves_previous_complete_file(tmp_path: Path) -> None:
    class _PartiallyWritingAnnData:
        uns: dict[str, object] = {}

        def copy(self):
            return self

        def write_h5ad(self, path: Path, **_kwargs) -> None:
            Path(path).write_bytes(b"partial")
            raise RuntimeError("disk full")

    destination = tmp_path / "active" / "dataset.h5ad"
    destination.parent.mkdir()
    destination.write_bytes(b"previous complete dataset")

    with pytest.raises(DataError, match="Failed to export data"):
        persistence.export_adata("dataset", _PartiallyWritingAnnData(), destination)

    assert destination.read_bytes() == b"previous complete dataset"
    assert list(destination.parent.iterdir()) == [destination]


def test_load_adata_uses_active_path_when_custom_path_not_provided(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
):
    monkeypatch.setattr(Path, "home", lambda: tmp_path)
    adata = _make_adata()
    persistence.export_adata("active_load", adata)

    loaded = persistence.load_adata_from_active("active_load")

    assert loaded.shape == adata.shape


def test_load_adata_wraps_underlying_read_errors(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
):
    corrupt_path = tmp_path / "broken.h5ad"
    corrupt_path.write_bytes(b"corrupt")

    import anndata

    monkeypatch.setattr(
        anndata,
        "read_h5ad",
        lambda _path: (_ for _ in ()).throw(RuntimeError("bad format")),
    )

    with pytest.raises(DataError, match="Failed to load data"):
        persistence.load_adata_from_active("unused", corrupt_path)


def test_check_reload_identity_rejects_unrelated_dataset(tmp_path: Path):
    """A stale active file from an earlier session must not silently replace data.

    Dataset IDs restart at ``data_1`` in every server process, so an old
    ``~/.chatspatial/active/data_1.h5ad`` sits exactly where the current
    dataset's file belongs.
    """
    current = _make_adata(n_obs=6)
    stale = _make_adata(n_obs=4)
    stale.obs_names = [f"other_{i}" for i in range(stale.n_obs)]

    with pytest.raises(DataError, match="different dataset"):
        persistence.check_reload_identity(
            current, stale, "data_1", tmp_path / "data_1.h5ad"
        )


def test_check_reload_identity_accepts_edited_export(tmp_path: Path):
    current = _make_adata(n_obs=6)
    edited = current.copy()
    edited.obs["annotation"] = ["a"] * edited.n_obs

    assert (
        persistence.check_reload_identity(
            current, edited, "data_1", tmp_path / "data_1.h5ad"
        )
        is None
    )


def test_check_reload_identity_warns_when_cells_were_filtered_out(tmp_path: Path):
    current = _make_adata(n_obs=6)
    filtered = current[:4].copy()

    message = persistence.check_reload_identity(
        current, filtered, "data_1", tmp_path / "data_1.h5ad"
    )
    assert message is not None
    assert "keeps 4 of 6 cells" in message


@pytest.mark.parametrize("storage", ["python", "pyarrow"])
def test_nullable_metadata_roundtrip_preserves_values_and_source(tmp_path, storage):
    if storage == "pyarrow":
        pytest.importorskip("pyarrow")
    adata = _make_adata(n_obs=5, n_vars=5)
    values = ["001", "", None, "nan", "β cell"]
    adata.obs["label"] = pd.array(values, dtype=f"string[{storage}]")
    adata.var["label"] = pd.array(values, dtype=f"string[{storage}]")
    adata.obs.index = pd.Index(adata.obs.index, dtype="string")
    adata.var.index = pd.Index(adata.var.index, dtype="string")
    adata.obs["ordered"] = pd.Categorical(
        ["b", "a", None, "b", "a"],
        categories=pd.Index(["b", "a", "unused"], dtype="string"),
        ordered=True,
    )
    adata.raw = adata.copy()
    adata.uns["nested"] = {"table": pd.DataFrame({"label": values})}
    before = adata.copy()
    setting = ad.settings.allow_write_nullable_strings
    path = persistence.export_adata("nullable", adata, tmp_path / "nullable.h5ad")
    result = ad.read_h5ad(path)
    for frame in [
        result.obs,
        result.var,
        result.raw.var,
        result.uns["nested"]["table"],
    ]:
        assert frame["label"].iloc[[0, 1, 3, 4]].tolist() == [
            "001",
            "",
            "nan",
            "β cell",
        ]
        assert pd.isna(frame["label"].iloc[2])
    assert result.obs["ordered"].cat.ordered
    assert result.obs["ordered"].cat.categories.tolist() == ["b", "a", "unused"]
    pd.testing.assert_frame_equal(adata.obs, before.obs)
    pd.testing.assert_frame_equal(adata.var, before.var)
    pd.testing.assert_frame_equal(
        adata.uns["nested"]["table"], before.uns["nested"]["table"]
    )
    assert ad.settings.allow_write_nullable_strings == setting


def test_export_failure_restores_anndata_setting(tmp_path, monkeypatch):
    def fail(*args, **kwargs):
        assert ad.settings.allow_write_nullable_strings is True
        raise OSError("disk full")

    monkeypatch.setattr(ad.AnnData, "write_h5ad", fail)
    with ad.settings.override(allow_write_nullable_strings=False):
        with pytest.raises(DataError, match="OSError: disk full") as caught:
            persistence.export_adata("broken", _make_adata(), tmp_path / "out.h5ad")
        assert isinstance(caught.value.__cause__, OSError)
        assert ad.settings.allow_write_nullable_strings is False


def _make_rich_adata() -> ad.AnnData:
    from scipy import sparse

    rng = np.random.default_rng(0)
    n_obs, n_vars = 12, 6
    adata = ad.AnnData(
        sparse.random(n_obs, n_vars, density=0.4, format="csr", random_state=1)
    )
    adata.obs_names = [f"cell_{i}" for i in range(n_obs)]
    adata.var_names = [f"gene_{i}" for i in range(n_vars)]
    adata.obs["label"] = np.array(["a", "b"] * (n_obs // 2), dtype=object)
    adata.var["symbol"] = np.array([f"S{i}" for i in range(n_vars)], dtype=object)
    adata.layers["counts"] = adata.X.copy()
    adata.obsm["spatial"] = rng.random((n_obs, 2))
    adata.varm["PCs"] = rng.random((n_vars, 2))
    adata.obsp["connectivities"] = sparse.eye(n_obs, format="csr")
    adata.varp["gene_graph"] = sparse.eye(n_vars, format="csr")
    adata.uns["table"] = pd.DataFrame({"x": ["a", None, 3]})
    raw = ad.AnnData(
        sparse.random(n_obs, n_vars + 2, density=0.4, format="csr", random_state=2)
    )
    raw.obs_names = adata.obs_names
    raw.var_names = [f"raw_gene_{i}" for i in range(n_vars + 2)]
    raw.var["kind"] = np.array(["r"] * (n_vars + 2), dtype=object)
    adata.raw = raw
    return adata


def test_prepare_export_shares_matrices_instead_of_copying():
    adata = _make_rich_adata()

    export_obj = persistence._prepare_export_adata(adata)

    assert export_obj.X is adata.X
    assert export_obj.layers["counts"] is adata.layers["counts"]
    assert export_obj.obsm["spatial"] is adata.obsm["spatial"]
    assert export_obj.obsp["connectivities"] is adata.obsp["connectivities"]
    assert export_obj.varp["gene_graph"] is adata.varp["gene_graph"]
    assert export_obj.raw.X is adata.raw.X
    assert export_obj.obs is not adata.obs
    assert export_obj.var is not adata.var
    assert export_obj.raw.var is not adata.raw.var


def test_export_roundtrip_is_complete_and_leaves_source_unchanged(tmp_path: Path):
    from scipy import sparse

    adata = _make_rich_adata()
    obs_before = adata.obs.copy()
    var_before = adata.var.copy()
    raw_var_before = adata.raw.var.copy()

    out = persistence.export_adata("d1", adata, tmp_path / "rich.h5ad")
    loaded = persistence.load_adata_from_active("d1", out)

    pd.testing.assert_frame_equal(adata.obs, obs_before)
    pd.testing.assert_frame_equal(adata.var, var_before)
    pd.testing.assert_frame_equal(adata.raw.var, raw_var_before)
    assert (loaded.X != adata.X).nnz == 0
    assert (loaded.layers["counts"] != adata.layers["counts"]).nnz == 0
    assert (loaded.raw.X != adata.raw.X).nnz == 0
    assert list(loaded.raw.var_names) == list(adata.raw.var_names)
    assert list(loaded.raw.var["kind"]) == ["r"] * adata.raw.n_vars
    np.testing.assert_array_equal(loaded.obsm["spatial"], adata.obsm["spatial"])
    np.testing.assert_array_equal(loaded.varm["PCs"], adata.varm["PCs"])
    assert sparse.issparse(loaded.obsp["connectivities"])
    assert sparse.issparse(loaded.varp["gene_graph"])
    assert list(loaded.obs["label"]) == list(adata.obs["label"])
    assert list(
        loaded.uns["table"]["x"]
        .astype(object)
        .where(loaded.uns["table"]["x"].notna(), None)
    ) == ["a", None, "3"]


def test_export_writes_tuples_in_uns_as_lists(tmp_path: Path):
    adata = _make_adata()
    adata.uns["params"] = {"figsize": (4, 3), "nested": [(1, "a")]}

    out = persistence.export_adata("d1", adata, tmp_path / "tuples.h5ad")
    loaded = persistence.load_adata_from_active("d1", out)

    assert list(loaded.uns["params"]["figsize"]) == [4, 3]
    assert adata.uns["params"]["figsize"] == (4, 3)


def test_export_converts_mixed_object_columns_on_the_copy_only(tmp_path: Path):
    adata = _make_adata(n_obs=4)
    adata.obs["mixed"] = pd.Series([1, "a", None, 2.5], index=adata.obs_names)
    adata.obs["all_missing"] = pd.Series([None] * 4, index=adata.obs_names)
    adata.obs["labels"] = pd.Series(["x", "y", "x", None], index=adata.obs_names)
    adata.var["mixed_var"] = pd.Series(
        ["g", 1, "h", 2, "i"], index=adata.var_names, dtype=object
    )
    obs_before = adata.obs.copy()
    var_before = adata.var.copy()
    notes: list[str] = []

    out = persistence.export_adata("d1", adata, tmp_path / "mixed.h5ad", messages=notes)
    loaded = persistence.load_adata_from_active("d1", out)

    pd.testing.assert_frame_equal(adata.obs, obs_before)
    pd.testing.assert_frame_equal(adata.var, var_before)
    mixed = loaded.obs["mixed"]
    assert list(mixed.iloc[[0, 1, 3]]) == ["1", "a", "2.5"]
    assert pd.isna(mixed.iloc[2])
    assert loaded.obs["all_missing"].isna().all()
    assert list(loaded.obs["labels"].iloc[:3]) == ["x", "y", "x"]
    assert list(loaded.var["mixed_var"]) == ["g", "1", "h", "2", "i"]
    assert len(notes) == 2
    assert "['mixed', 'all_missing']" in notes[0]
    assert "labels" not in notes[0]
    assert "['mixed_var']" in notes[1]


# The two tests below come from audit2/dynviz (f4760cd, 4c61147), merged here.


def _dynviz_rich_adata() -> ad.AnnData:
    import scipy.sparse as sp

    rng = np.random.default_rng(0)
    adata = _make_adata(n_obs=12, n_vars=6)
    adata.layers["counts"] = adata.X.copy()
    adata.obs["label"] = np.array(["a", "b", "c"], dtype=object)[rng.integers(0, 3, 12)]
    adata.obsm["X_pca"] = rng.random((12, 3))
    adata.obsp["connectivities"] = sp.eye(12, format="csr")
    adata.varm["PCs"] = rng.random((6, 3))
    adata.uns["nested"] = {"table": pd.DataFrame({"o": ["1", None]})}
    raw = ad.AnnData(rng.random((12, 8)).astype(np.float32))
    raw.var_names = [f"raw_{i}" for i in range(8)]
    raw.var["kind"] = np.array(["x", "y"], dtype=object)[rng.integers(0, 2, 8)]
    adata.raw = raw
    return adata


def test_export_shares_matrices_and_leaves_source_untouched(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    adata = _dynviz_rich_adata()
    orig_obs_dtype = adata.obs["label"].dtype
    orig_raw_dtype = adata.raw.var["kind"].dtype

    def _no_full_copy(self, *args, **kwargs):
        raise AssertionError("export must not deep-copy the dataset")

    monkeypatch.setattr(ad.AnnData, "copy", _no_full_copy)
    out = persistence.export_adata("d1", adata, tmp_path / "rich.h5ad")
    monkeypatch.undo()

    # Writing turns string columns into categoricals; that stays on the copy.
    assert adata.obs["label"].dtype == orig_obs_dtype
    assert not isinstance(adata.obs["label"].dtype, pd.CategoricalDtype)
    assert adata.raw.var["kind"].dtype == orig_raw_dtype
    assert not isinstance(adata.raw.var["kind"].dtype, pd.CategoricalDtype)
    assert isinstance(adata.uns["nested"]["table"], pd.DataFrame)

    loaded = ad.read_h5ad(out)
    np.testing.assert_array_equal(loaded.X, adata.X)
    np.testing.assert_array_equal(loaded.layers["counts"], adata.layers["counts"])
    np.testing.assert_array_equal(loaded.obsm["X_pca"], adata.obsm["X_pca"])
    np.testing.assert_array_equal(loaded.varm["PCs"], adata.varm["PCs"])
    assert (loaded.obsp["connectivities"] != adata.obsp["connectivities"]).nnz == 0
    np.testing.assert_array_equal(loaded.raw.X, adata.raw.X)
    assert list(loaded.raw.var["kind"]) == list(adata.raw.var["kind"])
    assert list(loaded.obs["label"]) == list(adata.obs["label"])
    assert str(loaded.obs["label"].dtype) == "category"


def _assert_adata_roundtrip_equal(left: ad.AnnData, right: ad.AnnData) -> None:
    np.testing.assert_array_equal(left.X, right.X)
    pd.testing.assert_frame_equal(left.obs, right.obs)
    pd.testing.assert_frame_equal(left.var, right.var)
    for attr in ("layers", "obsm", "varm"):
        lhs, rhs = getattr(left, attr), getattr(right, attr)
        keys = {k for k in lhs if k is not None}
        assert keys == {k for k in rhs if k is not None}
        for k in keys:
            np.testing.assert_array_equal(lhs[k], rhs[k])
    for attr in ("obsp", "varp"):
        lhs, rhs = getattr(left, attr), getattr(right, attr)
        assert set(lhs) == set(rhs)
        for k in lhs:
            assert (lhs[k] != rhs[k]).nnz == 0
    assert set(left.uns) == set(right.uns)
    pd.testing.assert_frame_equal(
        left.uns["nested"]["table"], right.uns["nested"]["table"]
    )


def test_export_reads_back_equal_to_the_full_copy_route(tmp_path: Path):
    import anndata

    adata = _dynviz_rich_adata()
    reference = adata.copy()
    for key in list(reference.uns.keys()):
        reference.uns[key] = persistence._sanitize_value_for_h5ad(reference.uns[key])
    with anndata.settings.override(allow_write_nullable_strings=True):
        reference.write_h5ad(tmp_path / "reference.h5ad")

    out = persistence.export_adata("d1", adata, tmp_path / "shared.h5ad")

    expected = ad.read_h5ad(tmp_path / "reference.h5ad")
    loaded = ad.read_h5ad(out)
    _assert_adata_roundtrip_equal(loaded, expected)
    np.testing.assert_array_equal(loaded.raw.X, expected.raw.X)
    pd.testing.assert_frame_equal(loaded.raw.var, expected.raw.var)


def test_export_writes_object_columns_anndata_cannot_store(tmp_path: Path):
    adata = _make_adata(n_obs=6, n_vars=3)
    adata.obs["plain"] = np.array(["a", None, "b"] * 2, dtype=object)
    adata.obs["mixed"] = pd.Series(
        [1, "a", None] * 2, index=adata.obs_names, dtype=object
    )
    adata.obs["flag"] = pd.Series(
        [True, False, None] * 2, index=adata.obs_names, dtype=object
    )
    adata.var["note"] = pd.Series([1, "x", None], index=adata.var_names, dtype=object)
    adata.obsm["table"] = pd.DataFrame(
        {"o": np.array(["m", 1] * 3, dtype=object)}, index=adata.obs_names
    )
    notes: list[str] = []

    out = persistence.export_adata("d1", adata, tmp_path / "mixed.h5ad", messages=notes)
    loaded = ad.read_h5ad(out)

    # Columns AnnData already writes keep their stored type.
    assert str(loaded.obs["plain"].dtype) == "category"
    assert loaded.obs["flag"].tolist()[:3] == [True, False, pd.NA]
    assert loaded.obs["mixed"].astype(object).tolist()[:2] == ["1", "a"]
    assert pd.isna(loaded.obs["mixed"].iloc[2])
    assert loaded.var["note"].astype(object).tolist()[:2] == ["1", "x"]
    assert loaded.obsm["table"]["o"].astype(str).tolist()[:2] == ["m", "1"]
    # The source keeps its original object columns.
    assert adata.obs["flag"].dtype == object
    assert adata.obsm["table"]["o"].dtype == object
    assert any("obsm['table']" in note for note in notes)
    assert any("'flag'" in note for note in notes)
