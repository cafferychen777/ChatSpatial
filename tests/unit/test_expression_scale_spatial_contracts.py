"""Which expression matrix reaches each backend after real preprocessing.

``preprocess_data`` defaults to Pearson residuals: ``adata.X`` then holds
signed deviations from an expected count, while the counts stay in
``adata.raw`` and ``layers['counts']``. Every backend documents the scale it
expects (counts, log-normalized expression, or any variance-stabilized
matrix), so each test runs a toy dataset through the real ``preprocess_data``
(default, ``normalization='log'``, or none at all) and asserts the matrix
handed to the backend, which is replaced by a stub that records its input.
"""

from __future__ import annotations

import sys
from types import ModuleType, SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData
from scipy import sparse

from chatspatial.models.data import (
    PreprocessingParameters,
    SpatialDomainParameters,
    SpatialStatisticsParameters,
    SpatialVariableGenesParameters,
)
from chatspatial.tools import embeddings as emb
from chatspatial.tools import spatial_domains as sd
from chatspatial.tools import spatial_genes as sg
from chatspatial.tools import spatial_registration as reg
from chatspatial.tools import spatial_statistics as ss
from chatspatial.tools import trajectory as traj
from chatspatial.tools import velocity as vel
from chatspatial.tools.preprocessing import preprocess_data
from chatspatial.tools.visualization import core as viz_core
from chatspatial.tools.visualization import main as viz_main
from chatspatial.utils.adata_utils import log_normalized_counts
from chatspatial.utils.exceptions import DataError

pytestmark = pytest.mark.unit

STATES = ("pearson_residuals", "log", "none")


class _Captured(Exception):
    """Raised by a backend stub once it has recorded its input."""


class _Ctx:
    def __init__(self, adata: AnnData | None = None):
        self.adata = adata
        self.warnings: list[str] = []
        self.infos: list[str] = []

    async def get_adata(self, _data_id: str) -> AnnData:
        return self.adata

    async def set_adata(self, _data_id: str, adata: AnnData) -> None:
        self.adata = adata

    async def warning(self, msg: str) -> None:
        self.warnings.append(msg)

    async def info(self, msg: str) -> None:
        self.infos.append(msg)

    def debug(self, _msg: str) -> None:
        pass

    def log_config(self, *_args, **_kwargs) -> None:
        pass


def _counts_adata(seed: int = 0, n_obs: int = 60, n_vars: int = 150) -> AnnData:
    """Poisson counts with a fourfold spread in library size."""
    rng = np.random.default_rng(seed)
    library = rng.uniform(0.5, 4.0, n_obs)
    means = rng.gamma(2.0, 1.5, n_vars)
    spliced = rng.poisson(library[:, None] * means[None, :]).astype(np.float32)
    unspliced = rng.poisson(0.4 * library[:, None] * means[None, :]).astype(np.float32)
    adata = AnnData(spliced + unspliced)
    adata.var_names = [f"gene_{i}" for i in range(n_vars)]
    adata.obs_names = [f"spot_{i}" for i in range(n_obs)]
    adata.obsm["spatial"] = np.array(
        [[float(i % 10), float(i // 10)] for i in range(n_obs)]
    )
    adata.layers["spliced"] = sparse.csr_matrix(spliced)
    adata.layers["unspliced"] = sparse.csr_matrix(unspliced)
    return adata


async def _prepared(state: str, seed: int = 0) -> AnnData:
    """Run the real preprocess_data, or none at all for state='none'."""
    adata = _counts_adata(seed)
    if state == "none":
        return adata
    ctx = _Ctx(adata)
    await preprocess_data(
        "d",
        ctx,
        PreprocessingParameters(
            normalization=state,
            n_hvgs=60,
            filter_genes_min_cells=1,
            filter_cells_min_genes=1,
        ),
    )
    return ctx.adata


def _dense(X) -> np.ndarray:
    return np.asarray(X.toarray() if sparse.issparse(X) else X, dtype=float)


def _counts_of(adata: AnnData) -> np.ndarray:
    """The counts preprocessing kept, one column per current gene."""
    if adata.raw is not None:
        return _dense(adata.raw[:, adata.var_names].X)
    return _dense(adata.X)


def _log_normalized(counts: np.ndarray) -> np.ndarray:
    return np.log1p(counts / counts.sum(axis=1, keepdims=True) * 1e4)


def _hvg(adata: AnnData) -> np.ndarray:
    if "highly_variable" in adata.var:
        return adata.var["highly_variable"].to_numpy(dtype=bool)
    return np.ones(adata.n_vars, dtype=bool)


def _is_integer_counts(X) -> bool:
    values = _dense(X)
    return bool(values.min() >= 0) and bool(np.allclose(values, np.round(values)))


@pytest.mark.asyncio
async def test_default_preprocessing_leaves_residuals_in_x_and_counts_beside_them():
    """The premise every test below relies on."""
    adata = await _prepared("pearson_residuals")

    assert _dense(adata.X).min() < 0
    assert _is_integer_counts(adata.raw.X)
    assert _is_integer_counts(adata.layers["counts"])
    assert 0 < int(adata.var["highly_variable"].sum()) < adata.n_vars


@pytest.mark.asyncio
async def test_log_normalized_counts_uses_full_library_and_current_genes():
    adata = await _prepared("pearson_residuals")
    matrix, source = log_normalized_counts(adata)

    assert source == "raw"
    np.testing.assert_allclose(
        _dense(matrix), _log_normalized(_counts_of(adata)), rtol=1e-5
    )


# ---------------------------------------------------------------------------
# Spatial statistics
# ---------------------------------------------------------------------------


@pytest.mark.asyncio
@pytest.mark.parametrize("state", STATES)
async def test_getis_ord_reads_log_normalized_counts_never_residuals(state):
    """Gi* divides by the global sum, so it needs expression with a true zero."""
    adata = await _prepared(state)
    before = _dense(adata.X).copy()

    async with ss._nonnegative_expression(adata, _Ctx(), "getis_ord"):
        lent = _dense(adata.X)

    assert lent.min() >= 0
    if state == "pearson_residuals":
        np.testing.assert_allclose(lent, _log_normalized(_counts_of(adata)), rtol=1e-5)
    else:
        # Non-negative X is already expression and is used as is.
        np.testing.assert_allclose(lent, before)
    np.testing.assert_allclose(_dense(adata.X), before)


@pytest.mark.asyncio
async def test_getis_ord_refuses_residuals_without_counts():
    adata = await _prepared("pearson_residuals")
    del adata.raw
    del adata.layers["counts"]

    with pytest.raises(DataError, match="no integer counts"):
        async with ss._nonnegative_expression(adata, _Ctx(), "getis_ord"):
            pass


@pytest.mark.asyncio
@pytest.mark.parametrize("mode", ["moran", "geary"])
async def test_moran_and_geary_read_x_including_residuals(mode, monkeypatch):
    """Both are invariant to per-gene location and scale: residuals are valid."""
    adata = await _prepared("pearson_residuals")
    seen: dict[str, np.ndarray] = {}

    def _spatial_autocorr(data, genes, **_kwargs):
        seen["X"] = _dense(data[:, genes].X)
        raise _Captured

    monkeypatch.setattr(
        ss,
        "sq",
        SimpleNamespace(gr=SimpleNamespace(spatial_autocorr=_spatial_autocorr)),
    )
    params = SpatialStatisticsParameters(analysis_type=mode, gene_selection="all")
    handler = ss._analyze_morans_i if mode == "moran" else ss._analyze_gearys_c

    with pytest.raises(_Captured):
        handler(adata, params, _Ctx())

    np.testing.assert_allclose(seen["X"], _dense(adata.X))
    assert seen["X"].shape[1] == adata.n_vars


# ---------------------------------------------------------------------------
# Spatial domains
# ---------------------------------------------------------------------------

_DOMAIN_BACKENDS = {
    "spagcn": "_identify_domains_spagcn",
    "stagate": "_identify_domains_stagate",
    "banksy": "_identify_domains_banksy",
    "graphst": "_identify_domains_graphst",
    "leiden": "_identify_domains_clustering",
    "louvain": "_identify_domains_clustering",
    "aestetik": "_identify_domains_aestetik",
}


async def _domain_input(method: str, adata: AnnData, monkeypatch) -> AnnData:
    seen: dict[str, AnnData] = {}

    async def _backend(adata_subset, _params, _ctx):
        seen["adata"] = adata_subset.copy()
        return ["0"] * adata_subset.n_obs, None, {}

    monkeypatch.setattr(sd, _DOMAIN_BACKENDS[method], _backend)
    monkeypatch.setattr(sd, "store_analysis_metadata", lambda *_a, **_k: None)
    monkeypatch.setattr(sd, "export_analysis_result", lambda *_a, **_k: [])
    await sd.identify_spatial_domains(
        "d",
        _Ctx(adata),
        SpatialDomainParameters(method=method, refine_domains=False),
    )
    return seen["adata"]


@pytest.mark.asyncio
@pytest.mark.parametrize("state", STATES)
async def test_spagcn_receives_counts_because_it_normalizes_them_itself(
    state, monkeypatch
):
    """detect_spatial_domains_ez_mode runs normalize_per_cell + log1p itself.

    Under normalization='log' it used to receive log-normalized X and
    log-transformed it a second time. It also filters genes itself, and the
    published recipe gives it every gene, so it receives all genes of the
    counts rather than the highly variable subset.
    """
    adata = await _prepared(state)
    counts = adata.raw if adata.raw is not None else adata

    received = await _domain_input("spagcn", adata, monkeypatch)

    assert list(received.var_names) == list(counts.var_names)
    np.testing.assert_allclose(_dense(received.X), _dense(counts.X))
    assert "spatial" in received.obsm


@pytest.mark.asyncio
@pytest.mark.parametrize("method", ["stagate", "banksy"])
@pytest.mark.parametrize("state", STATES)
async def test_stagate_and_banksy_receive_log_normalized_expression(
    method, state, monkeypatch
):
    """Both tutorials run normalize_total + log1p first.

    After the default preprocessing they used to receive raw counts.
    """
    adata = await _prepared(state)
    hvg = _hvg(adata)

    received = await _domain_input(method, adata, monkeypatch)

    if state == "log":
        expected = _dense(adata.X)[:, hvg]
    else:
        expected = _log_normalized(_counts_of(adata))[:, hvg]
    assert list(received.var_names) == list(adata.var_names[hvg])
    np.testing.assert_allclose(_dense(received.X), expected, rtol=1e-5)


@pytest.mark.asyncio
@pytest.mark.parametrize("method", ["leiden", "louvain", "aestetik"])
async def test_pca_based_backends_keep_the_residuals(method, monkeypatch):
    """PCA on Pearson residuals is the workflow the normalization is built for.

    Leiden used to swap in raw counts, so without a stored X_pca it ran PCA on
    depth-dominated counts.
    """
    adata = await _prepared("pearson_residuals")
    hvg = _hvg(adata)

    received = await _domain_input(method, adata, monkeypatch)

    np.testing.assert_allclose(_dense(received.X), _dense(adata.X)[:, hvg])
    assert _dense(received.X).min() < 0


@pytest.mark.asyncio
@pytest.mark.parametrize("state", STATES)
async def test_graphst_receives_non_negative_expression(state, monkeypatch):
    adata = await _prepared(state)
    hvg = _hvg(adata)

    received = await _domain_input("graphst", adata, monkeypatch)

    if state == "pearson_residuals":
        # adata.raw carries no highly_variable column, so GraphST runs its own
        # counts preprocessing on it.
        np.testing.assert_allclose(_dense(received.X), _counts_of(adata)[:, hvg])
        assert "highly_variable" not in received.var
    else:
        np.testing.assert_allclose(_dense(received.X), _dense(adata.X)[:, hvg])


@pytest.mark.asyncio
async def test_spagcn_refuses_data_without_counts(monkeypatch):
    adata = await _prepared("log")
    del adata.raw
    del adata.layers["counts"]

    with pytest.raises(DataError, match="needs raw counts"):
        await _domain_input("spagcn", adata, monkeypatch)


# ---------------------------------------------------------------------------
# Spatially variable genes
# ---------------------------------------------------------------------------


@pytest.mark.asyncio
@pytest.mark.parametrize("state", STATES)
async def test_spatialde_tests_counts_against_the_full_library_size(state, monkeypatch):
    """SpatialDE regresses out log(total counts) over every observed gene.

    With test_only_hvg=True it used to sum only the highly variable genes it
    tested, which is a different covariate from sequencing depth.
    """
    adata = await _prepared(state)
    seen: dict[str, object] = {}

    fake = ModuleType("SpatialDE")

    def _stabilize(counts_t):
        seen["counts"] = counts_t.T.copy()
        return counts_t

    def _regress_out(total_counts, expr_t, _formula):
        seen["total_counts"] = total_counts["total_counts"].to_numpy(dtype=float)
        raise _Captured

    fake.stabilize = _stabilize
    fake.regress_out = _regress_out
    fake_util = ModuleType("SpatialDE.util")
    monkeypatch.setitem(sys.modules, "SpatialDE", fake)
    monkeypatch.setitem(sys.modules, "SpatialDE.util", fake_util)
    monkeypatch.setattr(sg, "require", lambda *_a, **_k: fake)
    monkeypatch.setattr(sg, "require_module", lambda *_a, **_k: fake_util)

    params = SpatialVariableGenesParameters(
        method="spatialde", test_only_hvg=state != "none"
    )
    with pytest.raises(_Captured):
        await sg._identify_spatial_genes_spatialde("d", adata, params, _Ctx())

    counts = seen["counts"]
    assert _is_integer_counts(counts.to_numpy())
    full = _counts_of(adata)
    np.testing.assert_allclose(
        counts.to_numpy(), full[:, adata.var_names.get_indexer(counts.columns)]
    )
    observed = full.sum(axis=0) >= 3
    np.testing.assert_allclose(seen["total_counts"], full[:, observed].sum(axis=1))
    if state != "none":
        assert counts.shape[1] < int(observed.sum())


@pytest.mark.asyncio
@pytest.mark.parametrize("state", STATES)
async def test_sparkx_receives_integer_counts(state, monkeypatch):
    adata = await _prepared(state)
    seen: dict[str, np.ndarray] = {}
    original_to_dense = sg.to_dense

    def _to_dense(X, copy=False):
        seen["X"] = _dense(X)
        return original_to_dense(X, copy=copy)

    def _stop(*_a, **_k):
        raise _Captured

    monkeypatch.setattr(sg, "to_dense", _to_dense)
    monkeypatch.setattr(sg, "validate_r_environment", _stop)

    params = SpatialVariableGenesParameters(
        method="sparkx", test_only_hvg=state != "none"
    )
    with pytest.raises(_Captured):
        await sg._identify_spatial_genes_sparkx("d", adata, params, _Ctx())

    assert _is_integer_counts(seen["X"])


@pytest.mark.asyncio
@pytest.mark.parametrize("state", STATES)
async def test_flashs_receives_counts_it_is_recommended_for(state, monkeypatch):
    """FlashS documents normalize=False as recommended for raw counts."""
    adata = await _prepared(state)
    seen: dict[str, np.ndarray] = {}

    class _FlashS:
        def __init__(self, **_kwargs):
            pass

        def fit_test(self, _coords, X, gene_names=None):
            seen["X"] = _dense(X)
            seen["genes"] = list(gene_names)
            raise _Captured

    monkeypatch.setattr(
        sg, "require", lambda *_a, **_k: SimpleNamespace(FlashS=_FlashS)
    )
    params = SpatialVariableGenesParameters(
        method="flashs", test_only_hvg=state != "none"
    )
    ctx = _Ctx()
    with pytest.raises(_Captured):
        await sg._identify_spatial_genes_flashs("d", adata, params, ctx)

    assert _is_integer_counts(seen["X"])
    np.testing.assert_allclose(
        seen["X"],
        _counts_of(adata)[:, adata.var_names.get_indexer(seen["genes"])],
    )
    assert not [w for w in ctx.warnings if "which is not counts" in w]


# ---------------------------------------------------------------------------
# Embeddings and trajectory
# ---------------------------------------------------------------------------


def _capture_pca_input(monkeypatch, module, seen):
    def _ensure_pca(adata, *_args, **_kwargs):
        seen["X"] = _dense(adata.X)
        raise _Captured

    monkeypatch.setattr(module, "ensure_pca", _ensure_pca)


@pytest.mark.asyncio
@pytest.mark.parametrize("state", ["pearson_residuals", "log"])
async def test_compute_embeddings_runs_pca_on_the_normalized_matrix(state, monkeypatch):
    adata = await _prepared(state)
    seen: dict[str, np.ndarray] = {}
    _capture_pca_input(monkeypatch, emb, seen)

    with pytest.raises(_Captured):
        await emb.compute_embeddings("d", _Ctx(adata))

    np.testing.assert_allclose(seen["X"], _dense(adata.X))
    assert not _is_integer_counts(seen["X"])


@pytest.mark.asyncio
@pytest.mark.parametrize("method", ["dpt", "palantir"])
async def test_dpt_and_palantir_build_on_pca_of_the_normalized_matrix(
    method, monkeypatch
):
    adata = await _prepared("pearson_residuals")
    seen: dict[str, np.ndarray] = {}
    _capture_pca_input(monkeypatch, traj, seen)

    with pytest.raises(_Captured):
        if method == "dpt":
            traj.compute_dpt_trajectory(adata)
        else:
            traj.infer_pseudotime_palantir(adata, palantir_module=object())

    np.testing.assert_allclose(seen["X"], _dense(adata.X))


# ---------------------------------------------------------------------------
# RNA velocity
# ---------------------------------------------------------------------------


def _scv_recording_x(seen: dict) -> SimpleNamespace:
    def _filter_genes(adata, **_kwargs):
        seen["X"] = _dense(adata.X)
        raise _Captured

    return SimpleNamespace(pp=SimpleNamespace(filter_genes=_filter_genes))


@pytest.mark.asyncio
@pytest.mark.parametrize("state", STATES)
async def test_scvelo_normalizes_counts_not_residuals(state):
    """scVelo divides X by its per-cell total and log-transforms it.

    After the default preprocessing that total is a sum of residuals, so the
    division flipped signs and log1p returned NaN; after normalization='log'
    X was log-transformed twice.
    """
    adata = await _prepared(state)
    seen: dict[str, np.ndarray] = {}

    with pytest.raises(_Captured):
        vel.preprocess_for_velocity(adata, scv=_scv_recording_x(seen))

    np.testing.assert_allclose(seen["X"], _counts_of(adata))


@pytest.mark.asyncio
async def test_scvelo_falls_back_to_spliced_counts_when_no_counts_are_stored():
    adata = await _prepared("pearson_residuals")
    del adata.raw
    del adata.layers["counts"]
    seen: dict[str, np.ndarray] = {}

    with pytest.raises(_Captured):
        vel.preprocess_for_velocity(adata, scv=_scv_recording_x(seen))

    np.testing.assert_allclose(seen["X"], _dense(adata.layers["spliced"]))


@pytest.mark.asyncio
async def test_scvelo_normalization_of_default_preprocessed_data_is_finite():
    """Real scVelo on a toy dataset: no NaN reaches gene selection."""
    scv = pytest.importorskip("scvelo")
    adata = await _prepared("pearson_residuals")

    vel._use_counts_as_velocity_x(adata)
    vel._filter_and_normalize_for_velocity(
        adata, min_shared_counts=5, n_top_genes=40, scv=scv
    )

    values = _dense(adata.X)
    assert np.isfinite(values).all()
    assert values.min() >= 0


@pytest.mark.asyncio
@pytest.mark.parametrize("state", STATES)
async def test_velovi_prepares_spliced_counts(state):
    adata = await _prepared(state)
    seen: dict[str, np.ndarray] = {}

    with pytest.raises(Exception) as excinfo:
        await vel._prepare_velovi_data(adata, None, scv=_scv_recording_x(seen))

    assert isinstance(excinfo.value.__cause__, _Captured)
    np.testing.assert_allclose(seen["X"], _dense(adata.layers["spliced"]))


# ---------------------------------------------------------------------------
# Registration
# ---------------------------------------------------------------------------


@pytest.mark.asyncio
@pytest.mark.parametrize("state", STATES)
async def test_paste_normalizes_counts(state):
    slices = [await _prepared(state, seed=0), await _prepared(state, seed=1)]
    genes = list(slices[0].var_names.intersection(slices[1].var_names))

    prepared = reg._prepare_paste_slices(slices, genes, "spatial")

    for original, result in zip(slices, prepared, strict=True):
        counts = _counts_of(original)[:, original.var_names.get_indexer(genes)]
        np.testing.assert_allclose(_dense(result.X), _log_normalized(counts), rtol=1e-5)


@pytest.mark.asyncio
async def test_paste_refuses_residuals_instead_of_clipping_them():
    """Clipping turned every below-expectation value into a zero count."""
    adata = await _prepared("pearson_residuals")
    del adata.raw
    del adata.layers["counts"]

    with pytest.raises(DataError, match="negative values"):
        reg._prepare_paste_slices([adata], list(adata.var_names), "spatial")


@pytest.mark.asyncio
async def test_stalign_sums_counts_not_residuals():
    adata = await _prepared("pearson_residuals")
    source = await reg._stalign_expression_source(adata, _Ctx())
    np.testing.assert_allclose(_dense(source[:, adata.var_names].X), _counts_of(adata))

    del adata.raw
    source = await reg._stalign_expression_source(adata, _Ctx())
    np.testing.assert_allclose(_dense(source.X), _dense(adata.layers["counts"]))

    del adata.layers["counts"]
    with pytest.raises(DataError, match="stalign_use_expression=False"):
        await reg._stalign_expression_source(adata, _Ctx())


@pytest.mark.asyncio
async def test_stalign_uses_non_negative_x_as_is():
    adata = await _prepared("log")
    assert await reg._stalign_expression_source(adata, _Ctx()) is adata


# ---------------------------------------------------------------------------
# Visualization
# ---------------------------------------------------------------------------


@pytest.mark.asyncio
async def test_expression_plots_show_log_normalized_counts_not_residuals():
    adata = await _prepared("pearson_residuals")
    residuals = _dense(adata.X).copy()

    view, note = viz_core.expression_view_for_plotting(adata)

    np.testing.assert_allclose(
        _dense(view.X), _log_normalized(_counts_of(adata)), rtol=1e-5
    )
    assert "log1p-normalized counts" in note
    np.testing.assert_allclose(_dense(adata.X), residuals)
    assert view.obsm["spatial"] is adata.obsm["spatial"]


@pytest.mark.asyncio
@pytest.mark.parametrize("state", ["log", "none"])
async def test_expression_plots_keep_non_negative_x(state):
    adata = await _prepared(state)
    view, note = viz_core.expression_view_for_plotting(adata)
    assert view is adata
    assert note is None


@pytest.mark.asyncio
@pytest.mark.parametrize("plot_type", ["feature", "expression", "interaction"])
async def test_visualize_data_hands_expression_handlers_expression(
    plot_type, monkeypatch
):
    adata = await _prepared("pearson_residuals")
    seen: dict[str, np.ndarray] = {}

    async def _handler(data, _params, _ctx):
        seen["X"] = _dense(data.X)
        raise _Captured

    monkeypatch.setitem(viz_main.PLOT_HANDLERS, plot_type, _handler)
    params = SimpleNamespace(plot_type=plot_type, subtype=None, basis="spatial")
    ctx = _Ctx(adata)

    with pytest.raises(_Captured):
        await viz_main._create_and_export_visualization("d", ctx, params)

    np.testing.assert_allclose(seen["X"], _log_normalized(_counts_of(adata)), rtol=1e-5)
    assert any("log1p-normalized counts" in msg for msg in ctx.infos)


@pytest.mark.asyncio
async def test_visualize_data_leaves_other_plot_types_on_the_dataset(monkeypatch):
    adata = await _prepared("pearson_residuals")
    seen: dict[str, object] = {}

    async def _handler(data, _params, _ctx):
        seen["adata"] = data
        raise _Captured

    monkeypatch.setitem(viz_main.PLOT_HANDLERS, "statistics", _handler)
    params = SimpleNamespace(plot_type="statistics", subtype=None, basis=None)

    with pytest.raises(_Captured):
        await viz_main._create_and_export_visualization("d", _Ctx(adata), params)

    # Non-expression plots draw the dataset's own X (on a per-plot copy that
    # shares it), not a log-normalized replacement.
    assert seen["adata"].X is adata.X
    assert seen["adata"] is not adata
    assert isinstance(adata.obs, pd.DataFrame)
