"""Parameter wiring contracts for preprocessing, embeddings, DE and dynamics.

Each test sets parameters to non-default values, replaces only the heavy
backend with a recorder, and checks that every value reaches the backend under
the argument name the backend expects. The argument-passing code in the tools
runs unmodified.
"""

from __future__ import annotations

import sys
from contextlib import contextmanager
from types import ModuleType, SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData

from chatspatial.models.data import (
    DifferentialExpressionParameters,
    PreprocessingParameters,
    RNAVelocityParameters,
    TrajectoryParameters,
)
from chatspatial.tools import differential as differential_mod
from chatspatial.tools import embeddings as emb
from chatspatial.tools import preprocessing as preprocessing_mod
from chatspatial.tools import trajectory as traj
from chatspatial.tools import velocity as vel
from chatspatial.utils.dependency_manager import REnvironment
from chatspatial.utils.exceptions import DataError

pytestmark = pytest.mark.unit


class _Ctx:
    def __init__(self, adata: AnnData):
        self._adata = adata
        self.saved_adata: AnnData | None = None
        self.warnings: list[str] = []
        self.infos: list[str] = []

    async def get_adata(self, _data_id: str) -> AnnData:
        return self._adata

    async def set_adata(self, _data_id: str, adata: AnnData) -> None:
        self.saved_adata = adata

    async def warning(self, msg: str) -> None:
        self.warnings.append(msg)

    async def info(self, msg: str) -> None:
        self.infos.append(msg)

    def log_config(self, _title: str, _config: dict) -> None:
        return None


def _counts_adata(n_obs: int = 30, n_vars: int = 120, seed: int = 3) -> AnnData:
    rng = np.random.default_rng(seed)
    adata = AnnData(X=rng.poisson(5, size=(n_obs, n_vars)).astype(np.float32))
    adata.var_names = [f"gene_{i}" for i in range(n_vars)]
    adata.obs_names = [f"cell_{i}" for i in range(n_obs)]
    return adata


# ---------------------------------------------------------------------------
# Preprocessing
# ---------------------------------------------------------------------------


def _install_light_preprocessing(monkeypatch: pytest.MonkeyPatch) -> None:
    """Replace scanpy steps that are not under test with cheap stand-ins."""

    async def _noop_unique(_adata, _ctx, _label):
        return None

    def _qc(adata, qc_vars=None, percent_top=None, inplace=True):
        del qc_vars, percent_top, inplace
        counts = np.asarray(adata.X)
        adata.obs["n_genes_by_counts"] = (counts > 0).sum(axis=1)
        adata.obs["total_counts"] = counts.sum(axis=1)

    def _hvg(adata, n_top_genes=2000, **_kwargs):
        flags = np.zeros(adata.n_vars, dtype=bool)
        flags[: min(int(n_top_genes), adata.n_vars)] = True
        adata.var["highly_variable"] = flags

    def _no_op(*_args, **_kwargs):
        return None

    monkeypatch.setattr(
        preprocessing_mod, "ensure_unique_var_names_async", _noop_unique
    )
    monkeypatch.setattr(
        preprocessing_mod,
        "standardize_adata",
        lambda adata, copy=False: adata.copy() if copy else adata,
    )
    monkeypatch.setattr(preprocessing_mod.sc.pp, "calculate_qc_metrics", _qc)
    for name in ("filter_genes", "filter_cells", "normalize_total", "log1p", "scale"):
        monkeypatch.setattr(preprocessing_mod.sc.pp, name, _no_op)
    monkeypatch.setattr(preprocessing_mod.sc.pp, "highly_variable_genes", _hvg)


def _install_fake_scvi(monkeypatch: pytest.MonkeyPatch, calls: dict) -> None:
    class _FakeSCVI:
        @staticmethod
        def setup_anndata(adata, layer=None, batch_key=None):
            calls["setup"] = {"layer": layer, "batch_key": batch_key}

        def __init__(self, adata, **kwargs):
            self._adata = adata
            calls["init"] = kwargs

        def train(self, **kwargs):
            calls["train"] = kwargs

        def get_latent_representation(self):
            return np.ones((self._adata.n_obs, 2))

        def get_normalized_expression(self, library_size=1e4):
            del library_size
            return np.ones((self._adata.n_obs, self._adata.n_vars))

    monkeypatch.setitem(
        sys.modules, "scvi", SimpleNamespace(model=SimpleNamespace(SCVI=_FakeSCVI))
    )
    monkeypatch.setattr(
        preprocessing_mod, "require", lambda name, *_a, **_k: sys.modules[name]
    )


_SCVI_FIELDS = {
    # field: (non-default value, recorded call, backend argument)
    "scvi_n_hidden": (64, "init", "n_hidden"),
    "scvi_n_latent": (7, "init", "n_latent"),
    "scvi_n_layers": (2, "init", "n_layers"),
    "scvi_dropout_rate": (0.25, "init", "dropout_rate"),
    "scvi_gene_likelihood": ("nb", "init", "gene_likelihood"),
    "scvi_max_epochs": (11, "train", "max_epochs"),
    "scvi_early_stopping": (False, "train", "early_stopping"),
    "scvi_early_stopping_patience": (9, "train", "early_stopping_patience"),
    "scvi_train_size": (0.8, "train", "train_size"),
    "batch_key": ("sample", "setup", "batch_key"),
}


@pytest.mark.asyncio
async def test_every_scvi_field_reaches_scvi_tools(monkeypatch: pytest.MonkeyPatch):
    _install_light_preprocessing(monkeypatch)
    calls: dict = {}
    _install_fake_scvi(monkeypatch, calls)
    adata = _counts_adata()
    adata.obs["sample"] = ["s1", "s2"] * (adata.n_obs // 2)

    params = PreprocessingParameters(
        normalization="scvi",
        filter_mito_pct=None,
        **{field: value for field, (value, _, _) in _SCVI_FIELDS.items()},
    )
    await preprocess_data_checked(adata, params)

    for field, (value, call, argument) in _SCVI_FIELDS.items():
        assert calls[call][argument] == value, field


async def preprocess_data_checked(adata: AnnData, params) -> _Ctx:
    ctx = _Ctx(adata)
    await preprocessing_mod.preprocess_data("d", ctx, params)
    assert ctx.saved_adata is not None
    return ctx


@pytest.mark.asyncio
async def test_scvi_full_training_set_turns_off_early_stopping(
    monkeypatch: pytest.MonkeyPatch,
):
    """train_size=1.0 leaves no validation ELBO; scvi-tools raises without this."""
    _install_light_preprocessing(monkeypatch)
    calls: dict = {}
    _install_fake_scvi(monkeypatch, calls)

    ctx = await preprocess_data_checked(
        _counts_adata(),
        PreprocessingParameters(
            normalization="scvi", filter_mito_pct=None, scvi_train_size=1.0
        ),
    )

    assert calls["train"]["train_size"] == 1.0
    assert calls["train"]["early_stopping"] is False
    assert any("early stopping was disabled" in w for w in ctx.warnings)


@pytest.mark.asyncio
async def test_target_sum_outside_log_normalization_is_reported(
    monkeypatch: pytest.MonkeyPatch,
):
    _install_light_preprocessing(monkeypatch)
    _install_fake_scvi(monkeypatch, {})

    ctx = await preprocess_data_checked(
        _counts_adata(),
        PreprocessingParameters(
            normalization="scvi", filter_mito_pct=None, normalize_target_sum=1e4
        ),
    )

    assert any("normalize_target_sum" in w for w in ctx.warnings)


_SCRUBLET_FIELDS = {
    "scrublet_expected_doublet_rate": (0.12, "expected_doublet_rate"),
    "scrublet_threshold": (0.33, "threshold"),
    "scrublet_sim_doublet_ratio": (3.5, "sim_doublet_ratio"),
    "scrublet_n_prin_comps": (12, "n_prin_comps"),
    "batch_key": ("sample", "batch_key"),
}


@pytest.mark.asyncio
async def test_every_scrublet_field_reaches_scanpy(monkeypatch: pytest.MonkeyPatch):
    _install_light_preprocessing(monkeypatch)
    recorded: dict = {}

    def _scrublet(adata, **kwargs):
        recorded.update(kwargs)
        adata.obs["predicted_doublet"] = np.zeros(adata.n_obs, dtype=bool)
        adata.obs["doublet_score"] = np.zeros(adata.n_obs)

    monkeypatch.setattr(preprocessing_mod.sc.pp, "scrublet", _scrublet)
    adata = _counts_adata(n_obs=120)
    adata.obs["sample"] = ["s1", "s2"] * 60

    await preprocess_data_checked(
        adata,
        PreprocessingParameters(
            normalization="log",
            filter_mito_pct=None,
            use_scrublet=True,
            **{field: value for field, (value, _) in _SCRUBLET_FIELDS.items()},
        ),
    )

    for field, (value, argument) in _SCRUBLET_FIELDS.items():
        assert recorded[argument] == value, field


@pytest.mark.asyncio
async def test_explicit_n_hvgs_on_small_panel_is_reported(
    monkeypatch: pytest.MonkeyPatch,
):
    _install_light_preprocessing(monkeypatch)

    ctx = await preprocess_data_checked(
        _counts_adata(n_vars=60),
        PreprocessingParameters(normalization="log", filter_mito_pct=None, n_hvgs=10),
    )

    assert int(ctx.saved_adata.var["highly_variable"].sum()) == 60
    assert any("n_hvgs=10 was not applied" in w for w in ctx.warnings)


def _install_fake_sctransform(
    monkeypatch: pytest.MonkeyPatch, adata: AnnData
) -> SimpleNamespace:
    """Fake rpy2 session that records the R code and the variables bound for it."""
    record = SimpleNamespace(code=[], env=None)
    n_genes = adata.n_vars

    def _ro_r(code: str):
        text = code.strip()
        record.code.append(text)
        if text == "pearson_residuals":
            return np.zeros((n_genes, adata.n_obs))
        if text == "residual_variance":
            return np.linspace(0.0, 1.0, n_genes)
        if text == "kept_genes":
            return list(adata.var_names)
        return None

    class _Converter:
        def __add__(self, _other):
            return self

    ro_mod = ModuleType("rpy2.robjects")
    ro_mod.default_converter = _Converter()
    ro_mod.NULL = object()
    ro_mod.StrVector = list
    ro_mod.r = _ro_r
    ro_mod.globalenv = {}

    @contextmanager
    def _local_context(*, use_rlock: bool = True):
        del use_rlock
        previous = ro_mod.globalenv
        ro_mod.globalenv = {}
        try:
            yield ro_mod.globalenv
        finally:
            record.env = ro_mod.globalenv
            ro_mod.globalenv = previous

    ro_mod.local_context = _local_context

    @contextmanager
    def _localconverter(_converter):
        yield

    class _RLock:
        def __enter__(self):
            return self

        def __exit__(self, *_exc):
            return False

    environment = REnvironment(
        robjects=ro_mod,
        pandas2ri=SimpleNamespace(converter=_Converter()),
        numpy2ri=SimpleNamespace(converter=_Converter()),
        packages=SimpleNamespace(importr=lambda _package: object()),
        conversion=SimpleNamespace(localconverter=_localconverter),
        openrlib=SimpleNamespace(rlock=_RLock()),
        anndata2ri=None,
    )
    monkeypatch.setattr(
        preprocessing_mod, "validate_r_environment", lambda *_a, **_k: environment
    )
    return record


@pytest.mark.asyncio
async def test_sctransform_receives_exclude_poisson_and_all_cells(
    monkeypatch: pytest.MonkeyPatch,
):
    """sct_exclude_poisson was never passed to vst; n_cells=NULL meant 2000 in v2."""
    _install_light_preprocessing(monkeypatch)
    adata = _counts_adata(n_obs=40)
    record = _install_fake_sctransform(monkeypatch, adata)

    await preprocess_data_checked(
        adata,
        PreprocessingParameters(
            normalization="sct",
            filter_mito_pct=None,
            sct_method="offset",
            sct_exclude_poisson=False,
            sct_n_cells=None,
        ),
    )

    vst_code = next(code for code in record.code if "sctransform::vst" in code)
    assert "exclude_poisson = exclude_poisson_param" in vst_code
    assert "n_cells = n_cells_param" in vst_code
    assert record.env["exclude_poisson_param"] is False
    assert record.env["n_cells_param"] == 40
    assert record.env["vst_flavor"] == "v1"


@pytest.mark.asyncio
async def test_sctransform_v2_reports_overridden_exclude_poisson(
    monkeypatch: pytest.MonkeyPatch,
):
    _install_light_preprocessing(monkeypatch)
    adata = _counts_adata()
    record = _install_fake_sctransform(monkeypatch, adata)

    ctx = await preprocess_data_checked(
        adata,
        PreprocessingParameters(
            normalization="sct",
            filter_mito_pct=None,
            sct_exclude_poisson=False,
            sct_n_cells=500,
            n_hvgs=100,
        ),
    )

    assert record.env["n_cells_param"] == 500
    assert record.env["vst_flavor"] == "v2"
    assert any("sct_exclude_poisson=False has no effect" in w for w in ctx.warnings)
    assert any("n_hvgs=100 was ignored" in w for w in ctx.warnings)


# ---------------------------------------------------------------------------
# Embeddings
# ---------------------------------------------------------------------------


def _install_recording_embeddings(monkeypatch: pytest.MonkeyPatch) -> dict:
    calls: dict = {}

    def _pca(adata, **kwargs):
        calls["pca"] = kwargs
        adata.obsm["X_pca"] = np.zeros((adata.n_obs, kwargs["n_comps"]))
        return True

    def _neighbors(adata, **kwargs):
        calls["neighbors"] = kwargs
        adata.uns["neighbors"] = {"params": {"n_neighbors": kwargs["n_neighbors"]}}
        return True

    def _umap(adata, **kwargs):
        calls["umap"] = kwargs
        adata.obsm["X_umap"] = np.zeros((adata.n_obs, 2))
        return True

    def _cluster(name):
        def _run(adata, **kwargs):
            calls[name] = kwargs
            if kwargs["key_added"] in adata.obs:
                return False
            adata.obs[kwargs["key_added"]] = pd.Categorical(["0"] * adata.n_obs)
            return True

        return _run

    def _diffmap(adata, **kwargs):
        calls["diffmap"] = kwargs
        return True

    def _spatial(adata, **kwargs):
        calls["spatial"] = kwargs
        return True

    monkeypatch.setattr(emb, "ensure_pca", _pca)
    monkeypatch.setattr(emb, "ensure_neighbors", _neighbors)
    monkeypatch.setattr(emb, "ensure_umap", _umap)
    monkeypatch.setattr(emb, "ensure_leiden", _cluster("leiden"))
    monkeypatch.setattr(emb, "ensure_louvain", _cluster("louvain"))
    monkeypatch.setattr(emb, "ensure_diffmap", _diffmap)
    monkeypatch.setattr(emb, "ensure_spatial_neighbors", _spatial)
    monkeypatch.setattr(emb, "store_analysis_metadata", lambda *_a, **_k: None)
    monkeypatch.setattr(emb, "export_analysis_result", lambda *_a, **_k: [])
    return calls


_EMBEDDING_FIELDS = {
    "n_pcs": (12, [("pca", "n_comps"), ("neighbors", "n_pcs")]),
    "use_highly_variable": (False, [("pca", "use_highly_variable")]),
    "n_neighbors": (7, [("neighbors", "n_neighbors")]),
    "umap_min_dist": (0.2, [("umap", "min_dist")]),
    "clustering_method": ("louvain", [("louvain", "key_added")]),
    "clustering_resolution": (0.4, [("louvain", "resolution")]),
    "clustering_key": ("my_clusters", [("louvain", "key_added")]),
    "diffmap_n_comps": (5, [("diffmap", "n_comps")]),
    "spatial_coord_type": ("grid", [("spatial", "coord_type")]),
    "spatial_n_neighs": (4, [("spatial", "n_neighs")]),
    "spatial_n_rings": (2, [("spatial", "n_rings")]),
    "random_state": (
        11,
        [
            ("pca", "random_state"),
            ("neighbors", "random_state"),
            ("umap", "random_state"),
            ("louvain", "random_state"),
        ],
    ),
}


@pytest.mark.asyncio
async def test_every_embedding_field_reaches_its_backend(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    calls = _install_recording_embeddings(monkeypatch)
    values = {field: value for field, (value, _) in _EMBEDDING_FIELDS.items()}
    params = emb.EmbeddingParameters(compute_diffmap=True, **values)

    await emb.compute_embeddings("d", _Ctx(minimal_spatial_adata.copy()), params)

    for field, (value, targets) in _EMBEDDING_FIELDS.items():
        for call, argument in targets:
            recorded = calls[call][argument]
            if field == "clustering_method":
                assert call in calls, field
                continue
            assert recorded == value, (field, call, argument)


@pytest.mark.asyncio
async def test_louvain_without_key_writes_its_own_column(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    """Louvain used obs['leiden'], and an existing Leiden column blocked it."""
    calls = _install_recording_embeddings(monkeypatch)
    adata = minimal_spatial_adata.copy()
    adata.obs["leiden"] = pd.Categorical(["a", "b"] * (adata.n_obs // 2))
    ctx = _Ctx(adata)

    result = await emb.compute_embeddings(
        "d", ctx, emb.EmbeddingParameters(clustering_method="louvain")
    )

    assert calls["louvain"]["key_added"] == "louvain"
    assert "louvain" in ctx.saved_adata.obs
    assert ctx.saved_adata.obs["leiden"].nunique() == 2
    assert any("Louvain clustering" in item for item in result.computed)


# ---------------------------------------------------------------------------
# Differential expression
# ---------------------------------------------------------------------------


@pytest.mark.asyncio
async def test_pairwise_comparison_enforces_min_cells(monkeypatch):
    """min_cells only guarded the all-groups path; pairwise tests ran on 2 cells."""
    adata = _counts_adata(n_obs=12, n_vars=20)
    adata.obs["group"] = ["A"] * 2 + ["B"] * 10

    def _unexpected(*_a, **_k):
        raise AssertionError("rank_genes_groups must not run")

    monkeypatch.setattr(differential_mod.sc.tl, "rank_genes_groups", _unexpected)
    with pytest.raises(DataError, match="min_cells=3"):
        await differential_mod.differential_expression(
            "d",
            _Ctx(adata),
            DifferentialExpressionParameters(group_key="group", group1="A", group2="B"),
        )
    with pytest.raises(DataError, match="'rest': 2"):
        await differential_mod.differential_expression(
            "d",
            _Ctx(adata),
            DifferentialExpressionParameters(
                group_key="group", group1="B", min_cells=5
            ),
        )


# ---------------------------------------------------------------------------
# Trajectory
# ---------------------------------------------------------------------------


def test_palantir_start_cell_is_the_nearest_boundary_cell():
    ms = pd.DataFrame(
        {"dc1": [0.0, 1.0, 9.0, 10.0, 5.0], "dc2": [5.0, 4.0, 4.0, 5.0, 0.0]},
        index=[f"c{i}" for i in range(5)],
    )
    # c1 is interior; the boundary cells are c0, c3 (dc1) and c4, c0/c3 (dc2).
    assert traj._palantir_effective_start_cell(ms, "c1") == "c0"
    assert traj._palantir_effective_start_cell(ms, "c2") == "c3"
    assert traj._palantir_effective_start_cell(ms, "c4") == "c4"


def _fake_palantir(calls: dict) -> SimpleNamespace:
    def _run_diffusion_maps(pca_df, **kwargs):
        calls["diffusion"] = kwargs
        return pca_df

    def _multiscale(dm_res):
        n = len(dm_res)
        return pd.DataFrame(
            {"dc1": np.linspace(0.0, 1.0, n), "dc2": np.ones(n)}, index=dm_res.index
        )

    def _run_palantir(ms_data, start_cell, **kwargs):
        calls["palantir"] = {"start_cell": start_cell, **kwargs}
        return SimpleNamespace(
            pseudotime=pd.Series(np.linspace(0.0, 1.0, len(ms_data)), ms_data.index),
            branch_probs=pd.DataFrame(np.ones((len(ms_data), 1)), ms_data.index),
        )

    return SimpleNamespace(
        utils=SimpleNamespace(
            run_diffusion_maps=_run_diffusion_maps,
            determine_multiscale_space=_multiscale,
        ),
        core=SimpleNamespace(run_palantir=_run_palantir),
    )


def _silence_trajectory_exports(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(
        "chatspatial.utils.adata_utils.store_analysis_metadata",
        lambda *_a, **_k: None,
    )
    monkeypatch.setattr(
        "chatspatial.utils.results_export.export_analysis_result",
        lambda *_a, **_k: [],
    )


@pytest.mark.asyncio
async def test_palantir_fields_reach_palantir_and_root_records_actual_start(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    calls: dict = {}
    monkeypatch.setattr(traj, "require", lambda *_a, **_k: _fake_palantir(calls))
    _silence_trajectory_exports(monkeypatch)
    adata = minimal_spatial_adata.copy()
    requested = str(adata.obs_names[20])  # interior on dc1 = linspace
    ctx = _Ctx(adata)

    await traj.analyze_trajectory(
        "d",
        ctx,
        TrajectoryParameters(
            method="palantir",
            root_cells=[requested, str(adata.obs_names[1])],
            palantir_n_diffusion_components=6,
            palantir_n_waypoints=77,
        ),
    )

    assert calls["diffusion"]["n_components"] == 6
    assert calls["palantir"]["num_waypoints"] == 77
    assert calls["palantir"]["start_cell"] == requested
    actual = ctx.saved_adata.uns[traj.TRAJECTORY_ROOT_KEY]
    assert actual == str(adata.obs_names[0])
    assert any(f"from '{actual}'" in w for w in ctx.warnings)
    assert any("Only the first of 2 root_cells" in w for w in ctx.warnings)


@pytest.mark.asyncio
async def test_cellrank_fields_reach_the_kernel_builder(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    recorded: dict = {}

    def _cellrank(adata, **kwargs):
        recorded.update(kwargs)
        adata.obs["pseudotime"] = np.linspace(0.0, 1.0, adata.n_obs)
        adata.uns[traj.TRAJECTORY_SPATIAL_WEIGHT_KEY] = kwargs["spatial_weight"]
        return adata

    monkeypatch.setattr(traj, "infer_spatial_trajectory_cellrank", _cellrank)
    _silence_trajectory_exports(monkeypatch)
    adata = minimal_spatial_adata.copy()
    adata.uns["velocity_method"] = "scvelo_stochastic"
    ctx = _Ctx(adata)

    await traj.analyze_trajectory(
        "d",
        ctx,
        TrajectoryParameters(
            method="cellrank",
            spatial_weight=0.3,
            cellrank_kernel_weights=[0.6, 0.4],
            cellrank_n_states=4,
            cellrank_stability_threshold=0.8,
            root_cells=[str(adata.obs_names[0])],
        ),
    )

    assert recorded == {
        "spatial_weight": 0.3,
        "kernel_weights": (0.6, 0.4),
        "n_states": 4,
        "stability_threshold": 0.8,
        # Orients the macrostate fallback pseudotime when no terminal states.
        "root_cells": [str(adata.obs_names[0])],
    }
    assert any("CellRank orders cells" in w for w in ctx.warnings)


@pytest.mark.asyncio
async def test_stale_run_keys_do_not_leak_into_a_new_run(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    """A CellRank run's spatial weight was reported for a later DPT run."""
    adata = minimal_spatial_adata.copy()
    adata.uns[traj.TRAJECTORY_SPATIAL_WEIGHT_KEY] = 0.5
    adata.uns[traj.TRAJECTORY_ROOT_KEY] = "stale_cell"

    def _dpt(candidate, root_cells=None):
        del root_cells
        candidate.obs["dpt_pseudotime"] = np.linspace(0.0, 1.0, candidate.n_obs)
        return candidate

    monkeypatch.setattr(traj, "compute_dpt_trajectory", _dpt)
    _silence_trajectory_exports(monkeypatch)
    ctx = _Ctx(adata)

    result = await traj.analyze_trajectory(
        "d", ctx, TrajectoryParameters(method="dpt", spatial_weight=0.5)
    )

    assert result.spatial_weight == 0.0
    assert traj.TRAJECTORY_ROOT_KEY not in ctx.saved_adata.uns
    assert not any("stale_cell" in w for w in ctx.warnings)


# ---------------------------------------------------------------------------
# RNA velocity
# ---------------------------------------------------------------------------


def _velocity_adata(n_obs: int = 60, n_vars: int = 80) -> AnnData:
    adata = _counts_adata(n_obs=n_obs, n_vars=n_vars, seed=5)
    rng = np.random.default_rng(9)
    adata.layers["spliced"] = adata.X.copy()
    adata.layers["unspliced"] = rng.poisson(2, size=adata.shape).astype(np.float32)
    return adata


def test_scvelo_preprocessing_fields_reach_backends(monkeypatch):
    recorded: dict = {}
    fake_scv = SimpleNamespace(
        pp=SimpleNamespace(
            filter_genes=lambda _a, **kw: recorded.update(filter=kw),
            normalize_per_cell=lambda *_a, **_k: None,
            moments=lambda adata, **_k: adata.layers.update(
                Ms=adata.X.copy(), Mu=adata.X.copy()
            ),
        )
    )
    monkeypatch.setattr(
        vel,
        "ensure_highly_variable_genes",
        lambda _a, n, **kw: recorded.update(hvg=(n, kw)),
    )
    monkeypatch.setattr(
        "scanpy.pp.neighbors", lambda _a, **kw: recorded.update(neighbors=kw)
    )
    monkeypatch.setattr("scanpy.pp.log1p", lambda *_a, **_k: None)
    params = RNAVelocityParameters(
        min_shared_counts=7, n_top_genes=33, n_pcs=9, n_neighbors=12
    )

    vel.preprocess_for_velocity(_velocity_adata(), params=params, scv=fake_scv)

    assert recorded["filter"] == {"min_shared_counts": 7}
    assert recorded["hvg"][0] == 33
    assert recorded["neighbors"] == {"n_pcs": 9, "n_neighbors": 12}


def test_velocity_pca_is_recomputed_on_velocity_genes():
    """A carried-in 3-component PCA made n_pcs=5 fail and n_pcs<3 only slice it."""
    adata = _velocity_adata()
    adata.obsm["X_pca"] = np.zeros((adata.n_obs, 3))
    adata.uns["pca"] = {"variance_ratio": np.ones(3)}
    fake_scv = SimpleNamespace(
        pp=SimpleNamespace(
            filter_genes=lambda *_a, **_k: None,
            normalize_per_cell=lambda *_a, **_k: None,
            moments=lambda adata, **_k: adata.layers.update(
                Ms=adata.X.copy(), Mu=adata.X.copy()
            ),
        )
    )

    out = vel.preprocess_for_velocity(
        adata,
        params=RNAVelocityParameters(n_top_genes=60, n_pcs=5, n_neighbors=10),
        scv=fake_scv,
    )

    assert out.n_vars == 60
    assert out.obsm["X_pca"].shape[1] == 5
    assert np.abs(out.obsm["X_pca"]).sum() > 0


@pytest.mark.asyncio
async def test_existing_moments_report_ignored_preprocessing_fields(monkeypatch):
    adata = _velocity_adata()
    adata.layers["Ms"] = adata.X.copy()
    adata.layers["Mu"] = adata.X.copy()
    fake_scv = SimpleNamespace(
        tl=SimpleNamespace(
            velocity=lambda *_a, **_k: None,
            velocity_graph=lambda a, **_k: a.uns.update(velocity_graph=np.eye(1)),
        )
    )
    monkeypatch.setattr(vel, "require", lambda *_a, **_k: fake_scv)
    monkeypatch.setattr(vel, "store_analysis_metadata", lambda *_a, **_k: None)
    monkeypatch.setattr(vel, "export_analysis_result", lambda *_a, **_k: [])
    ctx = _Ctx(adata)

    await vel.analyze_rna_velocity(
        "d", ctx, RNAVelocityParameters(n_top_genes=500, n_neighbors=10)
    )

    assert any(
        "n_neighbors, n_top_genes had no effect" in w for w in ctx.warnings
    ), ctx.warnings


_VELOVI_FIELDS = {
    "velovi_n_hidden": (32, "init", "n_hidden"),
    "velovi_n_latent": (4, "init", "n_latent"),
    "velovi_n_layers": (2, "init", "n_layers"),
    "velovi_dropout_rate": (0.3, "init", "dropout_rate"),
    "velovi_n_epochs": (5, "train", "max_epochs"),
    "velovi_learning_rate": (0.02, "train", "lr"),
}


@pytest.mark.asyncio
async def test_every_velovi_field_reaches_scvi_tools(monkeypatch):
    calls: dict = {}
    adata = _velocity_adata(n_obs=20, n_vars=10)

    async def _prepare(source, _ctx, params=None, *, scv=None):
        del scv
        calls["prepare_params"] = params
        prepared = source.copy()
        prepared.layers["Ms"] = prepared.layers["spliced"]
        prepared.layers["Mu"] = prepared.layers["unspliced"]
        return prepared

    class _FakeVELOVI:
        @staticmethod
        def setup_anndata(_adata, **kwargs):
            calls["setup"] = kwargs

        def __init__(self, prepared, **kwargs):
            self._shape = prepared.shape
            calls["init"] = kwargs

        def train(self, **kwargs):
            calls["train"] = kwargs

        def get_latent_time(self, **_kwargs):
            return np.ones(self._shape)

        def get_velocity(self, **_kwargs):
            return np.ones(self._shape)

        def get_latent_representation(self):
            return np.ones((self._shape[0], 2))

    monkeypatch.setattr(vel, "_prepare_velovi_data", _prepare)
    monkeypatch.setattr(vel, "require", lambda *_a, **_k: SimpleNamespace())
    monkeypatch.setattr(
        vel,
        "require_module",
        lambda *_a, **_k: SimpleNamespace(VELOVI=_FakeVELOVI),
    )
    monkeypatch.setattr(
        vel,
        "get_accelerator",
        lambda prefer_gpu=False: calls.update(prefer_gpu=prefer_gpu) or "cpu",
    )
    monkeypatch.setattr(vel, "store_velovi_essential_data", lambda *_a, **_k: None)
    monkeypatch.setattr(vel, "store_analysis_metadata", lambda *_a, **_k: None)
    monkeypatch.setattr(vel, "export_analysis_result", lambda *_a, **_k: [])
    params = RNAVelocityParameters(
        method="velovi",
        velovi_use_gpu=True,
        min_shared_counts=4,
        **{field: value for field, (value, _, _) in _VELOVI_FIELDS.items()},
    )

    await vel.analyze_rna_velocity("d", _Ctx(adata), params)

    for field, (value, call, argument) in _VELOVI_FIELDS.items():
        assert calls[call][argument] == value, field
    assert calls["prefer_gpu"] is True
    assert calls["prepare_params"].min_shared_counts == 4


def _recording_seed(state: dict):
    @contextmanager
    def _scvi_seed(*_args, **_kwargs):
        state["seeded"] = True
        try:
            yield
        finally:
            state["seeded"] = False

    return _scvi_seed


@pytest.mark.asyncio
async def test_velovi_trains_and_samples_under_the_scvi_seed(monkeypatch):
    from chatspatial.tools.model_seeds import SCVI_RANDOM_SEED

    state = {"seeded": False}
    seen: dict = {}
    adata = _velocity_adata(n_obs=20, n_vars=10)

    async def _prepare(source, _ctx, params=None, *, scv=None):
        prepared = source.copy()
        prepared.layers["Ms"] = prepared.layers["spliced"]
        prepared.layers["Mu"] = prepared.layers["unspliced"]
        return prepared

    class _FakeVELOVI:
        @staticmethod
        def setup_anndata(_adata, **_kwargs):
            seen["setup"] = state["seeded"]

        def __init__(self, prepared, **_kwargs):
            self._shape = prepared.shape

        def train(self, **_kwargs):
            seen["train"] = state["seeded"]

        def get_latent_time(self, **_kwargs):
            seen["latent_time"] = state["seeded"]
            return np.ones(self._shape)

        def get_velocity(self, **_kwargs):
            seen["velocity"] = state["seeded"]
            return np.ones(self._shape)

        def get_latent_representation(self):
            return np.ones((self._shape[0], 2))

    monkeypatch.setattr(vel, "scvi_seed", _recording_seed(state))
    monkeypatch.setattr(vel, "_prepare_velovi_data", _prepare)
    monkeypatch.setattr(vel, "require", lambda *_a, **_k: SimpleNamespace())
    monkeypatch.setattr(
        vel, "require_module", lambda *_a, **_k: SimpleNamespace(VELOVI=_FakeVELOVI)
    )
    monkeypatch.setattr(vel, "store_velovi_essential_data", lambda *_a, **_k: None)
    recorded: dict = {}
    monkeypatch.setattr(
        vel,
        "store_analysis_metadata",
        lambda *_a, **kwargs: recorded.update(kwargs["parameters"]),
    )
    monkeypatch.setattr(vel, "export_analysis_result", lambda *_a, **_k: [])

    result = await vel.analyze_rna_velocity(
        "d", _Ctx(adata), RNAVelocityParameters(method="velovi", velovi_n_epochs=2)
    )

    assert seen == {"setup": True, "train": True, "latent_time": True, "velocity": True}
    assert not state["seeded"]
    assert result.random_seed == SCVI_RANDOM_SEED
    assert recorded["random_seed"] == SCVI_RANDOM_SEED


@pytest.mark.asyncio
async def test_scvi_normalization_trains_under_the_scvi_seed(monkeypatch):
    from chatspatial.tools.model_seeds import SCVI_RANDOM_SEED

    _install_light_preprocessing(monkeypatch)
    calls: dict = {}
    _install_fake_scvi(monkeypatch, calls)
    state = {"seeded": False}
    seen = {}
    fake_scvi = sys.modules["scvi"]
    original_train = fake_scvi.model.SCVI.train

    def _train(self, **kwargs):
        seen["train"] = state["seeded"]
        return original_train(self, **kwargs)

    monkeypatch.setattr(fake_scvi.model.SCVI, "train", _train)
    monkeypatch.setattr(preprocessing_mod, "scvi_seed", _recording_seed(state))

    ctx = await preprocess_data_checked(
        _counts_adata(),
        PreprocessingParameters(normalization="scvi", filter_mito_pct=None),
    )

    assert seen == {"train": True}
    assert not state["seeded"]
    assert ctx.saved_adata.uns["scvi"]["random_seed"] == SCVI_RANDOM_SEED
