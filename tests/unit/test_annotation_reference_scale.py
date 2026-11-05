"""Reference-based annotation must compare query and reference on one scale.

After preprocess_data, adata.raw holds counts while adata.X holds Pearson
residuals (the default normalization) or log-normalized expression, possibly
reduced to the highly variable genes. Tangram and SingleR compare a query with
a reference, so both inputs must be non-negative log-normalized expression
built the same way.
"""

from __future__ import annotations

import sys
from types import ModuleType

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scanpy as sc
from scipy import sparse

from chatspatial.models.data import AnnotationParameters
from chatspatial.tools import annotation as ann
from chatspatial.utils.exceptions import DataError

pytestmark = pytest.mark.unit

N_GENES = 30
N_HVG = 12


class DummyCtx:
    def __init__(self):
        self.warnings: list[str] = []

    async def warning(self, msg: str):
        self.warnings.append(msg)

    async def info(self, _msg: str):
        return None


class _Stop(Exception):
    """Raised by the fake backend once the inputs have been captured."""


def _counts(seed: int, n_obs: int = 40) -> ad.AnnData:
    rng = np.random.default_rng(seed)
    # Unequal depth per observation, so the scale of raw counts and of
    # log-normalized expression differ clearly.
    depth = rng.integers(1, 20, size=(n_obs, 1))
    X = rng.poisson(3 * depth, size=(n_obs, N_GENES)).astype(np.float32)
    adata = ad.AnnData(sparse.csr_matrix(X))
    adata.obs_names = [f"cell_{seed}_{i}" for i in range(n_obs)]
    adata.var_names = [f"Gene{i}" for i in range(N_GENES)]
    adata.obs["ctype"] = pd.Categorical(
        ["B"] * (n_obs // 2) + ["T"] * (n_obs - n_obs // 2)
    )
    adata.obsm["spatial"] = rng.uniform(0, 100, size=(n_obs, 2))
    return adata


def _expected_log_normalized(counts: ad.AnnData) -> np.ndarray:
    expected = counts.copy()
    sc.pp.normalize_total(expected, target_sum=1e4)
    sc.pp.log1p(expected)
    return expected.X.toarray()


def _preprocessed(counts: ad.AnnData, normalization: str) -> ad.AnnData:
    """Mimic preprocess_data: counts frozen in raw, X normalized, HVG subset."""
    adata = counts.copy()
    adata.raw = counts.copy()
    if normalization == "log":
        sc.pp.normalize_total(adata, target_sum=1e4)
        sc.pp.log1p(adata)
    else:
        sc.experimental.pp.normalize_pearson_residuals(adata)
    adata.var["highly_variable"] = [i < N_HVG for i in range(N_GENES)]
    return adata[:, adata.var["highly_variable"]].copy()


def _install_fake_tangram(monkeypatch: pytest.MonkeyPatch) -> dict:
    captured: dict = {}
    fake_tg = ModuleType("tangram")

    def _pp_adatas(adata_sc, adata_sp, genes=None):
        captured["sc"] = adata_sc.copy()
        captured["sp"] = adata_sp.copy()
        captured["genes"] = list(genes)

    def _map_cells_to_space(_adata_sc, adata_sp, **_kwargs):
        captured["density"] = adata_sp.obs.get("rna_count_based_density")
        raise _Stop

    fake_tg.pp_adatas = _pp_adatas
    fake_tg.map_cells_to_space = _map_cells_to_space
    monkeypatch.setitem(sys.modules, "tangram", fake_tg)
    monkeypatch.setattr(ann, "require", lambda *_a, **_k: fake_tg)
    monkeypatch.setattr(ann, "get_device", lambda prefer_gpu=False: "cpu")
    return captured


async def _run_tangram(query: ad.AnnData, reference: ad.AnnData) -> None:
    with pytest.raises(_Stop):
        await ann._annotate_with_tangram(
            query,
            AnnotationParameters(
                method="tangram", reference_data_id="ref", cell_type_key="ctype"
            ),
            DummyCtx(),
            "cell_type_tangram",
            "confidence_tangram",
            reference_adata=reference,
        )


@pytest.mark.asyncio
@pytest.mark.parametrize("query_norm", ["log", "pearson_residuals"])
async def test_tangram_query_is_log_normalized_like_log_reference(
    monkeypatch: pytest.MonkeyPatch, query_norm: str
):
    query_counts = _counts(seed=1)
    query = _preprocessed(query_counts, query_norm)
    reference = _preprocessed(_counts(seed=2), "log")
    captured = _install_fake_tangram(monkeypatch)

    await _run_tangram(query, reference)

    sp = captured["sp"]
    # Every measured gene, not only the highly variable subset of adata.X.
    assert list(sp.var_names) == list(query_counts.var_names)
    # Log-normalized counts, not the raw counts adata.raw holds.
    np.testing.assert_allclose(
        sp.X.toarray(), _expected_log_normalized(query_counts), rtol=1e-5
    )
    assert sp.X.max() < np.log1p(1e4)
    assert "spatial" in sp.obsm
    # Training genes still come from the reference's highly variable genes.
    assert captured["genes"] == [f"Gene{i}" for i in range(N_HVG)]


@pytest.mark.asyncio
async def test_tangram_reference_from_pearson_residuals_uses_counts(
    monkeypatch: pytest.MonkeyPatch,
):
    reference_counts = _counts(seed=2)
    reference = _preprocessed(reference_counts, "pearson_residuals")
    assert reference.X.min() < 0
    query = _preprocessed(_counts(seed=1), "pearson_residuals")
    captured = _install_fake_tangram(monkeypatch)

    await _run_tangram(query, reference)

    sc_view = captured["sc"]
    assert sc_view.X.min() >= 0
    np.testing.assert_allclose(
        sc_view.X.toarray(), _expected_log_normalized(reference_counts), rtol=1e-5
    )
    assert list(sc_view.obs["ctype"]) == list(reference.obs["ctype"])
    # The stored reference is left untouched.
    assert reference.X.min() < 0


@pytest.mark.asyncio
async def test_tangram_count_density_prior_comes_from_counts(
    monkeypatch: pytest.MonkeyPatch,
):
    query_counts = _counts(seed=1)
    query = _preprocessed(query_counts, "log")
    captured = _install_fake_tangram(monkeypatch)

    await _run_tangram(query, _preprocessed(_counts(seed=2), "log"))

    totals = np.asarray(query_counts.X.sum(axis=1)).ravel()
    np.testing.assert_allclose(
        np.asarray(captured["density"]), totals / totals.sum(), rtol=1e-6
    )


@pytest.mark.asyncio
async def test_tangram_rejects_residuals_without_counts(
    monkeypatch: pytest.MonkeyPatch,
):
    reference = _preprocessed(_counts(seed=2), "pearson_residuals")
    del reference.raw
    query = _preprocessed(_counts(seed=1), "log")
    _install_fake_tangram(monkeypatch)

    with pytest.raises(DataError, match="non-negative log-normalized.*reference"):
        await _run_tangram(query, reference)


def _install_fake_singler(monkeypatch: pytest.MonkeyPatch) -> dict:
    captured: dict = {}
    fake_singler = ModuleType("singler")

    def _annotate_single(**kwargs):
        captured.update(kwargs)
        raise _Stop

    fake_singler.annotate_single = _annotate_single
    monkeypatch.setitem(sys.modules, "singler", fake_singler)
    monkeypatch.setattr(
        ann,
        "require",
        lambda name, *_a, **_k: fake_singler if name == "singler" else object(),
    )
    monkeypatch.setattr(ann, "get", lambda *_a, **_k: None)
    return captured


def _singler_params() -> AnnotationParameters:
    return AnnotationParameters(
        method="singler", reference_data_id="ref", cell_type_key="ctype"
    )


@pytest.mark.asyncio
async def test_singler_reference_from_pearson_residuals_uses_counts(
    monkeypatch: pytest.MonkeyPatch,
):
    reference_counts = _counts(seed=2)
    reference = _preprocessed(reference_counts, "pearson_residuals")
    query = _preprocessed(_counts(seed=1), "pearson_residuals")
    query.layers["counts"] = query.raw[:, query.var_names].X
    captured = _install_fake_singler(monkeypatch)

    with pytest.raises(_Stop):
        await ann._annotate_with_singler(
            query, _singler_params(), DummyCtx(), "ct", "conf", reference
        )

    ref_data = captured["ref_data"]
    assert ref_data.min() >= 0
    np.testing.assert_allclose(
        ref_data.T.toarray(), _expected_log_normalized(reference_counts), rtol=1e-5
    )
    assert captured["ref_features"] == list(reference_counts.var_names)
    assert captured["test_data"].min() >= 0


@pytest.mark.asyncio
async def test_singler_rejects_reference_residuals_without_counts(
    monkeypatch: pytest.MonkeyPatch,
):
    reference = _preprocessed(_counts(seed=2), "pearson_residuals")
    del reference.raw
    query = _preprocessed(_counts(seed=1), "log")
    _install_fake_singler(monkeypatch)

    with pytest.raises(DataError, match="SingleR needs non-negative.*reference"):
        await ann._annotate_with_singler(
            query, _singler_params(), DummyCtx(), "ct", "conf", reference
        )


@pytest.mark.asyncio
async def test_singler_rejects_query_residuals_without_counts(
    monkeypatch: pytest.MonkeyPatch,
):
    reference = _preprocessed(_counts(seed=2), "log")
    query = _preprocessed(_counts(seed=1), "pearson_residuals")
    del query.raw
    _install_fake_singler(monkeypatch)

    with pytest.raises(DataError, match="SingleR needs non-negative.*query"):
        await ann._annotate_with_singler(
            query, _singler_params(), DummyCtx(), "ct", "conf", reference
        )


@pytest.mark.asyncio
@pytest.mark.parametrize("mode", ["cells", "clusters"])
async def test_tangram_validation_scores_projected_genes(
    monkeypatch: pytest.MonkeyPatch, mode: str
):
    """compare_spatial_geneexp takes project_genes' output, not the mapping.

    The fakes mirror the checks of tangram's own functions: compare rejects
    an AnnData without ``overlap_genes`` in ``uns`` (the mapping has none),
    and in clusters mode project_genes needs the cluster label so its
    reference rows match the mapping's cluster rows.
    """
    query = _preprocessed(_counts(seed=1), "log")
    reference = _preprocessed(_counts(seed=2), "log")
    calls: dict = {}
    fake_tg = ModuleType("tangram")

    def _pp_adatas(adata_sc, adata_sp, genes=None):
        for adata in (adata_sc, adata_sp):
            adata.uns["training_genes"] = list(genes)
            adata.uns["overlap_genes"] = list(adata_sc.var_names)

    def _map_cells_to_space(adata_sc, adata_sp, **kwargs):
        rows = (
            adata_sc.obs[kwargs["cluster_label"]].cat.categories
            if kwargs["mode"] == "clusters"
            else adata_sc.obs_names
        )
        return ad.AnnData(
            np.full((len(rows), adata_sp.n_obs), 1.0 / len(rows)),
            obs=pd.DataFrame(index=pd.Index(rows, dtype=str)),
            var=pd.DataFrame(index=adata_sp.obs_names),
            uns={"training_history": {"main_loss": [0.9]}},
        )

    def _project_genes(ad_map, adata_sc, cluster_label=None, scale=True):
        calls["cluster_label"] = cluster_label
        n_rows = (
            adata_sc.obs[cluster_label].nunique() if cluster_label else adata_sc.n_obs
        )
        if ad_map.n_obs != n_rows:
            raise ValueError("The two AnnDatas need to have same `obs` index.")
        return ad.AnnData(
            np.zeros((ad_map.n_vars, adata_sc.n_vars)),
            var=adata_sc.var.copy(),
            uns=dict(adata_sc.uns),
        )

    def _compare(adata_ge, adata_sp, adata_sc=None, genes=None):
        if "overlap_genes" not in adata_ge.uns:
            raise ValueError(
                "Missing tangram parameters. Use `project_genes()` to get adata_ge."
            )
        calls["compared"] = adata_ge
        return pd.DataFrame({"score": [0.5]})

    def _project_cell_annotations(_ad_map, adata_sp, annotation):
        adata_sp.obsm["tangram_ct_pred"] = pd.DataFrame(
            {"B": np.ones(adata_sp.n_obs)}, index=adata_sp.obs_names
        )

    fake_tg.pp_adatas = _pp_adatas
    fake_tg.map_cells_to_space = _map_cells_to_space
    fake_tg.project_genes = _project_genes
    fake_tg.compare_spatial_geneexp = _compare
    fake_tg.project_cell_annotations = _project_cell_annotations
    monkeypatch.setitem(sys.modules, "tangram", fake_tg)
    monkeypatch.setattr(ann, "require", lambda *_a, **_k: fake_tg)
    monkeypatch.setattr(ann, "get_device", lambda prefer_gpu=False: "cpu")

    ctx = DummyCtx()
    await ann._annotate_with_tangram(
        query,
        AnnotationParameters(
            method="tangram",
            reference_data_id="ref",
            cell_type_key="ctype",
            cluster_label="ctype",
            tangram_mode=mode,
            tangram_compute_validation=True,
            tangram_project_genes=True,
        ),
        ctx,
        "cell_type_tangram",
        "confidence_tangram",
        reference_adata=reference,
    )

    assert ctx.warnings == []
    assert calls["cluster_label"] == ("ctype" if mode == "clusters" else None)
    assert "overlap_genes" in calls["compared"].uns
    assert isinstance(query.uns["tangram_validation_scores"], pd.DataFrame)
    assert query.obsm["tangram_gene_predictions"].shape[0] == query.n_obs


def _tangram_toy_pair(rng: np.random.Generator) -> tuple[ad.AnnData, ad.AnnData]:
    """Sparse reference and spatial data sharing part of their genes."""
    n_cells, n_spots = 60, 25
    ref_genes = [f"Gene{i}" for i in range(50)]
    sp_genes = [f"GENE{i}" for i in range(10, 45)] + ["SpOnly1", "SpOnly2"]
    ref_X = sparse.random(n_cells, len(ref_genes), density=0.3, random_state=rng)
    ref_X = ref_X.tocsr().astype(np.float32)
    ref_X[:, 12] = 0  # an overlap gene no reference cell expresses
    ref_X.eliminate_zeros()
    reference = ad.AnnData(ref_X)
    reference.obs_names = [f"c{i}" for i in range(n_cells)]
    reference.var_names = ref_genes
    reference.obs["ctype"] = pd.Categorical(rng.choice(["A", "B", "C"], n_cells))
    sp_X = rng.poisson(2, size=(n_spots, len(sp_genes))).astype(np.float32)
    spatial = ad.AnnData(sp_X)
    spatial.obs_names = [f"s{i}" for i in range(n_spots)]
    spatial.var_names = sp_genes
    return reference, spatial


@pytest.mark.parametrize("mode", ["cells", "clusters"])
def test_overlap_projection_matches_tangram_project_genes(mode: str):
    """The slim validation projection gives tangram's own validation scores."""
    tg = pytest.importorskip("tangram")
    rng = np.random.default_rng(0)
    reference, spatial = _tangram_toy_pair(rng)
    tg.pp_adatas(reference, spatial, genes=[f"Gene{i}" for i in range(5, 30)])

    label = "ctype" if mode == "clusters" else None
    rows = (
        tg.adata_to_cluster_expression(reference, label, scale=True).obs
        if label
        else reference.obs.copy()
    )
    # No training needed: any non-negative mapping exercises the projection.
    ad_map = ad.AnnData(
        X=rng.random((len(rows), spatial.n_obs)).astype(np.float32),
        obs=rows,
        var=spatial.obs.copy(),
        uns={"train_genes_df": pd.DataFrame(index=reference.uns["training_genes"])},
    )

    sc_full, sp_full = reference.copy(), spatial.copy()
    full = tg.project_genes(ad_map, sc_full, cluster_label=label, scale=True)
    expected = tg.compare_spatial_geneexp(full, sp_full, sc_full)

    sc_slim, sp_slim = reference.copy(), spatial.copy()
    slim = ann._project_overlap_genes(tg, ad_map, sc_slim, cluster_label=label)
    observed = tg.compare_spatial_geneexp(slim, sp_slim, sc_slim)

    assert list(observed.index) == list(expected.index)
    assert list(observed.columns) == list(expected.columns)
    np.testing.assert_allclose(observed["score"], expected["score"], rtol=1e-5)
    assert observed["is_training"].tolist() == expected["is_training"].tolist()
    for column in ("sparsity_sp", "sparsity_sc", "sparsity_diff"):
        np.testing.assert_allclose(observed[column], expected[column])
    # Only the compared genes are projected, and the reference stays sparse.
    assert set(slim.var_names) == set(reference.uns["overlap_genes"])
    assert slim.n_vars < full.n_vars
    assert sparse.issparse(sc_slim.X)
