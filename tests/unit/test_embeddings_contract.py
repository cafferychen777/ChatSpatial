"""Unit contracts for embedding computation tool."""

from __future__ import annotations

import numpy as np
import pytest
from pydantic import ValidationError

from chatspatial.tools import embeddings as emb
from chatspatial.utils.exceptions import DataNotFoundError


class DummyCtx:
    def __init__(self, adata):
        self._adata = adata
        self.warnings: list[str] = []
        self.set_calls = 0

    async def get_adata(self, _data_id: str):
        return self._adata

    async def set_adata(self, _data_id: str, adata) -> None:
        self._adata = adata
        self.set_calls += 1

    async def warning(self, msg: str):
        self.warnings.append(msg)


@pytest.mark.asyncio
async def test_compute_embeddings_validates_result_before_publication(
    minimal_spatial_adata,
):
    adata = minimal_spatial_adata.copy()
    adata.uns["pca"] = {"variance_ratio": np.array([np.nan])}
    ctx = DummyCtx(adata)
    params = emb.EmbeddingParameters(
        compute_pca=False,
        compute_neighbors=False,
        compute_umap=False,
        compute_clustering=False,
        compute_diffmap=False,
        compute_spatial_neighbors=False,
    )

    with pytest.raises(ValidationError, match="finite number"):
        await emb.compute_embeddings("d1", ctx, params)

    assert ctx._adata is adata
    assert ctx.set_calls == 0


@pytest.mark.asyncio
async def test_compute_embeddings_happy_path_leiden_with_metadata_export(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = minimal_spatial_adata.copy()
    ctx = DummyCtx(adata)
    calls: dict[str, object] = {}

    monkeypatch.setattr(emb, "ensure_pca", lambda *_args, **_kwargs: True)
    monkeypatch.setattr(emb, "ensure_neighbors", lambda *_args, **_kwargs: True)
    monkeypatch.setattr(emb, "ensure_umap", lambda *_args, **_kwargs: True)
    monkeypatch.setattr(emb, "ensure_diffmap", lambda *_args, **_kwargs: True)
    monkeypatch.setattr(emb, "ensure_spatial_neighbors", lambda *_args, **_kwargs: True)

    def _ensure_leiden(adata_obj, *, key_added, **_kwargs):
        adata_obj.obs[key_added] = ["0"] * (adata_obj.n_obs // 2) + ["1"] * (
            adata_obj.n_obs - adata_obj.n_obs // 2
        )
        return True

    monkeypatch.setattr(emb, "ensure_leiden", _ensure_leiden)
    monkeypatch.setattr(emb, "ensure_louvain", lambda *_args, **_kwargs: False)

    def _store(*_args, **kwargs):
        calls["metadata"] = kwargs

    def _export(_adata, data_id, name):
        calls["export"] = (data_id, name)

    monkeypatch.setattr(emb, "store_analysis_metadata", _store)
    monkeypatch.setattr(emb, "export_analysis_result", _export)

    adata.uns["pca"] = {"variance_ratio": np.array([0.4, 0.2])}
    params = emb.EmbeddingParameters(
        compute_diffmap=True,
        clustering_method="leiden",
        clustering_key="cluster_x",
    )

    out = await emb.compute_embeddings("d1", ctx, params)

    assert out.data_id == "d1"
    assert "PCA" in out.computed
    assert "neighbors" in out.computed
    assert "UMAP" in out.computed
    assert "diffusion map" in out.computed
    assert "spatial neighbors" in out.computed
    assert out.n_clusters == 2
    assert out.pca_variance_ratio == pytest.approx(0.6)
    assert calls["export"] == ("d1", "embeddings_leiden")
    assert calls["metadata"]["analysis_name"] == "embeddings_leiden"
    assert calls["metadata"]["statistics"]["n_clusters"] == 2


@pytest.mark.asyncio
async def test_compute_embeddings_louvain_and_skip_paths(
    minimal_spatial_adata, monkeypatch
):
    adata = minimal_spatial_adata.copy()
    adata.obs["louvain_key"] = ["0"] * adata.n_obs
    ctx = DummyCtx(adata)

    monkeypatch.setattr(emb, "ensure_pca", lambda *_args, **_kwargs: False)
    monkeypatch.setattr(emb, "ensure_neighbors", lambda *_args, **_kwargs: False)
    monkeypatch.setattr(emb, "ensure_umap", lambda *_args, **_kwargs: False)
    monkeypatch.setattr(emb, "ensure_diffmap", lambda *_args, **_kwargs: False)
    monkeypatch.setattr(
        emb, "ensure_spatial_neighbors", lambda *_args, **_kwargs: False
    )
    monkeypatch.setattr(emb, "ensure_leiden", lambda *_args, **_kwargs: False)
    monkeypatch.setattr(emb, "ensure_louvain", lambda *_args, **_kwargs: False)
    monkeypatch.setattr(emb, "store_analysis_metadata", lambda *_args, **_kwargs: None)
    monkeypatch.setattr(emb, "export_analysis_result", lambda *_args, **_kwargs: None)

    out = await emb.compute_embeddings(
        "d2",
        ctx,
        emb.EmbeddingParameters(
            clustering_method="louvain",
            clustering_key="louvain_key",
            compute_diffmap=True,
        ),
    )

    assert out.computed == []
    assert any("PCA (already exists)" in s for s in out.skipped)
    assert any("neighbors (already exists)" in s for s in out.skipped)
    assert any("UMAP (already exists)" in s for s in out.skipped)
    assert any("diffusion map (already exists)" in s for s in out.skipped)
    assert any("spatial neighbors (already exists)" in s for s in out.skipped)
    assert any("louvain_key (already exists)" in s for s in out.skipped)
    assert out.n_clusters == 1


@pytest.mark.asyncio
async def test_compute_embeddings_force_removes_existing_artifacts(
    minimal_spatial_adata, monkeypatch
):
    adata = minimal_spatial_adata.copy()
    adata.obsm["X_pca"] = np.ones((adata.n_obs, 2))
    adata.uns["pca"] = {"variance_ratio": np.array([1.0])}
    adata.uns["neighbors"] = {"params": {}}
    adata.obsp["connectivities"] = np.eye(adata.n_obs)
    adata.obsp["distances"] = np.eye(adata.n_obs)
    adata.obsm["X_umap"] = np.ones((adata.n_obs, 2))
    adata.obs["leiden"] = ["0"] * adata.n_obs
    adata.obsm["X_diffmap"] = np.ones((adata.n_obs, 2))
    adata.obsp["spatial_connectivities"] = np.eye(adata.n_obs)
    adata.obsp["spatial_distances"] = np.eye(adata.n_obs)

    ctx = DummyCtx(adata)
    monkeypatch.setattr(emb, "ensure_pca", lambda *_args, **_kwargs: False)
    monkeypatch.setattr(emb, "ensure_neighbors", lambda *_args, **_kwargs: False)
    monkeypatch.setattr(emb, "ensure_umap", lambda *_args, **_kwargs: False)
    monkeypatch.setattr(emb, "ensure_diffmap", lambda *_args, **_kwargs: False)
    monkeypatch.setattr(
        emb, "ensure_spatial_neighbors", lambda *_args, **_kwargs: False
    )
    monkeypatch.setattr(emb, "ensure_leiden", lambda *_args, **_kwargs: False)
    monkeypatch.setattr(emb, "ensure_louvain", lambda *_args, **_kwargs: False)
    monkeypatch.setattr(emb, "store_analysis_metadata", lambda *_args, **_kwargs: None)
    monkeypatch.setattr(emb, "export_analysis_result", lambda *_args, **_kwargs: None)

    await emb.compute_embeddings(
        "d3",
        ctx,
        emb.EmbeddingParameters(
            force=True,
            clustering_key="leiden",
            compute_diffmap=True,
            compute_spatial_neighbors=True,
        ),
    )

    committed = ctx._adata
    assert committed is not adata
    assert "X_pca" not in committed.obsm
    assert "pca" not in committed.uns
    assert "neighbors" not in committed.uns
    assert "connectivities" not in committed.obsp
    assert "distances" not in committed.obsp
    assert "X_umap" not in committed.obsm
    assert "leiden" not in committed.obs
    assert "X_diffmap" not in committed.obsm
    assert "spatial_connectivities" not in committed.obsp
    assert "spatial_distances" not in committed.obsp
    assert ctx.set_calls == 1


@pytest.mark.asyncio
async def test_compute_embeddings_force_failure_preserves_source_artifacts(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = minimal_spatial_adata.copy()
    adata.obsm["X_pca"] = np.ones((adata.n_obs, 2))
    adata.uns["pca"] = {"variance_ratio": np.array([1.0])}
    ctx = DummyCtx(adata)

    def _fail_after_force_cleanup(*_args, **_kwargs):
        raise RuntimeError("PCA failed")

    monkeypatch.setattr(emb, "ensure_pca", _fail_after_force_cleanup)

    with pytest.raises(RuntimeError, match="PCA failed"):
        await emb.compute_embeddings(
            "d3",
            ctx,
            emb.EmbeddingParameters(
                force=True,
                compute_neighbors=False,
                compute_umap=False,
                compute_clustering=False,
                compute_spatial_neighbors=False,
            ),
        )

    assert ctx._adata is adata
    assert "X_pca" in adata.obsm
    assert "pca" in adata.uns
    assert ctx.set_calls == 0


@pytest.mark.asyncio
async def test_compute_embeddings_force_removes_dependency_artifacts(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = minimal_spatial_adata.copy()
    adata.obsm["X_pca"] = np.ones((adata.n_obs, 2))
    adata.uns["pca"] = {"variance_ratio": np.array([1.0])}
    adata.uns["neighbors"] = {"params": {"n_neighbors": 99}}
    adata.obsp["connectivities"] = np.eye(adata.n_obs)
    adata.obsp["distances"] = np.eye(adata.n_obs)
    ctx = DummyCtx(adata)

    def _ensure_neighbors(adata_obj, **_kwargs):
        # The stale PCA is gone; the one present is the recomputed dependency.
        assert adata_obj.obsm["X_pca"].shape[1] > 2
        assert not np.array_equal(adata_obj.uns["pca"]["variance_ratio"], [1.0])
        assert "neighbors" not in adata_obj.uns
        assert "connectivities" not in adata_obj.obsp
        assert "distances" not in adata_obj.obsp
        return True

    monkeypatch.setattr(emb, "ensure_neighbors", _ensure_neighbors)
    monkeypatch.setattr(emb, "ensure_umap", lambda *_args, **_kwargs: True)

    out = await emb.compute_embeddings(
        "d3",
        ctx,
        emb.EmbeddingParameters(
            force=True,
            compute_pca=False,
            compute_neighbors=False,
            compute_umap=True,
            compute_clustering=False,
            compute_diffmap=False,
            compute_spatial_neighbors=False,
        ),
    )

    assert "neighbors (dependency)" in out.computed
    assert "UMAP" in out.computed


@pytest.mark.asyncio
async def test_compute_embeddings_spatial_neighbor_error_is_non_fatal(
    minimal_spatial_adata, monkeypatch
):
    adata = minimal_spatial_adata.copy()
    adata.obs["leiden"] = ["0"] * adata.n_obs
    previous_connectivities = np.eye(adata.n_obs)
    previous_distances = np.eye(adata.n_obs) * 2
    previous_metadata = {"params": {"n_neighs": 4}}
    adata.obsp["spatial_connectivities"] = previous_connectivities
    adata.obsp["spatial_distances"] = previous_distances
    adata.uns["spatial_neighbors"] = previous_metadata
    ctx = DummyCtx(adata)

    monkeypatch.setattr(emb, "ensure_pca", lambda *_args, **_kwargs: False)
    monkeypatch.setattr(emb, "ensure_neighbors", lambda *_args, **_kwargs: False)
    monkeypatch.setattr(emb, "ensure_umap", lambda *_args, **_kwargs: False)
    monkeypatch.setattr(emb, "ensure_diffmap", lambda *_args, **_kwargs: False)
    monkeypatch.setattr(emb, "ensure_leiden", lambda *_args, **_kwargs: False)
    monkeypatch.setattr(emb, "ensure_louvain", lambda *_args, **_kwargs: False)
    monkeypatch.setattr(emb, "store_analysis_metadata", lambda *_args, **_kwargs: None)
    monkeypatch.setattr(emb, "export_analysis_result", lambda *_args, **_kwargs: None)

    def _spatial_fail(candidate, *_args, **_kwargs):
        candidate.obsp["spatial_connectivities"] = np.zeros((adata.n_obs, adata.n_obs))
        candidate.uns["spatial_neighbors"] = {"partial": True}
        raise ValueError("no spatial coordinates")

    monkeypatch.setattr(emb, "ensure_spatial_neighbors", _spatial_fail)

    out = await emb.compute_embeddings("d4", ctx, emb.EmbeddingParameters(force=True))
    assert any(
        "spatial neighbors (error: no spatial coordinates)" in s for s in out.skipped
    )
    assert any("Could not compute spatial neighbors" in w for w in ctx.warnings)
    np.testing.assert_array_equal(
        ctx._adata.obsp["spatial_connectivities"], previous_connectivities
    )
    np.testing.assert_array_equal(
        ctx._adata.obsp["spatial_distances"], previous_distances
    )
    assert ctx._adata.uns["spatial_neighbors"] == previous_metadata


@pytest.mark.asyncio
async def test_compute_embeddings_missing_spatial_coordinates_is_non_fatal(
    minimal_spatial_adata, monkeypatch
):
    adata = minimal_spatial_adata.copy()
    adata.obs["leiden"] = ["0"] * adata.n_obs
    ctx = DummyCtx(adata)

    monkeypatch.setattr(emb, "ensure_pca", lambda *_args, **_kwargs: False)
    monkeypatch.setattr(emb, "ensure_neighbors", lambda *_args, **_kwargs: False)
    monkeypatch.setattr(emb, "ensure_umap", lambda *_args, **_kwargs: False)
    monkeypatch.setattr(emb, "ensure_diffmap", lambda *_args, **_kwargs: False)
    monkeypatch.setattr(emb, "ensure_leiden", lambda *_args, **_kwargs: False)
    monkeypatch.setattr(emb, "ensure_louvain", lambda *_args, **_kwargs: False)
    monkeypatch.setattr(emb, "store_analysis_metadata", lambda *_args, **_kwargs: None)
    monkeypatch.setattr(emb, "export_analysis_result", lambda *_args, **_kwargs: None)

    def _spatial_fail(*_args, **_kwargs):
        raise DataNotFoundError("no spatial coordinates")

    monkeypatch.setattr(emb, "ensure_spatial_neighbors", _spatial_fail)

    out = await emb.compute_embeddings("d4", ctx, emb.EmbeddingParameters())
    assert any(
        "spatial neighbors (error: no spatial coordinates)" in item
        for item in out.skipped
    )
    assert any("Could not compute spatial neighbors" in item for item in ctx.warnings)


@pytest.mark.asyncio
async def test_compute_embeddings_uses_requested_neighbor_params_for_dependencies(
    minimal_spatial_adata, monkeypatch
):
    adata = minimal_spatial_adata.copy()
    adata.obsm.clear()
    adata.uns.clear()
    ctx = DummyCtx(adata)
    captured: dict[str, object] = {}

    def _ensure_neighbors(adata_obj, **kwargs):
        captured.update(kwargs)
        adata_obj.uns["neighbors"] = {}
        adata_obj.obsp["connectivities"] = np.eye(adata_obj.n_obs)
        return True

    monkeypatch.setattr(emb, "ensure_neighbors", _ensure_neighbors)
    monkeypatch.setattr(emb, "ensure_umap", lambda *_args, **_kwargs: True)

    out = await emb.compute_embeddings(
        "d4",
        ctx,
        emb.EmbeddingParameters(
            compute_pca=False,
            compute_neighbors=False,
            compute_umap=True,
            compute_clustering=False,
            compute_spatial_neighbors=False,
            n_pcs=12,
            n_neighbors=7,
            random_state=19,
        ),
    )

    assert captured == {"n_neighbors": 7, "n_pcs": 12, "random_state": 19}
    assert "neighbors (dependency)" in out.computed
    assert "UMAP" in out.computed


@pytest.mark.asyncio
async def test_compute_embeddings_louvain_computed_branch_sets_cluster_count(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = minimal_spatial_adata.copy()
    ctx = DummyCtx(adata)

    monkeypatch.setattr(emb, "ensure_pca", lambda *_a, **_k: False)
    monkeypatch.setattr(emb, "ensure_neighbors", lambda *_a, **_k: False)
    monkeypatch.setattr(emb, "ensure_umap", lambda *_a, **_k: False)
    monkeypatch.setattr(emb, "ensure_diffmap", lambda *_a, **_k: False)
    monkeypatch.setattr(emb, "ensure_spatial_neighbors", lambda *_a, **_k: False)
    monkeypatch.setattr(emb, "ensure_leiden", lambda *_a, **_k: False)

    def _ensure_louvain(adata_obj, *, key_added, **_kwargs):
        adata_obj.obs[key_added] = ["0"] * (adata_obj.n_obs // 2) + ["1"] * (
            adata_obj.n_obs - adata_obj.n_obs // 2
        )
        return True

    monkeypatch.setattr(emb, "ensure_louvain", _ensure_louvain)
    monkeypatch.setattr(emb, "store_analysis_metadata", lambda *_a, **_k: None)
    monkeypatch.setattr(emb, "export_analysis_result", lambda *_a, **_k: None)

    out = await emb.compute_embeddings(
        "d5",
        ctx,
        emb.EmbeddingParameters(
            clustering_method="louvain",
            clustering_key="louvain_auto",
            compute_diffmap=False,
        ),
    )

    assert out.n_clusters == 2
    assert any("Louvain clustering (2 clusters)" in s for s in out.computed)


@pytest.mark.asyncio
async def test_compute_embeddings_louvain_missing_key_reports_skip_message(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = minimal_spatial_adata.copy()
    ctx = DummyCtx(adata)

    monkeypatch.setattr(emb, "ensure_pca", lambda *_a, **_k: False)
    monkeypatch.setattr(emb, "ensure_neighbors", lambda *_a, **_k: False)
    monkeypatch.setattr(emb, "ensure_umap", lambda *_a, **_k: False)
    monkeypatch.setattr(emb, "ensure_diffmap", lambda *_a, **_k: False)
    monkeypatch.setattr(emb, "ensure_spatial_neighbors", lambda *_a, **_k: False)
    monkeypatch.setattr(emb, "ensure_leiden", lambda *_a, **_k: False)
    monkeypatch.setattr(emb, "ensure_louvain", lambda *_a, **_k: False)
    monkeypatch.setattr(emb, "store_analysis_metadata", lambda *_a, **_k: None)
    monkeypatch.setattr(emb, "export_analysis_result", lambda *_a, **_k: None)

    out = await emb.compute_embeddings(
        "d6",
        ctx,
        emb.EmbeddingParameters(
            clustering_method="louvain",
            clustering_key="not_written",
            compute_diffmap=False,
        ),
    )

    assert any(
        "not_written (missing; clustering not computed)" in s for s in out.skipped
    )


@pytest.mark.asyncio
async def test_reused_cluster_labels_keep_the_provenance_of_the_run_that_made_them(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    """A second call that finds labels stored must not relabel their provenance.

    The second call below asks for resolution 0.2 and reuses the resolution-1.0
    labels ("leiden (already exists)"). It used to overwrite the stored
    metadata with clustering_resolution=0.2, a clustering that never ran.
    """
    monkeypatch.setattr(emb, "export_analysis_result", lambda *_a, **_k: [])
    ctx = DummyCtx(minimal_spatial_adata.copy())
    common = {"compute_umap": False, "compute_spatial_neighbors": False}

    await emb.compute_embeddings(
        "d7", ctx, emb.EmbeddingParameters(clustering_resolution=1.0, **common)
    )
    labels = ctx._adata.obs["leiden"].copy()

    out = await emb.compute_embeddings(
        "d7", ctx, emb.EmbeddingParameters(clustering_resolution=0.2, **common)
    )

    assert "leiden (already exists)" in out.skipped
    assert ctx._adata.obs["leiden"].equals(labels)
    metadata = ctx._adata.uns["embeddings_leiden_metadata"]
    assert metadata["parameters"]["clustering_resolution"] == 1.0


@pytest.mark.asyncio
async def test_dependency_pca_follows_use_highly_variable(minimal_spatial_adata):
    """compute_pca=False still needs a PCA for the graph; it must use every gene
    when use_highly_variable=False, not the highly variable mask."""
    import scanpy as sc

    adata = minimal_spatial_adata.copy()
    adata.var["highly_variable"] = np.arange(adata.n_vars) < 8
    ctx = DummyCtx(adata)

    out = await emb.compute_embeddings(
        "d8",
        ctx,
        emb.EmbeddingParameters(
            compute_pca=False,
            compute_umap=False,
            compute_clustering=False,
            compute_spatial_neighbors=False,
            use_highly_variable=False,
            n_pcs=5,
        ),
    )

    assert "PCA (dependency)" in out.computed
    expected = sc.pp.pca(adata.X.copy(), n_comps=5, random_state=0)
    np.testing.assert_array_equal(ctx._adata.obsm["X_pca"], expected)


@pytest.mark.asyncio
async def test_compute_embeddings_publishes_without_copying_the_expression(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    """The published object shares X, layers and raw with the source.

    compute_embeddings only adds embeddings, graphs and labels, yet it
    deep-copied the whole dataset; the source must still stay unchanged.
    """
    import anndata as ad

    monkeypatch.setattr(emb, "export_analysis_result", lambda *_a, **_k: [])
    adata = minimal_spatial_adata.copy()
    adata.layers["counts"] = adata.X.copy()
    adata.raw = ad.AnnData(adata.X.copy(), var=adata.var.copy())
    before_obsm = set(adata.obsm)
    ctx = DummyCtx(adata)

    await emb.compute_embeddings(
        "d9", ctx, emb.EmbeddingParameters(compute_spatial_neighbors=False)
    )

    published = ctx._adata
    assert published is not adata
    assert np.shares_memory(published.X, adata.X)
    assert np.shares_memory(published.layers["counts"], adata.layers["counts"])
    assert np.shares_memory(published.raw.X, adata.raw.X)
    assert {"X_pca", "X_umap"} <= set(published.obsm)
    assert set(adata.obsm) == before_obsm
    assert "leiden" not in adata.obs and "neighbors" not in adata.uns


def _embedding_input():
    import anndata as ad
    import scanpy as sc
    import scipy.sparse as sp

    rng = np.random.default_rng(4)
    groups = rng.integers(0, 4, size=400)
    rates = 0.3 + 2.0 * (rng.random((4, 150)) < 0.15)
    counts = sp.csr_matrix(rng.poisson(rates[groups]).astype(np.float32))
    adata = ad.AnnData(counts)
    adata.obsm["spatial"] = rng.uniform(0, 1000, size=(400, 2))
    adata.layers["counts"] = counts.copy()
    adata.raw = adata.copy()
    sc.pp.normalize_total(adata)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=80)
    return adata


def _snapshot(adata):
    import scipy.sparse as sp

    def dense(m):
        return m.toarray() if sp.issparse(m) else np.array(m)

    arrays = {"X": adata.X, "counts": adata.layers["counts"], "raw": adata.raw.X}
    arrays.update({f"obsm:{k}": v for k, v in adata.obsm.items()})
    return {key: dense(value) for key, value in arrays.items()}


@pytest.mark.asyncio
@pytest.mark.parametrize("fail_midway", [False, True])
async def test_compute_embeddings_never_writes_into_the_source_arrays(
    monkeypatch: pytest.MonkeyPatch, fail_midway: bool
):
    """Real PCA, neighbours, UMAP, Leiden, diffusion map and spatial graph run
    on a candidate that shares X, layers and raw; the source keeps its values,
    also when the call fails after PCA and the graph were written."""
    monkeypatch.setattr(emb, "export_analysis_result", lambda *_a, **_k: [])
    adata = _embedding_input()
    before = _snapshot(adata)
    obsm_before, obsp_before, uns_before = (
        set(adata.obsm),
        set(adata.obsp),
        set(adata.uns),
    )
    ctx = DummyCtx(adata)
    if fail_midway:

        def _fail(*_a, **_k):
            raise RuntimeError("umap failed")

        monkeypatch.setattr(emb, "ensure_umap", _fail)
        with pytest.raises(RuntimeError, match="umap failed"):
            await emb.compute_embeddings(
                "d10", ctx, emb.EmbeddingParameters(compute_diffmap=True)
            )
        assert ctx.set_calls == 0
    else:
        await emb.compute_embeddings(
            "d10", ctx, emb.EmbeddingParameters(compute_diffmap=True)
        )
        assert np.shares_memory(ctx._adata.raw.X.data, adata.raw.X.data)

    after = _snapshot(adata)
    assert after.keys() == before.keys()
    for key, value in after.items():
        np.testing.assert_array_equal(value, before[key], err_msg=key)
    assert (set(adata.obsm), set(adata.obsp), set(adata.uns)) == (
        obsm_before,
        obsp_before,
        uns_before,
    )


@pytest.mark.asyncio
async def test_compute_embeddings_equals_the_deep_copy_result(
    monkeypatch: pytest.MonkeyPatch,
):
    monkeypatch.setattr(emb, "export_analysis_result", lambda *_a, **_k: [])
    params = emb.EmbeddingParameters(compute_diffmap=True)
    source = _embedding_input()

    shared_ctx = DummyCtx(source)
    shared = await emb.compute_embeddings("d11", shared_ctx, params)
    monkeypatch.setattr(emb, "annotation_candidate", lambda a: a.copy())
    copied_ctx = DummyCtx(source)
    copied = await emb.compute_embeddings("d11", copied_ctx, params)

    assert shared == copied
    a, b = shared_ctx._adata, copied_ctx._adata
    assert a.obs.equals(b.obs)
    assert set(a.obsm) == set(b.obsm) and set(a.obsp) == set(b.obsp)
    for key in a.obsm:
        np.testing.assert_array_equal(a.obsm[key], b.obsm[key])
    for key in a.obsp:
        assert (a.obsp[key] != b.obsp[key]).nnz == 0


@pytest.mark.asyncio
@pytest.mark.parametrize("flavor", ["leidenalg", "igraph"])
async def test_leiden_flavor_reaches_scanpy(
    monkeypatch: pytest.MonkeyPatch, flavor: str
):
    """leidenalg keeps scanpy's default call (no extra arguments); igraph uses
    scanpy's recommended settings."""
    import scanpy as sc

    from chatspatial.utils import compute

    calls: list[dict] = []
    real = sc.tl.leiden

    def _leiden(adata, **kwargs):
        calls.append(kwargs)
        return real(adata, **kwargs)

    monkeypatch.setattr(compute.sc.tl, "leiden", _leiden)
    monkeypatch.setattr(emb, "export_analysis_result", lambda *_a, **_k: [])
    ctx = DummyCtx(_embedding_input())
    params = emb.EmbeddingParameters(
        compute_umap=False, compute_spatial_neighbors=False
    )
    if flavor == "igraph":
        params = params.model_copy(update={"leiden_flavor": "igraph"})
    await emb.compute_embeddings("d12", ctx, params)

    expected = {"resolution", "key_added", "random_state"}
    if flavor == "leidenalg":
        assert set(calls[0]) == expected
    else:
        assert calls[0]["flavor"] == "igraph"
        assert calls[0]["n_iterations"] == 2 and calls[0]["directed"] is False
    metadata = ctx._adata.uns["embeddings_leiden_metadata"]["parameters"]
    assert ("leiden_flavor" in metadata) == (flavor == "igraph")


@pytest.mark.asyncio
async def test_skipping_umap_changes_no_clustering(monkeypatch: pytest.MonkeyPatch):
    """UMAP is visualization only: Leiden labels and the graph are the same
    with and without it."""
    monkeypatch.setattr(emb, "export_analysis_result", lambda *_a, **_k: [])
    source = _embedding_input()
    results = {}
    for compute_umap in (True, False):
        ctx = DummyCtx(source)
        await emb.compute_embeddings(
            "d13",
            ctx,
            emb.EmbeddingParameters(
                compute_umap=compute_umap, compute_spatial_neighbors=False
            ),
        )
        results[compute_umap] = ctx._adata
    with_umap, without = results[True], results[False]
    assert "X_umap" in with_umap.obsm and "X_umap" not in without.obsm
    assert with_umap.obs["leiden"].equals(without.obs["leiden"])
    assert (with_umap.obsp["connectivities"] != without.obsp["connectivities"]).nnz == 0


@pytest.mark.asyncio
async def test_large_datasets_are_warned_about_umap_and_leidenalg(
    monkeypatch: pytest.MonkeyPatch,
):
    from chatspatial.utils import compute

    monkeypatch.setattr(emb, "LARGE_LEIDEN_N_OBS", 100)
    monkeypatch.setattr(compute, "LARGE_LEIDEN_N_OBS", 100)
    monkeypatch.setattr(emb, "export_analysis_result", lambda *_a, **_k: [])
    ctx = DummyCtx(_embedding_input())  # 400 cells > 100
    await emb.compute_embeddings(
        "d14", ctx, emb.EmbeddingParameters(compute_spatial_neighbors=False)
    )
    assert any("compute_umap=False" in w for w in ctx.warnings)
    assert any("leiden_flavor='igraph'" in w for w in ctx.warnings)

    quiet = DummyCtx(_embedding_input())
    await emb.compute_embeddings(
        "d15",
        quiet,
        emb.EmbeddingParameters(
            compute_umap=False, leiden_flavor="igraph", compute_spatial_neighbors=False
        ),
    )
    assert not any("leiden_flavor" in w or "UMAP" in w for w in quiet.warnings)
