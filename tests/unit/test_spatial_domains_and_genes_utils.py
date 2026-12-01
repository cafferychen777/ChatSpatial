"""Unit tests for lightweight helpers in spatial_domains and spatial_genes."""

from __future__ import annotations

import numpy as np
import pytest
import scipy.sparse as sp
from pydantic import ValidationError

from chatspatial.models.data import SpatialDomainParameters
from chatspatial.tools import spatial_domains as sd
from chatspatial.tools import spatial_genes as sg
from chatspatial.tools.spatial_domains import _refine_spatial_domains
from chatspatial.tools.spatial_genes import _calculate_sparse_gene_stats
from chatspatial.utils import adata_utils as au
from chatspatial.utils.exceptions import (
    DataError,
    DataNotFoundError,
    DependencyError,
    ParameterError,
    ProcessingError,
)


@pytest.fixture(autouse=True)
def _resolve_fake_spatial_domain_submodules(
    monkeypatch: pytest.MonkeyPatch, request: pytest.FixtureRequest
):
    monkeypatch.setattr(
        sd,
        "require_module",
        lambda _name, module_name, *_args, **_kwargs: __import__("sys").modules[
            module_name
        ],
    )
    if not request.node.name.endswith("timeout_is_wrapped"):
        monkeypatch.setattr(sd, "run_sync_with_timeout", _run_timed_worker_inline)
    # GraphST seeds its training worker with GraphST.preprocess.fix_seed.
    graphst_preprocess = __import__("types").ModuleType("GraphST.preprocess")
    graphst_preprocess.fix_seed = lambda _seed: None
    monkeypatch.setitem(
        __import__("sys").modules, "GraphST.preprocess", graphst_preprocess
    )


def _required_dependency(name: str, *_args, **_kwargs):
    return __import__("sys").modules.get(name, object())


async def _run_timed_worker_inline(function, **_kwargs):
    """Keep backend-focused tests in-process; process lifecycle is tested separately."""
    return function()


def _patch_stagate_dependencies(
    monkeypatch: pytest.MonkeyPatch,
    torch_module: object,
    stagate_module: object,
) -> None:
    dependencies = {"torch": torch_module, "STAGATE_pyG": stagate_module}

    def _require(name: str, *_args, **_kwargs):
        try:
            return dependencies[name]
        except KeyError as exc:
            raise AssertionError(f"Unexpected dependency request: {name}") from exc

    monkeypatch.setattr(sd, "require", _require)


class DummyCtx:
    def __init__(self, adata):
        self.adata = adata
        self.warnings: list[str] = []
        self.debug_logs: list[str] = []
        self.set_calls = 0

    async def get_adata(self, _data_id: str):
        return self.adata

    async def set_adata(self, _data_id: str, adata) -> None:
        self.adata = adata
        self.set_calls += 1

    async def warning(self, msg: str):
        self.warnings.append(msg)

    def debug(self, msg: str):
        self.debug_logs.append(msg)


def test_calculate_sparse_gene_stats_handles_dense_and_sparse_equivalently(
    minimal_spatial_adata,
):
    X_dense = np.asarray(minimal_spatial_adata.X)
    X_sparse = sp.csr_matrix(X_dense)

    dense_totals, dense_expr = _calculate_sparse_gene_stats(X_dense)
    sparse_totals, sparse_expr = _calculate_sparse_gene_stats(X_sparse)

    np.testing.assert_allclose(dense_totals, sparse_totals)
    np.testing.assert_array_equal(dense_expr, sparse_expr)


def test_top_n_indices_returns_descending_and_handles_bounds():
    values = np.array([1.0, 7.0, 4.0, 7.5], dtype=float)

    top2 = sg._top_n_indices(values, 2)
    assert list(top2) == [3, 1]

    top_all = sg._top_n_indices(values, 10)
    assert list(top_all) == [3, 1, 2, 0]

    top_zero = sg._top_n_indices(values, 0)
    assert top_zero.size == 0


def test_refine_spatial_domains_returns_same_length_series(minimal_spatial_adata):
    adata = minimal_spatial_adata.copy()
    adata.obs["domain"] = ["0"] * 20 + ["1"] * 20 + ["2"] * 20

    refined = _refine_spatial_domains(adata, "domain", threshold=0.5)
    assert len(refined) == adata.n_obs
    assert set(refined.unique()).issubset({"0", "1", "2"})


@pytest.mark.asyncio
async def test_identify_spatial_domains_missing_spatial_coordinates_raises_processing_error(
    minimal_spatial_adata,
):
    adata = minimal_spatial_adata.copy()
    del adata.obsm["spatial"]
    params = SpatialDomainParameters(method="leiden", refine_domains=False)

    with pytest.raises(DataNotFoundError, match="No spatial coordinates found"):
        await sd.identify_spatial_domains("d1", DummyCtx(adata), params)


@pytest.mark.asyncio
async def test_identify_spatial_domains_leiden_happy_path_stores_metadata(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = minimal_spatial_adata.copy()
    ctx = DummyCtx(adata)
    captured: dict[str, object] = {}

    async def _fake_clustering(adata_subset, params, _ctx):
        adata_subset.obsm["X_fake"] = np.zeros((adata_subset.n_obs, 2))
        labels = ["0"] * (adata_subset.n_obs // 2) + ["1"] * (
            adata_subset.n_obs - adata_subset.n_obs // 2
        )
        return labels, "X_fake", {"silhouette": 0.5}

    monkeypatch.setattr(sd, "_identify_domains_clustering", _fake_clustering)
    monkeypatch.setattr(
        sd,
        "store_analysis_metadata",
        lambda _adata, **kwargs: captured.update(kwargs),
    )
    monkeypatch.setattr(sd, "export_analysis_result", lambda *_args, **_kwargs: [])

    out = await sd.identify_spatial_domains(
        "d1",
        ctx,
        SpatialDomainParameters(method="leiden", refine_domains=False),
    )
    assert out.method == "leiden"
    assert out.domain_key == "spatial_domains_leiden_res0_50"
    assert out.refined_domain_key is None
    assert captured["analysis_name"] == "spatial_domains_leiden_res0_50"
    assert captured["results_keys"] == {
        "obs": ["spatial_domains_leiden_res0_50"],
        "obsm": ["X_fake"],
    }
    assert ctx.adata is not adata
    assert out.domain_key in ctx.adata.obs
    assert ctx.set_calls == 1


@pytest.mark.asyncio
async def test_identify_spatial_domains_refinement_failure_does_not_abort(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = minimal_spatial_adata.copy()
    ctx = DummyCtx(adata)

    async def _fake_clustering(adata_subset, params, _ctx):
        labels = ["0"] * (adata_subset.n_obs // 2) + ["1"] * (
            adata_subset.n_obs - adata_subset.n_obs // 2
        )
        return labels, None, {"silhouette": 0.4}

    monkeypatch.setattr(sd, "_identify_domains_clustering", _fake_clustering)

    def _partially_refine_then_fail(candidate, domain_key, **_kwargs):
        candidate.obs[f"{domain_key}_refined"] = "partial"
        raise RuntimeError("refine boom")

    monkeypatch.setattr(sd, "_refine_spatial_domains", _partially_refine_then_fail)
    monkeypatch.setattr(sd, "store_analysis_metadata", lambda *_args, **_kwargs: None)
    monkeypatch.setattr(sd, "export_analysis_result", lambda *_args, **_kwargs: [])

    out = await sd.identify_spatial_domains(
        "d1",
        ctx,
        SpatialDomainParameters(method="leiden", refine_domains=True),
    )
    assert out.refined_domain_key is None
    assert any("Domain refinement failed" in w for w in ctx.warnings)
    assert "spatial_domains_leiden_res0_50_refined" not in ctx.adata.obs


@pytest.mark.asyncio
async def test_identify_spatial_domains_late_failure_preserves_managed_source(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = minimal_spatial_adata.copy()
    ctx = DummyCtx(adata)

    async def _fake_clustering(adata_subset, params, _ctx):
        del params, _ctx
        return ["0"] * adata_subset.n_obs, None, {"score": 1.0}

    def _partially_store_then_fail(candidate, **_kwargs):
        candidate.uns["partial_domain_metadata"] = True
        raise RuntimeError("metadata failed")

    monkeypatch.setattr(sd, "_identify_domains_clustering", _fake_clustering)
    monkeypatch.setattr(sd, "store_analysis_metadata", _partially_store_then_fail)

    with pytest.raises(ProcessingError, match="metadata failed"):
        await sd.identify_spatial_domains(
            "d1",
            ctx,
            SpatialDomainParameters(method="leiden", refine_domains=False),
        )

    assert ctx.adata is adata
    assert "spatial_domains_leiden_res0_50" not in adata.obs
    assert "partial_domain_metadata" not in adata.uns
    assert ctx.set_calls == 0


@pytest.mark.asyncio
async def test_identify_spatial_genes_routes_to_spatialde(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = minimal_spatial_adata.copy()
    ctx = DummyCtx(adata)

    async def _fake_spatialde(data_id, adata_obj, params, _ctx):
        return sg.SpatialVariableGenesResult(
            data_id=data_id,
            method="spatialde",
            n_genes_analyzed=10,
            n_significant_genes=2,
            spatial_genes=["gene_0", "gene_1"],
            results_key="spatialde_results_d1",
        )

    monkeypatch.setattr(sg, "_identify_spatial_genes_spatialde", _fake_spatialde)

    out = await sg.identify_spatial_genes(
        "d1",
        ctx,
        sg.SpatialVariableGenesParameters(method="spatialde", spatial_key="spatial"),
    )
    assert out.method == "spatialde"
    assert out.n_significant_genes == 2


@pytest.mark.asyncio
async def test_identify_spatial_genes_routes_to_sparkx(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = minimal_spatial_adata.copy()
    ctx = DummyCtx(adata)

    async def _fake_sparkx(data_id, adata_obj, params, _ctx):
        return sg.SpatialVariableGenesResult(
            data_id=data_id,
            method="sparkx",
            n_genes_analyzed=8,
            n_significant_genes=1,
            spatial_genes=["gene_2"],
            results_key="sparkx_results_d1",
        )

    monkeypatch.setattr(sg, "_identify_spatial_genes_sparkx", _fake_sparkx)

    out = await sg.identify_spatial_genes(
        "d1",
        ctx,
        sg.SpatialVariableGenesParameters(method="sparkx", spatial_key="spatial"),
    )
    assert out.method == "sparkx"
    assert out.spatial_genes == ["gene_2"]


@pytest.mark.asyncio
async def test_identify_spatial_genes_routes_to_flashs(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = minimal_spatial_adata.copy()
    ctx = DummyCtx(adata)

    async def _fake_flashs(data_id, adata_obj, params, _ctx):
        return sg.SpatialVariableGenesResult(
            data_id=data_id,
            method="flashs",
            n_genes_analyzed=12,
            n_significant_genes=3,
            spatial_genes=["gene_1", "gene_4", "gene_8"],
            results_key="flashs_results_d1",
        )

    monkeypatch.setattr(sg, "_identify_spatial_genes_flashs", _fake_flashs)

    out = await sg.identify_spatial_genes(
        "d1",
        ctx,
        sg.SpatialVariableGenesParameters(method="flashs", spatial_key="spatial"),
    )
    assert out.method == "flashs"
    assert out.n_significant_genes == 3


@pytest.mark.asyncio
async def test_identify_spatial_genes_late_failure_preserves_managed_source(
    minimal_spatial_adata,
    monkeypatch: pytest.MonkeyPatch,
):
    adata = minimal_spatial_adata.copy()
    ctx = DummyCtx(adata)

    async def _partially_publish_then_fail(data_id, candidate, params, _ctx):
        del data_id, params, _ctx
        candidate.var["partial_spatial_score"] = 1.0
        candidate.uns["partial_spatial_metadata"] = True
        raise RuntimeError("spatial export failed")

    monkeypatch.setattr(
        sg,
        "_identify_spatial_genes_flashs",
        _partially_publish_then_fail,
    )

    with pytest.raises(RuntimeError, match="spatial export failed"):
        await sg.identify_spatial_genes(
            "d1",
            ctx,
            sg.SpatialVariableGenesParameters(method="flashs"),
        )

    assert ctx.adata is adata
    assert "partial_spatial_score" not in adata.var
    assert "partial_spatial_metadata" not in adata.uns
    assert ctx.set_calls == 0


@pytest.mark.asyncio
async def test_identify_spatial_genes_rejects_unknown_method_via_runtime_guard(
    minimal_spatial_adata,
):
    adata = minimal_spatial_adata.copy()
    ctx = DummyCtx(adata)
    params = sg.SpatialVariableGenesParameters(method="sparkx").model_copy(
        update={"method": "unknown_method"}
    )

    with pytest.raises(ParameterError, match="Unsupported method"):
        await sg.identify_spatial_genes("d1", ctx, params)


@pytest.mark.asyncio
async def test_identify_spatial_genes_requires_spatial_coordinates(
    minimal_spatial_adata,
):
    adata = minimal_spatial_adata.copy()
    del adata.obsm["spatial"]
    ctx = DummyCtx(adata)

    with pytest.raises(Exception, match="Spatial coordinates"):
        await sg.identify_spatial_genes(
            "d1", ctx, sg.SpatialVariableGenesParameters(method="sparkx")
        )


@pytest.mark.asyncio
async def test_identify_spatial_domains_unknown_method_is_wrapped(
    minimal_spatial_adata,
):
    adata = minimal_spatial_adata.copy()
    params = SpatialDomainParameters(method="leiden").model_copy(
        update={"method": "unknown"}
    )

    with pytest.raises(ParameterError, match="Unsupported method"):
        await sd.identify_spatial_domains("d1", DummyCtx(adata), params)


@pytest.mark.asyncio
async def test_identify_domains_clustering_louvain_falls_back_to_leiden(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = minimal_spatial_adata.copy()
    ctx = DummyCtx(adata)
    # _identify_domains_clustering expects expression graph to exist.
    adata.obsp["connectivities"] = np.eye(adata.n_obs, dtype=float)

    monkeypatch.setattr(sd, "ensure_pca", lambda *_a, **_k: None)
    monkeypatch.setattr(sd, "ensure_neighbors", lambda *_a, **_k: None)

    class _FakeSq:
        class gr:
            @staticmethod
            def spatial_neighbors(a, **_kw):
                a.obsp["spatial_connectivities"] = np.eye(a.n_obs, dtype=float)

    monkeypatch.setattr(sd, "require", lambda *_a, **_k: _FakeSq)
    monkeypatch.setattr(
        sd.sc.tl,
        "louvain",
        lambda *_a, **_k: (_ for _ in ()).throw(ImportError("missing louvain")),
    )

    def _fake_leiden(a, resolution=1.0, key_added="spatial_leiden"):
        del resolution
        a.obs[key_added] = ["0"] * a.n_obs

    monkeypatch.setattr(sd.sc.tl, "leiden", _fake_leiden)

    labels, emb_key, stats = await sd._identify_domains_clustering(
        adata,
        SpatialDomainParameters(method="louvain", resolution=0.5),
        ctx,
    )

    assert len(labels) == adata.n_obs
    assert emb_key == "X_pca"
    # Leiden ran, so the result says leiden: labelling another algorithm's
    # output "louvain" would leave nothing downstream able to tell them apart.
    assert stats["method"] == "leiden"
    assert any("deprecated" in w.lower() for w in ctx.warnings)
    assert any("used leiden clustering instead" in w.lower() for w in ctx.warnings)


@pytest.mark.asyncio
async def test_identify_domains_clustering_spatial_graph_failure_is_wrapped(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = minimal_spatial_adata.copy()

    monkeypatch.setattr(sd, "ensure_pca", lambda *_a, **_k: None)
    monkeypatch.setattr(sd, "ensure_neighbors", lambda *_a, **_k: None)

    class _FakeSq:
        class gr:
            @staticmethod
            def spatial_neighbors(_a, **_kw):
                raise RuntimeError("sq boom")

    monkeypatch.setattr(sd, "require", lambda *_a, **_k: _FakeSq)

    with pytest.raises(ProcessingError, match="Spatial graph construction failed"):
        await sd._identify_domains_clustering(
            adata,
            SpatialDomainParameters(method="leiden"),
            DummyCtx(adata),
        )


@pytest.mark.asyncio
async def test_identify_domains_clustering_preserves_dependency_errors(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = minimal_spatial_adata.copy()
    monkeypatch.setattr(sd, "ensure_pca", lambda *_args, **_kwargs: None)
    monkeypatch.setattr(sd, "ensure_neighbors", lambda *_args, **_kwargs: None)
    monkeypatch.setattr(
        sd,
        "require",
        lambda *_args, **_kwargs: (_ for _ in ()).throw(
            DependencyError("squidpy is unavailable")
        ),
    )

    with pytest.raises(DependencyError, match="squidpy is unavailable"):
        await sd._identify_domains_clustering(
            adata,
            SpatialDomainParameters(method="leiden"),
            DummyCtx(adata),
        )


def test_refine_spatial_domains_single_spot_preserves_coordinate_error(
    minimal_spatial_adata,
):
    adata = minimal_spatial_adata[:1].copy()
    adata.obs["domain"] = ["A"]

    with pytest.raises(DataError, match="All spatial coordinates are identical"):
        _refine_spatial_domains(adata, "domain", threshold=0.5)


@pytest.mark.asyncio
async def test_identify_spatial_domains_cleans_dense_nan_inf_before_clustering(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = minimal_spatial_adata.copy()
    dense = np.asarray(adata.X, dtype=float)
    dense[0, 0] = np.nan
    dense[1, 1] = np.inf
    adata.X = dense

    async def _fake_clustering(adata_subset, params, _ctx):
        del params
        assert np.isfinite(np.asarray(adata_subset.X)).all()
        return ["0"] * adata_subset.n_obs, None, {"ok": 1}

    monkeypatch.setattr(sd, "_identify_domains_clustering", _fake_clustering)
    monkeypatch.setattr(sd, "store_analysis_metadata", lambda *_a, **_k: None)
    monkeypatch.setattr(sd, "export_analysis_result", lambda *_a, **_k: [])

    ctx = DummyCtx(adata)
    out = await sd.identify_spatial_domains(
        "d1", ctx, SpatialDomainParameters(method="leiden", refine_domains=False)
    )

    assert out.n_domains == 1
    assert any("NaN or infinite values" in w for w in ctx.warnings)


@pytest.mark.asyncio
async def test_identify_spatial_domains_uses_raw_when_current_has_negatives(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = minimal_spatial_adata.copy()
    adata.raw = adata.copy()
    adata.X = np.asarray(adata.X, dtype=float)
    adata.X[0, 0] = -1.0

    async def _fake_clustering(adata_subset, params, _ctx):
        del params
        assert np.min(np.asarray(adata_subset.X)) >= 0.0
        return ["0"] * adata_subset.n_obs, None, {"ok": 1}

    monkeypatch.setattr(sd, "_identify_domains_graphst", _fake_clustering)
    monkeypatch.setattr(sd, "store_analysis_metadata", lambda *_a, **_k: None)
    monkeypatch.setattr(sd, "export_analysis_result", lambda *_a, **_k: [])

    ctx = DummyCtx(adata)
    await sd.identify_spatial_domains(
        "d1", ctx, SpatialDomainParameters(method="graphst", refine_domains=False)
    )

    assert any("negative values" in w for w in ctx.warnings)


@pytest.mark.asyncio
async def test_spagcn_imports_without_legacy_compatibility_patch(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    events: list[str] = []

    def _stop_after_import(name: str, *_args, **_kwargs):
        events.append(name)
        raise DependencyError("stop after import order check")

    monkeypatch.setattr(sd, "require", _stop_after_import)

    with pytest.raises(DependencyError, match="import order check"):
        await sd._identify_domains_spagcn(
            minimal_spatial_adata.copy(),
            SpatialDomainParameters(method="spagcn"),
            DummyCtx(minimal_spatial_adata),
        )

    assert events == ["SpaGCN"]


@pytest.mark.asyncio
async def test_identify_domains_spagcn_success_with_dummy_histology_fallback(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = minimal_spatial_adata.copy()
    ctx = DummyCtx(adata)

    class _FakeSpg:
        @staticmethod
        def prefilter_genes(_adata, min_cells=3):
            del _adata, min_cells

        @staticmethod
        def prefilter_specialgenes(_adata):
            del _adata

    monkeypatch.setattr(sd, "require", lambda *_a, **_k: _FakeSpg)

    import sys
    import types

    ez_mod = types.ModuleType("SpaGCN.ez_mode")
    ez_mod.detect_spatial_domains_ez_mode = lambda ad, *args, **kwargs: ["0"] * ad.n_obs
    pkg = types.ModuleType("SpaGCN")
    pkg.ez_mode = ez_mod
    monkeypatch.setitem(sys.modules, "SpaGCN", pkg)
    monkeypatch.setitem(sys.modules, "SpaGCN.ez_mode", ez_mod)

    params = SpatialDomainParameters(
        method="spagcn",
        n_domains=20,
        spagcn_use_histology=True,
    )

    labels, emb_key, stats = await sd._identify_domains_spagcn(adata, params, ctx)

    assert len(labels) == adata.n_obs
    assert emb_key is None
    assert stats["method"] == "spagcn"
    assert stats["use_histology"] is False
    assert any("unstable or noisy" in w for w in ctx.warnings)


@pytest.mark.asyncio
@pytest.mark.parametrize(
    ("overrides", "expected"),
    [({}, "spagcn-1.2.7"), ({"spagcn_compat": "modern"}, "modern")],
)
async def test_identify_domains_spagcn_passes_compat_mode(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch, overrides, expected
):
    adata = minimal_spatial_adata.copy()
    ctx = DummyCtx(adata)

    class _FakeSpg:
        @staticmethod
        def prefilter_genes(_adata, min_cells=3):
            del _adata, min_cells

        @staticmethod
        def prefilter_specialgenes(_adata):
            del _adata

    monkeypatch.setattr(sd, "require", lambda *_a, **_k: _FakeSpg)

    import sys
    import types

    calls = []

    def _fake_ez_mode(ad, *args, **kwargs):
        calls.append(kwargs)
        return ["0"] * ad.n_obs

    ez_mod = types.ModuleType("SpaGCN.ez_mode")
    ez_mod.detect_spatial_domains_ez_mode = _fake_ez_mode
    pkg = types.ModuleType("SpaGCN")
    pkg.ez_mode = ez_mod
    monkeypatch.setitem(sys.modules, "SpaGCN", pkg)
    monkeypatch.setitem(sys.modules, "SpaGCN.ez_mode", ez_mod)

    params = SpatialDomainParameters(method="spagcn", **overrides)
    _, _, stats = await sd._identify_domains_spagcn(adata, params, ctx)

    assert calls[0]["compat"] == expected
    assert stats["compat"] == expected


def test_spagcn_compat_rejects_unknown_mode():
    with pytest.raises(ValidationError):
        SpatialDomainParameters(method="spagcn", spagcn_compat="1.3")


@pytest.mark.asyncio
async def test_identify_domains_spagcn_timeout_is_wrapped(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = minimal_spatial_adata.copy()

    class _FakeSpg:
        @staticmethod
        def prefilter_genes(_adata, min_cells=3):
            del _adata, min_cells

        @staticmethod
        def prefilter_specialgenes(_adata):
            del _adata

    monkeypatch.setattr(sd, "require", lambda *_a, **_k: _FakeSpg)

    import sys
    import types

    ez_mod = types.ModuleType("SpaGCN.ez_mode")
    ez_mod.detect_spatial_domains_ez_mode = lambda ad, *args, **kwargs: ["0"] * ad.n_obs
    pkg = types.ModuleType("SpaGCN")
    pkg.ez_mode = ez_mod
    monkeypatch.setitem(sys.modules, "SpaGCN", pkg)
    monkeypatch.setitem(sys.modules, "SpaGCN.ez_mode", ez_mod)

    async def _raise_timeout(*_args, **_kwargs):
        raise TimeoutError

    monkeypatch.setattr(sd, "run_sync_with_timeout", _raise_timeout)

    with pytest.raises(ProcessingError, match="SpaGCN timed out"):
        await sd._identify_domains_spagcn(
            adata,
            SpatialDomainParameters(method="spagcn", timeout=1),
            DummyCtx(adata),
        )


@pytest.mark.asyncio
async def test_identify_domains_spagcn_rejects_mismatched_coordinate_length(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = minimal_spatial_adata.copy()

    class _FakeSpg:
        @staticmethod
        def prefilter_genes(_adata, min_cells=3):
            del _adata, min_cells

        @staticmethod
        def prefilter_specialgenes(_adata):
            del _adata

    monkeypatch.setattr(sd, "require", lambda *_a, **_k: _FakeSpg)
    monkeypatch.setattr(
        sd,
        "require_spatial_coords",
        lambda _adata: np.asarray(_adata.obsm["spatial"])[:-1],
    )

    import sys
    import types

    ez_mod = types.ModuleType("SpaGCN.ez_mode")
    ez_mod.detect_spatial_domains_ez_mode = lambda ad, *args, **kwargs: ["0"] * ad.n_obs
    pkg = types.ModuleType("SpaGCN")
    pkg.ez_mode = ez_mod
    monkeypatch.setitem(sys.modules, "SpaGCN", pkg)
    monkeypatch.setitem(sys.modules, "SpaGCN.ez_mode", ez_mod)

    with pytest.raises(DataError, match="doesn't match data"):
        await sd._identify_domains_spagcn(
            adata,
            SpatialDomainParameters(method="spagcn"),
            DummyCtx(adata),
        )


@pytest.mark.asyncio
async def test_identify_domains_stagate_success_returns_embeddings_and_stats(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    import sys
    import types

    adata = minimal_spatial_adata.copy()

    torch_mod = types.ModuleType("torch")
    torch_mod.__version__ = "2.9.0"
    torch_mod.device = lambda x: f"device:{x}"
    monkeypatch.setitem(sys.modules, "torch", torch_mod)

    class _FakeSTAGATE:
        @staticmethod
        def Cal_Spatial_Net(a, rad_cutoff=50):
            a.uns["rad_cutoff"] = rad_cutoff

        @staticmethod
        def Stats_Spatial_Net(_a):
            return None

        @staticmethod
        def train_STAGATE(a, device=None, random_seed=0):
            del device, random_seed
            a.obsm["STAGATE"] = np.ones((a.n_obs, 4), dtype=float)
            return a

    _patch_stagate_dependencies(monkeypatch, torch_mod, _FakeSTAGATE)
    monkeypatch.setattr(
        "chatspatial.utils.compute.gmm_clustering",
        lambda data, n_clusters, **_kwargs: np.arange(data.shape[0]) % n_clusters,
    )

    async def _fake_resolve_device(prefer_gpu: bool, ctx):
        del prefer_gpu, ctx
        return "cpu"

    monkeypatch.setattr(sd, "resolve_device_async", _fake_resolve_device)

    labels, emb_key, stats = await sd._identify_domains_stagate(
        adata,
        SpatialDomainParameters(
            method="stagate",
            n_domains=3,
            stagate_use_gpu=False,
            stagate_rad_cutoff=40,
        ),
        DummyCtx(adata),
    )

    assert len(labels) == adata.n_obs
    assert emb_key == "X_stagate"
    assert "X_stagate" in adata.obsm
    assert stats["method"] == "stagate_pyg"
    assert stats["target_n_clusters"] == 3
    assert stats["rad_cutoff"] == 40
    assert stats["framework"] == "PyTorch Geometric (tensor edge index)"


@pytest.mark.asyncio
async def test_identify_domains_stagate_stats_failure_logs_debug_and_continues(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    import sys
    import types

    adata = minimal_spatial_adata.copy()
    ctx = DummyCtx(adata)

    torch_mod = types.ModuleType("torch")
    torch_mod.__version__ = "2.8.0"
    torch_mod.device = lambda x: f"device:{x}"
    monkeypatch.setitem(sys.modules, "torch", torch_mod)

    class _FakeSTAGATE:
        @staticmethod
        def Cal_Spatial_Net(a, rad_cutoff=50):
            a.uns["rad_cutoff"] = rad_cutoff

        @staticmethod
        def Stats_Spatial_Net(_a):
            raise RuntimeError("stats boom")

        @staticmethod
        def train_STAGATE(a, device=None, random_seed=0):
            del device, random_seed
            a.obsm["STAGATE"] = np.ones((a.n_obs, 2), dtype=float)
            return a

    _patch_stagate_dependencies(monkeypatch, torch_mod, _FakeSTAGATE)
    monkeypatch.setattr(
        "chatspatial.utils.compute.gmm_clustering",
        lambda data, n_clusters, **_kwargs: np.arange(data.shape[0]) % n_clusters,
    )

    async def _fake_resolve_device(prefer_gpu: bool, ctx):
        del prefer_gpu, ctx
        return "cpu"

    monkeypatch.setattr(sd, "resolve_device_async", _fake_resolve_device)

    labels, emb_key, stats = await sd._identify_domains_stagate(
        adata,
        SpatialDomainParameters(method="stagate", n_domains=2, stagate_use_gpu=False),
        ctx,
    )

    assert len(labels) == adata.n_obs
    assert emb_key == "X_stagate"
    assert stats["method"] == "stagate_pyg"
    assert any("stats boom" in msg for msg in ctx.debug_logs)


@pytest.mark.asyncio
async def test_identify_domains_stagate_timeout_is_wrapped(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    import sys
    import types

    adata = minimal_spatial_adata.copy()

    torch_mod = types.ModuleType("torch")
    torch_mod.__version__ = "2.8.0"
    torch_mod.device = lambda x: x
    monkeypatch.setitem(sys.modules, "torch", torch_mod)

    class _FakeSTAGATE:
        @staticmethod
        def Cal_Spatial_Net(_a, rad_cutoff=50):
            del rad_cutoff

        @staticmethod
        def train_STAGATE(a, device=None, random_seed=0):
            del a, device, random_seed
            return None

    _patch_stagate_dependencies(monkeypatch, torch_mod, _FakeSTAGATE)

    async def _fake_resolve_device(prefer_gpu: bool, ctx):
        del prefer_gpu, ctx
        return "cpu"

    monkeypatch.setattr(sd, "resolve_device_async", _fake_resolve_device)

    async def _raise_timeout(*_args, **_kwargs):
        raise TimeoutError

    monkeypatch.setattr(sd, "run_sync_with_timeout", _raise_timeout)

    with pytest.raises(ProcessingError, match="STAGATE training timeout"):
        await sd._identify_domains_stagate(
            adata,
            SpatialDomainParameters(method="stagate", timeout=1),
            DummyCtx(adata),
        )


@pytest.mark.asyncio
async def test_identify_domains_graphst_mclust_path_success(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    import sys
    import types
    import warnings

    adata = minimal_spatial_adata.copy()

    torch_mod = types.ModuleType("torch")
    torch_mod.__version__ = "2.8.0"
    torch_mod.device = lambda x: f"device:{x}"
    monkeypatch.setitem(sys.modules, "torch", torch_mod)

    class _FakeGraphST:
        def __init__(self, adata_graphst, device=None, random_seed=0):
            del device, random_seed
            self._adata = adata_graphst

        def train(self):
            self._adata.obsm["emb"] = np.ones((self._adata.n_obs, 24), dtype=float)
            return self._adata

    graphst_sub = types.ModuleType("GraphST.GraphST")
    graphst_sub.GraphST = _FakeGraphST
    graphst_pkg = types.ModuleType("GraphST")
    graphst_pkg.GraphST = graphst_sub
    monkeypatch.setitem(sys.modules, "GraphST", graphst_pkg)
    monkeypatch.setitem(sys.modules, "GraphST.GraphST", graphst_sub)

    monkeypatch.setattr(sd, "require", _required_dependency)
    monkeypatch.setattr(
        "chatspatial.utils.compute.gmm_clustering",
        lambda data, n_clusters, **_kwargs: np.arange(data.shape[0]) % n_clusters,
    )

    async def _fake_resolve_device(prefer_gpu: bool, ctx):
        del prefer_gpu, ctx
        return "cpu"

    monkeypatch.setattr(sd, "resolve_device_async", _fake_resolve_device)

    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore",
            message="invalid value encountered in divide",
            category=RuntimeWarning,
        )
        labels, emb_key, stats = await sd._identify_domains_graphst(
            adata,
            SpatialDomainParameters(
                method="graphst",
                graphst_clustering_method="mclust",
                graphst_refinement=False,
                graphst_n_clusters=4,
                n_domains=4,
            ),
            DummyCtx(adata),
        )

    assert len(labels) == adata.n_obs
    assert emb_key == "X_graphst"
    assert "X_graphst" in adata.obsm
    assert stats["method"] == "graphst"
    assert stats["clustering_method"] == "mclust"
    assert stats["n_clusters"] == 4


@pytest.mark.asyncio
async def test_identify_domains_graphst_timeout_is_wrapped(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    import sys
    import types

    adata = minimal_spatial_adata.copy()

    torch_mod = types.ModuleType("torch")
    torch_mod.__version__ = "2.8.0"
    torch_mod.device = lambda x: x
    monkeypatch.setitem(sys.modules, "torch", torch_mod)

    class _FakeGraphST:
        def __init__(self, adata_graphst, device=None, random_seed=0):
            del adata_graphst, device, random_seed

        def train(self):
            return adata

    graphst_sub = types.ModuleType("GraphST.GraphST")
    graphst_sub.GraphST = _FakeGraphST
    graphst_pkg = types.ModuleType("GraphST")
    graphst_pkg.GraphST = graphst_sub
    monkeypatch.setitem(sys.modules, "GraphST", graphst_pkg)
    monkeypatch.setitem(sys.modules, "GraphST.GraphST", graphst_sub)

    monkeypatch.setattr(sd, "require", _required_dependency)

    async def _fake_resolve_device(prefer_gpu: bool, ctx):
        del prefer_gpu, ctx
        return "cpu"

    monkeypatch.setattr(sd, "resolve_device_async", _fake_resolve_device)

    async def _raise_timeout(*_args, **_kwargs):
        raise TimeoutError

    monkeypatch.setattr(sd, "run_sync_with_timeout", _raise_timeout)

    with pytest.raises(ProcessingError, match="GraphST training timeout"):
        await sd._identify_domains_graphst(
            adata,
            SpatialDomainParameters(method="graphst", timeout=1),
            DummyCtx(adata),
        )


@pytest.mark.asyncio
async def test_identify_domains_banksy_success_path(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    import sys
    import types

    adata = minimal_spatial_adata.copy()
    banksy_matrix = adata.copy()

    init_mod = types.ModuleType("banksy.initialize_banksy")
    init_mod.initialize_banksy = lambda *_a, **_k: {"ok": True}
    embed_mod = types.ModuleType("banksy.embed_banksy")
    embed_mod.generate_banksy_matrix = lambda *_a, **_k: (None, banksy_matrix)

    monkeypatch.setitem(sys.modules, "banksy", types.ModuleType("banksy"))
    monkeypatch.setitem(sys.modules, "banksy.initialize_banksy", init_mod)
    monkeypatch.setitem(sys.modules, "banksy.embed_banksy", embed_mod)

    monkeypatch.setattr(sd, "require", _required_dependency)
    monkeypatch.setattr(
        sd.sc.pp,
        "pca",
        lambda a, n_comps=20: a.obsm.__setitem__("X_pca", np.ones((a.n_obs, n_comps))),
    )
    monkeypatch.setattr(sd.sc.pp, "neighbors", lambda *_a, **_k: None)

    def _assign_banksy_clusters(
        a, resolution=0.5, key_added="banksy_cluster", **kwargs
    ):
        del resolution
        assert kwargs == {
            "flavor": "igraph",
            "n_iterations": 2,
            "directed": False,
        }
        labels = ["0"] * (a.n_obs // 2) + ["1"] * (a.n_obs - a.n_obs // 2)
        a.obs = a.obs.assign(**{key_added: labels})

    monkeypatch.setattr(
        sd.sc.tl,
        "leiden",
        _assign_banksy_clusters,
    )
    monkeypatch.setattr(sd, "run_sync_with_timeout", _run_timed_worker_inline)

    labels, emb_key, stats = await sd._identify_domains_banksy(
        adata,
        SpatialDomainParameters(method="banksy", banksy_pca_dims=5, n_domains=2),
        DummyCtx(adata),
    )

    assert len(labels) == adata.n_obs
    assert emb_key == "X_banksy_pca"
    assert "X_banksy_pca" in adata.obsm
    assert stats["method"] == "banksy"
    assert stats["n_clusters"] == 2
    assert stats["feature_expansion"].endswith("x")


@pytest.mark.asyncio
async def test_identify_domains_banksy_timeout_is_wrapped(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    import sys
    import types

    adata = minimal_spatial_adata.copy()

    init_mod = types.ModuleType("banksy.initialize_banksy")
    init_mod.initialize_banksy = lambda *_a, **_k: {"ok": True}
    embed_mod = types.ModuleType("banksy.embed_banksy")
    embed_mod.generate_banksy_matrix = lambda *_a, **_k: (None, adata.copy())

    monkeypatch.setitem(sys.modules, "banksy", types.ModuleType("banksy"))
    monkeypatch.setitem(sys.modules, "banksy.initialize_banksy", init_mod)
    monkeypatch.setitem(sys.modules, "banksy.embed_banksy", embed_mod)

    monkeypatch.setattr(sd, "require", _required_dependency)

    async def _raise_timeout(*_args, **_kwargs):
        raise TimeoutError

    monkeypatch.setattr(sd, "run_sync_with_timeout", _raise_timeout)

    with pytest.raises(ProcessingError, match="BANKSY timeout"):
        await sd._identify_domains_banksy(
            adata,
            SpatialDomainParameters(method="banksy", timeout=1),
            DummyCtx(adata),
        )


def _install_fake_spagcn_modules(monkeypatch: pytest.MonkeyPatch, detect_fn) -> None:
    import sys
    import types

    ez_mod = types.ModuleType("SpaGCN.ez_mode")
    ez_mod.detect_spatial_domains_ez_mode = detect_fn
    pkg = types.ModuleType("SpaGCN")
    pkg.ez_mode = ez_mod

    monkeypatch.setitem(sys.modules, "SpaGCN", pkg)
    monkeypatch.setitem(sys.modules, "SpaGCN.ez_mode", ez_mod)


def _install_fake_banksy_modules(
    monkeypatch: pytest.MonkeyPatch,
    initialize_fn,
    generate_fn,
) -> None:
    import sys
    import types

    init_mod = types.ModuleType("banksy.initialize_banksy")
    init_mod.initialize_banksy = initialize_fn
    embed_mod = types.ModuleType("banksy.embed_banksy")
    embed_mod.generate_banksy_matrix = generate_fn

    monkeypatch.setitem(sys.modules, "banksy", types.ModuleType("banksy"))
    monkeypatch.setitem(sys.modules, "banksy.initialize_banksy", init_mod)
    monkeypatch.setitem(sys.modules, "banksy.embed_banksy", embed_mod)


@pytest.mark.asyncio
@pytest.mark.parametrize(
    ("method", "helper_name", "expected_suffix"),
    [
        ("spagcn", "_identify_domains_spagcn", "spagcn_n7"),
        ("stagate", "_identify_domains_stagate", "stagate_n7"),
        ("graphst", "_identify_domains_graphst", "graphst_n7"),
        # banksy clusters by resolution, so its key encodes that instead.
        ("banksy", "_identify_domains_banksy", "banksy_res0_50"),
    ],
)
async def test_identify_spatial_domains_dispatches_non_clustering_methods(
    minimal_spatial_adata,
    monkeypatch: pytest.MonkeyPatch,
    method: str,
    helper_name: str,
    expected_suffix: str,
):
    adata = minimal_spatial_adata.copy()
    ctx = DummyCtx(adata)
    labels = ["0"] * adata.n_obs
    called = {"value": False}

    async def _fake_method(*_args, **_kwargs):
        called["value"] = True
        return labels, None, {"method": method}

    monkeypatch.setattr(sd, helper_name, _fake_method)
    monkeypatch.setattr(sd, "store_analysis_metadata", lambda *_a, **_k: None)
    monkeypatch.setattr(sd, "export_analysis_result", lambda *_a, **_k: [])

    out = await sd.identify_spatial_domains(
        "d1",
        ctx,
        SpatialDomainParameters(method=method, refine_domains=False),
    )

    assert called["value"] is True
    assert out.method == method
    # The key encodes whichever parameter the backend actually obeys.
    assert out.domain_key == f"spatial_domains_{expected_suffix}"


@pytest.mark.asyncio
async def test_identify_spatial_domains_refinement_success_updates_metadata(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = minimal_spatial_adata.copy()
    ctx = DummyCtx(adata)
    captured: dict[str, object] = {}

    async def _fake_clustering(adata_subset, params, _ctx):
        del params, _ctx
        return ["0"] * adata_subset.n_obs, None, {"score": 1.0}

    monkeypatch.setattr(sd, "_identify_domains_clustering", _fake_clustering)
    monkeypatch.setattr(
        sd,
        "_refine_spatial_domains",
        lambda a, domain_key, threshold=0.5: np.array(["1"] * a.n_obs, dtype=object),
    )
    monkeypatch.setattr(
        sd,
        "store_analysis_metadata",
        lambda _adata, **kwargs: captured.update(kwargs),
    )
    monkeypatch.setattr(sd, "export_analysis_result", lambda *_a, **_k: [])

    out = await sd.identify_spatial_domains(
        "d1",
        ctx,
        SpatialDomainParameters(method="leiden", refine_domains=True),
    )

    assert out.refined_domain_key == "spatial_domains_leiden_res0_50_refined"
    assert captured["results_keys"] == {
        "obs": [
            "spatial_domains_leiden_res0_50",
            "spatial_domains_leiden_res0_50_refined",
        ]
    }


@pytest.mark.asyncio
async def test_identify_spatial_domains_sparse_zero_matrix_path(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = minimal_spatial_adata.copy()
    adata.X = sp.csr_matrix((adata.n_obs, adata.n_vars), dtype=np.float32)

    async def _fake_clustering(adata_subset, params, _ctx):
        del params, _ctx
        assert sp.issparse(adata_subset.X)
        assert adata_subset.X.data.size == 0
        return ["0"] * adata_subset.n_obs, None, {"ok": 1}

    monkeypatch.setattr(sd, "_identify_domains_clustering", _fake_clustering)
    monkeypatch.setattr(sd, "store_analysis_metadata", lambda *_a, **_k: None)
    monkeypatch.setattr(sd, "export_analysis_result", lambda *_a, **_k: [])

    out = await sd.identify_spatial_domains(
        "d1",
        DummyCtx(adata),
        SpatialDomainParameters(method="leiden", refine_domains=False),
    )

    assert out.n_domains == 1


@pytest.mark.asyncio
async def test_identify_spatial_domains_hvg_subset_casts_to_float_and_warns_large_values(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = minimal_spatial_adata.copy()
    mask = np.arange(adata.n_vars) % 2 == 0
    adata.var["highly_variable"] = mask
    adata.X = np.asarray(adata.X, dtype=np.int16)
    adata.X[0, 0] = 120

    async def _fake_clustering(adata_subset, params, _ctx):
        del params, _ctx
        assert adata_subset.n_vars == int(mask.sum())
        assert adata_subset.X.dtype in (np.float32, np.float64)
        return ["0"] * adata_subset.n_obs, None, {"ok": 1}

    monkeypatch.setattr(sd, "_identify_domains_clustering", _fake_clustering)
    monkeypatch.setattr(sd, "store_analysis_metadata", lambda *_a, **_k: None)
    monkeypatch.setattr(sd, "export_analysis_result", lambda *_a, **_k: [])

    ctx = DummyCtx(adata)
    await sd.identify_spatial_domains(
        "d1",
        ctx,
        SpatialDomainParameters(
            method="leiden",
            refine_domains=False,
            use_highly_variable=True,
        ),
    )

    assert any("large values" in w for w in ctx.warnings)


@pytest.mark.asyncio
async def test_identify_spatial_domains_uses_raw_hvg_subset_with_negative_current_matrix(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = minimal_spatial_adata.copy()
    adata.raw = adata.copy()
    mask = np.arange(adata.n_vars) % 2 == 1
    adata.var["highly_variable"] = mask
    adata.X = np.asarray(adata.X, dtype=float)
    adata.X[0, 0] = -2.0

    expected_hvg = list(adata.var_names[mask])

    async def _fake_clustering(adata_subset, params, _ctx):
        del params, _ctx
        assert list(adata_subset.var_names) == expected_hvg
        assert float(np.min(np.asarray(adata_subset.X))) >= 0.0
        return ["0"] * adata_subset.n_obs, None, {"ok": 1}

    monkeypatch.setattr(sd, "_identify_domains_graphst", _fake_clustering)
    monkeypatch.setattr(sd, "store_analysis_metadata", lambda *_a, **_k: None)
    monkeypatch.setattr(sd, "export_analysis_result", lambda *_a, **_k: [])

    ctx = DummyCtx(adata)
    await sd.identify_spatial_domains(
        "d1",
        ctx,
        SpatialDomainParameters(
            method="graphst",
            refine_domains=False,
            use_highly_variable=True,
        ),
    )

    assert any("negative values" in w for w in ctx.warnings)


@pytest.mark.asyncio
async def test_identify_spatial_domains_cleans_sparse_nan_inf(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = minimal_spatial_adata.copy()
    dense = np.asarray(adata.X, dtype=float)
    dense[0, 0] = np.nan
    dense[1, 1] = np.inf
    adata.X = sp.csr_matrix(dense)

    async def _fake_clustering(adata_subset, params, _ctx):
        del params, _ctx
        assert sp.issparse(adata_subset.X)
        assert np.isfinite(adata_subset.X.data).all()
        return ["0"] * adata_subset.n_obs, None, {"ok": 1}

    monkeypatch.setattr(sd, "_identify_domains_clustering", _fake_clustering)
    monkeypatch.setattr(sd, "store_analysis_metadata", lambda *_a, **_k: None)
    monkeypatch.setattr(sd, "export_analysis_result", lambda *_a, **_k: [])

    ctx = DummyCtx(adata)
    await sd.identify_spatial_domains(
        "d1",
        ctx,
        SpatialDomainParameters(method="leiden", refine_domains=False),
    )

    assert any("sparse data" in w for w in ctx.warnings)


@pytest.mark.asyncio
@pytest.mark.parametrize(
    ("images", "scalefactors", "expected_scale"),
    [
        (
            {"hires": np.ones((5, 5, 3), dtype=np.uint8)},
            {"tissue_hires_scalef": 2.0},
            2.0,
        ),
        (
            {"lowres": np.ones((5, 5, 3), dtype=np.uint8)},
            {"tissue_lowres_scalef": 3.0},
            3.0,
        ),
        ({"hires": np.ones((5, 5, 3), dtype=np.uint8)}, {}, 1.0),
        ({"lowres": np.ones((5, 5, 3), dtype=np.uint8)}, {}, 1.0),
    ],
)
async def test_identify_domains_spagcn_histology_image_selection_and_scaling(
    minimal_spatial_adata,
    monkeypatch: pytest.MonkeyPatch,
    images: dict,
    scalefactors: dict,
    expected_scale: float,
):
    adata = minimal_spatial_adata.copy()
    ctx = DummyCtx(adata)
    adata.uns["spatial"] = {"lib1": {"images": images, "scalefactors": scalefactors}}
    captured: dict[str, object] = {}

    class _FakeSpg:
        @staticmethod
        def prefilter_genes(_adata, min_cells=3):
            del _adata, min_cells

        @staticmethod
        def prefilter_specialgenes(_adata):
            del _adata

    def _detect_fn(_adata, _img, x_array, _y_array, x_pixel, _y_pixel, **_kwargs):
        captured["x_array"] = x_array
        captured["x_pixel"] = x_pixel
        return ["0"] * _adata.n_obs

    monkeypatch.setattr(sd, "require", lambda *_a, **_k: _FakeSpg)
    _install_fake_spagcn_modules(monkeypatch, _detect_fn)
    monkeypatch.setattr(sd, "run_sync_with_timeout", _run_timed_worker_inline)

    labels, emb_key, stats = await sd._identify_domains_spagcn(
        adata,
        SpatialDomainParameters(method="spagcn", spagcn_use_histology=True),
        ctx,
    )

    expected_pixels = [int(x * expected_scale) for x in captured["x_array"]]
    assert list(captured["x_pixel"]) == expected_pixels
    assert len(labels) == adata.n_obs
    assert emb_key is None
    assert stats["use_histology"] is True


@pytest.mark.asyncio
async def test_identify_domains_spagcn_prefilter_failure_warns_and_continues(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = minimal_spatial_adata.copy()
    ctx = DummyCtx(adata)

    class _FakeSpg:
        @staticmethod
        def prefilter_genes(_adata, min_cells=3):
            del _adata, min_cells
            raise RuntimeError("prefilter failed")

        @staticmethod
        def prefilter_specialgenes(_adata):
            del _adata

    monkeypatch.setattr(sd, "require", lambda *_a, **_k: _FakeSpg)
    _install_fake_spagcn_modules(monkeypatch, lambda ad, *_a, **_k: ["0"] * ad.n_obs)

    labels, _, _ = await sd._identify_domains_spagcn(
        adata,
        SpatialDomainParameters(method="spagcn"),
        ctx,
    )

    assert len(labels) == adata.n_obs
    assert any("gene filtering failed" in w for w in ctx.warnings)


@pytest.mark.asyncio
async def test_identify_domains_clustering_leiden_without_spatial_sets_zero_spatial_weight(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = minimal_spatial_adata.copy()
    del adata.obsm["spatial"]

    monkeypatch.setattr(sd, "ensure_pca", lambda *_a, **_k: None)
    monkeypatch.setattr(sd, "ensure_neighbors", lambda *_a, **_k: None)

    def _fake_leiden(a, resolution=1.0, key_added="spatial_leiden"):
        del resolution
        a.obs[key_added] = ["0"] * a.n_obs

    monkeypatch.setattr(sd.sc.tl, "leiden", _fake_leiden)

    labels, _, stats = await sd._identify_domains_clustering(
        adata,
        SpatialDomainParameters(method="leiden"),
        DummyCtx(adata),
    )

    assert len(labels) == adata.n_obs
    assert stats["spatial_weight"] == 0.0


def test_refine_spatial_domains_empty_dataset_preserves_data_error(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = minimal_spatial_adata[:0].copy()
    adata.obs["domain"] = []
    monkeypatch.setattr(sd, "require_spatial_coords", lambda _adata: np.empty((0, 2)))

    with pytest.raises(DataNotFoundError, match="Dataset is empty"):
        _refine_spatial_domains(adata, "domain", threshold=0.5)


def test_refine_spatial_domains_single_spot_returns_original_when_coords_are_mocked(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = minimal_spatial_adata[:1].copy()
    adata.obs["domain"] = ["A"]
    monkeypatch.setattr(
        sd, "require_spatial_coords", lambda _adata: np.array([[1.0, 2.0]])
    )

    refined = _refine_spatial_domains(adata, "domain", threshold=0.5)
    assert refined.tolist() == ["A"]


def test_refine_spatial_domains_nn_failure_is_wrapped(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = minimal_spatial_adata.copy()
    adata.obs["domain"] = ["A"] * adata.n_obs

    class _BrokenNN:
        def __init__(self, n_neighbors):
            del n_neighbors

        def fit(self, coords):
            del coords
            raise RuntimeError("nn boom")

    monkeypatch.setattr("sklearn.neighbors.NearestNeighbors", _BrokenNN)

    with pytest.raises(ProcessingError, match="Nearest neighbors computation failed"):
        _refine_spatial_domains(adata, "domain", threshold=0.5)


@pytest.mark.asyncio
async def test_identify_domains_stagate_generic_error_is_wrapped(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    import sys
    import types

    adata = minimal_spatial_adata.copy()
    torch_mod = types.ModuleType("torch")
    torch_mod.__version__ = "2.8.0"
    torch_mod.device = lambda x: x
    monkeypatch.setitem(sys.modules, "torch", torch_mod)

    class _FakeSTAGATE:
        @staticmethod
        def Cal_Spatial_Net(_adata, rad_cutoff=50):
            del _adata, rad_cutoff
            raise RuntimeError("cal graph failed")

    _patch_stagate_dependencies(monkeypatch, torch_mod, _FakeSTAGATE)

    with pytest.raises(ProcessingError, match="STAGATE execution failed"):
        await sd._identify_domains_stagate(
            adata,
            SpatialDomainParameters(method="stagate"),
            DummyCtx(adata),
        )


@pytest.mark.asyncio
async def test_identify_domains_graphst_leiden_refinement_branch_and_radius_stats(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    import sys
    import types

    adata = minimal_spatial_adata.copy()

    torch_mod = types.ModuleType("torch")
    torch_mod.__version__ = "2.8.0"
    torch_mod.device = lambda x: x
    monkeypatch.setitem(sys.modules, "torch", torch_mod)

    class _FakeGraphST:
        def __init__(self, adata_graphst, device=None, random_seed=0):
            del device, random_seed
            self._adata = adata_graphst

        def train(self):
            rng = np.random.default_rng(7)
            self._adata.obsm["emb"] = rng.normal(size=(self._adata.n_obs, 24))
            return self._adata

    graphst_sub = types.ModuleType("GraphST.GraphST")
    graphst_sub.GraphST = _FakeGraphST
    graphst_pkg = types.ModuleType("GraphST")
    graphst_pkg.GraphST = graphst_sub
    graphst_utils = types.ModuleType("GraphST.utils")
    graphst_utils.refine_label = lambda a, radius=50, key="domain": [
        f"r_{v}" for v in a.obs[key].astype(str).tolist()
    ]

    monkeypatch.setitem(sys.modules, "GraphST", graphst_pkg)
    monkeypatch.setitem(sys.modules, "GraphST.GraphST", graphst_sub)
    monkeypatch.setitem(sys.modules, "GraphST.utils", graphst_utils)

    monkeypatch.setattr(sd, "require", _required_dependency)
    monkeypatch.setattr(sd.sc.pp, "neighbors", lambda *_a, **_k: None)

    calls = {"n": 0}

    def _fake_leiden(a, resolution=1.0, random_state=0):
        del resolution, random_state
        calls["n"] += 1
        if calls["n"] == 1:
            n = 2  # < target
        elif calls["n"] == 2:
            n = 4  # > target
        else:
            n = 3  # == target
        a.obs["leiden"] = [str(i % n) for i in range(a.n_obs)]

    monkeypatch.setattr(sd.sc.tl, "leiden", _fake_leiden)

    async def _fake_resolve_device(prefer_gpu: bool, ctx):
        del prefer_gpu, ctx
        return "cpu"

    monkeypatch.setattr(sd, "resolve_device_async", _fake_resolve_device)

    labels, emb_key, stats = await sd._identify_domains_graphst(
        adata,
        SpatialDomainParameters(
            method="graphst",
            n_domains=3,
            graphst_n_clusters=3,
            graphst_clustering_method="leiden",
            graphst_refinement=True,
            graphst_radius=77,
        ),
        DummyCtx(adata),
    )

    assert len(labels) == adata.n_obs
    assert all(label.startswith("r_") for label in labels[:5])
    assert emb_key == "X_graphst"
    assert stats["refinement"] is True
    assert stats["refinement_radius"] == 77


@pytest.mark.asyncio
async def test_identify_domains_banksy_missing_spatial_coordinates_is_wrapped(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = minimal_spatial_adata.copy()
    del adata.obsm["spatial"]
    adata.uns.pop("spatial", None)

    _install_fake_banksy_modules(
        monkeypatch,
        initialize_fn=lambda *_a, **_k: {"ok": True},
        generate_fn=lambda *_a, **_k: (None, adata.copy()),
    )
    monkeypatch.setattr(sd, "require", _required_dependency)

    with pytest.raises(ProcessingError, match="No spatial coordinates found"):
        await sd._identify_domains_banksy(
            adata,
            SpatialDomainParameters(method="banksy"),
            DummyCtx(adata),
        )


@pytest.mark.asyncio
async def test_identify_domains_banksy_uses_alternative_spatial_key(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = minimal_spatial_adata.copy()
    adata.obsm["X_spatial"] = adata.obsm.pop("spatial")
    banksy_matrix = adata.copy()

    _install_fake_banksy_modules(
        monkeypatch,
        initialize_fn=lambda *_a, **_k: {"ok": True},
        generate_fn=lambda *_a, **_k: (None, banksy_matrix),
    )
    monkeypatch.setattr(sd, "require", _required_dependency)
    monkeypatch.setattr(
        sd.sc.pp,
        "pca",
        lambda a, n_comps=20: a.obsm.__setitem__("X_pca", np.ones((a.n_obs, n_comps))),
    )
    monkeypatch.setattr(sd.sc.pp, "neighbors", lambda *_a, **_k: None)

    def _assign_banksy_clusters(
        a, resolution=0.5, key_added="banksy_cluster", **kwargs
    ):
        del resolution
        assert kwargs == {
            "flavor": "igraph",
            "n_iterations": 2,
            "directed": False,
        }
        a.obs = a.obs.assign(**{key_added: ["0"] * a.n_obs})

    monkeypatch.setattr(
        sd.sc.tl,
        "leiden",
        _assign_banksy_clusters,
    )

    labels, emb_key, _stats = await sd._identify_domains_banksy(
        adata,
        SpatialDomainParameters(method="banksy", banksy_pca_dims=5),
        DummyCtx(adata),
    )

    assert len(labels) == adata.n_obs
    assert emb_key == "X_banksy_pca"
    assert "spatial" in adata.obsm


@pytest.mark.asyncio
async def test_identify_domains_banksy_generic_error_is_wrapped(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = minimal_spatial_adata.copy()

    _install_fake_banksy_modules(
        monkeypatch,
        initialize_fn=lambda *_a, **_k: (_ for _ in ()).throw(
            RuntimeError("init boom")
        ),
        generate_fn=lambda *_a, **_k: (None, adata.copy()),
    )
    monkeypatch.setattr(sd, "require", _required_dependency)

    with pytest.raises(ProcessingError, match="BANKSY execution failed"):
        await sd._identify_domains_banksy(
            adata,
            SpatialDomainParameters(method="banksy"),
            DummyCtx(adata),
        )


@pytest.mark.asyncio
async def test_identify_domains_graphst_mclust_refinement_branch(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    import sys
    import types

    adata = minimal_spatial_adata.copy()

    torch_mod = types.ModuleType("torch")
    torch_mod.__version__ = "2.8.0"
    torch_mod.device = lambda x: x
    monkeypatch.setitem(sys.modules, "torch", torch_mod)

    class _FakeGraphST:
        def __init__(self, adata_graphst, device=None, random_seed=0):
            del device, random_seed
            self._adata = adata_graphst

        def train(self):
            rng = np.random.default_rng(11)
            self._adata.obsm["emb"] = rng.normal(size=(self._adata.n_obs, 24))
            return self._adata

    graphst_sub = types.ModuleType("GraphST.GraphST")
    graphst_sub.GraphST = _FakeGraphST
    graphst_pkg = types.ModuleType("GraphST")
    graphst_pkg.GraphST = graphst_sub
    graphst_utils = types.ModuleType("GraphST.utils")
    graphst_utils.refine_label = lambda a, radius=50, key="domain": [
        f"m_{v}" for v in a.obs[key].astype(str).tolist()
    ]

    monkeypatch.setitem(sys.modules, "GraphST", graphst_pkg)
    monkeypatch.setitem(sys.modules, "GraphST.GraphST", graphst_sub)
    monkeypatch.setitem(sys.modules, "GraphST.utils", graphst_utils)

    monkeypatch.setattr(sd, "require", _required_dependency)
    monkeypatch.setattr(
        "chatspatial.utils.compute.gmm_clustering",
        lambda data, n_clusters, **_kwargs: np.arange(data.shape[0]) % n_clusters,
    )

    async def _fake_resolve_device(prefer_gpu: bool, ctx):
        del prefer_gpu, ctx
        return "cpu"

    monkeypatch.setattr(sd, "resolve_device_async", _fake_resolve_device)

    labels, _, stats = await sd._identify_domains_graphst(
        adata,
        SpatialDomainParameters(
            method="graphst",
            graphst_clustering_method="mclust",
            graphst_refinement=True,
            graphst_radius=66,
            n_domains=3,
            graphst_n_clusters=3,
        ),
        DummyCtx(adata),
    )

    assert len(labels) == adata.n_obs
    assert all(label.startswith("m_") for label in labels[:5])
    assert stats["refinement_radius"] == 66


@pytest.mark.asyncio
async def test_identify_domains_graphst_leiden_early_stopping_branch(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    import sys
    import types

    adata = minimal_spatial_adata.copy()

    torch_mod = types.ModuleType("torch")
    torch_mod.__version__ = "2.8.0"
    torch_mod.device = lambda x: x
    monkeypatch.setitem(sys.modules, "torch", torch_mod)

    class _FakeGraphST:
        def __init__(self, adata_graphst, device=None, random_seed=0):
            del device, random_seed
            self._adata = adata_graphst

        def train(self):
            rng = np.random.default_rng(13)
            self._adata.obsm["emb"] = rng.normal(size=(self._adata.n_obs, 24))
            return self._adata

    graphst_sub = types.ModuleType("GraphST.GraphST")
    graphst_sub.GraphST = _FakeGraphST
    graphst_pkg = types.ModuleType("GraphST")
    graphst_pkg.GraphST = graphst_sub
    monkeypatch.setitem(sys.modules, "GraphST", graphst_pkg)
    monkeypatch.setitem(sys.modules, "GraphST.GraphST", graphst_sub)

    monkeypatch.setattr(sd, "require", _required_dependency)
    monkeypatch.setattr(sd.sc.pp, "neighbors", lambda *_a, **_k: None)

    def _fake_leiden(a, resolution=1.0, random_state=0):
        del resolution, random_state
        a.obs["leiden"] = [str(i % 2) for i in range(a.n_obs)]

    monkeypatch.setattr(sd.sc.tl, "leiden", _fake_leiden)

    async def _fake_resolve_device(prefer_gpu: bool, ctx):
        del prefer_gpu, ctx
        return "cpu"

    monkeypatch.setattr(sd, "resolve_device_async", _fake_resolve_device)

    labels, _, stats = await sd._identify_domains_graphst(
        adata,
        SpatialDomainParameters(
            method="graphst",
            graphst_clustering_method="leiden",
            graphst_refinement=False,
            n_domains=9,  # Unreachable by fake leiden => triggers early-stop branch
            graphst_n_clusters=9,
        ),
        DummyCtx(adata),
    )

    assert len(labels) == adata.n_obs
    assert stats["clustering_method"] == "leiden"


@pytest.mark.asyncio
async def test_identify_domains_graphst_generic_error_is_wrapped(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    import sys
    import types

    adata = minimal_spatial_adata.copy()

    torch_mod = types.ModuleType("torch")
    torch_mod.__version__ = "2.8.0"
    torch_mod.device = lambda x: x
    monkeypatch.setitem(sys.modules, "torch", torch_mod)

    class _FakeGraphST:
        def __init__(self, adata_graphst, device=None, random_seed=0):
            del adata_graphst, device, random_seed

        def train(self):
            raise RuntimeError("train failed")

    graphst_sub = types.ModuleType("GraphST.GraphST")
    graphst_sub.GraphST = _FakeGraphST
    graphst_pkg = types.ModuleType("GraphST")
    graphst_pkg.GraphST = graphst_sub
    monkeypatch.setitem(sys.modules, "GraphST", graphst_pkg)
    monkeypatch.setitem(sys.modules, "GraphST.GraphST", graphst_sub)

    monkeypatch.setattr(sd, "require", _required_dependency)

    async def _fake_resolve_device(prefer_gpu: bool, ctx):
        del prefer_gpu, ctx
        return "cpu"

    monkeypatch.setattr(sd, "resolve_device_async", _fake_resolve_device)

    with pytest.raises(ProcessingError, match="GraphST execution failed"):
        await sd._identify_domains_graphst(
            adata,
            SpatialDomainParameters(method="graphst"),
            DummyCtx(adata),
        )


def _aestetik_adata(minimal_spatial_adata):
    """Return an AnnData carrying both AESTETIK representations and a lattice."""
    adata = minimal_spatial_adata.copy()
    n_obs = adata.n_obs
    adata.obsm["X_pca"] = np.tile(np.arange(4, dtype=float), (n_obs, 1))
    adata.obsm["X_pca_morphology"] = np.tile(np.arange(3, dtype=float), (n_obs, 1))
    adata.obs["array_row"] = np.arange(n_obs) % 6
    adata.obs["array_col"] = np.arange(n_obs) // 6
    return adata


def _install_fake_aestetik(monkeypatch: pytest.MonkeyPatch, estimator_cls) -> None:
    import sys
    import types

    module = types.ModuleType("aestetik")
    module.AESTETIK = estimator_cls
    monkeypatch.setitem(sys.modules, "aestetik", module)
    monkeypatch.setattr(sd, "require", _required_dependency)


def test_managed_aestetik_estimator_disables_lightning_artifacts(tmp_path):
    configured_loggers = []

    class _LoggerConnector:
        def configure_logger(self, logger):
            configured_loggers.append(logger)

    class _Trainer:
        def __init__(self):
            self._default_root_dir = "original"
            self._logger_connector = _LoggerConnector()

    class _BaseEstimator:
        def __init__(self, **kwargs):
            self.kwargs = kwargs

        def _build_trainer(self):
            return _Trainer(), ["callback"]

    estimator = sd._managed_aestetik_estimator(
        _BaseEstimator, str(tmp_path), n_cluster=3
    )
    trainer, callbacks = estimator._build_trainer()

    assert estimator.kwargs == {"n_cluster": 3}
    assert trainer._default_root_dir == str(tmp_path)
    assert configured_loggers == [False]
    assert callbacks == ["callback"]


@pytest.mark.asyncio
async def test_identify_domains_aestetik_success_path(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = _aestetik_adata(minimal_spatial_adata)
    recorded: dict = {}

    class _FakeAestetik:
        def __init__(self, **kwargs):
            recorded.update(kwargs)

        def fit(self, X):
            recorded["x_array"] = X.obs["x_array"].to_numpy()
            recorded["y_array"] = X.obs["y_array"].to_numpy()
            self.embedding_ = np.ones((X.n_obs, 5))
            self.labels_ = np.array(
                ["0"] * (X.n_obs // 2) + ["1"] * (X.n_obs - X.n_obs // 2)
            )
            return self

    _install_fake_aestetik(monkeypatch, _FakeAestetik)
    monkeypatch.setattr(sd, "run_sync_with_timeout", _run_timed_worker_inline)

    labels, emb_key, stats = await sd._identify_domains_aestetik(
        adata,
        SpatialDomainParameters(method="aestetik", n_domains=2),
        DummyCtx(adata),
    )

    assert len(labels) == adata.n_obs
    assert emb_key == "X_aestetik"
    assert adata.obsm["X_aestetik"].shape == (adata.n_obs, 5)
    assert stats["method"] == "aestetik"
    assert stats["n_clusters"] == 2
    assert stats["lattice_source"] == "array_row/array_col"

    # AESTETIK 0.3.x exposes custom input keys but its dataset still reads
    # clusters from these canonical aliases. ChatSpatial installs them only on
    # the request-local working copy and removes the transcriptomics alias here.
    assert recorded["used_obsm_transcriptomics"] == "X_pca_transcriptomics"
    assert recorded["used_obsm_morphology"] == "X_pca_morphology"
    assert recorded["used_obsm_combined"] != recorded["used_obsm_transcriptomics"]
    assert recorded["n_cluster"] == 2
    assert recorded["refine_cluster"] is False
    assert "X_pca_transcriptomics" not in adata.obsm
    np.testing.assert_array_equal(recorded["x_array"], adata.obs["array_row"])
    np.testing.assert_array_equal(recorded["y_array"], adata.obs["array_col"])


@pytest.mark.asyncio
async def test_identify_domains_aestetik_restores_canonical_input_keys(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = _aestetik_adata(minimal_spatial_adata)
    n_obs = adata.n_obs
    original_transcriptomics = np.full((n_obs, 2), 11.0)
    original_morphology = np.full((n_obs, 2), 13.0)
    custom_transcriptomics = np.full((n_obs, 3), 17.0)
    custom_morphology = np.full((n_obs, 4), 19.0)
    adata.obsm["X_pca_transcriptomics"] = original_transcriptomics.copy()
    adata.obsm["X_pca_morphology"] = original_morphology.copy()
    adata.obsm["custom_transcriptomics"] = custom_transcriptomics
    adata.obsm["custom_morphology"] = custom_morphology

    class _FakeAestetik:
        def __init__(self, **kwargs):
            assert kwargs["used_obsm_transcriptomics"] == "X_pca_transcriptomics"
            assert kwargs["used_obsm_morphology"] == "X_pca_morphology"

        def fit(self, X):
            np.testing.assert_array_equal(
                X.obsm["X_pca_transcriptomics"], custom_transcriptomics
            )
            np.testing.assert_array_equal(X.obsm["X_pca_morphology"], custom_morphology)
            self.embedding_ = np.ones((X.n_obs, 2))
            self.labels_ = np.zeros(X.n_obs, dtype=int)
            return self

    _install_fake_aestetik(monkeypatch, _FakeAestetik)

    await sd._identify_domains_aestetik(
        adata,
        SpatialDomainParameters(
            method="aestetik",
            aestetik_transcriptomics_key="custom_transcriptomics",
            aestetik_morphology_key="custom_morphology",
        ),
        DummyCtx(adata),
    )

    np.testing.assert_array_equal(
        adata.obsm["X_pca_transcriptomics"], original_transcriptomics
    )
    np.testing.assert_array_equal(adata.obsm["X_pca_morphology"], original_morphology)


@pytest.mark.asyncio
async def test_identify_domains_aestetik_uses_resolution_for_graph_clustering(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = _aestetik_adata(minimal_spatial_adata)
    recorded: dict = {}

    class _FakeAestetik:
        def __init__(self, **kwargs):
            recorded.update(kwargs)

        def fit(self, X):
            self.embedding_ = np.ones((X.n_obs, 2))
            self.labels_ = np.zeros(X.n_obs, dtype=int)
            return self

    _install_fake_aestetik(monkeypatch, _FakeAestetik)
    monkeypatch.setattr(sd, "run_sync_with_timeout", _run_timed_worker_inline)

    await sd._identify_domains_aestetik(
        adata,
        SpatialDomainParameters(
            method="aestetik", aestetik_clustering_method="leiden", resolution=0.8
        ),
        DummyCtx(adata),
    )

    assert recorded["n_cluster"] == 0.8


@pytest.mark.asyncio
async def test_identify_domains_aestetik_reuses_existing_x_array_columns(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = _aestetik_adata(minimal_spatial_adata)
    adata.obs["x_array"] = np.arange(adata.n_obs) % 4
    adata.obs["y_array"] = np.arange(adata.n_obs) // 4

    class _FakeAestetik:
        def __init__(self, **kwargs):
            del kwargs

        def fit(self, X):
            self.embedding_ = np.ones((X.n_obs, 2))
            self.labels_ = np.zeros(X.n_obs, dtype=int)
            return self

    _install_fake_aestetik(monkeypatch, _FakeAestetik)

    _labels, _emb_key, stats = await sd._identify_domains_aestetik(
        adata,
        SpatialDomainParameters(method="aestetik"),
        DummyCtx(adata),
    )

    assert stats["lattice_source"] == "x_array/y_array"
    np.testing.assert_array_equal(adata.obs["x_array"], np.arange(adata.n_obs) % 4)


@pytest.mark.asyncio
async def test_identify_domains_aestetik_requires_morphology_embedding(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = _aestetik_adata(minimal_spatial_adata)
    del adata.obsm["X_pca_morphology"]

    class _FakeAestetik:
        def __init__(self, **kwargs):
            raise AssertionError("estimator must not be constructed")

    _install_fake_aestetik(monkeypatch, _FakeAestetik)

    with pytest.raises(DataNotFoundError, match="morphology"):
        await sd._identify_domains_aestetik(
            adata,
            SpatialDomainParameters(method="aestetik"),
            DummyCtx(adata),
        )


@pytest.mark.asyncio
async def test_identify_domains_aestetik_rejects_non_finite_representation(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = _aestetik_adata(minimal_spatial_adata)
    adata.obsm["X_pca_morphology"][0, 0] = np.nan

    class _FakeAestetik:
        def __init__(self, **kwargs):
            raise AssertionError("estimator must not be constructed")

    _install_fake_aestetik(monkeypatch, _FakeAestetik)

    with pytest.raises(DataNotFoundError, match="NaN or infinite"):
        await sd._identify_domains_aestetik(
            adata,
            SpatialDomainParameters(method="aestetik"),
            DummyCtx(adata),
        )


@pytest.mark.asyncio
async def test_identify_domains_aestetik_rejects_non_numeric_representation(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = _aestetik_adata(minimal_spatial_adata)
    adata.obsm["X_pca_morphology"] = np.full((adata.n_obs, 2), "not-numeric")

    class _FakeAestetik:
        def __init__(self, **kwargs):
            raise AssertionError("estimator must not be constructed")

    _install_fake_aestetik(monkeypatch, _FakeAestetik)

    with pytest.raises(DataNotFoundError, match="not a numeric morphology"):
        await sd._identify_domains_aestetik(
            adata,
            SpatialDomainParameters(method="aestetik"),
            DummyCtx(adata),
        )


@pytest.mark.asyncio
async def test_identify_domains_aestetik_requires_lattice_coordinates(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = _aestetik_adata(minimal_spatial_adata)
    del adata.obs["array_row"]
    del adata.obs["array_col"]

    class _FakeAestetik:
        def __init__(self, **kwargs):
            raise AssertionError("estimator must not be constructed")

    _install_fake_aestetik(monkeypatch, _FakeAestetik)

    with pytest.raises(DataNotFoundError, match="lattice coordinates"):
        await sd._identify_domains_aestetik(
            adata,
            SpatialDomainParameters(method="aestetik"),
            DummyCtx(adata),
        )


@pytest.mark.asyncio
async def test_identify_domains_aestetik_rejects_non_integer_lattice(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = _aestetik_adata(minimal_spatial_adata)
    adata.obs["array_row"] = np.linspace(0.5, 5.5, adata.n_obs)

    class _FakeAestetik:
        def __init__(self, **kwargs):
            raise AssertionError("estimator must not be constructed")

    _install_fake_aestetik(monkeypatch, _FakeAestetik)

    with pytest.raises(DataNotFoundError, match="non-integer"):
        await sd._identify_domains_aestetik(
            adata,
            SpatialDomainParameters(method="aestetik"),
            DummyCtx(adata),
        )


@pytest.mark.asyncio
async def test_identify_domains_aestetik_rejects_label_length_mismatch(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = _aestetik_adata(minimal_spatial_adata)

    class _FakeAestetik:
        def __init__(self, **kwargs):
            del kwargs

        def fit(self, X):
            self.embedding_ = np.ones((X.n_obs, 2))
            self.labels_ = np.zeros(X.n_obs - 1, dtype=int)
            return self

    _install_fake_aestetik(monkeypatch, _FakeAestetik)

    with pytest.raises(ProcessingError, match="cluster labels"):
        await sd._identify_domains_aestetik(
            adata,
            SpatialDomainParameters(method="aestetik"),
            DummyCtx(adata),
        )


@pytest.mark.asyncio
async def test_identify_domains_aestetik_missing_estimator_is_reported(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    import sys
    import types

    adata = _aestetik_adata(minimal_spatial_adata)
    monkeypatch.setitem(sys.modules, "aestetik", types.ModuleType("aestetik"))
    monkeypatch.setattr(sd, "require", _required_dependency)

    with pytest.raises(DependencyError, match="fit/predict API"):
        await sd._identify_domains_aestetik(
            adata,
            SpatialDomainParameters(method="aestetik"),
            DummyCtx(adata),
        )


@pytest.mark.asyncio
async def test_identify_domains_aestetik_reports_python_314_incompatibility(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = _aestetik_adata(minimal_spatial_adata)
    monkeypatch.setattr(sd.sys, "version_info", (3, 14, 0))

    with pytest.raises(DependencyError, match="does not support Python 3.14"):
        await sd._identify_domains_aestetik(
            adata,
            SpatialDomainParameters(method="aestetik"),
            DummyCtx(adata),
        )


@pytest.mark.asyncio
async def test_identify_domains_aestetik_timeout_is_wrapped(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = _aestetik_adata(minimal_spatial_adata)

    class _FakeAestetik:
        def __init__(self, **kwargs):
            del kwargs

        def fit(self, X):
            del X
            return self

    _install_fake_aestetik(monkeypatch, _FakeAestetik)

    async def _raise_timeout(*_args, **_kwargs):
        raise TimeoutError

    monkeypatch.setattr(sd, "run_sync_with_timeout", _raise_timeout)

    with pytest.raises(ProcessingError, match="AESTETIK timeout"):
        await sd._identify_domains_aestetik(
            adata,
            SpatialDomainParameters(method="aestetik", timeout=1),
            DummyCtx(adata),
        )


class _WarnCtx:
    def __init__(self):
        self.warnings: list[str] = []

    async def warning(self, msg: str) -> None:
        self.warnings.append(msg)

    async def info(self, msg: str) -> None:
        pass


def _adata_with_values(values, with_raw: bool):
    import anndata as ad

    adata = ad.AnnData(np.asarray(values, dtype=np.float32))
    adata.var_names = [f"gene_{i}" for i in range(adata.n_vars)]
    if with_raw:
        adata.raw = adata.copy()
    return adata


@pytest.mark.asyncio
async def test_expression_source_warning_names_the_running_method():
    """Regression: this warning hardcoded SpaGCN on a path shared by all methods."""
    adata = _adata_with_values([[-2.0, 1.0], [0.5, 3.0]], with_raw=True)
    ctx = _WarnCtx()

    use_raw = await au.resolve_expression_source(adata, ctx, feature="leiden")

    assert use_raw is True
    assert len(ctx.warnings) == 1
    assert "leiden" in ctx.warnings[0]
    assert "SpaGCN" not in ctx.warnings[0]
    # Negative values are a normal Pearson-residual outcome, not evidence of
    # z-scoring, so the message must not assert a cause it cannot know.
    assert "z-scored" not in ctx.warnings[0]


@pytest.mark.asyncio
async def test_expression_source_reports_when_no_raw_is_available():
    adata = _adata_with_values([[-2.0, 1.0], [0.5, 3.0]], with_raw=False)
    ctx = _WarnCtx()

    use_raw = await au.resolve_expression_source(adata, ctx, feature="stagate")

    assert use_raw is False
    assert "no adata.raw" in ctx.warnings[0]
    assert "stagate" in ctx.warnings[0]


@pytest.mark.asyncio
async def test_expression_source_flags_unnormalized_counts():
    adata = _adata_with_values([[0.0, 5000.0], [1.0, 200.0]], with_raw=False)
    ctx = _WarnCtx()

    use_raw = await au.resolve_expression_source(adata, ctx, feature="graphst")

    assert use_raw is False
    assert "unnormalized counts" in ctx.warnings[0]
    assert "graphst" in ctx.warnings[0]


@pytest.mark.asyncio
async def test_expression_source_stays_silent_on_normalized_data():
    adata = _adata_with_values([[0.0, 2.5], [1.0, 3.0]], with_raw=True)
    ctx = _WarnCtx()

    assert await au.resolve_expression_source(adata, ctx, feature="leiden") is False
    assert ctx.warnings == []


@pytest.mark.asyncio
async def test_spagcn_preserves_a_sparse_matrix(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    """The maintained SpaGCN handles sparse input without a dense workaround."""
    adata = minimal_spatial_adata.copy()
    adata.X = sp.csr_matrix(adata.X)
    ctx = DummyCtx(adata)
    seen: dict[str, bool] = {}

    class _FakeSpg:
        @staticmethod
        def prefilter_genes(_adata, min_cells=3):
            del _adata, min_cells

        @staticmethod
        def prefilter_specialgenes(_adata):
            del _adata

    monkeypatch.setattr(sd, "require", lambda *_a, **_k: _FakeSpg)
    import sys
    import types

    def _capture(ad_arg, *_args, **_kwargs):
        seen["sparse"] = sp.issparse(ad_arg.X)
        return ["0"] * ad_arg.n_obs

    ez_mod = types.ModuleType("SpaGCN.ez_mode")
    ez_mod.detect_spatial_domains_ez_mode = _capture
    pkg = types.ModuleType("SpaGCN")
    pkg.ez_mode = ez_mod
    monkeypatch.setitem(sys.modules, "SpaGCN", pkg)
    monkeypatch.setitem(sys.modules, "SpaGCN.ez_mode", ez_mod)

    labels, _emb, _stats = await sd._identify_domains_spagcn(
        adata, SpatialDomainParameters(method="spagcn", n_domains=3), ctx
    )

    assert seen["sparse"] is True
    assert len(labels) == adata.n_obs


@pytest.mark.asyncio
async def test_resolution_driven_backend_says_n_domains_is_ignored(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    """banksy clusters by resolution and cannot hit an exact domain count."""
    adata = minimal_spatial_adata.copy()
    ctx = DummyCtx(adata)

    async def _fake_banksy(*_args, **_kwargs):
        return ["0"] * adata.n_obs, None, {"method": "banksy"}

    monkeypatch.setattr(sd, "_identify_domains_banksy", _fake_banksy)
    monkeypatch.setattr(sd, "store_analysis_metadata", lambda *_a, **_k: None)
    monkeypatch.setattr(sd, "export_analysis_result", lambda *_a, **_k: [])

    await sd.identify_spatial_domains(
        "d1",
        ctx,
        SpatialDomainParameters(method="banksy", n_domains=8, refine_domains=False),
    )

    ignored = [w for w in ctx.warnings if "n_domains=8 is ignored" in w]
    assert len(ignored) == 1
    assert "banksy_cluster_resolution" in ignored[0]


@pytest.mark.asyncio
async def test_no_ignored_parameter_warning_when_n_domains_is_untouched(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    """Defaults must not produce noise — only an explicit value is worth flagging."""
    adata = minimal_spatial_adata.copy()
    ctx = DummyCtx(adata)

    async def _fake_banksy(*_args, **_kwargs):
        return ["0"] * adata.n_obs, None, {"method": "banksy"}

    monkeypatch.setattr(sd, "_identify_domains_banksy", _fake_banksy)
    monkeypatch.setattr(sd, "store_analysis_metadata", lambda *_a, **_k: None)
    monkeypatch.setattr(sd, "export_analysis_result", lambda *_a, **_k: [])

    await sd.identify_spatial_domains(
        "d1", ctx, SpatialDomainParameters(method="banksy", refine_domains=False)
    )

    assert not [w for w in ctx.warnings if "is ignored" in w]


def _loop_refine_reference(coords: np.ndarray, labels: np.ndarray, threshold: float):
    """The per-spot loop _refine_spatial_domains replaced, kept as the oracle."""
    from collections import Counter

    from sklearn.neighbors import NearestNeighbors

    k = min(10, len(labels) - 1)
    _, indices = NearestNeighbors(n_neighbors=k + 1).fit(coords).kneighbors(coords)
    refined = []
    for i, neighbors in enumerate(indices):
        neighbor_labels = labels[neighbors[neighbors != i][:k]]
        if np.sum(neighbor_labels != labels[i]) / len(neighbor_labels) >= threshold:
            refined.append(Counter(neighbor_labels).most_common(1)[0][0])
        else:
            refined.append(labels[i])
    return refined


@pytest.mark.parametrize("threshold", [0.0, 0.3, 0.5, 1.0])
@pytest.mark.parametrize("layout", ["lattice", "duplicates", "tiny"])
def test_refinement_matches_the_per_spot_majority_rule(layout: str, threshold: float):
    """Same labels as the per-spot loop, including majority ties and duplicates.

    A hexagonal lattice ties neighbour distances, two-label noise ties the
    majority, and repeated coordinates can push a spot out of its own
    neighbour row.
    """
    import anndata as ad
    import pandas as pd

    rng = np.random.default_rng(5)
    if layout == "lattice":
        grid = np.array(
            [(c, r) for r in range(20) for c in range(40) if (r + c) % 2 == 0],
            dtype=float,
        )
        coords = np.column_stack([grid[:, 0] * 69.0, grid[:, 1] * 119.5])
    elif layout == "duplicates":
        coords = np.repeat(rng.uniform(0, 100, size=(60, 2)), 4, axis=0)
    else:
        coords = rng.uniform(0, 10, size=(3, 2))
    labels = rng.integers(0, 2, size=len(coords)).astype(str)

    adata = ad.AnnData(np.zeros((len(coords), 1), dtype=np.float32))
    adata.obsm["spatial"] = coords
    adata.obs["domain"] = pd.Categorical(labels)

    refined = _refine_spatial_domains(adata, "domain", threshold=threshold)

    expected = _loop_refine_reference(coords, labels.astype(object), threshold)
    assert refined.tolist() == expected
    assert list(refined.index) == list(adata.obs_names)


@pytest.mark.parametrize("use_mask", [True, False])
@pytest.mark.parametrize("sparse_x", [True, False])
def test_expression_copy_matches_anndata_copy_without_raw_or_layers(
    minimal_spatial_adata, use_mask: bool, sparse_x: bool
):
    """The adata.X workspace keeps what backends read and drops raw and layers.

    AnnData.copy duplicated adata.raw (all genes) and every layer, which no
    backend handed adata.X reads.
    """
    import anndata as ad

    adata = minimal_spatial_adata.copy()
    if sparse_x:
        adata.X = sp.csr_matrix(adata.X)
    adata.layers["counts"] = adata.X.copy()
    adata.raw = ad.AnnData(adata.X.copy(), var=adata.var.copy())
    adata.var["highly_variable"] = np.arange(adata.n_vars) % 3 == 0
    adata.obsm["X_pca"] = np.ones((adata.n_obs, 4))
    adata.obsp["connectivities"] = sp.identity(adata.n_obs, format="csr")
    adata.varm["PCs"] = np.ones((adata.n_vars, 4))
    mask = adata.var["highly_variable"] if use_mask else None

    workspace = sd._expression_copy(adata, mask)
    reference = adata[:, mask].copy() if use_mask else adata.copy()

    assert (
        workspace.raw is None
        and {k for k in workspace.layers if k is not None} == set()
    )
    X, X_ref = workspace.X, reference.X
    if sparse_x:
        assert sp.issparse(X) and (X != X_ref).nnz == 0
    else:
        np.testing.assert_array_equal(X, X_ref)
    assert workspace.obs.equals(reference.obs)
    assert workspace.var.equals(reference.var)
    for key in reference.obsm:
        np.testing.assert_array_equal(workspace.obsm[key], reference.obsm[key])
    assert set(workspace.obsp) == set(reference.obsp)
    np.testing.assert_array_equal(workspace.varm["PCs"], reference.varm["PCs"])
    assert workspace.uns.keys() == reference.uns.keys()

    # Independent of the source: editing the workspace leaves adata untouched.
    workspace.obsm["X_pca"][:] = 0
    workspace.uns["spatial"]["library_id"]["scalefactors"]["x"] = 1
    assert adata.obsm["X_pca"].min() == 1
    assert "x" not in adata.uns["spatial"]["library_id"]["scalefactors"]


@pytest.mark.asyncio
async def test_domain_result_shares_the_source_expression(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    """Publishing domain labels must not deep-copy X, layers and raw."""
    import anndata as ad

    monkeypatch.setattr(sd, "export_analysis_result", lambda *_a, **_k: [])

    async def _backend(adata_subset, _params, _ctx):
        adata_subset.obsm["X_fake"] = np.ones((adata_subset.n_obs, 2))
        return ["0"] * adata_subset.n_obs, "X_fake", {}

    monkeypatch.setattr(sd, "_identify_domains_clustering", _backend)
    adata = minimal_spatial_adata.copy()
    adata.layers["counts"] = adata.X.copy()
    adata.raw = ad.AnnData(adata.X.copy(), var=adata.var.copy())
    ctx = DummyCtx(adata)

    out = await sd.identify_spatial_domains(
        "d1", ctx, SpatialDomainParameters(method="leiden")
    )

    published = ctx.adata
    assert published is not adata
    assert np.shares_memory(published.X, adata.X)
    assert np.shares_memory(published.layers["counts"], adata.layers["counts"])
    assert np.shares_memory(published.raw.X, adata.raw.X)
    assert out.domain_key in published.obs and out.domain_key not in adata.obs
    assert "X_fake" in published.obsm and "X_fake" not in adata.obsm
    assert not any(key.endswith("_metadata") for key in adata.uns)


def test_annotation_candidate_isolates_containers_and_shares_matrices():
    import anndata as ad

    rng = np.random.default_rng(0)
    adata = ad.AnnData(sp.random(30, 12, density=0.3, format="csr", random_state=0))
    adata.layers["counts"] = adata.X.copy()
    adata.raw = ad.AnnData(sp.random(30, 20, density=0.3, format="csr"))
    adata.obsm["X_pca"] = rng.normal(size=(30, 3))
    adata.obsp["g"] = sp.identity(30, format="csr")
    adata.uns["nested"] = {"a": {"b": 1}}

    candidate = au.annotation_candidate(adata)
    candidate.obs["label"] = "x"
    candidate.var["flag"] = True
    candidate.obsm["X_new"] = np.zeros((30, 1))
    del candidate.obsm["X_pca"]
    candidate.obsp["h"] = sp.identity(30, format="csr")
    candidate.uns["nested"]["a"]["b"] = 2
    candidate.raw.var["flag"] = True

    assert "label" not in adata.obs and "flag" not in adata.var
    assert set(adata.obsm) == {"X_pca"} and set(adata.obsp) == {"g"}
    assert adata.uns["nested"]["a"]["b"] == 1
    assert "flag" not in adata.raw.var
    assert np.shares_memory(candidate.X.data, adata.X.data)
    assert np.shares_memory(candidate.raw.X.data, adata.raw.X.data)
    assert candidate.raw.shape == adata.raw.shape


@pytest.mark.asyncio
async def test_duplicate_gene_names_get_a_clear_error_for_log_input_backends():
    """STAGATE/BANKSY rebuild log expression from counts matched by gene name.

    With duplicate names that match is ambiguous; it used to fail inside pandas
    with "Reindexing only valid with uniquely valued Index objects".
    """
    import anndata as ad

    rng = np.random.default_rng(0)
    adata = ad.AnnData(
        sp.csr_matrix(rng.poisson(1.0, size=(40, 12)).astype(np.float32))
    )
    adata.var_names = [f"g{i % 10}" for i in range(12)]
    adata.obsm["spatial"] = rng.uniform(0, 100, size=(40, 2))
    adata.raw = adata.copy()
    adata.X = adata.X.toarray() - 0.5  # residual-like, negative values

    with pytest.raises(DataError, match="gene names are not unique"):
        await sd.identify_spatial_domains(
            "d1", DummyCtx(adata), SpatialDomainParameters(method="banksy")
        )


def _realistic_domain_input():
    """Visium-like lattice with counts in raw/layers, residual X and a graph."""
    import anndata as ad
    import scanpy as sc

    rng = np.random.default_rng(11)
    grid = np.array(
        [(c, r) for r in range(20) for c in range(60) if (r + c) % 2 == 0],
        dtype=float,
    )
    coords = np.column_stack([grid[:, 0] * 69.0, grid[:, 1] * 119.5])
    zone = (coords[:, 0] // 900).astype(int) % 4
    rates = 0.3 + 2.0 * (rng.random((4, 200)) < 0.15)
    counts = sp.csr_matrix(rng.poisson(rates[zone]).astype(np.float32))
    adata = ad.AnnData(counts)
    adata.var_names = [f"g{i}" for i in range(200)]
    adata.obs_names = [f"s{i}" for i in range(adata.n_obs)]
    adata.obsm["spatial"] = coords
    adata.layers["counts"] = counts.copy()
    adata.raw = adata.copy()
    sc.experimental.pp.normalize_pearson_residuals(adata)
    adata.var["highly_variable"] = np.arange(200) < 100
    sc.pp.pca(adata, n_comps=20, random_state=0)
    sc.pp.neighbors(adata, n_neighbors=15, random_state=0)
    return adata


def _array_snapshot(adata):
    def dense(m):
        return m.toarray() if sp.issparse(m) else np.array(m)

    arrays = {"X": adata.X, "counts": adata.layers["counts"], "raw": adata.raw.X}
    arrays.update({f"obsm:{k}": v for k, v in adata.obsm.items()})
    arrays.update({f"obsp:{k}": v for k, v in adata.obsp.items()})
    return arrays, {key: dense(value) for key, value in arrays.items()}


def _assert_arrays_unchanged(adata, snapshot):
    _, values = _array_snapshot(adata)
    assert values.keys() == snapshot.keys()
    for key, value in values.items():
        np.testing.assert_array_equal(value, snapshot[key], err_msg=key)


@pytest.mark.asyncio
@pytest.mark.parametrize("fail_midway", [False, True])
async def test_domain_publication_never_writes_into_the_source_arrays(
    monkeypatch: pytest.MonkeyPatch, fail_midway: bool
):
    """X, layers, raw, obsm and obsp of the source keep their values.

    The published candidate shares these arrays, so any in-place write on the
    way to publication would leak into the managed dataset. Checked after a
    real leiden run with refinement and after a run that fails at export,
    once metadata and refined labels were already written to the candidate.
    """
    adata = _realistic_domain_input()
    obs_before, uns_before = adata.obs.copy(), set(adata.uns)
    _, snapshot = _array_snapshot(adata)
    ctx = DummyCtx(adata)

    def _export(*_args, **_kwargs):
        if fail_midway:
            raise RuntimeError("export failed")
        return []

    monkeypatch.setattr(sd, "export_analysis_result", _export)
    params = SpatialDomainParameters(method="leiden", refine_domains=True)
    if fail_midway:
        with pytest.raises(ProcessingError, match="export failed"):
            await sd.identify_spatial_domains("d1", ctx, params)
        assert ctx.set_calls == 0
    else:
        out = await sd.identify_spatial_domains("d1", ctx, params)
        assert ctx.adata is not adata
        assert np.shares_memory(ctx.adata.X, adata.X)
        assert out.refined_domain_key in ctx.adata.obs

    _assert_arrays_unchanged(adata, snapshot)
    assert adata.obs.equals(obs_before) and set(adata.uns) == uns_before


@pytest.mark.asyncio
async def test_domain_result_equals_the_deep_copy_result(
    monkeypatch: pytest.MonkeyPatch,
):
    monkeypatch.setattr(sd, "export_analysis_result", lambda *_a, **_k: [])
    params = SpatialDomainParameters(method="leiden", refine_domains=True)
    source = _realistic_domain_input()

    shared_ctx = DummyCtx(source)
    shared = await sd.identify_spatial_domains("d1", shared_ctx, params)
    monkeypatch.setattr(sd, "annotation_candidate", lambda a: a.copy())
    copied_ctx = DummyCtx(source)
    copied = await sd.identify_spatial_domains("d1", copied_ctx, params)

    assert shared == copied
    a, b = shared_ctx.adata, copied_ctx.adata
    assert a.obs.equals(b.obs)
    assert set(a.obsm) == set(b.obsm)
    for key in a.obsm:
        np.testing.assert_array_equal(a.obsm[key], b.obsm[key])
    assert set(a.uns) == set(b.uns)


@pytest.mark.asyncio
async def test_spagcn_input_copies_the_raw_counts_once():
    """SpaGCN normalizes in place, so it needs its own counts, but one copy.

    get_raw_data_source copied raw.X and the workspace copied it again.
    """
    import tracemalloc

    import anndata as ad

    rng = np.random.default_rng(0)
    counts = sp.csr_matrix(rng.poisson(1.0, size=(2000, 300)).astype(np.float32))
    adata = ad.AnnData(counts.copy())
    adata.obsm["spatial"] = rng.uniform(0, 100, size=(2000, 2))
    adata.raw = adata.copy()
    adata.X = np.log1p(adata.X)
    raw_bytes = counts.data.nbytes + counts.indices.nbytes + counts.indptr.nbytes

    tracemalloc.start()
    try:
        workspace, label = await sd._prepare_domain_input(
            adata, "spagcn", None, DummyCtx(adata)
        )
        _, peak = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()

    assert label.startswith("counts (raw")
    assert not np.shares_memory(workspace.X.data, adata.raw.X.data)
    assert (workspace.X != adata.raw.X).nnz == 0
    # One raw-sized copy for the workspace plus the integer-counts check's
    # temporaries (about one more); two copies peaked at 3x raw.
    assert peak < 2.5 * raw_bytes
