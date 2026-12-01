"""Tools that publish without copying the expression give the same results.

differential expression and condition comparison publish an
annotation_candidate (shared matrices, own obs/var/uns) instead of a full
copy, and the read-only callers of get_raw_data_source no longer copy raw.X.
Each test runs a tool twice, once as it is and once with the old copies
forced back, and checks that the published results agree and that the
managed dataset is left unchanged.
"""

from __future__ import annotations

import asyncio
import warnings

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from chatspatial.models.data import (
    CellCommunicationParameters,
    ConditionComparisonParameters,
    DifferentialExpressionParameters,
    EnrichmentParameters,
    SpatialVariableGenesParameters,
)
from chatspatial.tools import cell_communication as ccc
from chatspatial.tools import condition_comparison as cc
from chatspatial.tools import differential as de
from chatspatial.tools import enrichment as enr
from chatspatial.tools import spatial_genes as sg
from chatspatial.utils import adata_utils

pytestmark = pytest.mark.unit


class _Ctx:
    def __init__(self, adata):
        self.adata = adata

    async def get_adata(self, _id):
        return self.adata

    async def set_adata(self, _id, adata):
        self.adata = adata

    def __getattr__(self, _name):
        async def _noop(*_args, **_kwargs):
            return None

        return _noop


def _dataset(seed: int = 0) -> ad.AnnData:
    rng = np.random.default_rng(seed)
    n_obs, n_genes = 96, 60
    rate = np.full((n_obs, n_genes), 2.0)
    group = np.array(["A", "B", "C"])[np.arange(n_obs) % 3]
    rate[group == "A", :8] *= 4
    counts = sp.csr_matrix(rng.poisson(rate).astype(np.float32))
    adata = ad.AnnData(counts.copy())
    adata.var_names = [f"G{i}" for i in range(n_genes)]
    adata.obs_names = [f"c{i}" for i in range(n_obs)]
    adata.obs["group"] = pd.Categorical(group)
    adata.obs["sample"] = [f"s{i % 8}" for i in range(n_obs)]
    adata.obs["condition"] = np.where(np.arange(n_obs) % 8 < 4, "ctrl", "trt")
    adata.obsm["spatial"] = rng.uniform(0, 20, (n_obs, 2))
    adata.raw = adata.copy()
    adata.layers["counts"] = counts.copy()
    # Downstream tools see log-normalized X.
    x = counts.multiply(1e4 / counts.sum(axis=1)).tocsr()
    x.data = np.log1p(x.data)
    adata.X = x.astype(np.float32)
    return adata


def _snapshot(adata: ad.AnnData) -> dict:
    return {
        "X": adata.X.copy(),
        "raw": adata.raw.X.copy(),
        "counts": adata.layers["counts"].copy(),
        "obs": adata.obs.copy(),
        "var": adata.var.copy(),
        "uns": set(adata.uns),
    }


def _assert_unchanged(adata: ad.AnnData, before: dict) -> None:
    assert (adata.X != before["X"]).nnz == 0
    assert (adata.raw.X != before["raw"]).nnz == 0
    assert (adata.layers["counts"] != before["counts"]).nnz == 0
    pd.testing.assert_frame_equal(adata.obs, before["obs"])
    pd.testing.assert_frame_equal(adata.var, before["var"])
    assert set(adata.uns) == before["uns"]


def _force_old_copies(monkeypatch) -> None:
    """Restore the full publication copy and the copy of raw.X."""
    original = adata_utils.get_raw_data_source

    def _copying(*args, **kwargs):
        kwargs["copy_raw"] = True
        return original(*args, **kwargs)

    for module in (de, cc, enr, sg, ccc):
        if hasattr(module, "get_raw_data_source"):
            monkeypatch.setattr(module, "get_raw_data_source", _copying)
        if hasattr(module, "annotation_candidate"):
            monkeypatch.setattr(module, "annotation_candidate", lambda a: a.copy())


def _run(coro_factory, monkeypatch, *, old: bool):
    adata = _dataset()
    before = _snapshot(adata)
    with monkeypatch.context() as patch:
        if old:
            _force_old_copies(patch)
        ctx = _Ctx(adata)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            result = asyncio.run(coro_factory(ctx))
    _assert_unchanged(adata, before)
    return ctx.adata, result


def _same_uns_entry(new, old) -> None:
    if isinstance(new, pd.DataFrame):
        pd.testing.assert_frame_equal(new, old)
    elif isinstance(new, np.ndarray) and new.dtype.names:
        for name in new.dtype.names:
            np.testing.assert_array_equal(new[name], old[name])
    elif isinstance(new, dict):
        assert set(new) == set(old)
        for key in new:
            _same_uns_entry(new[key], old[key])
    elif isinstance(new, np.ndarray):
        np.testing.assert_array_equal(new, old)
    else:
        assert new == old


@pytest.mark.parametrize(
    "kwargs",
    [
        {"group_key": "group"},
        {"group_key": "group", "group1": "A", "group2": "B"},
        {"group_key": "group", "group1": "A"},
    ],
)
def test_find_markers_publishes_the_same_results(monkeypatch, kwargs):
    monkeypatch.setattr(de, "export_analysis_result", lambda *_a, **_k: [])
    params = DifferentialExpressionParameters(**kwargs)

    def run(ctx):
        return de.differential_expression("d", ctx, params)

    new_adata, new = _run(run, monkeypatch, old=False)
    old_adata, old = _run(run, monkeypatch, old=True)

    assert new.model_dump() == old.model_dump()
    for key in old_adata.uns:
        if key.startswith("rank_genes_groups"):
            _same_uns_entry(new_adata.uns[key], old_adata.uns[key])
    assert new_adata.X is not None and new_adata.n_vars == old_adata.n_vars


def test_pydeseq2_markers_publish_the_same_results(monkeypatch):
    pytest.importorskip("pydeseq2")
    monkeypatch.setattr(de, "export_analysis_result", lambda *_a, **_k: [])
    params = DifferentialExpressionParameters(
        group_key="group",
        group1="A",
        group2="B",
        method="pydeseq2",
        sample_key="sample",
    )

    def run(ctx):
        return de.differential_expression("d", ctx, params)

    new_adata, new = _run(run, monkeypatch, old=False)
    old_adata, old = _run(run, monkeypatch, old=True)

    assert new.model_dump() == old.model_dump()
    pd.testing.assert_frame_equal(
        new_adata.uns["pydeseq2_results_A_vs_B"],
        old_adata.uns["pydeseq2_results_A_vs_B"],
    )


@pytest.mark.parametrize("cell_type_key", [None, "group"])
def test_compare_conditions_publishes_the_same_results(monkeypatch, cell_type_key):
    pytest.importorskip("pydeseq2")
    monkeypatch.setattr(cc, "export_analysis_result", lambda *_a, **_k: [])
    params = ConditionComparisonParameters(
        condition_key="condition",
        condition1="trt",
        condition2="ctrl",
        sample_key="sample",
        cell_type_key=cell_type_key,
        min_cells_per_sample=3,
    )

    def run(ctx):
        return cc.compare_conditions("d", ctx, params)

    new_adata, new = _run(run, monkeypatch, old=False)
    old_adata, old = _run(run, monkeypatch, old=True)

    assert new.model_dump() == old.model_dump()
    key = "condition_comparison_trt_vs_ctrl_de_results"
    pd.testing.assert_frame_equal(new_adata.uns[key], old_adata.uns[key])


@pytest.mark.parametrize("method", ["pathway_ora", "pathway_gsea"])
def test_enrichment_publishes_the_same_results(monkeypatch, method):
    if method == "pathway_gsea":
        pytest.importorskip("gseapy")
    gene_sets = {
        "UP": [f"G{i}" for i in range(10)],
        "OTHER": [f"G{i}" for i in range(20, 35)],
    }

    def run(ctx):
        adata = ctx.adata
        # ORA reads the markers of a previous find_markers run.
        names = np.zeros(10, dtype=[("A", "U8")])
        names["A"] = [f"G{i}" for i in range(10)]
        pvals = np.zeros(10, dtype=[("A", "f8")])
        adata.uns["rank_genes_groups"] = {"names": names, "pvals_adj": pvals}
        params = EnrichmentParameters(
            species="human",
            method=method,
            gene_sets=gene_sets,
            min_genes=5,
            n_permutations=50,
        )
        return enr.analyze_enrichment("d", ctx, params)

    monkeypatch.setattr(enr, "export_analysis_result", lambda *_a, **_k: [])
    new_adata, new = _run_without_uns_check(run, monkeypatch, old=False)
    old_adata, old = _run_without_uns_check(run, monkeypatch, old=True)

    assert new.model_dump() == old.model_dump()
    key = "ora_results" if method == "pathway_ora" else "gsea_results"
    pd.testing.assert_frame_equal(new_adata.uns[key], old_adata.uns[key])


def _run_without_uns_check(coro_factory, monkeypatch, *, old: bool):
    adata = _dataset()
    before = _snapshot(adata)
    with monkeypatch.context() as patch:
        if old:
            _force_old_copies(patch)
        ctx = _Ctx(adata)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            result = asyncio.run(coro_factory(ctx))
    before["uns"] = set(adata.uns)  # the test added rank_genes_groups
    _assert_unchanged(adata, before)
    return ctx.adata, result


def test_cellphonedb_validation_reads_raw_without_copying(monkeypatch):
    adata = _dataset()
    params = CellCommunicationParameters(
        method="cellphonedb", species="human", cell_type_key="group"
    )
    seen = {}
    original = ccc.get_raw_data_source

    def _spy(*args, **kwargs):
        result = original(*args, **kwargs)
        seen["shares_raw"] = result.X is adata.raw.X
        return result

    monkeypatch.setattr(ccc, "get_raw_data_source", _spy)
    asyncio.run(ccc._validate_ccc_params(adata, params, _Ctx(adata)))
    assert seen["shares_raw"]


def test_spatialde_publishes_the_same_results(monkeypatch):
    pytest.importorskip("SpatialDE")
    monkeypatch.setattr(
        "chatspatial.utils.results_export.export_analysis_result",
        lambda *_a, **_k: [],
    )
    params = SpatialVariableGenesParameters(method="spatialde", test_only_hvg=False)

    def run(ctx):
        return sg.identify_spatial_genes("d", ctx, params)

    new_adata, new = _run(run, monkeypatch, old=False)
    old_adata, old = _run(run, monkeypatch, old=True)

    assert new.model_dump() == old.model_dump()
    for column in ("spatialde_pval", "spatialde_qval", "spatialde_l"):
        pd.testing.assert_series_equal(new_adata.var[column], old_adata.var[column])


def test_annotation_candidate_shares_matrices_and_owns_containers():
    adata = _dataset()
    before = _snapshot(adata)
    candidate = adata_utils.annotation_candidate(adata)

    assert candidate.X is adata.X
    assert candidate.raw.X is adata.raw.X
    candidate.obs["new"] = 1
    candidate.var["new"] = 1
    candidate.uns["new"] = {"a": 1}
    candidate.obsm["new"] = np.zeros((adata.n_obs, 2))
    candidate.layers["new"] = adata.X
    _assert_unchanged(adata, before)
    assert "new" not in adata.obsm and "new" not in adata.layers
