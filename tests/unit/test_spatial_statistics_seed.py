"""Permutation nulls in spatial statistics are seeded, and the seed is recorded.

squidpy's spatial_autocorr and ripley and esda's local statistics draw their
null distributions at random. Unseeded, a replay of a recorded call gives
different permutation p-values. These tests run the real libraries on a small
dataset, twice with different global RNG states, and compare the outputs.
"""

from __future__ import annotations

import asyncio

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import squidpy as sq

from chatspatial.models.data import SpatialStatisticsParameters
from chatspatial.tools import spatial_statistics as ss

pytestmark = pytest.mark.unit


class _Ctx:
    def __init__(self, adata):
        self.adata = adata

    async def get_adata(self, _data_id):
        return self.adata

    async def set_adata(self, _data_id, adata):
        self.adata = adata

    async def info(self, _msg):
        return None

    async def warning(self, _msg):
        return None


def _adata() -> ad.AnnData:
    rng = np.random.default_rng(3)
    side = 12
    xs, ys = np.meshgrid(np.arange(side), np.arange(side))
    coords = np.column_stack([xs.ravel(), ys.ravel()]).astype(float)
    n = coords.shape[0]
    gradient = coords[:, 0] / side
    X = np.column_stack(
        [
            rng.poisson(1 + 6 * gradient),
            rng.poisson(3, n),
            rng.poisson(1 + 6 * (1 - gradient)),
        ]
        + [rng.poisson(2, n) for _ in range(5)]
    ).astype(np.float32)
    adata = ad.AnnData(np.log1p(X))
    adata.var_names = [f"G{i}" for i in range(X.shape[1])]
    adata.obs_names = [f"s{i}" for i in range(n)]
    adata.obsm["spatial"] = coords
    adata.obs["cluster"] = pd.Categorical(np.where(gradient < 0.5, "a", "b"))
    adata.obs["tri"] = pd.Categorical(
        np.array(["a", "b", "c"])[(coords[:, 1] // 4).astype(int) % 3]
    )
    return adata


def _run(adata: ad.AnnData, global_seed: int, **kwargs):
    np.random.seed(global_seed)  # a different global state before each run
    ctx = _Ctx(adata.copy())
    result = asyncio.run(
        ss.analyze_spatial_statistics("d", ctx, SpatialStatisticsParameters(**kwargs))
    )
    return ctx.adata, result


@pytest.fixture(autouse=True)
def _no_export(monkeypatch: pytest.MonkeyPatch):
    monkeypatch.setattr(ss, "export_analysis_result", lambda *_a, **_k: [])


GENES = ["G0", "G1", "G2"]


@pytest.mark.parametrize(
    "analysis, key, statistic",
    [("moran", "moranI", "I"), ("geary", "gearyC", "C")],
)
def test_global_autocorrelation_permutations_replay(analysis, key, statistic):
    adata = _adata()
    first, result = _run(
        adata, 1, analysis_type=analysis, genes=GENES, moran_n_perms=50, n_jobs=1
    )
    second, _ = _run(
        adata, 2, analysis_type=analysis, genes=GENES, moran_n_perms=50, n_jobs=1
    )

    table_1, table_2 = first.uns[key], second.uns[key]
    perm_columns = [c for c in table_1.columns if "sim" in c]
    assert perm_columns  # pval_sim, var_sim, ...
    pd.testing.assert_frame_equal(table_1, table_2)

    # The statistic itself does not depend on the seed: it equals squidpy's
    # value computed without permutations on the same graph.
    reference = first.copy()
    sq.gr.spatial_autocorr(
        reference, mode=analysis, genes=GENES, n_perms=None, show_progress_bar=False
    )
    np.testing.assert_array_equal(
        table_1.loc[GENES, statistic].to_numpy(),
        reference.uns[key].loc[GENES, statistic].to_numpy(),
    )

    assert result.random_seed == ss.PERMUTATION_SEED
    assert result.model_dump()["random_seed"] == ss.PERMUTATION_SEED
    metadata = first.uns[f"spatial_stats_{analysis}_metadata"]
    assert metadata["parameters"]["random_seed"] == ss.PERMUTATION_SEED


def _obs_columns(adata: ad.AnnData, prefix_or_suffix: str) -> pd.DataFrame:
    return adata.obs[[c for c in adata.obs.columns if prefix_or_suffix in c]]


@pytest.mark.parametrize(
    "kwargs, marker",
    [
        (
            {
                "analysis_type": "local_moran",
                "genes": GENES,
                "local_moran_permutations": 49,
            },
            "local_moran",
        ),
        ({"analysis_type": "getis_ord", "genes": GENES}, "getis"),
        ({"analysis_type": "local_join_count", "cluster_key": "tri"}, "ljc_"),
    ],
)
def test_local_statistic_permutations_replay(kwargs, marker):
    pytest.importorskip("esda")
    pytest.importorskip("libpysal")
    adata = _adata()
    first, result = _run(adata, 1, **kwargs)
    second, _ = _run(adata, 2, **kwargs)

    columns_1 = _obs_columns(first, marker)
    assert not columns_1.empty
    pd.testing.assert_frame_equal(columns_1, _obs_columns(second, marker))
    assert result.random_seed == ss.PERMUTATION_SEED
    metadata = first.uns[f"spatial_stats_{kwargs['analysis_type']}_metadata"]
    assert metadata["parameters"]["random_seed"] == ss.PERMUTATION_SEED


def test_join_count_and_ripley_replay_and_leave_numpy_global_state():
    pytest.importorskip("esda")
    pytest.importorskip("libpysal")
    adata = _adata()
    np.random.seed(5)
    before = np.random.get_state()[1].copy()
    _, jc_1 = _run(adata, 5, analysis_type="join_count", cluster_key="cluster")
    _, jc_2 = _run(adata, 6, analysis_type="join_count", cluster_key="cluster")
    assert jc_1.statistics["p_value"] == jc_2.statistics["p_value"]
    assert jc_1.random_seed == ss.PERMUTATION_SEED

    np.random.seed(5)
    ss._analyze_join_count(
        adata.copy(),
        SpatialStatisticsParameters(analysis_type="join_count", cluster_key="cluster"),
        _Ctx(adata),
    )
    np.testing.assert_array_equal(np.random.get_state()[1], before)

    first, ripley = _run(adata, 1, analysis_type="ripley", cluster_key="cluster")
    second, _ = _run(adata, 2, analysis_type="ripley", cluster_key="cluster")
    sims_1 = first.uns["cluster_ripley_L"]["sims_stat"]
    sims_2 = second.uns["cluster_ripley_L"]["sims_stat"]
    pd.testing.assert_frame_equal(sims_1, sims_2)
    assert ripley.random_seed == ss.PERMUTATION_SEED


def test_analyses_without_a_random_null_report_no_seed():
    adata = _adata()
    _, result = _run(adata, 1, analysis_type="centrality", cluster_key="cluster")
    assert result.random_seed is None
    assert "random_seed" not in result.model_dump()
