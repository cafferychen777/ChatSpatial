"""Audit fixes in spatial statistics.

Each statistical fix is checked against a reference implementation (esda,
squidpy) on synthetic data.
"""

from __future__ import annotations

import warnings

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from chatspatial.models.data import SpatialStatisticsParameters
from chatspatial.tools import spatial_statistics as ss

pytestmark = pytest.mark.unit


class _Ctx:
    def __init__(self):
        self.warnings: list[str] = []

    async def info(self, _msg):
        return None

    async def warning(self, msg):
        self.warnings.append(msg)


def _grid(side: int = 10) -> np.ndarray:
    xs, ys = np.meshgrid(np.arange(side), np.arange(side))
    return np.column_stack([xs.ravel(), ys.ravel()]).astype(float)


# ---------------------------------------------------------------------------
# Join Count: the indicator must be the 0/1 code of the observed categories
# ---------------------------------------------------------------------------


def _esda_join_counts(labels: np.ndarray, coords: np.ndarray, k: int):
    from esda.join_counts import Join_Counts
    from libpysal.weights import KNN

    w = KNN.from_array(coords, k=k)
    with ss._seeded_numpy_global_rng(ss._ANALYSIS_SEEDS["join_count"]):
        return Join_Counts(labels, w)


def test_join_count_ignores_unused_categories():
    coords = _grid()
    labels = np.where(coords[:, 0] < 5, "a", "c")
    adata = ad.AnnData(np.zeros((len(coords), 1), dtype=np.float32))
    adata.obsm["spatial"] = coords
    # "b" is declared but no spot carries it, as after subsetting a dataset.
    adata.obs["cl"] = pd.Categorical(labels, categories=["a", "b", "c"])
    params = SpatialStatisticsParameters(
        analysis_type="join_count", cluster_key="cl", n_neighbors=4
    )

    result = ss._analyze_join_count(adata, params, _Ctx())

    reference = _esda_join_counts((labels == "c").astype(int), coords, k=4)
    assert result["bb"] == pytest.approx(reference.bb)
    assert result["ww"] == pytest.approx(reference.ww)
    assert result["bw"] == pytest.approx(reference.bw)
    assert result["J"] == pytest.approx(reference.J)


def test_join_count_excludes_unlabelled_spots():
    coords = _grid()
    labels = np.where(coords[:, 1] < 5, "x", "y").astype(object)
    labels[[3, 47, 88]] = None
    adata = ad.AnnData(np.zeros((len(coords), 1), dtype=np.float32))
    adata.obsm["spatial"] = coords
    adata.obs["cl"] = pd.Categorical(labels)
    params = SpatialStatisticsParameters(
        analysis_type="join_count", cluster_key="cl", n_neighbors=4
    )

    result = ss._analyze_join_count(adata, params, _Ctx())

    keep = pd.notna(labels)
    reference = _esda_join_counts((labels[keep] == "y").astype(int), coords[keep], k=4)
    assert result["bb"] == pytest.approx(reference.bb)
    assert result["ww"] == pytest.approx(reference.ww)
    assert result["bw"] == pytest.approx(reference.bw)
    assert result["n_unlabelled_excluded"] == 3
    assert result["warnings"]


# ---------------------------------------------------------------------------
# Geary's C honours moran_two_tailed
# ---------------------------------------------------------------------------


def _autocorr_adata() -> ad.AnnData:
    import squidpy as sq

    rng = np.random.default_rng(1)
    coords = _grid(12)
    gradient = coords[:, 0] / 12
    X = np.column_stack(
        [rng.poisson(1 + 6 * gradient), rng.poisson(3, len(coords))]
    ).astype(np.float32)
    adata = ad.AnnData(np.log1p(X))
    adata.var_names = ["G0", "G1"]
    adata.obsm["spatial"] = coords
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sq.gr.spatial_neighbors(adata, coord_type="generic", n_neighs=6)
    return adata


def test_geary_two_tailed_doubles_the_normal_p_value():
    one = _autocorr_adata()
    two = _autocorr_adata()
    ss._analyze_gearys_c(
        one,
        SpatialStatisticsParameters(analysis_type="geary", genes=["G0", "G1"]),
        None,
    )
    ss._analyze_gearys_c(
        two,
        SpatialStatisticsParameters(
            analysis_type="geary", genes=["G0", "G1"], moran_two_tailed=True
        ),
        None,
    )
    p_one = one.uns["gearyC"].loc[["G0", "G1"], "pval_norm"].to_numpy()
    p_two = two.uns["gearyC"].loc[["G0", "G1"], "pval_norm"].to_numpy()
    np.testing.assert_allclose(p_two, np.minimum(2 * p_one, 1.0))


# ---------------------------------------------------------------------------
# Bivariate Moran's I names the gene pairs it could not score
# ---------------------------------------------------------------------------


def test_bivariate_moran_reports_skipped_pairs():
    adata = _autocorr_adata()
    params = SpatialStatisticsParameters(
        analysis_type="bivariate_moran",
        gene_pairs=[("G0", "G1"), ("G0", "MISSING")],
        n_neighbors=6,
    )

    result = ss._analyze_bivariate_moran(adata, params, _Ctx())

    assert set(result["bivariate_morans_i"]) == {"G0_vs_G1"}
    assert result["skipped_pairs"] == ["G0_vs_MISSING"]
    assert "G0_vs_MISSING" in result["warnings"][0]
