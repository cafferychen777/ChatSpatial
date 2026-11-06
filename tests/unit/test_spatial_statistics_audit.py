"""Audit fixes in spatial statistics.

Each statistical fix is checked against a reference implementation (esda,
squidpy, networkx) on synthetic data, and each speed or memory change
against the code it replaced, which must produce the same output.
"""

from __future__ import annotations

import asyncio
import warnings

import anndata as ad
import networkx as nx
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


def test_join_count_reports_positive_autocorrelation_p_value():
    """A segregated grid: like-with-like joins far above every permutation."""
    coords = _grid(20)
    labels = np.where(coords[:, 0] < 10, "left", "right")
    adata = ad.AnnData(np.zeros((len(coords), 1), dtype=np.float32))
    adata.obsm["spatial"] = coords
    adata.obs["cl"] = pd.Categorical(labels)
    params = SpatialStatisticsParameters(
        analysis_type="join_count", cluster_key="cl", n_neighbors=4
    )

    result = ss._analyze_join_count(adata, params, _Ctx())

    reference = _esda_join_counts((labels == "right").astype(int), coords, k=4)
    assert result["p_value"] == pytest.approx(reference.p_sim_autocorr_pos)
    assert result["p_value_bb"] == pytest.approx(reference.p_sim_bb)
    assert result["p_value_bw"] == pytest.approx(reference.p_sim_bw)
    assert result["p_value"] <= 0.01
    # Unlike joins are scarce, so the dispersion tail is not significant.
    assert result["p_value_bw"] > 0.5
    summary = ss._extract_result_summary(result, "join_count")
    assert summary["n_significant"] >= 1
    assert summary["summary_metrics"]["p_value"] == result["p_value"]


def test_join_count_p_value_does_not_depend_on_label_coding():
    coords = _grid(12)
    rng = np.random.default_rng(4)
    labels = np.where(rng.random(len(coords)) < 0.3, "x", "y")
    results = []
    for categories in (["x", "y"], ["y", "x"]):
        adata = ad.AnnData(np.zeros((len(coords), 1), dtype=np.float32))
        adata.obsm["spatial"] = coords
        adata.obs["cl"] = pd.Categorical(labels, categories=categories)
        results.append(
            ss._analyze_join_count(
                adata,
                SpatialStatisticsParameters(
                    analysis_type="join_count", cluster_key="cl", n_neighbors=4
                ),
                _Ctx(),
            )
        )
    assert results[0]["p_value"] == results[1]["p_value"]


# ---------------------------------------------------------------------------
# Getis-Ord: not keeping the simulations leaves Zs and p_sim unchanged
# ---------------------------------------------------------------------------


def test_getis_ord_matches_esda_with_simulations_kept():
    from esda.getisord import G_Local
    from libpysal.weights import KNN

    rng = np.random.default_rng(5)
    coords = _grid(12)
    gradient = coords[:, 0] / 12
    X = np.column_stack(
        [rng.poisson(1 + 6 * gradient), rng.poisson(3, len(coords))]
    ).astype(np.float32)
    adata = ad.AnnData(np.log1p(X))
    adata.var_names = ["G0", "G1"]
    adata.obsm["spatial"] = coords
    params = SpatialStatisticsParameters(
        analysis_type="getis_ord", genes=["G0", "G1"], n_neighbors=6
    )

    ss._analyze_getis_ord(adata, params, _Ctx())

    w = KNN.from_array(coords, k=6)
    w.transform = "r"
    for i, gene in enumerate(["G0", "G1"]):
        reference = G_Local(
            np.asarray(adata.X[:, i], dtype=np.float64),
            w,
            transform="R",
            star=True,
            seed=ss._ANALYSIS_SEEDS["getis_ord"],
        )
        np.testing.assert_array_equal(
            adata.obs[f"{gene}_getis_ord_z"].to_numpy(), reference.Zs
        )
        np.testing.assert_array_equal(
            adata.obs[f"{gene}_getis_ord_p"].to_numpy(), reference.p_sim
        )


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
# Network properties: bounded eccentricity gives the exact diameter and radius
# ---------------------------------------------------------------------------


def test_network_properties_diameter_and_radius_are_exact():
    import squidpy as sq

    adata = ad.AnnData(np.zeros((150, 1), dtype=np.float32))
    rng = np.random.default_rng(2)
    adata.obsm["spatial"] = rng.uniform(0, 30, size=(150, 2))
    adata.obs["cl"] = pd.Categorical(rng.choice(["a", "b"], 150))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sq.gr.spatial_neighbors(adata, coord_type="generic", n_neighs=8)
    G = nx.from_scipy_sparse_array(adata.obsp["spatial_connectivities"])
    assert nx.is_connected(G)

    result = ss._analyze_network_properties(
        adata,
        SpatialStatisticsParameters(
            analysis_type="network_properties", cluster_key="cl"
        ),
        None,
    )

    assert result["diameter"] == nx.diameter(G)
    assert result["radius"] == nx.radius(G)


# ---------------------------------------------------------------------------
# Groups without an internal edge: one pass over the edges, same groups
# ---------------------------------------------------------------------------


def _isolated_groups_by_slicing(adata: ad.AnnData, key: str) -> list[tuple[str, int]]:
    """The implementation this replaced, kept as the reference."""
    connectivities = adata.obsp["spatial_connectivities"]
    labels = adata.obs[key].to_numpy()
    isolated = []
    for group in pd.unique(labels):
        members = labels == group
        size = int(members.sum())
        if size == 0:
            continue
        if connectivities[members][:, members].sum() == 0:
            isolated.append((str(group), size))
    return isolated


def test_isolated_group_warning_matches_per_group_slicing():
    import squidpy as sq

    coords = _grid(10)
    labels = np.where(coords[:, 0] < 5, "left", "right").astype(object)
    labels[[0, 99]] = "corners"  # two far-apart spots: no internal edge
    labels[55] = "single"
    labels[[12, 13]] = None
    adata = ad.AnnData(np.zeros((len(coords), 1), dtype=np.float32))
    adata.obsm["spatial"] = coords
    adata.obs["cl"] = pd.Categorical(labels)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sq.gr.spatial_neighbors(adata, coord_type="generic", n_neighs=4)

    expected = _isolated_groups_by_slicing(adata, "cl")
    assert {g for g, _ in expected} == {"corners", "single"}

    ctx = _Ctx()
    asyncio.run(ss._warn_about_groups_without_a_neighbourhood(adata, ctx, "cl"))

    assert len(ctx.warnings) == 1
    described = ", ".join(f"'{group}' ({size} spots)" for group, size in expected)
    assert described in ctx.warnings[0]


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
