"""Every schema field of the spatial tools must reach its backend under the right name.

Each test replaces only the heavy backend call with a recorder and keeps
ChatSpatial's own argument-passing code, then checks that a non-default value of
each field arrives where the backend reads it.
"""

from __future__ import annotations

import types
from types import SimpleNamespace

import anndata as ad
import numpy as np
import pytest
import squidpy as sq

from chatspatial.models.data import (
    RegistrationParameters,
    SpatialDomainParameters,
    SpatialStatisticsParameters,
    SpatialVariableGenesParameters,
)
from chatspatial.tools import spatial_domains as sd
from chatspatial.tools import spatial_genes as sg
from chatspatial.tools import spatial_registration as reg
from chatspatial.tools import spatial_statistics as st
from chatspatial.utils.dependency_manager import REnvironment

pytestmark = pytest.mark.unit


class _Ctx:
    def __init__(self, adata=None):
        self.adata = adata
        self.warnings: list[str] = []

    async def get_adata(self, _data_id):
        return self.adata

    async def set_adata(self, _data_id, adata):
        self.adata = adata

    async def warning(self, msg):
        self.warnings.append(msg)

    def debug(self, _msg):
        return None


async def _inline(function, **_kwargs):
    return function()


def _adata(n_obs: int = 80, n_vars: int = 12, seed: int = 0) -> ad.AnnData:
    rng = np.random.default_rng(seed)
    adata = ad.AnnData(rng.poisson(4, size=(n_obs, n_vars)).astype(np.float32))
    adata.obs_names = [f"s{i}" for i in range(n_obs)]
    adata.var_names = [f"G{i}" for i in range(n_vars)]
    side = int(np.ceil(np.sqrt(n_obs)))
    xs, ys = np.meshgrid(np.arange(side), np.arange(side))
    adata.obsm["spatial"] = np.column_stack([xs.ravel(), ys.ravel()])[:n_obs].astype(
        float
    )
    adata.var["highly_variable"] = True
    return adata


# =============================================================================
# Spatial domains
# =============================================================================


@pytest.fixture
def spagcn_calls(monkeypatch: pytest.MonkeyPatch) -> list[dict]:
    calls: list[dict] = []

    def _ez_mode(adata, *_args, **kwargs):
        calls.append(kwargs)
        return ["0"] * adata.n_obs

    spg = SimpleNamespace(
        prefilter_genes=lambda *_a, **_k: None,
        prefilter_specialgenes=lambda *_a, **_k: None,
    )
    ez_module = SimpleNamespace(detect_spatial_domains_ez_mode=_ez_mode)
    monkeypatch.setattr(sd, "require", lambda *_a, **_k: spg)
    monkeypatch.setattr(sd, "require_module", lambda *_a, **_k: ez_module)
    monkeypatch.setattr(sd, "run_sync_with_timeout", _inline)
    return calls


SPAGCN_FIELDS = {
    "n_domains": (3, "n_clusters", 3),
    "spagcn_s": (0.25, "s", 0.25),
    "spagcn_b": (31, "b", 31),
    "spagcn_p": (0.3, "p", 0.3),
    "spagcn_compat": ("modern", "compat", "modern"),
    "spagcn_use_histology": (False, "histology", False),
    "spagcn_random_seed": (7, "r_seed", 7),
}


@pytest.mark.asyncio
@pytest.mark.parametrize("field", sorted(SPAGCN_FIELDS))
async def test_spagcn_forwards_every_field(field, spagcn_calls):
    value, kwarg, expected = SPAGCN_FIELDS[field]
    adata = _adata()
    params = SpatialDomainParameters(method="spagcn", **{field: value})
    await sd._identify_domains_spagcn(adata, params, _Ctx(adata))
    assert spagcn_calls[0][kwarg] == expected


@pytest.mark.asyncio
async def test_spagcn_seed_reaches_torch_and_numpy_generators(spagcn_calls):
    adata = _adata()
    params = SpatialDomainParameters(method="spagcn", spagcn_random_seed=7)
    _, _, stats = await sd._identify_domains_spagcn(adata, params, _Ctx(adata))
    call = spagcn_calls[0]
    # SpaGCN seeds random, torch and NumPy from three separate arguments.
    assert (call["r_seed"], call["t_seed"], call["n_seed"]) == (7, 7, 7)
    assert stats["random_seed"] == 7


@pytest.mark.asyncio
async def test_banksy_forwards_fields_and_keeps_spatial_k_out_of_cluster_graph(
    monkeypatch: pytest.MonkeyPatch,
):
    adata = _adata(n_obs=80)
    calls: dict[str, dict] = {}

    def _initialize(_adata, **kwargs):
        calls["initialize"] = kwargs
        return {}

    def _generate(adata_in, _banksy_dict, **kwargs):
        calls["generate"] = kwargs
        return None, adata_in.copy()

    modules = {
        "banksy.embed_banksy": SimpleNamespace(generate_banksy_matrix=_generate),
        "banksy.initialize_banksy": SimpleNamespace(initialize_banksy=_initialize),
    }
    monkeypatch.setattr(
        sd, "require_module", lambda _name, module, *_a, **_k: modules[module]
    )
    monkeypatch.setattr(sd, "run_sync_with_timeout", _inline)

    def _pca(a, n_comps):
        calls["pca"] = {"n_comps": n_comps}
        a.obsm["X_pca"] = np.ones((a.n_obs, n_comps))

    def _neighbors(_a, **kwargs):
        calls["neighbors"] = kwargs

    def _leiden(a, **kwargs):
        calls["leiden"] = kwargs
        a.obs[kwargs["key_added"]] = ["0"] * a.n_obs

    monkeypatch.setattr(sd.sc.pp, "pca", _pca)
    monkeypatch.setattr(sd.sc.pp, "neighbors", _neighbors)
    monkeypatch.setattr(sd.sc.tl, "leiden", _leiden)

    params = SpatialDomainParameters(
        method="banksy",
        banksy_lambda=0.4,
        banksy_num_neighbours=9,
        banksy_max_m=0,
        banksy_pca_dims=4,
        banksy_cluster_resolution=0.9,
    )
    _, _, stats = await sd._identify_domains_banksy(adata, params, _Ctx(adata))

    assert calls["initialize"]["num_neighbours"] == 9
    assert calls["initialize"]["max_m"] == 0
    assert calls["generate"]["lambda_list"] == [0.4]
    assert calls["generate"]["max_m"] == 0
    assert calls["pca"]["n_comps"] == 4
    assert calls["leiden"]["resolution"] == 0.9
    # The Leiden k-NN graph uses pybanksy's num_nn, not the spatial k_geom.
    assert calls["neighbors"]["n_neighbors"] == 50
    assert stats["cluster_n_neighbors"] == 50


@pytest.mark.asyncio
async def test_aestetik_forwards_every_field(monkeypatch: pytest.MonkeyPatch):
    adata = _adata(n_obs=36)
    adata.obsm["emb_t"] = np.tile(np.arange(4.0), (adata.n_obs, 1))
    adata.obsm["emb_m"] = np.tile(np.arange(3.0), (adata.n_obs, 1))
    adata.obs["array_row"] = np.arange(adata.n_obs) % 6
    adata.obs["array_col"] = np.arange(adata.n_obs) // 6
    recorded: dict = {}

    class _FakeAestetik:
        def __init__(self, **kwargs):
            recorded.update(kwargs)

        def fit(self, X):
            recorded["transcriptomics"] = X.obsm["X_pca_transcriptomics"].copy()
            self.embedding_ = np.ones((X.n_obs, 2))
            self.labels_ = np.zeros(X.n_obs, dtype=int)
            return self

    monkeypatch.setattr(
        sd, "require", lambda *_a, **_k: SimpleNamespace(AESTETIK=_FakeAestetik)
    )
    monkeypatch.setattr(sd, "run_sync_with_timeout", _inline)

    params = SpatialDomainParameters(
        method="aestetik",
        n_domains=4,
        aestetik_transcriptomics_key="emb_t",
        aestetik_morphology_key="emb_m",
        aestetik_morphology_weight=2.0,
        aestetik_window_size=5,
        aestetik_clustering_method="bgm",
        aestetik_latent_dim=8,
        aestetik_max_epochs=3,
        aestetik_random_seed=11,
    )
    await sd._identify_domains_aestetik(adata, params, _Ctx(adata))

    assert recorded["n_cluster"] == 4
    assert recorded["morphology_weight"] == 2.0
    assert recorded["window_size"] == 5
    assert recorded["clustering_method"] == "bgm"
    assert recorded["latent_dim"] == 8
    assert recorded["max_epochs"] == 3
    assert recorded["random_state"] == 11
    np.testing.assert_array_equal(recorded["transcriptomics"], adata.obsm["emb_t"])


# =============================================================================
# Spatially variable genes
# =============================================================================


@pytest.mark.asyncio
async def test_flashs_forwards_every_field(monkeypatch: pytest.MonkeyPatch):
    adata = _adata()
    recorded: dict = {}

    class _FakeFlashS:
        def __init__(self, **kwargs):
            recorded.update(kwargs)

        def fit_test(self, _coords, _X, gene_names):
            n = len(gene_names)
            return SimpleNamespace(
                pvalues=np.full(n, 0.5),
                qvalues=np.full(n, 0.5),
                statistics=np.zeros(n),
                effect_size=np.zeros(n),
                pvalues_binary=np.full(n, 0.5),
                pvalues_rank=np.full(n, 0.5),
                n_expressed=np.full(n, adata.n_obs),
                tested_mask=np.ones(n, dtype=bool),
                n_tested=n,
                n_significant=0,
            )

    monkeypatch.setattr(
        sg, "require", lambda *_a, **_k: SimpleNamespace(FlashS=_FakeFlashS)
    )
    monkeypatch.setattr(
        "chatspatial.utils.results_export.export_analysis_result",
        lambda *_a, **_k: [],
    )

    params = SpatialVariableGenesParameters(
        method="flashs",
        test_only_hvg=False,
        flashs_n_features=64,
        flashs_n_scales=3,
        flashs_min_expressed=2,
        flashs_adjustment="holm",
        flashs_random_state=5,
    )
    await sg._identify_spatial_genes_flashs("d", adata, params, _Ctx())

    assert recorded == {
        "n_features": 64,
        "n_scales": 3,
        "min_expressed": 2,
        "adjustment": "holm",
        "random_state": 5,
    }


def _install_fake_spark(monkeypatch: pytest.MonkeyPatch, recorded: dict) -> None:
    """A recording stand-in for rpy2 + SPARK that echoes one p-value per gene."""

    class _Matrix:
        def __init__(self, values, nrow, ncol, byrow=True):
            del byrow
            self.values = np.asarray(list(values)).reshape(nrow, ncol)
            self.nrow = nrow
            self.ncol = ncol
            self.rownames: list[str] = []
            self.colnames: list[str] = []

    class _R:
        matrix = staticmethod(_Matrix)

        def __getitem__(self, key):
            return {
                "data.frame": lambda **kwargs: kwargs,
                "is.data.frame": lambda _obj: [True],
                "$": lambda obj, key: obj[key],
                "rownames": lambda obj: obj.get("rownames", []),
            }[key]

    class _Spark:
        @staticmethod
        def sparkx(count_in, locus_in, X_in, numCores, option, verbose):
            del X_in
            recorded.update(
                counts=count_in,
                locus=locus_in,
                numCores=numCores,
                option=option,
                verbose=verbose,
            )
            n = count_in.nrow
            table = {
                "combinedPval": [0.01] * n,
                "adjustedPval": [0.02] * n,
                "rownames": list(count_in.rownames),
            }
            return SimpleNamespace(
                rx2=lambda key: table if key == "res_mtest" else None
            )

    class _Converter:
        def __enter__(self):
            return None

        def __exit__(self, *_exc):
            return False

    fake_ro = types.ModuleType("rpy2.robjects")
    fake_ro.r = _R()
    fake_ro.NULL = None
    fake_ro.default_converter = object()
    fake_ro.IntVector = list
    fake_ro.FloatVector = list
    fake_ro.StrVector = list
    conversion = types.ModuleType("rpy2.robjects.conversion")
    conversion.localconverter = lambda *_a, **_k: _Converter()
    environment = REnvironment(
        robjects=fake_ro,
        pandas2ri=SimpleNamespace(converter=object()),
        numpy2ri=SimpleNamespace(converter=object()),
        packages=SimpleNamespace(importr=lambda _name: _Spark()),
        conversion=conversion,
        openrlib=SimpleNamespace(rlock=_Converter()),
        anndata2ri=None,
        loaded_packages={"SPARK": _Spark()},
    )
    monkeypatch.setattr(sg, "validate_r_environment", lambda *_a, **_k: environment)
    monkeypatch.setattr(
        "chatspatial.utils.results_export.export_analysis_result",
        lambda *_a, **_k: [],
    )


def _sparkx_adata() -> ad.AnnData:
    """20 spots with genes and spots that each sit on one side of a SPARK filter."""
    n_spots = 20
    X = np.zeros((n_spots, 5), dtype=np.float32)
    X[2:, 0] = 8  # KEEP: broad and abundant
    X[2:6, 1] = 1  # LOWTOTAL: 4 spots, 4 counts in total (< 10)
    X[0, 2] = 50  # RARE: one spot < floor(0.1 * 20) = 2 spots
    X[:2, 3] = 1  # ONLY_DROPPED: expressed only in the two low-count spots
    X[2:, 4] = 3  # KEEP2
    adata = ad.AnnData(X)
    adata.obs_names = [f"s{i}" for i in range(n_spots)]
    adata.var_names = ["KEEP", "LOWTOTAL", "RARE", "ONLY_DROPPED", "KEEP2"]
    adata.obsm["spatial"] = np.column_stack(
        [np.arange(n_spots), np.arange(n_spots) % 4]
    ).astype(float)
    # RARE fails the gene filter first, so s0 and s1 keep 1 count each
    # (ONLY_DROPPED), not more than min_total_counts=10; every other spot has
    # at least 11.
    return adata


@pytest.mark.asyncio
async def test_sparkx_filters_genes_by_percentage_and_spots_by_total_counts(
    monkeypatch: pytest.MonkeyPatch,
):
    recorded: dict = {}
    _install_fake_spark(monkeypatch, recorded)
    adata = _sparkx_adata()
    ctx = _Ctx()

    params = SpatialVariableGenesParameters(
        method="sparkx",
        test_only_hvg=False,
        filter_mt_genes=False,
        sparkx_percentage=0.1,
        sparkx_min_total_counts=10,
        sparkx_n_cores=3,
        sparkx_option="single",
        sparkx_verbose=True,
    )
    out = await sg._identify_spatial_genes_sparkx("d", adata, params, ctx)

    counts = recorded["counts"]
    # SPARK's min_total_counts removes spots, not genes: LOWTOTAL (4 counts in
    # total) is tested; the low-count spots s0/s1 are not.
    assert counts.rownames == ["KEEP", "LOWTOTAL", "KEEP2"]
    assert counts.colnames == [f"s{i}" for i in range(2, 20)]
    assert counts.values.shape == (3, 18)
    assert recorded["locus"]["row_names"] == counts.colnames
    assert (recorded["numCores"], recorded["option"], recorded["verbose"]) == (
        3,
        "single",
        True,
    )
    assert out.n_genes_analyzed == 3
    assert any("2 of 20 spots" in w for w in ctx.warnings)


def test_sparkx_quality_filter_matches_spark_createsparkobject():
    adata = _sparkx_adata()
    X = adata.X
    gene_mask, spot_mask = sg._sparkx_quality_filter(
        X,
        np.ones(X.shape[1], dtype=bool),
        (X > 0).sum(axis=0),
        percentage=0.1,
        min_total_counts=10,
    )
    np.testing.assert_array_equal(gene_mask, [True, True, False, False, True])
    np.testing.assert_array_equal(spot_mask, [False, False] + [True] * 18)


# =============================================================================
# Spatial statistics
# =============================================================================


def _record_autocorr(monkeypatch: pytest.MonkeyPatch, recorded: dict) -> None:
    import pandas as pd

    def _autocorr(adata, mode, genes, **kwargs):
        recorded.update(kwargs)
        column = "I" if mode == "moran" else "C"
        adata.uns["moranI" if mode == "moran" else "gearyC"] = pd.DataFrame(
            {column: np.linspace(0.1, 0.5, len(genes)), "pval_norm": 0.01},
            index=genes,
        )

    monkeypatch.setattr(st.sq.gr, "spatial_autocorr", _autocorr)


AUTOCORR_FIELDS = {
    "moran_n_perms": (33, "n_perms", 33),
    "n_jobs": (2, "n_jobs", 2),
    "backend": ("loky", "backend", "loky"),
}


@pytest.mark.parametrize("mode", ["moran", "geary"])
@pytest.mark.parametrize("field", sorted(AUTOCORR_FIELDS))
def test_global_autocorrelation_forwards_every_field(
    mode, field, monkeypatch: pytest.MonkeyPatch
):
    recorded: dict = {}
    _record_autocorr(monkeypatch, recorded)
    value, kwarg, expected = AUTOCORR_FIELDS[field]
    params = SpatialStatisticsParameters(
        analysis_type=mode, genes=["G0", "G1"], **{field: value}
    )
    handler = st._analyze_morans_i if mode == "moran" else st._analyze_gearys_c
    handler(_adata(), params, _Ctx())
    assert recorded[kwarg] == expected


def test_moran_forwards_two_tailed(monkeypatch: pytest.MonkeyPatch):
    recorded: dict = {}
    _record_autocorr(monkeypatch, recorded)
    params = SpatialStatisticsParameters(
        analysis_type="moran", genes=["G0"], moran_two_tailed=True
    )
    st._analyze_morans_i(_adata(), params, _Ctx())
    assert recorded["two_tailed"] is True


def test_neighborhood_and_co_occurrence_forward_their_fields(
    monkeypatch: pytest.MonkeyPatch,
):
    recorded: dict = {}

    def _nhood(adata, cluster_key, **kwargs):
        recorded["nhood"] = kwargs
        adata.uns[f"{cluster_key}_nhood_enrichment"] = {"zscore": np.zeros((2, 2))}

    def _co_occurrence(adata, cluster_key, interval):
        recorded["interval"] = interval
        adata.uns[f"{cluster_key}_co_occurrence"] = {
            "occ": np.ones((2, 2, interval)),
            "interval": np.arange(interval + 1, dtype=float),
        }

    monkeypatch.setattr(st.sq.gr, "nhood_enrichment", _nhood)
    monkeypatch.setattr(st.sq.gr, "co_occurrence", _co_occurrence)
    adata = _adata()
    adata.obs["cl"] = (["a", "b"] * adata.n_obs)[: adata.n_obs]
    adata.obs["cl"] = adata.obs["cl"].astype("category")

    st._analyze_neighborhood_enrichment(
        adata,
        SpatialStatisticsParameters(
            cluster_key="cl", neighborhood_n_perms=17, n_jobs=2, backend="loky"
        ),
        _Ctx(),
    )
    st._analyze_co_occurrence(
        adata,
        SpatialStatisticsParameters(
            analysis_type="co_occurrence", cluster_key="cl", co_occurrence_interval=7
        ),
        _Ctx(),
    )

    assert recorded["nhood"]["n_perms"] == 17
    assert recorded["nhood"]["n_jobs"] == 2
    assert recorded["nhood"]["backend"] == "loky"
    assert recorded["interval"] == 7


def _install_fake_esda(monkeypatch: pytest.MonkeyPatch, recorded: dict) -> None:
    import importlib

    class _MoranLocal:
        def __init__(self, y, w, permutations, seed=None, keep_simulations=True):
            recorded.setdefault("local_moran_genes", 0)
            recorded["local_moran_genes"] += 1
            recorded["permutations"] = permutations
            n = len(y)
            self.Is = np.zeros(n)
            self.p_sim = np.full(n, 0.5)
            self.q = np.ones(n, dtype=int)

    class _GLocal:
        permutations = 999

        def __init__(
            self, y, w, transform, star, keep_simulations=True, n_jobs=-1, seed=None
        ):
            recorded["getis_k"] = int(max(w.cardinalities.values()))
            recorded["getis_n_jobs"] = n_jobs
            n = len(y)
            self.Zs = np.zeros(n)
            self.p_sim = np.full(n, 0.5)

    class _FakeKNN:
        @staticmethod
        def from_array(coords, k=8):
            return SimpleNamespace(
                cardinalities={i: k for i in range(len(coords))}, transform="b"
            )

    fakes = {
        "esda.moran": SimpleNamespace(Moran_Local=_MoranLocal),
        "esda.getisord": SimpleNamespace(G_Local=_GLocal),
        "libpysal.weights": SimpleNamespace(
            KNN=_FakeKNN,
            W=lambda neighbors, weights: SimpleNamespace(
                neighbors=neighbors, weights=weights
            ),
        ),
    }

    def _require_module(_name, module_name, *_a, **_k):
        return fakes.get(module_name) or importlib.import_module(module_name)

    monkeypatch.setattr(st, "require_module", _require_module)
    monkeypatch.setattr(st, "export_analysis_result", lambda *_a, **_k: [])


@pytest.mark.asyncio
@pytest.mark.parametrize(
    ("overrides", "expected_genes"), [({}, 5), ({"n_top_genes": 8}, 8)]
)
async def test_local_moran_honours_explicit_n_top_genes(
    overrides, expected_genes, monkeypatch: pytest.MonkeyPatch
):
    recorded: dict = {}
    _install_fake_esda(monkeypatch, recorded)
    adata = _adata()
    ctx = _Ctx(adata)
    params = SpatialStatisticsParameters(
        analysis_type="local_moran", local_moran_permutations=49, **overrides
    )

    await st.analyze_spatial_statistics("d", ctx, params)

    assert recorded["local_moran_genes"] == expected_genes
    assert recorded["permutations"] == 49
    metadata = ctx.adata.uns["spatial_stats_local_moran_metadata"]
    assert metadata["parameters"]["n_perms"] == 49


@pytest.mark.asyncio
async def test_own_knn_analyses_report_the_graph_they_used(
    monkeypatch: pytest.MonkeyPatch,
):
    recorded: dict = {}
    _install_fake_esda(monkeypatch, recorded)
    adata = _adata()
    # A stored 6-NN graph, e.g. from compute_embeddings.
    sq.gr.spatial_neighbors(adata, coord_type="generic", n_neighs=6)
    ctx = _Ctx(adata)

    result = await st.analyze_spatial_statistics(
        "d", ctx, SpatialStatisticsParameters(analysis_type="getis_ord", genes=["G0"])
    )

    # Getis-Ord weighs spots with its own k = n_neighbors (default 8) graph.
    assert recorded["getis_k"] == 8
    assert result.spatial_graph["n_neighbors"] == 8
    assert result.spatial_graph["source"] == "knn_from_coordinates"
    assert result.statistics["n_neighbors"] == 8


@pytest.mark.asyncio
@pytest.mark.parametrize(("n_jobs", "expected"), [(1, 1), (3, 3), (-1, 6)])
async def test_getis_ord_runs_esda_with_the_requested_workers(
    n_jobs, expected, monkeypatch: pytest.MonkeyPatch
):
    # esda's own default (n_jobs=-1) means os.cpu_count(): every core of a
    # cluster node, however few the job was allocated. ChatSpatial passes the
    # tool's n_jobs instead, with -1 meaning the allocated CPUs.
    recorded: dict = {}
    _install_fake_esda(monkeypatch, recorded)
    monkeypatch.setattr(st, "allocated_cpu_count", lambda: 6)

    await st.analyze_spatial_statistics(
        "d",
        _Ctx(_adata(n_obs=80)),
        SpatialStatisticsParameters(
            analysis_type="getis_ord", genes=["G0"], n_jobs=n_jobs
        ),
    )

    assert recorded["getis_n_jobs"] == expected


@pytest.mark.asyncio
@pytest.mark.parametrize(
    ("correction", "warns"), [("bonferroni", True), ("fdr_bh", False)]
)
async def test_getis_ord_warns_when_bonferroni_cannot_reach_significance(
    correction, warns, monkeypatch: pytest.MonkeyPatch
):
    recorded: dict = {}
    _install_fake_esda(monkeypatch, recorded)
    adata = _adata(n_obs=80)  # 80 spots / 1000 > alpha = 0.05
    ctx = _Ctx(adata)

    await st.analyze_spatial_statistics(
        "d",
        ctx,
        SpatialStatisticsParameters(
            analysis_type="getis_ord", genes=["G0"], getis_ord_correction=correction
        ),
    )

    assert any("cannot detect any" in w for w in ctx.warnings) is warns


# =============================================================================
# Registration
# =============================================================================


def test_paste_pairwise_forwards_every_field(monkeypatch: pytest.MonkeyPatch):
    recorded: dict = {}

    def _pairwise_align(ref, moving, **kwargs):
        recorded.update(kwargs, ref_n=ref.n_obs, moving_n=moving.n_obs)
        return np.full((ref.n_obs, moving.n_obs), 1.0 / (ref.n_obs * moving.n_obs))

    def _stack(slices, _pis):
        return [s.copy() for s in slices]

    pst = SimpleNamespace(pairwise_align=_pairwise_align, stack_slices_pairwise=_stack)
    monkeypatch.setattr(reg, "get_ot_backend", lambda _use_gpu: "backend")
    source, target = _adata(n_obs=30, seed=1), _adata(n_obs=20, seed=2)

    params = RegistrationParameters(
        method="paste",
        reference_idx=1,
        paste_alpha=0.4,
        paste_numItermax=77,
        use_gpu=True,
    )
    reg._register_paste([source, target], params, pst=pst)

    assert recorded["alpha"] == 0.4
    assert recorded["numItermax"] == 77
    assert recorded["use_gpu"] is True
    assert recorded["backend"] == "backend"
    # reference_idx=1 makes the target the fixed slice A.
    assert (recorded["ref_n"], recorded["moving_n"]) == (20, 30)


def test_stalign_forwards_every_field(monkeypatch: pytest.MonkeyPatch):
    recorded: dict = {}

    def _image(coords, intensity, image_size, *, torch_module=None):
        del torch_module
        recorded.setdefault("image_size", []).append(image_size)
        recorded.setdefault("intensity", []).append(np.asarray(intensity))
        transform = reg._ImageCoordinateTransform.from_coords(
            np.asarray(coords, dtype=np.float32), image_size
        )
        return None, None, transform

    def _lddmm(**kwargs):
        recorded.update(kwargs)
        return {"A": "A", "v": "v", "xv": "xv"}

    stalign = SimpleNamespace(
        LDDMM=_lddmm,
        transform_points_source_to_target=lambda _xv, _v, _A, points: points,
    )
    torch = SimpleNamespace(
        float32="float32",
        tensor=lambda x, dtype=None, device=None: np.asarray(x),
        Tensor=np.ndarray,
    )
    monkeypatch.setattr(reg, "_prepare_stalign_image", _image)
    monkeypatch.setattr(reg, "get_device", lambda prefer_gpu=False: f"gpu={prefer_gpu}")

    params = RegistrationParameters(
        method="stalign",
        stalign_image_size=[40, 50],
        stalign_niter=12,
        stalign_a=250.0,
        stalign_use_expression=False,
        use_gpu=True,
    )
    reg._register_stalign(
        [_adata(n_obs=30), _adata(n_obs=25)],
        params,
        stalign_module=stalign,
        torch_module=torch,
    )

    assert recorded["a"] == 250.0
    assert recorded["niter"] == 12
    assert recorded["device"] == "gpu=True"
    assert recorded["image_size"] == [(40, 50), (40, 50)]
    # stalign_use_expression=False rasterizes a uniform intensity.
    assert all(np.all(values == 1.0) for values in recorded["intensity"])


# =============================================================================
# SpaGCN input: gene set and histology geometry
# =============================================================================


@pytest.mark.asyncio
async def test_spagcn_receives_every_count_gene_not_the_hvg_subset(
    monkeypatch: pytest.MonkeyPatch,
):
    """SpaGCN filters genes itself; the published recipe gives it all genes."""
    full = _adata(n_obs=80, n_vars=30)
    adata = full[:, :12].copy()  # the current gene set after preprocessing
    adata.raw = full.copy()
    adata.var["highly_variable"] = [True] * 4 + [False] * 8
    adata.X = np.log1p(adata.X)
    seen: dict = {}

    async def _backend(adata_subset, _params, _ctx):
        seen["adata"] = adata_subset.copy()
        return ["0"] * adata_subset.n_obs, None, {}

    monkeypatch.setattr(sd, "_identify_domains_spagcn", _backend)
    monkeypatch.setattr(sd, "store_analysis_metadata", lambda *_a, **_k: None)
    monkeypatch.setattr(sd, "export_analysis_result", lambda *_a, **_k: [])
    ctx = _Ctx(adata)
    await sd.identify_spatial_domains(
        "d",
        ctx,
        SpatialDomainParameters(
            method="spagcn", refine_domains=False, use_highly_variable=True
        ),
    )

    received = seen["adata"]
    assert list(received.var_names) == list(full.var_names)
    np.testing.assert_array_equal(np.asarray(received.X), np.asarray(full.X))
    np.testing.assert_array_equal(received.obsm["spatial"], full.obsm["spatial"])
    assert any("use_highly_variable=True was not applied" in w for w in ctx.warnings)


def _histology_adata(scale_factor: float) -> tuple[ad.AnnData, np.ndarray]:
    """Spots on a non-square tissue; each image pixel stores its (row, col)."""
    full_res_rows, full_res_cols = 2000, 3000
    rows = np.array([10.0, 1006.0, 1990.0, 500.0, 1500.0, 1234.0] * 10)
    cols = np.array([2990.0, 20.0, 1500.0, 2222.0, 777.0, 1006.0] * 10)
    adata = _adata(n_obs=rows.size, n_vars=12)
    adata.obsm["spatial"] = np.column_stack([cols, rows])  # (x, y) = (col, row)
    shape = (int(full_res_rows * scale_factor), int(full_res_cols * scale_factor))
    row_index, col_index = np.indices(shape)
    image = np.stack([row_index, col_index, np.zeros(shape)], axis=-1)
    adata.uns["spatial"] = {
        "lib": {
            "images": {"hires": image.astype(np.float32)},
            "scalefactors": {"tissue_hires_scalef": scale_factor},
        }
    }
    return adata, image


@pytest.mark.asyncio
@pytest.mark.parametrize("scale_factor", [0.15, 0.1])
async def test_spagcn_histology_reads_each_spot_at_its_row_and_column(
    scale_factor, monkeypatch: pytest.MonkeyPatch
):
    calls: list[dict] = []

    def _ez_mode(adata, img, x_array, y_array, x_pixel, y_pixel, **kwargs):
        calls.append(
            {
                "img": img,
                "x_pixel": list(x_pixel),
                "y_pixel": list(y_pixel),
                **kwargs,
            }
        )
        return ["0"] * adata.n_obs

    spg = SimpleNamespace(
        prefilter_genes=lambda *_a, **_k: None,
        prefilter_specialgenes=lambda *_a, **_k: None,
    )
    monkeypatch.setattr(sd, "require", lambda *_a, **_k: spg)
    monkeypatch.setattr(
        sd,
        "require_module",
        lambda *_a, **_k: SimpleNamespace(detect_spatial_domains_ez_mode=_ez_mode),
    )
    monkeypatch.setattr(sd, "run_sync_with_timeout", _inline)
    adata, image = _histology_adata(scale_factor)
    full_res = adata.obsm["spatial"].copy()

    params = SpatialDomainParameters(method="spagcn", spagcn_use_histology=True)
    _, _, stats = await sd._identify_domains_spagcn(adata, params, _Ctx(adata))

    call = calls[0]
    # Truncated to int like the SpaGCN tutorial: 1006 * 0.15 = 150.9 -> 150.
    expected_rows = [int(r * scale_factor) for r in full_res[:, 1]]
    expected_cols = [int(c * scale_factor) for c in full_res[:, 0]]
    assert call["x_pixel"] == expected_rows
    assert call["y_pixel"] == expected_cols
    # b=49 is a full-resolution patch; in this image it is int(49 * scale).
    assert call["b"] == int(49 * scale_factor)
    assert stats["histology_patch_size_px"] == int(49 * scale_factor)

    # SpaGCN's extract_color reads image[x_pixel, y_pixel]: every spot must
    # land on the pixel that encodes its own row and column.
    img = call["img"]
    assert img.shape[:2] == image.shape[:2]
    for x, y, row, col in zip(
        call["x_pixel"], call["y_pixel"], expected_rows, expected_cols, strict=True
    ):
        assert tuple(img[x, y, :2]) == (row, col)

    if scale_factor == 0.15:
        # The geometry of the forensics reference arm (hires, b 49 -> 7).
        assert call["b"] == 7


@pytest.mark.asyncio
async def test_spagcn_without_histology_keeps_full_resolution_coordinates_and_b(
    spagcn_calls,
):
    adata, _ = _histology_adata(0.15)
    params = SpatialDomainParameters(method="spagcn", spagcn_use_histology=False)
    _, _, stats = await sd._identify_domains_spagcn(adata, params, _Ctx(adata))
    assert spagcn_calls[0]["b"] == 49
    assert "histology_patch_size_px" not in stats
