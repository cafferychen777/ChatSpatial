"""Parameter-wiring contracts for cell communication, enrichment and CNV.

Each test mocks only the heavy backend call and keeps ChatSpatial's own
argument-passing code, so a schema field that never reaches its backend, or
reaches it under the wrong name, fails here.
"""

from __future__ import annotations

import sys
import types
from types import ModuleType, SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from scipy import sparse as sp

from chatspatial.models.data import (
    CellCommunicationParameters,
    CNVParameters,
    EnrichmentParameters,
)
from chatspatial.tools import cell_communication as ccc
from chatspatial.tools import cnv_analysis as cnv
from chatspatial.tools import enrichment as enr
from chatspatial.utils.exceptions import DataNotFoundError

pytestmark = pytest.mark.unit


class _Ctx:
    def __init__(self, adata=None):
        self.adata = adata
        self.warnings: list[str] = []
        self.infos: list[str] = []
        self.committed = None

    async def get_adata(self, _data_id: str):
        return self.adata

    async def set_adata(self, _data_id: str, adata):
        self.adata = adata
        self.committed = adata

    async def warning(self, msg: str):
        self.warnings.append(msg)

    async def info(self, msg: str):
        self.infos.append(msg)

    async def error(self, msg: str):
        self.warnings.append(msg)


def _with_cell_types(adata):
    adata = adata.copy()
    half = adata.n_obs // 2
    adata.obs["cell_type"] = pd.Categorical(["T"] * half + ["B"] * (adata.n_obs - half))
    return adata


def _fake_lrdata(n_obs: int):
    var = pd.DataFrame(
        {"morans": [0.9, 0.2], "morans_pvals": [0.001, 0.4]},
        index=["L1^R1", "L2^R2"],
    )
    return SimpleNamespace(
        n_vars=2,
        var=var,
        X=np.ones((n_obs, 2)),
        layers={"pvals": np.full((n_obs, 2), 0.01)},
    )


# ---------------------------------------------------------------------------
# LIANA
# ---------------------------------------------------------------------------


def _fake_liana(calls: dict, adata_holder: dict):
    def _spatial_neighbors(adata, **kwargs):
        calls["spatial_neighbors"] = kwargs
        return sp.identity(adata.n_obs, format="csr") * 0.5

    def _bivariate(adata, **kwargs):
        calls["bivariate"] = kwargs
        key = kwargs["connectivity_key"]
        calls["graph_present_during_run"] = key in adata.obsp
        adata_holder["graph"] = adata.obsp[key]
        return _fake_lrdata(adata.n_obs)

    def _rank_aggregate(adata, **kwargs):
        calls["rank_aggregate"] = kwargs
        adata.uns["liana_res"] = pd.DataFrame(
            {
                "ligand_complex": ["L1"],
                "receptor_complex": ["R1"],
                "magnitude_rank": [0.01],
            }
        )

    return SimpleNamespace(
        ut=SimpleNamespace(spatial_neighbors=_spatial_neighbors),
        mt=SimpleNamespace(bivariate=_bivariate, rank_aggregate=_rank_aggregate),
    )


@pytest.mark.asyncio
async def test_liana_bandwidth_and_cutoff_build_the_graph_bivariate_uses(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = _with_cell_types(minimal_spatial_adata)
    assert "spatial_connectivities" not in adata.obsp
    calls: dict = {}
    holder: dict = {}
    monkeypatch.setattr(ccc, "require", lambda *_a, **_k: _fake_liana(calls, holder))

    params = CellCommunicationParameters(
        method="liana",
        species="human",
        cell_type_key="cell_type",
        liana_bandwidth=150,
        liana_cutoff=0.2,
    )
    # A bandwidth is enough: validation must not demand a precomputed graph.
    await ccc._validate_ccc_params(adata, params, _Ctx())

    out = await ccc._analyze_communication_liana(adata, params, _Ctx())

    assert calls["spatial_neighbors"]["bandwidth"] == 150
    assert calls["spatial_neighbors"]["cutoff"] == 0.2
    assert calls["spatial_neighbors"]["kernel"] == "gaussian"
    assert calls["spatial_neighbors"]["inplace"] is False
    assert calls["bivariate"]["connectivity_key"] == ccc._LIANA_CONNECTIVITY_KEY
    assert calls["graph_present_during_run"] is True
    # The run-scoped graph is not left behind and never replaces a shared one.
    assert ccc._LIANA_CONNECTIVITY_KEY not in adata.obsp
    assert "spatial_connectivities" not in adata.obsp
    assert out.statistics["bandwidth"] == 150
    assert out.statistics["cutoff"] == 0.2
    assert "spatial_graph_built" not in out.statistics


@pytest.mark.asyncio
async def test_liana_without_bandwidth_uses_existing_graph_and_flags_cutoff(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = _with_cell_types(minimal_spatial_adata)
    existing = sp.identity(adata.n_obs, format="csr")
    adata.obsp["spatial_connectivities"] = existing
    calls: dict = {}
    holder: dict = {}
    monkeypatch.setattr(ccc, "require", lambda *_a, **_k: _fake_liana(calls, holder))
    ctx = _Ctx()

    params = CellCommunicationParameters(
        method="liana", species="human", cell_type_key="cell_type", liana_cutoff=0.3
    )
    out = await ccc._analyze_communication_liana(adata, params, ctx)

    assert "spatial_neighbors" not in calls
    assert calls["bivariate"]["connectivity_key"] == "spatial_connectivities"
    assert holder["graph"] is existing
    assert "bandwidth" not in out.statistics
    assert "spatial_graph_built" not in out.statistics
    assert any("liana_cutoff" in w for w in ctx.warnings)


@pytest.mark.asyncio
async def test_liana_without_graph_or_bandwidth_builds_the_squidpy_graph(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    """Without a graph or liana_bandwidth, the 1.6.0 squidpy graph is built."""
    adata = _with_cell_types(minimal_spatial_adata)
    assert "spatial_connectivities" not in adata.obsp
    calls: dict = {}
    holder: dict = {}
    built = sp.identity(adata.n_obs, format="csr")

    def _squidpy_neighbors(data, **kwargs):
        calls["squidpy_neighbors"] = kwargs
        data.obsp["spatial_connectivities"] = built

    fake_sq = SimpleNamespace(gr=SimpleNamespace(spatial_neighbors=_squidpy_neighbors))
    fake_li = _fake_liana(calls, holder)
    monkeypatch.setattr(
        ccc,
        "require",
        lambda name, *_a, **_k: fake_sq if name == "squidpy" else fake_li,
    )
    ctx = _Ctx()
    params = CellCommunicationParameters(
        method="liana", species="human", cell_type_key="cell_type"
    )
    # Coordinates are enough: validation must not demand a precomputed graph.
    await ccc._validate_ccc_params(adata, params, ctx)

    out = await ccc._analyze_communication_liana(adata, params, ctx)

    assert "spatial_neighbors" not in calls  # no LIANA kernel graph
    assert calls["squidpy_neighbors"] == {
        "spatial_key": "spatial",
        "coord_type": "generic",
        "n_neighs": min(30, max(6, adata.n_obs // 100)),
        "radius": 200,
        "delaunay": True,
        "set_diag": False,
    }
    assert calls["bivariate"]["connectivity_key"] == "spatial_connectivities"
    assert holder["graph"] is built
    assert out.statistics["spatial_graph_built"]["builder"] == (
        "squidpy.gr.spatial_neighbors"
    )
    assert out.statistics["spatial_graph_built"]["radius"] == 200
    assert "bandwidth" not in out.statistics
    assert any(
        "squidpy.gr.spatial_neighbors" in w and "radius 200" in w for w in ctx.warnings
    )


@pytest.mark.asyncio
async def test_liana_validation_requires_a_graph_or_coordinates(
    minimal_spatial_adata,
):
    adata = _with_cell_types(minimal_spatial_adata)
    for key in list(adata.obsm):
        del adata.obsm[key]
    params = CellCommunicationParameters(
        method="liana", species="human", cell_type_key="cell_type"
    )
    with pytest.raises(DataNotFoundError, match="spatial coordinates"):
        await ccc._validate_ccc_params(adata, params, _Ctx())


@pytest.mark.parametrize(
    "field, value, backend_kwarg",
    [
        ("liana_local_metric", "pearson", "local_name"),
        ("liana_global_metric", "lee", "global_name"),
        ("liana_n_perms", 37, "n_perms"),
        ("liana_nz_prop", 0.33, "nz_prop"),
        ("liana_resource", "cellphonedb", "resource_name"),
    ],
)
def test_every_liana_spatial_field_reaches_bivariate(
    field, value, backend_kwarg, minimal_spatial_adata
):
    adata = _with_cell_types(minimal_spatial_adata)
    adata.obsp["spatial_connectivities"] = sp.identity(adata.n_obs, format="csr")
    calls: dict = {}
    li = _fake_liana(calls, {})
    if field == "liana_global_metric":
        # The fake result carries Moran columns; rename for Lee's L.
        original = li.mt.bivariate

        def _lee(adata, **kwargs):
            res = original(adata, **kwargs)
            res.var.columns = ["lee", "lee_pvals"]
            return res

        li.mt.bivariate = _lee
    params = CellCommunicationParameters(
        method="liana", species="human", cell_type_key="cell_type", **{field: value}
    )
    ccc._run_liana_spatial_analysis(adata, params, _Ctx(), li)
    assert calls["bivariate"][backend_kwarg] == value


@pytest.mark.parametrize(
    "field, value, backend_kwarg",
    [
        ("liana_n_perms", 37, "n_perms"),
        ("liana_nz_prop", 0.33, "expr_prop"),
        ("min_cells", 7, "min_cells"),
        ("liana_resource", "cellphonedb", "resource_name"),
        ("cell_type_key", "cell_type", "groupby"),
    ],
)
def test_every_liana_cluster_field_reaches_rank_aggregate(
    field, value, backend_kwarg, minimal_spatial_adata
):
    adata = _with_cell_types(minimal_spatial_adata)
    calls: dict = {}
    base = {
        "method": "liana",
        "species": "human",
        "cell_type_key": "cell_type",
        "perform_spatial_analysis": False,
    }
    base[field] = value
    params = CellCommunicationParameters(**base)
    ccc._run_liana_cluster_analysis(adata, params, _Ctx(), _fake_liana(calls, {}))
    assert calls["rank_aggregate"][backend_kwarg] == value


# ---------------------------------------------------------------------------
# CellPhoneDB
# ---------------------------------------------------------------------------


@pytest.mark.asyncio
async def test_every_cellphonedb_field_reaches_the_backend(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = _with_cell_types(minimal_spatial_adata)
    means = pd.DataFrame(
        {"interacting_pair": ["L1^R1"], "T|B": [0.8], "B|T": [0.6]}, index=["p1"]
    )
    pvals = pd.DataFrame({"T|B": [0.001], "B|T": [0.01]}, index=["p1"])
    captured: dict = {}

    def _call(**kwargs):
        captured.update(kwargs)
        return {
            "deconvoluted": pd.DataFrame(),
            "means": means,
            "pvalues": pvals,
            "significant_means": means.copy(),
        }

    monkeypatch.setattr(
        ccc, "require_module", lambda *_a, **_k: SimpleNamespace(call=_call)
    )
    monkeypatch.setattr(ccc, "_ensure_cellphonedb_database", lambda *_a, **_k: "db")

    params = CellCommunicationParameters(
        method="cellphonedb",
        species="human",
        cell_type_key="cell_type",
        cellphonedb_threshold=0.27,
        cellphonedb_iterations=57,  # debug_seed needs at least 50
        cellphonedb_result_precision=4,
        cellphonedb_pvalue=0.04,
        cellphonedb_debug_seed=5,
        cellphonedb_spatial_radius=30.0,
    )
    await ccc._analyze_communication_cellphonedb(adata, params, _Ctx())

    assert captured["threshold"] == 0.27
    assert captured["iterations"] == 57
    assert captured["result_precision"] == 4
    assert captured["pvalue"] == 0.04
    assert captured["debug_seed"] == 5
    # cellphonedb_use_microenvironments (default True) with spatial data
    # passes a microenvironment file.
    assert captured["microenvs_file_path"] is not None


# ---------------------------------------------------------------------------
# FastCCC
# ---------------------------------------------------------------------------


def _patch_fastccc(monkeypatch: pytest.MonkeyPatch, module: object) -> None:
    monkeypatch.setattr(ccc, "require", lambda *_a, **_k: module)
    monkeypatch.setattr(ccc, "_ensure_fastccc_database_dir", lambda _d: "/fake/db")
    monkeypatch.setattr(
        ccc, "_build_fastccc_lri_pair_map", lambda _d: {"L1^R1": "L1^R1"}
    )
    monkeypatch.setattr(
        ccc,
        "get_raw_data_source",
        lambda adata, prefer_complete_genes=True: SimpleNamespace(
            X=sp.csr_matrix(np.asarray(adata.X)), var_names=adata.var_names
        ),
    )


_FASTCCC_STRENGTH = pd.DataFrame({"T|B": [0.5]}, index=["L1^R1"])
_FASTCCC_PVALS = pd.DataFrame({"T|B": [0.01]}, index=["L1^R1"])


@pytest.mark.asyncio
async def test_every_fastccc_single_method_field_reaches_the_backend(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = _with_cell_types(minimal_spatial_adata)
    captured: dict = {}

    def _single(**kwargs):
        captured.update(kwargs)
        return _FASTCCC_STRENGTH, _FASTCCC_PVALS, None

    _patch_fastccc(monkeypatch, SimpleNamespace(statistical_analysis_method=_single))
    params = CellCommunicationParameters(
        method="fastccc",
        species="human",
        cell_type_key="cell_type",
        fastccc_use_cauchy=False,
        fastccc_single_unit_summary="Q3",
        fastccc_complex_aggregation="Average",
        fastccc_lr_combination="Geometric",
        fastccc_min_percentile=0.25,
        fastccc_use_deg=True,
    )
    out = await ccc._analyze_communication_fastccc(adata, params, _Ctx())

    assert captured["single_unit_summary"] == "Q3"
    assert captured["complex_aggregation"] == "Average"
    assert captured["LR_combination"] == "Geometric"
    assert captured["min_percentile"] == 0.25
    assert captured["use_DEG"] is True
    assert captured["meta_key"] == "cell_type"
    assert out.statistics["single_unit_summary"] == "Q3"


@pytest.mark.asyncio
async def test_fastccc_cauchy_reports_that_single_method_fields_are_unused(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch, tmp_path
):
    adata = _with_cell_types(minimal_spatial_adata)
    captured: dict = {}

    def _cauchy(**kwargs):
        captured.update(kwargs)
        out_dir = kwargs["save_path"]
        _FASTCCC_PVALS.to_csv(f"{out_dir}/task_Cauchy_pvals.tsv", sep="\t")
        _FASTCCC_STRENGTH.to_csv(
            f"{out_dir}/task_average_interactions_strength.tsv", sep="\t"
        )

    _patch_fastccc(
        monkeypatch,
        SimpleNamespace(Cauchy_combination_of_statistical_analysis_methods=_cauchy),
    )
    ctx = _Ctx()
    params = CellCommunicationParameters(
        method="fastccc",
        species="human",
        cell_type_key="cell_type",
        fastccc_single_unit_summary="Median",
        fastccc_min_percentile=0.3,
    )
    out = await ccc._analyze_communication_fastccc(adata, params, ctx)

    assert captured["min_percentile"] == 0.3
    assert "single_unit_summary" not in captured
    assert any("fastccc_single_unit_summary" in w for w in ctx.warnings)
    # The stored provenance must not claim the ignored single choice was used.
    assert out.statistics["single_unit_summary"] != "Median"
    assert "Cauchy" in out.statistics["single_unit_summary"]


# ---------------------------------------------------------------------------
# CellChat
# ---------------------------------------------------------------------------


def _install_fake_cellchat(monkeypatch: pytest.MonkeyPatch, prob, pval, names):
    from contextlib import contextmanager

    from chatspatial.utils.dependency_manager import REnvironment

    class _Conv:
        def __add__(self, _other):
            return self

    lookup = {
        "cellchat_genes": [f"gene_{i}" for i in range(6)],
        "n_lr_pairs": np.array([len(names)]),
        "top_pathways": ["P1"],
        "as.data.frame(lr_pairs)": pd.DataFrame({"interaction_name": names}),
        "net$prob": prob,
        "net$pval": pval,
        "dimnames(net$prob)[[3]]": names,
        "rownames(net$prob)": ["T", "B"],
    }
    scripts: list[str] = []

    def _r(code: str):
        key = code.strip()
        if key in lookup:
            return lookup[key]
        scripts.append(code)
        return None

    ro = types.ModuleType("rpy2.robjects")
    ro.r = _r

    @contextmanager
    def _local_context(*, use_rlock: bool = True):
        yield {}

    ro.local_context = _local_context
    ro.default_converter = _Conv()
    ro.numpy2ri = SimpleNamespace(converter=_Conv())
    ro.pandas2ri = SimpleNamespace(converter=_Conv())
    conversion = types.ModuleType("rpy2.robjects.conversion")
    conversion.localconverter = lambda _c: __import__("contextlib").nullcontext()

    class _Lock:
        def __enter__(self):
            return self

        def __exit__(self, *_exc):
            return False

    env = REnvironment(
        robjects=ro,
        pandas2ri=ro.pandas2ri,
        numpy2ri=ro.numpy2ri,
        packages=SimpleNamespace(importr=lambda _p: object()),
        conversion=conversion,
        openrlib=SimpleNamespace(rlock=_Lock()),
        anndata2ri=None,
    )
    monkeypatch.setattr(ccc, "validate_r_environment", lambda *_a, **_k: env)
    monkeypatch.setitem(sys.modules, "rpy2", SimpleNamespace(robjects=ro))
    monkeypatch.setitem(sys.modules, "rpy2.robjects", ro)
    monkeypatch.setitem(sys.modules, "rpy2.robjects.conversion", conversion)
    return scripts


def test_cellchat_top_pairs_follow_probability_and_plot_top_pairs(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = _with_cell_types(minimal_spatial_adata)
    names = ["A_RA", "B_RB", "C_RC"]
    prob = np.zeros((2, 2, 3))
    prob[:, :, 0] = 0.01  # weakest, but first in database order
    prob[:, :, 1] = 0.30  # strongest
    prob[:, :, 2] = 0.10
    pval = np.ones((2, 2, 3))
    pval[0, 1, 1] = 0.01  # B_RB significant in one sender-receiver pair
    pval[1, 0, 1] = 0.01  # ... and another: still one interaction
    pval[0, 0, 2] = 0.01  # C_RC significant
    scripts = _install_fake_cellchat(monkeypatch, prob, pval, names)
    monkeypatch.setattr(ccc, "get_spatial_key", lambda *_a, **_k: None)

    params = CellCommunicationParameters(
        method="cellchat_r",
        species="mouse",
        cell_type_key="cell_type",
        plot_top_pairs=2,
    )
    out = ccc._analyze_communication_cellchat_r(adata, params, _Ctx())

    assert out.top_lr_pairs == [
        ccc.standardize_lr_pair("B_RB"),
        ccc.standardize_lr_pair("C_RC"),
    ]
    # Counted per ligand-receptor pair, never above the number of pairs.
    assert out.n_significant == 2
    assert out.n_significant <= out.n_pairs
    # projectData does not exist in CellChat v2 and its output was never used.
    assert "projectData" not in "\n".join(scripts)


def test_every_cellchat_field_reaches_the_r_calls(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = _with_cell_types(minimal_spatial_adata)
    names = ["A_RA"]
    scripts = _install_fake_cellchat(
        monkeypatch, np.ones((2, 2, 1)), np.ones((2, 2, 1)), names
    )
    monkeypatch.setattr(ccc, "get_spatial_key", lambda *_a, **_k: "spatial")

    params = CellCommunicationParameters(
        method="cellchat_r",
        species="human",
        cell_type_key="cell_type",
        cellchat_db_category="ECM-Receptor",
        cellchat_type="truncatedMean",
        cellchat_trim=0.23,
        cellchat_population_size=False,
        cellchat_min_cells=13,
        cellchat_interaction_range=123.0,
        cellchat_scale_distance=0.07,
        cellchat_contact_range=55.0,
    )
    ccc._analyze_communication_cellchat_r(adata, params, _Ctx())
    joined = "\n".join(scripts)

    for expected in (
        'search = "ECM-Receptor"',
        'type = "truncatedMean"',
        "trim = 0.23",
        "population.size = FALSE",
        "min.cells = 13",
        "interaction.range = 123.0",
        "scale.distance = 0.07",
        "contact.range = 55.0",
    ):
        assert expected in joined, expected


# ---------------------------------------------------------------------------
# Enrichment
# ---------------------------------------------------------------------------


def _patch_enrichment_io(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(enr, "store_analysis_metadata", lambda *_a, **_k: None)
    monkeypatch.setattr(enr, "export_analysis_result", lambda *_a, **_k: None)


@pytest.mark.asyncio
async def test_spatial_enrichmap_names_a_single_gene_list_by_score_keys(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = minimal_spatial_adata.copy()
    adata.obs["batch"] = ["b1", "b2"] * (adata.n_obs // 2)
    adata.obsm["coords"] = adata.obsm["spatial"].copy()
    captured: dict = {}

    def _score(*, adata, score_key, **kwargs):
        captured.update(kwargs, score_key=score_key)
        adata.obs[f"{score_key}_score"] = np.linspace(0, 1, adata.n_obs)

    fake = SimpleNamespace(tl=SimpleNamespace(score=_score))
    monkeypatch.setattr(enr, "require", lambda *_a, **_k: fake)
    _patch_enrichment_io(monkeypatch)
    ctx = _Ctx(adata)

    params = EnrichmentParameters(
        species="human",
        method="spatial_enrichmap",
        gene_sets=["gene_0", "gene_1", "gene_2"],
        score_keys="hypoxia",
        spatial_key="coords",
        n_neighbors=9,
        smoothing=False,
        correct_spatial_covariates=False,
        batch_key="batch",
    )
    out = await enr.analyze_enrichment("d1", ctx, params)

    assert captured["score_key"] == "hypoxia"
    assert "hypoxia_score" in ctx.committed.obs
    assert out.top_gene_sets == ["hypoxia"]
    assert captured["spatial_key"] == "coords"
    assert captured["n_neighbors"] == 9
    assert captured["smoothing"] is False
    assert captured["correct_spatial_covariates"] is False
    assert captured["batch_key"] == "batch"


@pytest.mark.asyncio
async def test_gsea_fields_reach_prerank(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = minimal_spatial_adata.copy()
    adata.var["my_rank"] = np.linspace(-1, 1, adata.n_vars)
    captured: dict = {}

    def _prerank(**kwargs):
        captured.update(kwargs)
        return SimpleNamespace(
            res2d=pd.DataFrame(
                {
                    "Term": ["S"],
                    "ES": [0.5],
                    "NES": [1.5],
                    "NOM p-val": [0.01],
                    "FDR q-val": [0.02],
                }
            )
        )

    monkeypatch.setattr(
        enr, "_get_gseapy", lambda *_a, **_k: SimpleNamespace(prerank=_prerank)
    )
    _patch_enrichment_io(monkeypatch)
    params = EnrichmentParameters(
        species="human",
        method="pathway_gsea",
        gene_sets={"S": [f"gene_{i}" for i in range(12)]},
        score_keys="my_rank",
        n_permutations=77,
        min_genes=3,
        max_genes=40,
    )
    await enr.analyze_enrichment("d1", _Ctx(adata), params)

    assert captured["permutation_num"] == 77
    assert captured["min_size"] == 3
    assert captured["max_size"] == 40
    ranked = captured["rnk"]["score"]
    assert ranked.loc["gene_0"] == pytest.approx(-1.0)


@pytest.mark.asyncio
async def test_enrichr_warns_that_custom_gene_sets_are_not_submitted(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = minimal_spatial_adata.copy()
    captured: dict = {}

    def _enrichr(**kwargs):
        captured.update(kwargs)
        return SimpleNamespace(
            results=pd.DataFrame(
                {
                    "Term": ["T1"],
                    "Combined Score": [3.0],
                    "P-value": [0.001],
                    "Adjusted P-value": [0.01],
                    "Overlap": ["2/10"],
                    "Genes": ["gene_0;gene_1"],
                }
            )
        )

    monkeypatch.setattr(
        enr, "_get_gseapy", lambda *_a, **_k: SimpleNamespace(enrichr=_enrichr)
    )
    _patch_enrichment_io(monkeypatch)
    ctx = _Ctx(adata)
    params = EnrichmentParameters(
        species="mouse",
        method="pathway_enrichr",
        gene_sets={"mine": ["gene_0", "gene_1"]},
        gene_set_database="Reactome_Pathways",
        pvalue_cutoff=0.02,
    )
    await enr.analyze_enrichment("d1", ctx, params)

    assert any("does not use the provided gene_sets" in w for w in ctx.warnings)
    assert captured["organism"] == "mouse"
    assert captured["cutoff"] == 0.02
    assert captured["gene_sets"] == [
        enr.map_gene_set_database_to_enrichr_library("Reactome_Pathways", "mouse")
    ]


# ---------------------------------------------------------------------------
# CNV
# ---------------------------------------------------------------------------


def _cnv_adata(minimal_spatial_adata, chromosomes=None):
    adata = minimal_spatial_adata.copy()
    adata.obs["cell_type"] = ["A"] * 30 + ["B"] * 30
    if chromosomes is None:
        chromosomes = ["chr1"] * 12 + ["chr2"] * 12
    adata.var["chromosome"] = chromosomes
    adata.var["start"] = np.arange(adata.n_vars) * 1000
    adata.var["end"] = adata.var["start"] + 999
    return adata


def _install_fake_infercnvpy(monkeypatch, captured: dict, n_windows: int = 6):
    fake = ModuleType("infercnvpy")

    def _infercnv(adata, **kwargs):
        captured.update(kwargs)
        # Two CNV profiles that the expression matrix does not reflect.
        block = np.zeros((adata.n_obs, n_windows))
        block[:30, : n_windows // 2] = 3.0
        block[30:, n_windows // 2 :] = 3.0
        block += np.random.default_rng(0).normal(0, 0.01, block.shape)
        adata.obsm["X_cnv"] = sp.csr_matrix(block)
        adata.uns["cnv"] = {"chr_pos": {"chr1": 0, "chr2": n_windows // 2}}

    fake.tl = SimpleNamespace(infercnv=_infercnv)
    monkeypatch.setitem(sys.modules, "infercnvpy", fake)
    monkeypatch.setattr(cnv, "require", lambda name, *_a, **_k: sys.modules[name])
    monkeypatch.setattr(cnv, "store_analysis_metadata", lambda *_a, **_k: None)
    monkeypatch.setattr(cnv, "export_analysis_result", lambda *_a, **_k: [])


@pytest.mark.asyncio
async def test_every_infercnvpy_field_reaches_infercnv(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    captured: dict = {}
    _install_fake_infercnvpy(monkeypatch, captured)
    params = CNVParameters(
        reference_key="cell_type",
        reference_categories=["A"],
        window_size=33,
        step=4,
        dynamic_threshold=2.5,
    )
    await cnv.infer_cnv("d1", _Ctx(_cnv_adata(minimal_spatial_adata)), params)

    assert captured["reference_key"] == "cell_type"
    assert captured["reference_cat"] == ["A"]
    assert captured["window_size"] == 33
    assert captured["step"] == 4
    assert captured["dynamic_threshold"] == 2.5


@pytest.mark.asyncio
async def test_cnv_dendrogram_is_built_from_cnv_profiles(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    import scanpy as sc

    _install_fake_infercnvpy(monkeypatch, {})
    real_dendrogram = sc.tl.dendrogram
    seen: dict = {}

    def _spy(adata, **kwargs):
        rep = kwargs.get("use_rep")
        seen["use_rep"] = rep
        seen["rep_width"] = None if rep is None else adata.obsm[rep].shape[1]
        return real_dendrogram(adata, **kwargs)

    monkeypatch.setattr(cnv.sc.tl, "dendrogram", _spy)
    ctx = _Ctx(_cnv_adata(minimal_spatial_adata))
    params = CNVParameters(
        reference_key="cell_type",
        reference_categories=["A"],
        cluster_cells=True,
        dendrogram=True,
    )
    await cnv.infer_cnv("d1", ctx, params)

    assert not [w for w in ctx.warnings if "dendrogram" in w.lower()], ctx.warnings
    assert seen["use_rep"] is not None
    assert seen["rep_width"] == 6  # CNV windows, not genes or expression PCs
    assert "dendrogram_cnv_clusters" in ctx.committed.uns
    assert not [k for k in ctx.committed.obsm if "dendrogram" in k]


@pytest.mark.asyncio
async def test_cnv_dendrogram_without_clustering_is_reported(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    _install_fake_infercnvpy(monkeypatch, {})
    ctx = _Ctx(_cnv_adata(minimal_spatial_adata))
    params = CNVParameters(
        reference_key="cell_type", reference_categories=["A"], dendrogram=True
    )
    await cnv.infer_cnv("d1", ctx, params)
    assert any("cluster_cells=True" in w for w in ctx.warnings)


@pytest.mark.asyncio
async def test_cnv_exclude_chromosomes_with_unmatched_names_is_reported(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    captured: dict = {}
    _install_fake_infercnvpy(monkeypatch, captured)
    adata = _cnv_adata(minimal_spatial_adata, ["1"] * 12 + ["X"] * 12)
    ctx = _Ctx(adata)
    params = CNVParameters(
        reference_key="cell_type",
        reference_categories=["A"],
        exclude_chromosomes=["chrX"],
    )
    await cnv.infer_cnv("d1", ctx, params)
    assert any("chrX" in w and "match no chromosome" in w for w in ctx.warnings)


def test_numbat_t_default_matches_upstream_run_numbat():
    # numbat::run_numbat(t = 1e-05); 0.15 made almost every gene a state switch.
    params = CNVParameters(
        method="numbat", reference_key="cell_type", reference_categories=["A"]
    )
    assert params.numbat_t == pytest.approx(1e-5)
