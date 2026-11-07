"""Each backend receives the expression scale it documents, whatever the input.

``preprocess_data`` defaults to Pearson residuals: signed values in ``adata.X``,
counts in ``adata.raw`` and ``layers['counts']``. A backend that reads
``adata.X`` directly, or follows scanpy in assuming ``adata.raw`` is
log-normalized, then receives residuals or counts. These tests run the real
preprocessing on a toy dataset and assert the matrix each backend is handed:

* log-normalized expression for LIANA+, CellPhoneDB, CellChat, FastCCC,
  scanpy's rank tests, GSEA signal-to-noise, ssGSEA, EnrichMap and infercnvpy;
* integer counts for PyDESeq2, pseudobulk condition comparison and Numbat.

They cover three states: default preprocessing (Pearson residuals), log
normalization, and no preprocessing (counts in ``adata.X``). Heavy backends are
replaced by capturing fakes.
"""

from __future__ import annotations

import asyncio
import sys
from types import ModuleType, SimpleNamespace

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from chatspatial.models.data import (
    CellCommunicationParameters,
    CNVParameters,
    ConditionComparisonParameters,
    DifferentialExpressionParameters,
    PreprocessingParameters,
)
from chatspatial.tools import cell_communication as ccc
from chatspatial.tools import cnv_analysis as cnv
from chatspatial.tools import condition_comparison as cond
from chatspatial.tools import differential as de
from chatspatial.tools import enrichment as enr
from chatspatial.tools.preprocessing import preprocess_data
from chatspatial.utils import adata_utils
from chatspatial.utils.exceptions import ChatSpatialError, DataError

N_CELLS = 64
N_GENES = 150
pytestmark = pytest.mark.unit

STATES = ("pearson_residuals", "log", "unprocessed")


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

    async def info(self, _msg):
        return None

    def log_config(self, *_args, **_kwargs):
        return None


class _Stop(Exception):
    """Raised by a fake backend once it has captured its input."""


def _toy_counts() -> ad.AnnData:
    rng = np.random.default_rng(11)
    counts = rng.negative_binomial(2, 0.3, size=(N_CELLS, N_GENES)).astype(np.float32)
    # Depth differs between cells, so normalized and raw values differ.
    counts[: N_CELLS // 2] *= 3
    adata = ad.AnnData(counts)
    adata.var_names = [f"G{i}" for i in range(N_GENES)]
    adata.obs_names = [f"c{i}" for i in range(N_CELLS)]
    half = N_CELLS // 2
    quarter = N_CELLS // 4
    adata.obs["cell_type"] = pd.Categorical((["A"] * quarter + ["B"] * quarter) * 2)
    adata.obs["condition"] = pd.Categorical(["treat"] * half + ["ctrl"] * half)
    adata.obs["sample"] = pd.Categorical(
        [f"s{i // (N_CELLS // 8)}" for i in range(N_CELLS)]
    )
    adata.obsm["spatial"] = rng.uniform(0, 100, size=(N_CELLS, 2))
    return adata


def _prepared(state: str) -> ad.AnnData:
    """Return the toy data after the given preprocessing state."""
    adata = _toy_counts()
    if state == "unprocessed":
        return adata
    ctx = _Ctx(adata)
    params = PreprocessingParameters(normalization=state, filter_mito_pct=None)
    asyncio.run(preprocess_data("toy", ctx, params))
    return ctx.adata


def _counts_frame(adata: ad.AnnData) -> pd.DataFrame:
    """The counts behind ``adata``, cells x genes."""
    if adata.raw is not None:
        X, genes = adata.raw.X, adata.raw.var_names
    else:
        X, genes = adata.X, adata.var_names
    X = X.toarray() if sparse.issparse(X) else np.asarray(X)
    return pd.DataFrame(X, index=adata.obs_names, columns=genes)


def _expected_log(adata: ad.AnnData) -> pd.DataFrame:
    counts = _counts_frame(adata)
    return np.log1p(counts.div(counts.sum(axis=1), axis=0) * 1e4)


def _assert_log_normalized(X, genes, adata: ad.AnnData, cells=None) -> None:
    """X (cells x genes) is log1p(CP10k) of the counts behind adata."""
    X = X.toarray() if sparse.issparse(X) else np.asarray(X, dtype=float)
    assert X.min() >= 0, "backend received negative values"
    assert X.max() < 14, "backend received counts, not log expression"
    expected = _expected_log(adata)
    if cells is not None:
        expected = expected.loc[list(cells)]
    expected = expected.loc[:, list(genes)].to_numpy()
    np.testing.assert_allclose(X, expected, rtol=1e-4, atol=1e-4)


def _residuals_only() -> ad.AnnData:
    """Pearson residuals with the counts discarded."""
    adata = _prepared("pearson_residuals")
    del adata.layers["counts"]
    adata.raw = None
    assert np.asarray(adata.X).min() < 0
    return adata


def _ccc_params(method: str, **kwargs) -> CellCommunicationParameters:
    return CellCommunicationParameters(
        method=method, species="human", cell_type_key="cell_type", **kwargs
    )


# ---------------------------------------------------------------------------
# Cell communication
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("state", STATES)
def test_liana_cluster_scores_log_normalized_counts(state):
    adata = _prepared(state)
    captured: dict = {}

    def _rank_aggregate(data, **kwargs):
        captured["X"] = data.X.copy()
        captured["genes"] = list(data.var_names)
        captured["use_raw"] = kwargs["use_raw"]
        data.uns["liana_res"] = pd.DataFrame(
            {
                "source": ["A"],
                "target": ["B"],
                "ligand_complex": ["G1"],
                "receptor_complex": ["G2"],
                "magnitude_rank": [0.01],
            }
        )

    li = SimpleNamespace(mt=SimpleNamespace(rank_aggregate=_rank_aggregate))
    out = ccc._run_liana_cluster_analysis(
        adata, _ccc_params("liana", perform_spatial_analysis=False), _Ctx(), li
    )

    # use_raw=True would read adata.raw, which holds counts here.
    assert captured["use_raw"] is False
    _assert_log_normalized(captured["X"], captured["genes"], adata)
    assert out.statistics["expression_source"].startswith("log1p-normalized")


@pytest.mark.parametrize("state", STATES)
def test_liana_bivariate_scores_log_normalized_counts(state):
    adata = _prepared(state)
    adata.obsp["spatial_connectivities"] = sparse.eye(adata.n_obs, format="csr")
    captured: dict = {}

    def _bivariate(data, **kwargs):
        captured["X"] = data.X.copy()
        captured["genes"] = list(data.var_names)
        captured["use_raw"] = kwargs["use_raw"]
        captured["has_graph"] = "spatial_connectivities" in data.obsp
        raise _Stop

    li = SimpleNamespace(mt=SimpleNamespace(bivariate=_bivariate))
    with pytest.raises(_Stop):
        ccc._run_liana_spatial_analysis(adata, _ccc_params("liana"), _Ctx(), li)

    assert captured["use_raw"] is False
    assert captured["has_graph"]
    _assert_log_normalized(captured["X"], captured["genes"], adata)


def test_liana_refuses_residuals_without_counts():
    li = SimpleNamespace(mt=SimpleNamespace(rank_aggregate=None))
    with pytest.raises(DataError, match="negative values"):
        ccc._run_liana_cluster_analysis(
            _residuals_only(),
            _ccc_params("liana", perform_spatial_analysis=False),
            _Ctx(),
            li,
        )


def _install_fake_cellphonedb(monkeypatch, captured: dict) -> None:
    def _call(**kwargs):
        table = pd.read_csv(kwargs["counts_file_path"], sep="\t", index_col=0)
        captured["counts"] = table.T  # cells x genes
        raise _Stop

    fake = SimpleNamespace(call=_call)
    monkeypatch.setattr(ccc, "require_module", lambda *_a, **_k: fake)
    monkeypatch.setattr(ccc, "_ensure_cellphonedb_database", lambda _d: "/fake/db")


@pytest.mark.parametrize("state", STATES)
def test_cellphonedb_counts_file_is_log_normalized(monkeypatch, state):
    adata = _prepared(state)
    captured: dict = {}
    _install_fake_cellphonedb(monkeypatch, captured)

    with pytest.raises(ChatSpatialError):
        asyncio.run(
            ccc._analyze_communication_cellphonedb(
                adata,
                _ccc_params("cellphonedb", cellphonedb_use_microenvironments=False),
                _Ctx(),
            )
        )

    table = captured["counts"]
    # Cells cross the file boundary as neutral codes "cell<i>", in obs order.
    cells = [adata.obs_names[int(code.removeprefix("cell"))] for code in table.index]
    _assert_log_normalized(table.to_numpy(), table.columns, adata, cells=cells)


def test_cellphonedb_refuses_residuals_without_counts(monkeypatch):
    captured: dict = {}
    _install_fake_cellphonedb(monkeypatch, captured)
    with pytest.raises(DataError, match="negative values"):
        asyncio.run(
            ccc._analyze_communication_cellphonedb(
                _residuals_only(),
                _ccc_params("cellphonedb", cellphonedb_use_microenvironments=False),
                _Ctx(),
            )
        )
    assert "counts" not in captured


@pytest.mark.parametrize("state", STATES)
def test_cellchat_receives_log_normalized_counts(monkeypatch, state):
    adata = _prepared(state)
    captured: dict = {}
    real_view = ccc.build_nonnegative_log_view

    def _recording_view(*args, **kwargs):
        view, source = real_view(*args, **kwargs)
        captured["view"] = view
        return view, source

    def _stop(*_args, **_kwargs):
        raise _Stop

    monkeypatch.setattr(ccc, "build_nonnegative_log_view", _recording_view)
    monkeypatch.setattr(ccc, "validate_r_environment", _stop)

    with pytest.raises((_Stop, ChatSpatialError)):
        ccc._analyze_communication_cellchat_r(adata, _ccc_params("cellchat_r"), _Ctx())

    view = captured["view"]
    _assert_log_normalized(view.X, view.var_names, adata)


def test_cellchat_refuses_residuals_instead_of_clipping(monkeypatch):
    monkeypatch.setattr(
        ccc,
        "validate_r_environment",
        lambda *_a, **_k: pytest.fail("CellChat must not run on residuals"),
    )
    with pytest.raises(DataError, match="negative values"):
        ccc._analyze_communication_cellchat_r(
            _residuals_only(), _ccc_params("cellchat_r"), _Ctx()
        )


def _install_fake_fastccc(monkeypatch, captured: dict) -> None:
    def _statistical_analysis_method(**kwargs):
        saved = ad.read_h5ad(kwargs["counts_file_path"])
        captured["X"] = saved.X
        captured["genes"] = list(saved.var_names)
        captured["cells"] = list(saved.obs_names)
        frame = pd.DataFrame({"A|B": [0.5]}, index=["G1^G2"])
        return frame, frame * 0 + 0.01, frame

    fastccc = ModuleType("fastccc")
    fastccc.statistical_analysis_method = _statistical_analysis_method
    monkeypatch.setattr(ccc, "require", lambda *_a, **_k: fastccc)
    monkeypatch.setattr(ccc, "_ensure_fastccc_database_dir", lambda _d: "/fake")
    monkeypatch.setattr(ccc, "_build_fastccc_lri_pair_map", lambda _d: {})


@pytest.mark.parametrize("state", STATES)
def test_fastccc_receives_log_normalized_counts(monkeypatch, state):
    adata = _prepared(state)
    captured: dict = {}
    _install_fake_fastccc(monkeypatch, captured)

    asyncio.run(
        ccc._analyze_communication_fastccc(
            adata, _ccc_params("fastccc", fastccc_use_cauchy=False), _Ctx()
        )
    )

    _assert_log_normalized(
        captured["X"], captured["genes"], adata, cells=captured["cells"]
    )


def test_fastccc_refuses_residuals_without_counts(monkeypatch):
    captured: dict = {}
    _install_fake_fastccc(monkeypatch, captured)
    with pytest.raises(DataError, match="negative values"):
        asyncio.run(
            ccc._analyze_communication_fastccc(
                _residuals_only(),
                _ccc_params("fastccc", fastccc_use_cauchy=False),
                _Ctx(),
            )
        )
    assert "X" not in captured


# ---------------------------------------------------------------------------
# Differential expression and condition comparison
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("state", STATES)
@pytest.mark.parametrize("method", ["wilcoxon", "t-test", "logreg"])
def test_rank_tests_run_on_log_normalized_counts(monkeypatch, state, method):
    adata = _prepared(state)
    captured: dict = {}
    real_rank = de.sc.tl.rank_genes_groups

    def _recording_rank(data, *args, **kwargs):
        captured["X"] = data.X.copy()
        captured["genes"] = list(data.var_names)
        captured["cells"] = list(data.obs_names)
        captured["use_raw"] = kwargs.get("use_raw")
        return real_rank(data, *args, **kwargs)

    monkeypatch.setattr(de.sc.tl, "rank_genes_groups", _recording_rank)
    params = DifferentialExpressionParameters(group_key="cell_type", method=method)
    asyncio.run(de.differential_expression("toy", _Ctx(adata), params))

    assert captured["use_raw"] is False
    _assert_log_normalized(
        captured["X"], captured["genes"], adata, cells=captured["cells"]
    )


def _expected_pseudobulk(adata: ad.AnnData, groups: list[str]) -> pd.DataFrame:
    counts = _counts_frame(adata)
    keep = adata.obs["condition"].isin(groups).to_numpy()
    return counts.loc[keep].groupby(adata.obs["sample"].to_numpy()[keep]).sum()


def _assert_pseudobulk_counts(counts_df: pd.DataFrame, adata: ad.AnnData) -> None:
    values = counts_df.to_numpy()
    assert np.issubdtype(values.dtype, np.integer)
    assert values.min() >= 0
    expected = _expected_pseudobulk(adata, ["treat", "ctrl"])
    # Row labels embed the sample; order rows by it before comparing.
    observed = counts_df.copy()
    observed.index = [
        next(s for s in expected.index if str(s) in str(label))
        for label in observed.index
    ]
    observed = observed.sort_index()
    np.testing.assert_array_equal(
        observed.to_numpy(),
        expected.loc[observed.index, list(observed.columns)].to_numpy(),
    )


@pytest.mark.parametrize("state", STATES)
def test_pydeseq2_aggregates_integer_counts(monkeypatch, state):
    adata = _prepared(state)
    captured: dict = {}

    def _deseq_dataset(*, counts, **_kwargs):
        captured["counts"] = counts
        raise _Stop

    fake = SimpleNamespace(
        DeseqDataSet=_deseq_dataset,
        DeseqStats=None,
        DefaultInference=lambda n_cpus=None: None,
    )
    monkeypatch.setattr(de, "require_module", lambda *_a, **_k: fake)
    params = DifferentialExpressionParameters(
        group_key="condition",
        group1="treat",
        group2="ctrl",
        method="pydeseq2",
        sample_key="sample",
    )

    with pytest.raises((_Stop, ChatSpatialError)):
        asyncio.run(de.differential_expression("toy", _Ctx(adata), params))

    _assert_pseudobulk_counts(captured["counts"], adata)


@pytest.mark.parametrize("state", STATES)
def test_condition_comparison_aggregates_integer_counts(monkeypatch, state):
    adata = _prepared(state)
    captured: dict = {}

    def _run_deseq2(counts_df, *_args, **_kwargs):
        captured["counts"] = counts_df
        raise _Stop

    monkeypatch.setattr(cond, "_run_deseq2", _run_deseq2)
    params = ConditionComparisonParameters(
        condition_key="condition",
        condition1="treat",
        condition2="ctrl",
        sample_key="sample",
        min_cells_per_sample=2,
    )

    with pytest.raises((_Stop, ChatSpatialError)):
        asyncio.run(cond.compare_conditions("toy", _Ctx(adata), params))

    _assert_pseudobulk_counts(captured["counts"], adata)


def test_condition_comparison_refuses_residuals_without_counts(monkeypatch):
    monkeypatch.setattr(
        cond, "_run_deseq2", lambda *_a, **_k: pytest.fail("DESeq2 ran on residuals")
    )
    params = ConditionComparisonParameters(
        condition_key="condition",
        condition1="treat",
        condition2="ctrl",
        sample_key="sample",
        min_cells_per_sample=2,
    )
    with pytest.raises(DataError, match="No raw integer counts"):
        asyncio.run(cond.compare_conditions("toy", _Ctx(_residuals_only()), params))


# ---------------------------------------------------------------------------
# Enrichment
# ---------------------------------------------------------------------------


def _fake_gseapy(captured: dict) -> SimpleNamespace:
    def _prerank(*, rnk, **_kwargs):
        captured["ranking"] = rnk["score"]
        raise _Stop

    def _ssgsea(*, data, **_kwargs):
        captured["ssgsea"] = data  # genes x cells
        raise _Stop

    return SimpleNamespace(prerank=_prerank, ssgsea=_ssgsea)


@pytest.mark.parametrize("state", STATES)
def test_gsea_signal_to_noise_ranks_log_normalized_expression(monkeypatch, state):
    adata = _prepared(state)
    adata.obs["group"] = adata.obs["condition"].astype(str)
    captured: dict = {}
    monkeypatch.setattr(enr, "_get_gseapy", lambda _ctx=None: _fake_gseapy(captured))

    with pytest.raises((_Stop, ChatSpatialError)):
        enr.perform_gsea(adata, {"set": ["G1", "G2"]}, method="signal_to_noise")

    expression = _expected_log(adata)
    groups = adata.obs["group"].unique()
    first = (adata.obs["group"] == groups[0]).to_numpy()
    mean1, mean2 = expression[first].mean(), expression[~first].mean()
    std1 = np.maximum(expression[first].std(ddof=1), 0.2 * mean1.abs())
    std2 = np.maximum(expression[~first].std(ddof=1), 0.2 * mean2.abs())
    expected = (mean1 - mean2) / (std1 + std2)

    ranking = captured["ranking"]
    np.testing.assert_allclose(
        ranking.to_numpy(), expected.loc[ranking.index].to_numpy(), rtol=1e-3
    )


@pytest.mark.parametrize("state", STATES)
def test_ssgsea_ranks_log_normalized_expression(monkeypatch, state):
    adata = _prepared(state)
    captured: dict = {}
    monkeypatch.setattr(enr, "_get_gseapy", lambda _ctx=None: _fake_gseapy(captured))

    with pytest.raises((_Stop, ChatSpatialError)):
        enr.perform_ssgsea(adata, {"set": ["G1", "G2"]})

    table = captured["ssgsea"].T  # cells x genes
    _assert_log_normalized(table.to_numpy(), table.columns, adata, cells=table.index)


@pytest.mark.parametrize("state", STATES)
def test_enrichmap_scores_log_normalized_expression(monkeypatch, state):
    adata = _prepared(state)
    captured: dict = {}

    def _score(*, adata, score_key, **_kwargs):
        captured["X"] = adata.X.copy()
        captured["genes"] = list(adata.var_names)
        captured["has_spatial"] = "spatial" in adata.obsm
        adata.obs[f"{score_key}_score"] = np.linspace(0, 1, adata.n_obs)
        adata.uns.setdefault("gene_contributions", {})[score_key] = {}

    fake = SimpleNamespace(tl=SimpleNamespace(score=_score))
    monkeypatch.setattr(enr, "require", lambda *_a, **_k: fake)
    monkeypatch.setattr(enr, "export_analysis_result", lambda *_a, **_k: [])
    ctx = _Ctx(adata)

    asyncio.run(enr.perform_spatial_enrichment("toy", ctx, {"sig": ["G1", "G2", "G3"]}))

    assert captured["has_spatial"]
    _assert_log_normalized(captured["X"], captured["genes"], adata)
    # Scores are written back to the dataset, not left on the view.
    assert "sig_score" in ctx.adata.obs
    assert "sig" in ctx.adata.uns["gene_contributions"]


def test_enrichmap_refuses_residuals_without_counts(monkeypatch):
    fake = SimpleNamespace(
        tl=SimpleNamespace(score=lambda **_k: pytest.fail("ran on residuals"))
    )
    monkeypatch.setattr(enr, "require", lambda *_a, **_k: fake)
    with pytest.raises(DataError, match="negative values"):
        asyncio.run(
            enr.perform_spatial_enrichment(
                "toy", _Ctx(_residuals_only()), {"sig": ["G1", "G2"]}
            )
        )


# ---------------------------------------------------------------------------
# CNV
# ---------------------------------------------------------------------------


def _with_positions(adata: ad.AnnData) -> ad.AnnData:
    half = adata.n_vars // 2
    adata.var["chromosome"] = ["chr1"] * half + ["chr2"] * (adata.n_vars - half)
    adata.var["start"] = np.arange(adata.n_vars) * 1000
    adata.var["end"] = adata.var["start"] + 999
    return adata


def _cnv_params(method: str) -> CNVParameters:
    return CNVParameters(
        method=method,
        reference_key="cell_type",
        reference_categories=["A"],
        cluster_cells=False,
        dendrogram=False,
    )


@pytest.mark.parametrize("state", STATES)
def test_infercnvpy_receives_log_normalized_expression(monkeypatch, state):
    adata = _with_positions(_prepared(state))
    captured: dict = {}

    def _infercnv(data, **_kwargs):
        captured["X"] = data.X.copy()
        captured["genes"] = list(data.var_names)
        raise _Stop

    infercnvpy = ModuleType("infercnvpy")
    infercnvpy.tl = SimpleNamespace(infercnv=_infercnv)
    monkeypatch.setitem(sys.modules, "infercnvpy", infercnvpy)
    monkeypatch.setattr(cnv, "require", lambda *_a, **_k: infercnvpy)

    with pytest.raises((_Stop, ChatSpatialError)):
        asyncio.run(cnv.infer_cnv("toy", _Ctx(adata), _cnv_params("infercnvpy")))

    _assert_log_normalized(captured["X"], captured["genes"], adata)


def test_infercnvpy_refuses_residuals_without_counts(monkeypatch):
    adata = _with_positions(_residuals_only())
    infercnvpy = ModuleType("infercnvpy")
    infercnvpy.tl = SimpleNamespace(
        infercnv=lambda *_a, **_k: pytest.fail("ran on residuals")
    )
    monkeypatch.setitem(sys.modules, "infercnvpy", infercnvpy)
    monkeypatch.setattr(cnv, "require", lambda *_a, **_k: infercnvpy)
    with pytest.raises(DataError, match="negative values"):
        asyncio.run(cnv.infer_cnv("toy", _Ctx(adata), _cnv_params("infercnvpy")))


@pytest.mark.parametrize("state", STATES)
def test_numbat_receives_integer_counts(monkeypatch, state):
    adata = _prepared(state)
    adata.uns["numbat_allele_data_raw"] = pd.DataFrame(
        {
            "cell": [adata.obs_names[0]],
            "snp_id": ["1_100_A_G"],
            "CHROM": [1],
            "POS": [100],
            "cM": [0.1],
            "REF": ["A"],
            "ALT": ["G"],
            "AD": [3],
            "DP": [5],
            "GT": ["1|0"],
            "gene": ["G1"],
        }
    )
    captured: dict = {}
    real_source = adata_utils.get_raw_data_source

    def _recording_source(*args, **kwargs):
        result = real_source(*args, **kwargs)
        captured["X"] = result.X
        captured["genes"] = list(result.var_names)
        return result

    def _stop(*_args, **_kwargs):
        raise _Stop

    monkeypatch.setattr(adata_utils, "get_raw_data_source", _recording_source)
    monkeypatch.setattr(cnv, "validate_r_environment", _stop)

    with pytest.raises((_Stop, ChatSpatialError)):
        asyncio.run(cnv.infer_cnv("toy", _Ctx(adata), _cnv_params("numbat")))

    X = captured["X"]
    X = X.toarray() if sparse.issparse(X) else np.asarray(X)
    np.testing.assert_array_equal(
        X, _counts_frame(adata).loc[:, captured["genes"]].to_numpy()
    )
