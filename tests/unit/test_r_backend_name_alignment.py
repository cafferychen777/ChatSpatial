"""Name and observation alignment across R and file-based external backends.

Each backend gets awkward cell-type labels, barcodes or gene names that the
external package rejects, rewrites or re-parses, plus observations or genes the
package drops. Mocked tests replace only the package call and keep
ChatSpatial's own conversion and alignment code real. Tests named ``*_real_*``
run the installed package and skip when it is missing.
"""

from __future__ import annotations

import asyncio
import importlib.util
from contextlib import contextmanager
from pathlib import Path
from types import SimpleNamespace

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from chatspatial.models.data import (
    CellCommunicationParameters,
    PreprocessingParameters,
    SpatialVariableGenesParameters,
)
from chatspatial.tools import cell_communication as ccc
from chatspatial.tools import spatial_genes as sg
from chatspatial.utils.exceptions import DataError, ParameterError, ProcessingError

AWKWARD_LABELS = ["L2/3 IT", "CD4+ T", "B cell", "1_type", "0", "NA"]

# CellChatDB / CellPhoneDB ligands and receptors, plus two housekeeping genes.
LR_GENES = [
    "TGFB1",
    "TGFBR1",
    "TGFBR2",
    "CXCL12",
    "CXCR4",
    "CCL5",
    "CCR5",
    "IL6",
    "IL6R",
    "IL6ST",
    "VEGFA",
    "KDR",
    "FLT1",
    "SPP1",
    "CD44",
    "MIF",
    "CD74",
    "APP",
    "CD47",
    "SIRPA",
    "COL1A1",
    "ITGA1",
    "ITGB1",
    "FN1",
    "GAPDH",
    "ACTB",
]


class DummyCtx:
    def __init__(self, adata=None):
        self.adata = adata
        self.saved_adata = None
        self.warnings: list[str] = []

    async def warning(self, msg: str) -> None:
        self.warnings.append(msg)

    async def info(self, _msg: str) -> None:
        return None

    async def get_adata(self, _data_id: str):
        return self.adata

    async def set_adata(self, _data_id: str, adata) -> None:
        self.saved_adata = adata

    def log_config(self, *_args, **_kwargs) -> None:
        return None


def _require_r_package(package: str) -> None:
    if importlib.util.find_spec("rpy2") is None:
        pytest.skip("rpy2 is not installed")
    try:
        from rpy2.robjects.packages import isinstalled
    except Exception as exc:  # R itself missing or broken
        pytest.skip(f"R is unavailable: {exc}")
    if not isinstalled(package):
        pytest.skip(f"R package {package} is not installed")


def _ccc_adata(labels: list[str], *, n_per: int = 30, barcodes: str = "text"):
    rng = np.random.default_rng(0)
    n_obs = n_per * len(labels)
    X = rng.poisson(2, size=(n_obs, len(LR_GENES))).astype(np.float32)
    for k in range(len(labels)):
        rows = slice(k * n_per, (k + 1) * n_per)
        X[rows, (2 * k) % len(LR_GENES)] += 15
        X[rows, (2 * k + 1) % len(LR_GENES)] += 15
    adata = ad.AnnData(X)
    if barcodes == "numeric":
        adata.obs_names = [f"{i:04d}" for i in range(n_obs)]
    else:
        adata.obs_names = [f"AAAC-{i}" for i in range(n_obs)]
    adata.var_names = LR_GENES
    adata.obs["cell_type"] = pd.Categorical(np.repeat(labels, n_per))
    adata.obsm["spatial"] = rng.uniform(0, 1000, size=(n_obs, 2))
    return adata


# ---------------------------------------------------------------------------
# CellChat (R): setIdent() stops on the label "0"; ChatSpatial prefixes the
# labels for R and must report the user's labels back.
# ---------------------------------------------------------------------------


@pytest.mark.unit
def test_cellchat_r_labels_are_one_to_one_and_only_prefixed_when_needed():
    mapping = ccc._cellchat_r_labels(["0", "L2/3 IT", "cluster_0", "0"])
    assert mapping == {
        "0": "cluster_0",
        "L2/3 IT": "cluster_L2/3 IT",
        "cluster_0": "cluster_cluster_0",
    }
    assert len(set(mapping.values())) == len(mapping)
    assert ccc._cellchat_r_labels(["B cell", "CD4+ T"]) == {
        "B cell": "B cell",
        "CD4+ T": "CD4+ T",
    }


def _install_fake_cellchat(monkeypatch: pytest.MonkeyPatch) -> dict:
    """Fake the R session; CellChat orders groups by its sorted factor levels."""
    session: dict = {}

    def _r(code: str):
        code = code.strip()
        if code == "cellchat_genes":
            return list(LR_GENES)
        if "meta_df" not in session:
            return None
        levels = sorted(set(session["meta_df"]["labels"]))
        k = len(levels)
        answers = {
            "n_lr_pairs": [1],
            "n_significant": [1],
            "top_pathways": ["CXCL"],
            "top_lr": ["CXCL12_CXCR4"],
            "as.data.frame(lr_pairs)": pd.DataFrame(
                {"interaction_name": ["CXCL12_CXCR4"]}
            ),
            "net$prob": np.arange(k * k, dtype=float).reshape(k, k, 1),
            "net$pval": np.zeros((k, k, 1)),
            "dimnames(net$prob)[[3]]": ["CXCL12_CXCR4"],
            "rownames(net$prob)": levels,
        }
        return answers.get(code)

    @contextmanager
    def _local_context(**_kwargs):
        yield session

    env = SimpleNamespace(robjects=SimpleNamespace(r=_r), local_context=_local_context)
    monkeypatch.setattr(ccc, "validate_r_environment", lambda *_a, **_k: env)
    return session


@pytest.mark.unit
def test_cellchat_reports_user_labels_not_r_labels(monkeypatch):
    session = _install_fake_cellchat(monkeypatch)
    adata = _ccc_adata(AWKWARD_LABELS, n_per=5)
    storage = ccc._analyze_communication_cellchat_r(
        adata,
        CellCommunicationParameters(
            method="cellchat_r", species="human", cell_type_key="cell_type"
        ),
        DummyCtx(),
    )

    # R never sees the label "0" ...
    assert "0" not in set(session["meta_df"]["labels"])
    # ... and every per-cell label is still matched to its observation.
    expected = "cluster_" + adata.obs["cell_type"].astype(str)
    assert session["meta_df"]["labels"].tolist() == expected.tolist()
    assert list(session["meta_df"].index) == list(adata.obs_names)
    # Users see their own labels, in the order of the R matrix axes.
    names = storage.method_data["cell_type_names"]
    assert names == [
        label.removeprefix("cluster_")
        for label in sorted("cluster_" + lab for lab in AWKWARD_LABELS)
    ]
    assert set(names) == set(AWKWARD_LABELS)


def test_cellchat_real_r_reports_user_labels():
    _require_r_package("CellChat")
    adata = _ccc_adata(AWKWARD_LABELS)
    storage = ccc._analyze_communication_cellchat_r(
        adata,
        CellCommunicationParameters(
            method="cellchat_r",
            species="human",
            cell_type_key="cell_type",
            cellchat_min_cells=5,
            cellchat_distance_use=False,
        ),
        DummyCtx(),
    )
    names = storage.method_data["cell_type_names"]
    assert set(names) == set(AWKWARD_LABELS)
    assert storage.method_data["prob_matrix"].shape[:2] == (
        len(AWKWARD_LABELS),
        len(AWKWARD_LABELS),
    )


# ---------------------------------------------------------------------------
# CellPhoneDB: inputs cross as text files that CellPhoneDB re-reads with pandas
# type inference ("0001" -> 1, "NA" -> NaN). ChatSpatial writes neutral codes and
# restores the labels on every result table.
# ---------------------------------------------------------------------------


@pytest.mark.unit
def test_cellphonedb_label_codes_restore_pair_and_label_columns():
    codes = ccc._cellphonedb_label_codes(["NA", "1", "L2/3 IT", "NA"])
    assert codes == {"1": "celltype0", "L2/3 IT": "celltype1", "NA": "celltype2"}
    code_to_label = {code: label for label, code in codes.items()}
    table = pd.DataFrame(
        columns=["interacting_pair", "celltype0|celltype2", "celltype1", "gene"]
    )
    restored = ccc._restore_cellphonedb_labels(table, code_to_label)
    assert list(restored.columns) == ["interacting_pair", "1|NA", "L2/3 IT", "gene"]
    assert ccc._restore_cellphonedb_labels(None, code_to_label) is None


def _fake_cellphonedb_module(captured: dict):
    """Imitate CellPhoneDB v5: re-read the text inputs the way it does."""

    def call(**kwargs):
        meta = pd.read_csv(kwargs["meta_file_path"], sep="\t")
        counts = pd.read_csv(kwargs["counts_file_path"], sep="\t", index_col=0)
        if not set(meta["Cell"]).issubset(set(counts.columns)):
            raise ValueError("Invalid Counts data")
        captured["meta"] = meta
        clusters = sorted(meta["cell_type"].astype(str).unique())
        pairs = [f"{a}|{b}" for a in clusters for b in clusters]
        base = {"id_cp_interaction": ["CPI-1"], "interacting_pair": ["CXCL12_CXCR4"]}
        means = pd.DataFrame({**base, **{p: [1.0] for p in pairs}})
        pvalues = pd.DataFrame({**base, **{p: [0.001] for p in pairs}})
        deconvoluted = pd.DataFrame(
            {"gene_name": ["CXCL12"], **{c: [0.5] for c in clusters}}
        )
        return {
            "means": means,
            "pvalues": pvalues,
            "significant_means": means.copy(),
            "deconvoluted": deconvoluted,
        }

    return SimpleNamespace(call=call)


@pytest.mark.unit
async def test_cellphonedb_numeric_barcodes_and_awkward_labels(monkeypatch):
    captured: dict = {}
    monkeypatch.setattr(
        ccc, "require_module", lambda *_a, **_k: _fake_cellphonedb_module(captured)
    )
    monkeypatch.setattr(ccc, "_ensure_cellphonedb_database", lambda _d: "/fake.zip")
    adata = _ccc_adata(AWKWARD_LABELS, n_per=4, barcodes="numeric")

    storage = await ccc._analyze_communication_cellphonedb(
        adata,
        CellCommunicationParameters(
            method="cellphonedb", species="human", cell_type_key="cell_type"
        ),
        DummyCtx(),
    )

    # Labels CellPhoneDB would have re-parsed ("NA", "0", "1_type") survive.
    pair_columns = ccc._cell_pair_columns(storage.results)
    senders = {column.partition("|")[0] for column in pair_columns}
    assert senders == set(AWKWARD_LABELS)
    assert set(ccc._cell_pair_columns(storage.pvalues)) == set(pair_columns)
    deconvoluted = storage.method_data["deconvoluted"]
    assert set(AWKWARD_LABELS).issubset(deconvoluted.columns)
    # Each observation kept its own label across the file boundary.
    codes = ccc._cellphonedb_label_codes(AWKWARD_LABELS)
    expected = [codes[label] for label in adata.obs["cell_type"].astype(str)]
    assert captured["meta"]["cell_type"].tolist() == expected
    ccc._integrate_autocrine_detection(storage, 5)
    assert storage.autocrine.n_loops == 1


@pytest.mark.unit
async def test_cellphonedb_debug_seed_rejects_too_few_iterations(monkeypatch):
    # CellPhoneDB's single-thread loop computes `i % round(iterations / 100)`.
    monkeypatch.setattr(
        ccc, "require_module", lambda *_a, **_k: _fake_cellphonedb_module({})
    )
    with pytest.raises(ParameterError, match="at least 50"):
        await ccc._analyze_communication_cellphonedb(
            _ccc_adata(["A", "B"], n_per=3),
            CellCommunicationParameters(
                method="cellphonedb",
                species="human",
                cell_type_key="cell_type",
                cellphonedb_iterations=10,
                cellphonedb_debug_seed=0,
            ),
            DummyCtx(),
        )


@pytest.mark.unit
@pytest.mark.parametrize("method", ["cellphonedb", "fastccc"])
async def test_pair_column_backends_reject_pipe_in_labels(method):
    adata = _ccc_adata(["A|B", "C"], n_per=3)
    with pytest.raises(ParameterError, match="cannot contain '\\|'"):
        await ccc._validate_ccc_params(
            adata,
            CellCommunicationParameters(
                method=method, species="human", cell_type_key="cell_type"
            ),
            DummyCtx(),
        )


def test_cellphonedb_real_numeric_barcodes_and_awkward_labels():
    if importlib.util.find_spec("cellphonedb") is None:
        pytest.skip("cellphonedb is not installed")
    from chatspatial.config import get_cache_dir

    database = (
        get_cache_dir()
        / "cellphonedb"
        / ccc.CELLPHONEDB_DATABASE_VERSION
        / "cellphonedb.zip"
    )
    if not Path(database).is_file():
        pytest.skip("CellPhoneDB database is not cached (avoids a download)")

    adata = _ccc_adata(AWKWARD_LABELS, n_per=15, barcodes="numeric")
    adata.X = np.log1p(adata.X)
    storage = asyncio.run(
        ccc._analyze_communication_cellphonedb(
            adata,
            CellCommunicationParameters(
                method="cellphonedb",
                species="human",
                cell_type_key="cell_type",
                cellphonedb_iterations=100,
                # Single-threaded: no worker processes on the test machine.
                cellphonedb_debug_seed=0,
            ),
            DummyCtx(),
        )
    )
    senders = {c.partition("|")[0] for c in ccc._cell_pair_columns(storage.results)}
    assert senders == set(AWKWARD_LABELS)


# ---------------------------------------------------------------------------
# Missing cell-type labels: cells without a label (NaN/None/empty) are
# excluded once, at the tool entry, instead of forming a "nan" group.
# ---------------------------------------------------------------------------


def _with_missing_labels(adata: ad.AnnData) -> ad.AnnData:
    labels = adata.obs["cell_type"].astype(object).to_numpy().copy()
    labels[[0, 1]] = np.nan
    labels[2] = None
    labels[3] = ""
    labels[4] = "  "
    adata.obs["cell_type"] = pd.Categorical(labels)
    return adata


def _no_publication(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(
        "chatspatial.utils.adata_utils.store_analysis_metadata",
        lambda *_a, **_k: None,
    )
    monkeypatch.setattr(
        "chatspatial.utils.results_export.export_analysis_result",
        lambda *_a, **_k: [],
    )


@pytest.mark.unit
@pytest.mark.parametrize(
    ("method", "spatial", "expected_missing"),
    [
        ("cellchat_r", False, 5),
        ("cellphonedb", False, 5),
        ("fastccc", False, 5),
        ("liana", False, 5),
        # LIANA's spatial mode scores observations without groups.
        ("liana", True, 0),
    ],
)
def test_exclude_unlabeled_masks_only_label_based_runs(
    method, spatial, expected_missing
):
    adata = _with_missing_labels(_ccc_adata(["A", "B"], n_per=6))
    params = CellCommunicationParameters(
        method=method,
        species="human",
        cell_type_key="cell_type",
        perform_spatial_analysis=spatial,
    )
    mask, n_missing = ccc._exclude_unlabeled(adata, params, None)
    assert n_missing == expected_missing
    if expected_missing:
        assert mask.tolist() == [False] * 5 + [True] * 7
    else:
        assert mask is None


@pytest.mark.unit
def test_exclude_unlabeled_counts_only_inside_the_subset():
    adata = _with_missing_labels(_ccc_adata(["A", "B"], n_per=6))
    params = CellCommunicationParameters(
        method="cellchat_r", species="human", cell_type_key="cell_type"
    )
    subset = np.zeros(adata.n_obs, dtype=bool)
    subset[[0, 6, 7]] = True
    mask, n_missing = ccc._exclude_unlabeled(adata, params, subset)
    assert n_missing == 1
    assert np.flatnonzero(mask).tolist() == [6, 7]

    with pytest.raises(DataError, match="in the selected subset"):
        ccc._exclude_unlabeled(adata, params, np.arange(adata.n_obs) < 3)


@pytest.mark.unit
async def test_cellchat_excludes_unlabeled_cells_and_reports_them(monkeypatch):
    session = _install_fake_cellchat(monkeypatch)
    _no_publication(monkeypatch)
    adata = _with_missing_labels(_ccc_adata(["L2/3 IT", "0"], n_per=6))
    ctx = DummyCtx(adata)

    result = await ccc.analyze_cell_communication(
        "toy",
        ctx,
        CellCommunicationParameters(
            method="cellchat_r", species="human", cell_type_key="cell_type"
        ),
    )

    assert set(session["meta_df"]["labels"]) == {"cluster_L2/3 IT", "cluster_0"}
    assert list(session["meta_df"].index) == list(adata.obs_names[5:])
    assert [w for w in ctx.warnings if "Excluded 5 observations" in w]
    assert result.statistics["n_obs_missing_cell_type"] == 5
    assert result.n_obs_analyzed == adata.n_obs - 5
    stored = ctx.saved_adata.uns["ccc_cellchat_r"]["method_data"]
    assert list(stored["cell_type_names"]) == ["0", "L2/3 IT"]
    # The published dataset keeps every observation.
    assert ctx.saved_adata.n_obs == adata.n_obs


@pytest.mark.unit
async def test_ccc_rejects_dataset_without_any_cell_type_label(monkeypatch):
    _install_fake_cellchat(monkeypatch)
    adata = _ccc_adata(["A"], n_per=4)
    adata.obs["cell_type"] = pd.Categorical([np.nan, None, "", np.nan])
    with pytest.raises(DataError, match="No observations have a label"):
        await ccc.analyze_cell_communication(
            "toy",
            DummyCtx(adata),
            CellCommunicationParameters(
                method="cellchat_r", species="human", cell_type_key="cell_type"
            ),
        )


def test_cellchat_real_r_excludes_unlabeled_cells(monkeypatch):
    _require_r_package("CellChat")
    _no_publication(monkeypatch)
    adata = _with_missing_labels(_ccc_adata(["L2/3 IT", "CD4+ T", "B cell"]))
    ctx = DummyCtx(adata)
    result = asyncio.run(
        ccc.analyze_cell_communication(
            "toy",
            ctx,
            CellCommunicationParameters(
                method="cellchat_r",
                species="human",
                cell_type_key="cell_type",
                cellchat_min_cells=5,
                cellchat_distance_use=False,
            ),
        )
    )
    stored = ctx.saved_adata.uns["ccc_cellchat_r"]["method_data"]
    assert set(stored["cell_type_names"]) == {"L2/3 IT", "CD4+ T", "B cell"}
    assert result.statistics["n_obs_missing_cell_type"] == 5


def test_cellphonedb_real_excludes_unlabeled_cells(monkeypatch):
    if importlib.util.find_spec("cellphonedb") is None:
        pytest.skip("cellphonedb is not installed")
    from chatspatial.config import get_cache_dir

    database = (
        get_cache_dir()
        / "cellphonedb"
        / ccc.CELLPHONEDB_DATABASE_VERSION
        / "cellphonedb.zip"
    )
    if not Path(database).is_file():
        pytest.skip("CellPhoneDB database is not cached (avoids a download)")
    _no_publication(monkeypatch)
    adata = _with_missing_labels(_ccc_adata(["L2/3 IT", "CD4+ T", "B cell"]))
    adata.X = np.log1p(adata.X)
    ctx = DummyCtx(adata)
    result = asyncio.run(
        ccc.analyze_cell_communication(
            "toy",
            ctx,
            CellCommunicationParameters(
                method="cellphonedb",
                species="human",
                cell_type_key="cell_type",
                cellphonedb_iterations=100,
                cellphonedb_debug_seed=0,
            ),
        )
    )
    stored = ctx.saved_adata.uns["ccc_cellphonedb"]
    senders = {c.partition("|")[0] for c in ccc._cell_pair_columns(stored["results"])}
    assert senders == {"L2/3 IT", "CD4+ T", "B cell"}
    assert result.statistics["n_obs_missing_cell_type"] == 5
    assert result.statistics["n_cell_types"] == 3


# ---------------------------------------------------------------------------
# SPARK-X (R): sparkx() drops all-zero spots and then all-zero genes before
# testing, so res_mtest rows are matched to genes by row name.
# ---------------------------------------------------------------------------


@pytest.mark.unit
def test_align_sparkx_results_matches_by_name_when_genes_are_dropped():
    tested = ["HLA-A", "1-Mar", "gene/x", "gene x", "CD4+"]
    # SPARK-X dropped "1-Mar" and returned the rest.
    out = sg._align_sparkx_results(
        tested,
        ["HLA-A", "gene/x", "gene x", "CD4+"],
        [0.1, 0.2, 0.3, 0.4],
        [1, 2, 3, 4],
    )
    assert out["gene"].tolist() == ["HLA-A", "gene/x", "gene x", "CD4+"]
    assert dict(zip(out["gene"], out["pvalue"], strict=True))["gene/x"] == 0.2
    with pytest.raises(ProcessingError, match="do not match the tested genes"):
        sg._align_sparkx_results(tested, ["NAgene"], [0.1], [0.1])
    with pytest.raises(ProcessingError, match="row names do not match"):
        sg._align_sparkx_results(tested, ["HLA-A"], [0.1, 0.2], [0.1, 0.2])


def test_sparkx_real_r_drops_zero_genes_and_rows_are_named():
    """The R behavior the name alignment depends on."""
    _require_r_package("SPARK")
    import rpy2.robjects as ro

    with ro.default_converter.context():
        ro.r(
            """
            set.seed(1)
            m <- matrix(rpois(5 * 40, 3), 5, 40)
            m[2, ] <- 0
            rownames(m) <- c("HLA-A", "1-Mar", "gene/x", "gene x", "CD4+")
            colnames(m) <- paste0("s", 1:40)
            loc <- data.frame(x = runif(40), y = runif(40))
            invisible(capture.output(
                res <- SPARK::sparkx(m, loc, numCores = 1, option = "single")
            ))
            """
        )
        rows = [str(x) for x in ro.r("rownames(res$res_mtest)")]
    assert rows == ["HLA-A", "gene/x", "gene x", "CD4+"]


async def test_sparkx_real_r_end_to_end_keeps_gene_identity(monkeypatch):
    _require_r_package("SPARK")
    rng = np.random.default_rng(3)
    n_spots = 120
    coords = rng.uniform(0, 10, size=(n_spots, 2))
    genes = ["HLA-A", "1-Mar", "gene/x", "gene x", "CD4+", "G6", "G7", "G8"]
    X = rng.poisson(3, size=(n_spots, len(genes))).astype(np.float32)
    # Only "gene x" (fourth column) follows the x coordinate.
    X[:, 3] = rng.poisson(1 + 3 * coords[:, 0])
    adata = ad.AnnData(X)
    adata.var_names = genes
    adata.obs_names = [f"{i:04d}" for i in range(n_spots)]
    adata.obsm["spatial"] = coords
    monkeypatch.setattr(
        "chatspatial.utils.results_export.export_analysis_result",
        lambda *_a, **_k: [],
    )

    result = await sg._identify_spatial_genes_sparkx(
        "toy",
        adata,
        SpatialVariableGenesParameters(
            method="sparkx",
            spatial_key="spatial",
            test_only_hvg=False,
            warn_housekeeping=False,
            sparkx_option="single",
        ),
        DummyCtx(),
    )
    assert result.n_genes_analyzed == len(genes)
    assert adata.var["sparkx_pval"].idxmin() == "gene x"


# ---------------------------------------------------------------------------
# SCTransform (R): vst() drops genes detected in fewer than 5 cells and stops
# on cells without counts.
# ---------------------------------------------------------------------------


def _sct_adata() -> ad.AnnData:
    rng = np.random.default_rng(1)
    X = rng.poisson(3, size=(80, 40)).astype(np.float32)
    X[:, :3] = 0
    X[:2, :3] = 1  # three genes seen in only two cells
    adata = ad.AnnData(X)
    names = [f"G{i}" for i in range(40)]
    names[3:8] = ["HLA-A", "1-Mar", "gene/x", "gene x", "CD4+"]
    adata.var_names = names
    adata.obs_names = [f"{i:04d}" for i in range(80)]
    return adata


async def test_sctransform_real_r_warns_about_dropped_genes():
    _require_r_package("sctransform")
    adata = _sct_adata()
    ctx = DummyCtx(adata)
    from chatspatial.tools.preprocessing import preprocess_data

    await preprocess_data(
        "toy",
        ctx,
        PreprocessingParameters(
            normalization="sct",
            filter_genes_min_cells=1,
            filter_cells_min_genes=1,
            filter_mito_pct=None,
            remove_mito_genes=False,
            scale=False,
        ),
    )
    saved = ctx.saved_adata
    assert saved.uns["sctransform"]["n_genes_filtered_by_sct"] == 3
    assert any("SCTransform removed 3 of 40 genes" in w for w in ctx.warnings)
    assert {"HLA-A", "1-Mar", "gene/x", "gene x", "CD4+"}.issubset(saved.var_names)
    assert list(saved.obs_names) == list(adata.obs_names)


async def test_sctransform_real_r_rejects_cells_without_counts():
    _require_r_package("sctransform")
    adata = _sct_adata()
    adata.X[5, :] = 0
    from chatspatial.tools.preprocessing import preprocess_data

    with pytest.raises(DataError, match="1 observations with zero total counts"):
        await preprocess_data(
            "toy",
            DummyCtx(adata),
            PreprocessingParameters(
                normalization="sct",
                filter_genes_min_cells=1,
                filter_cells_min_genes=None,
                filter_mito_pct=None,
                remove_mito_genes=False,
                scale=False,
            ),
        )
