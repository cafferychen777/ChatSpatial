"""Audit fixes in cell communication and enrichment.

Autocrine loops are checked on hand-built CellChat matrices, ORA p-values
against scipy's Fisher exact test, the GSEA signal-to-noise ranking against
GSEA.GeneRanking's formula, and each speed change against the code it
replaced, which must produce the same output.
"""

from __future__ import annotations

import csv

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp
from scipy import stats

from chatspatial.tools import cell_communication as ccc
from chatspatial.tools import enrichment as enr
from chatspatial.utils.adata_utils import to_dense
from chatspatial.utils.exceptions import ParameterError

pytestmark = pytest.mark.unit


# ---------------------------------------------------------------------------
# ORA: contingency counts without scanning the background per gene set
# ---------------------------------------------------------------------------


def test_ora_pvalues_match_fisher_exact_on_explicit_sets():
    rng = np.random.default_rng(0)
    genes = [f"G{i}" for i in range(300)]
    adata = ad.AnnData(rng.poisson(1, size=(20, 300)).astype(np.float32))
    adata.var_names = genes
    query = genes[:40]
    gene_sets = {
        "enriched": genes[:15] + genes[200:215],
        "random": list(rng.choice(genes, 25, replace=False)),
        "partly_absent": genes[30:50] + [f"ABSENT{i}" for i in range(10)],
    }

    result = enr.perform_ora(
        adata, gene_sets, gene_list=query, min_size=5, max_size=500
    )

    assert result.n_gene_sets == len(gene_sets)
    background = set(genes)
    query_set = set(query)
    for name, members in gene_sets.items():
        gs = set(members) & background
        a = len(query_set & gs)
        b = len(query_set - gs)
        c = len(gs - query_set)
        d = len(background - query_set - gs)
        _, expected = stats.fisher_exact([[a, b], [c, d]], alternative="greater")
        stored = adata.uns["ora_results"].set_index("pathway").loc[name, "pvalue"]
        assert stored == expected


# ---------------------------------------------------------------------------
# LIANA pair labels: same strings as the per-row f-string they replace
# ---------------------------------------------------------------------------


def test_liana_pair_labels_match_row_formatting():
    liana_res = pd.DataFrame(
        {
            "ligand_complex": pd.Categorical(["CXCL12", "HLA-A", "CXCL12"]),
            "receptor_complex": ["CXCR4", "KIR2DL1", "ACKR3_CXCR4"],
            "magnitude_rank": [0.3, 0.1, 0.2],
        },
        index=[5, 5, 2],
    )
    expected = [
        f"{row['ligand_complex']}^{row['receptor_complex']}"
        for _, row in liana_res.iterrows()
    ]
    assert ccc._liana_pair_labels(liana_res) == expected


# ---------------------------------------------------------------------------
# CellPhoneDB counts file: byte-identical to the per-gene csv writer
# ---------------------------------------------------------------------------


def _legacy_cellphonedb_counts(path, X, var_names, cell_codes) -> None:
    """The writer this replaced, kept as the reference."""
    with open(path, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow([""] + cell_codes)
        X_csc = X.tocsc() if sp.issparse(X) else X
        for i, gene_name in enumerate(var_names):
            gene_expression = to_dense(X_csc[:, i]).flatten()
            writer.writerow([gene_name] + list(gene_expression))


@pytest.mark.parametrize("dtype", [np.float32, np.float64])
@pytest.mark.parametrize("layout", ["csr", "csc", "dense"])
def test_cellphonedb_counts_file_is_byte_identical(tmp_path, dtype, layout):
    rng = np.random.default_rng(7)
    dense = rng.poisson(0.4, size=(37, 23)).astype(dtype)
    dense = np.log1p(dense * rng.uniform(1, 50, size=(37, 1)).astype(dtype))
    dense[0, 0] = -0.0
    if layout == "dense":
        X = dense
    else:
        X = sp.csr_matrix(dense) if layout == "csr" else sp.csc_matrix(dense)
        # An explicitly stored zero must still be written as zero.
        X = X.tolil()
        X[1, 2] = 0.0
        X = X.tocsr() if layout == "csr" else X.tocsc()
    # Names the csv module has to quote go through it unchanged.
    var_names = pd.Index([f"GENE{i}" for i in range(20)] + ['QUOTE"D', "TAB\tBED", ""])
    cells = [f"cell{i}" for i in range(37)]

    ccc._write_cellphonedb_counts(str(tmp_path / "new.txt"), X, var_names, cells)
    _legacy_cellphonedb_counts(str(tmp_path / "old.txt"), X, var_names, cells)

    assert (tmp_path / "new.txt").read_bytes() == (tmp_path / "old.txt").read_bytes()


# ---------------------------------------------------------------------------
# CellChat autocrine loops: significant diagonal entries, strongest first
# ---------------------------------------------------------------------------


def test_cellchat_autocrine_loops_need_significance_and_rank_by_strength():
    lr_pairs = ["L1^R1", "L2^R2", "L3^R3", "L4^R4"]
    prob = np.zeros((2, 2, 4))
    pval = np.ones((2, 2, 4))
    prob[0, 0] = [0.2, 0.9, 0.0, 0.4]
    pval[0, 0] = [0.01, 0.30, 0.01, 0.02]  # L2 not significant, L3 no prob
    prob[1, 1, 0] = 0.5
    pval[1, 1, 0] = 0.01
    prob[0, 1, 2] = 5.0  # strong and significant, but not autocrine
    pval[0, 1, 2] = 0.0
    storage = ccc.CCCStorage(
        method="cellchat_r",
        analysis_type="cluster",
        species="human",
        database="CellChatDB.human",
        lr_pairs=lr_pairs,
        results=pd.DataFrame({"interaction_name": lr_pairs}),
        method_data={"prob_matrix": prob, "pval_matrix": pval},
    )

    ccc._integrate_autocrine_detection(storage, n_top=10)

    # L1: 0.2 + 0.5 = 0.7, L4: 0.4.
    assert storage.autocrine.top_pairs == ["L1^R1", "L4^R4"]
    assert storage.autocrine.n_loops == 2


# ---------------------------------------------------------------------------
# GSEA signal-to-noise: fixed direction, explicit reference, GSEA's sigma rule
# ---------------------------------------------------------------------------


def _two_group_adata(order=None) -> ad.AnnData:
    """60 cells; genes G0-G19 are up in 'treated'. G299 is never expressed."""
    rng = np.random.default_rng(0)
    X = rng.poisson(2, (60, 300)).astype(np.float32)
    X[:30, :20] += rng.poisson(6, (30, 20))
    X[:, 299] = 0
    condition = np.where(np.arange(60) < 30, "treated", "control")
    order = np.arange(60) if order is None else np.asarray(order)
    adata = ad.AnnData(X[order].copy())
    adata.var_names = [f"G{i}" for i in range(300)]
    adata.obs_names = [f"c{i}" for i in order]
    adata.obs["condition"] = pd.Categorical(condition[order])
    adata.layers["counts"] = adata.X.copy()
    return adata


_GENE_SETS = {
    "UP": [f"G{i}" for i in range(20)],
    "RANDOM": [f"G{i}" for i in range(100, 130)],
}


def _gsea(adata, **kwargs):
    pytest.importorskip("gseapy")
    return enr.perform_gsea(
        adata, _GENE_SETS, permutation_num=100, min_size=5, pvalue_cutoff=1.0, **kwargs
    )


def _nes(adata) -> dict[str, float]:
    table = adata.uns["gsea_results"]
    return dict(zip(table["Term"], table["NES"].astype(float), strict=True))


def test_gsea_s2n_does_not_depend_on_row_order():
    first, second = _two_group_adata(), _two_group_adata(
        list(range(30, 60)) + list(range(30))
    )
    result_first, result_second = _gsea(first), _gsea(second)

    assert _nes(first) == pytest.approx(_nes(second))
    assert result_first.comparison == result_second.comparison


def test_gsea_s2n_default_reference_is_first_category_and_named():
    adata = _two_group_adata()
    result = _gsea(adata)

    # Categories sort as ['control', 'treated'], so control is the reference
    # and the treated-up set has a positive NES.
    assert result.comparison == "treated vs control (reference)"
    assert _nes(adata)["UP"] > 0
    assert "UP" in result.top_gene_sets
    stored = adata.uns["enrichment_gsea_metadata"]
    assert stored["parameters"]["ranking_comparison"] == result.comparison


def test_gsea_s2n_swapping_the_reference_flips_the_sign():
    vs_control, vs_treated = _two_group_adata(), _two_group_adata()
    a = _gsea(vs_control, reference_group="control")
    b = _gsea(vs_treated, reference_group="treated")

    assert a.comparison == "treated vs control (reference)"
    assert b.comparison == "control vs treated (reference)"
    nes_a, nes_b = _nes(vs_control), _nes(vs_treated)
    assert nes_a["UP"] > 0 > nes_b["UP"]
    # The ranking itself is exactly negated.
    ranking_a, _ = enr._signal_to_noise_ranking(_two_group_adata(), "control")
    ranking_b, _ = enr._signal_to_noise_ranking(_two_group_adata(), "treated")
    assert ranking_a == {gene: -value for gene, value in ranking_b.items()}


def test_gsea_s2n_sigma_follows_gsea_gene_ranking():
    adata = _two_group_adata()
    adata.X[:30, 298] = 0  # absent from treated, expressed in control
    adata.layers["counts"] = adata.X.copy()

    ranking, comparison = enr._signal_to_noise_ranking(adata, None)

    assert comparison == "treated vs control (reference)"
    # Never expressed: sigma 0 in both groups becomes 0.2 each, not 0/0.
    assert ranking["G299"] == 0.0
    assert np.isfinite(list(ranking.values())).all()

    # GSEA.GeneRanking (sigma.correction = "GeneCluster") on the same matrix.
    from chatspatial.utils.adata_utils import build_nonnegative_log_view

    view, _ = build_nonnegative_log_view(adata, feature="test")
    X = to_dense(view.X).astype(float)
    treated = adata.obs["condition"].to_numpy() == "treated"

    def corrected_sd(values):
        mean = values.mean(axis=0)
        sd = values.std(axis=0, ddof=1)
        sd = np.where(0.2 * np.abs(mean) < sd, sd, 0.2 * np.abs(mean))
        return mean, np.where(sd == 0, 0.2, sd)

    m1, s1 = corrected_sd(X[treated])
    m2, s2 = corrected_sd(X[~treated])
    expected = (m1 - m2) / (s1 + s2)
    got = np.array([ranking[g] for g in view.var_names])
    np.testing.assert_allclose(got, expected, rtol=1e-5, atol=1e-6)


@pytest.mark.parametrize(
    "kwargs, message",
    [
        ({"reference_group": "placebo"}, "not a level"),
        ({"reference_group": "control", "ranking_key": "score"}, "precomputed"),
        (
            {"reference_group": "control", "method": "variance"},
            "another ranking method",
        ),
    ],
)
def test_gsea_reference_group_errors(kwargs, message):
    adata = _two_group_adata()
    adata.var["score"] = np.arange(adata.n_vars, dtype=float)
    with pytest.raises(ParameterError, match=message):
        _gsea(adata, **kwargs)


def test_gsea_reference_group_needs_two_groups():
    adata = _two_group_adata()
    adata.obs["condition"] = pd.Categorical(["a", "b", "c"] * 20)
    with pytest.raises(ParameterError, match="found 3 group"):
        _gsea(adata, reference_group="a")


def test_analyze_enrichment_passes_gsea_reference_group(monkeypatch):
    import asyncio

    from chatspatial.models.data import EnrichmentParameters

    captured = {}

    def _fake_gsea(**kwargs):
        captured.update(kwargs)
        return enr.EnrichmentResult(
            method="gsea", n_gene_sets=1, top_gene_sets=[], top_depleted_sets=[]
        )

    class _Ctx:
        async def get_adata(self, _id):
            return _two_group_adata()

        async def set_adata(self, _id, _adata):
            return None

        async def info(self, _msg):
            return None

        async def warning(self, _msg):
            return None

    monkeypatch.setattr(enr, "perform_gsea", _fake_gsea)
    params = EnrichmentParameters(
        species="human",
        method="pathway_gsea",
        gene_sets=_GENE_SETS,
        gsea_reference_group="treated",
    )
    asyncio.run(enr.analyze_enrichment("d", _Ctx(), params))

    assert captured["reference_group"] == "treated"


# ---------------------------------------------------------------------------
# LIANA spatial matrices: stored once, read back from h5ad and old layouts
# ---------------------------------------------------------------------------


def _spatial_ccc_adata(n_obs: int = 40) -> ad.AnnData:
    rng = np.random.default_rng(0)
    adata = ad.AnnData(rng.poisson(1, (n_obs, 5)).astype(np.float32))
    adata.obs_names = [f"s{i}" for i in range(n_obs)]
    adata.obsm["spatial"] = rng.uniform(0, 10, (n_obs, 2))
    adata.obs["cell_type"] = pd.Categorical(["T", "B"] * (n_obs // 2))
    return adata


async def _run_fake_liana_spatial(monkeypatch, adata, scores, pvals):
    class _Ctx:
        def __init__(self):
            self.adata = adata

        async def get_adata(self, _id):
            return self.adata

        async def set_adata(self, _id, new):
            self.adata = new

        async def info(self, _msg):
            return None

        async def warning(self, _msg):
            return None

    async def _run(*_args, **_kwargs):
        return ccc.CCCStorage(
            method="liana",
            analysis_type="spatial",
            species="human",
            database="consensus",
            lr_pairs=[f"L{i}^R{i}" for i in range(scores.shape[1])],
            top_lr_pairs=["L0^R0"],
            n_pairs=scores.shape[1],
            n_significant=1,
            results=pd.DataFrame(
                {"morans": np.linspace(0, 1, scores.shape[1])},
                index=[f"L{i}^R{i}" for i in range(scores.shape[1])],
            ),
            method_data={"spatial_scores": scores, "spatial_pvals": pvals},
        )

    async def _validate(*_args, **_kwargs):
        return None

    monkeypatch.setattr(ccc, "_validate_ccc_params", _validate)
    monkeypatch.setattr(ccc, "_run_ccc_analysis", _run)
    monkeypatch.setattr(
        "chatspatial.utils.results_export.export_analysis_result",
        lambda *_a, **_k: [],
    )
    ctx = _Ctx()
    params = ccc.CellCommunicationParameters(
        method="liana",
        species="human",
        cell_type_key="cell_type",
        perform_spatial_analysis=True,
    )
    await ccc.analyze_cell_communication("d", ctx, params)
    return ctx.adata


def test_liana_spatial_matrices_round_trip_through_h5ad(tmp_path, monkeypatch):
    import asyncio

    from chatspatial.tools.visualization.cell_comm import (
        get_cell_communication_data,
    )
    from chatspatial.utils import results_export

    adata = _spatial_ccc_adata()
    rng = np.random.default_rng(1)
    scores = rng.normal(size=(adata.n_obs, 6))
    pvals = rng.uniform(size=(adata.n_obs, 6))
    result = asyncio.run(_run_fake_liana_spatial(monkeypatch, adata, scores, pvals))

    stored = [k for k in result.obsm if "spatial_scores" in k or "spatial_pvals" in k]
    assert sorted(stored) == ["ccc_spatial_pvals_liana", "ccc_spatial_scores_liana"]

    path = tmp_path / "ccc.h5ad"
    result.write_h5ad(path)
    reloaded = ad.read_h5ad(path)

    for method in (None, "liana"):
        data = asyncio.run(get_cell_communication_data(reloaded, method=method))
        np.testing.assert_array_equal(data.spatial_scores, scores)
        np.testing.assert_array_equal(data.spatial_pvals, pvals)
    exported = results_export._extract_from_obsm(reloaded, "ccc_spatial_scores_liana")
    assert list(exported.columns) == [f"L{i}^R{i}" for i in range(6)]
    np.testing.assert_array_equal(exported.to_numpy(), scores)


def test_spatial_matrices_of_pre_1_7_files_are_still_read():
    """Files written before 1.7.0 hold the matrices under the shared keys and
    in method_data, with no key names."""
    import asyncio

    from chatspatial.tools.visualization.cell_comm import (
        get_cell_communication_data,
    )

    adata = _spatial_ccc_adata()
    scores = np.arange(adata.n_obs * 2, dtype=float).reshape(adata.n_obs, 2)
    storage = ccc.CCCStorage(
        method="liana",
        analysis_type="spatial",
        species="human",
        database="consensus",
        lr_pairs=["A^B", "C^D"],
        results=pd.DataFrame({"morans": [0.1, 0.2]}, index=["A^B", "C^D"]),
        method_data={"spatial_scores": scores, "spatial_pvals": None},
    )
    adata.uns["ccc"] = storage.to_dict()
    adata.obsm["ccc_spatial_scores"] = scores

    data = asyncio.run(get_cell_communication_data(adata))
    np.testing.assert_array_equal(data.spatial_scores, scores)
