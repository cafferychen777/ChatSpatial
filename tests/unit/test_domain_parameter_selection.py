"""Count-split selection of spatial-domain nuisance parameters."""

from __future__ import annotations

import anndata as ad
import numpy as np
import pytest
import scanpy as sc
import scipy.sparse as sp

from chatspatial.models.data import SpatialDomainParameters
from chatspatial.tools import domain_selection as ds
from chatspatial.tools.spatial_domains import identify_spatial_domains
from chatspatial.utils.exceptions import DataError, ParameterError

pytestmark = pytest.mark.unit


class _Ctx:
    def __init__(self, adata):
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

    def debug(self, _msg):
        return None

    def log_config(self, _title, _config):
        return None


def _tissue(n_side: int = 20, n_genes: int = 60, seed: int = 0) -> ad.AnnData:
    """Three horizontal bands with distinct NB expression, log-normalized like the benchmark."""
    rng = np.random.default_rng(seed)
    yy, xx = np.meshgrid(np.arange(n_side), np.arange(n_side), indexing="ij")
    coords = np.c_[xx.ravel(), yy.ravel()].astype(float)
    band = np.minimum(yy.ravel() * 3 // n_side, 2)
    base = rng.gamma(2.0, 2.0, size=(3, n_genes))
    base[:, :10] *= np.array([[4.0], [1.0], [0.25]])
    mu = base[band] * rng.uniform(0.7, 1.3, size=(len(band), 1))
    counts = rng.negative_binomial(5, 5 / (5 + mu)).astype(np.float32)
    adata = ad.AnnData(sp.csr_matrix(counts))
    adata.obs_names = [f"s{i}" for i in range(len(band))]
    adata.var_names = [f"G{i}" for i in range(n_genes)]
    adata.obsm["spatial"] = coords
    adata.obs["band"] = band.astype(str)
    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=40)
    sc.pp.pca(adata, n_comps=10, mask_var="highly_variable")
    sc.pp.neighbors(adata, n_neighbors=10)
    return adata


def test_nb_split_sums_to_counts_and_is_deterministic():
    adata = _tissue()
    X = adata.layers["counts"]
    size = ds.estimate_nb_size(X, adata.obsm["spatial"])
    a1, b1 = ds.nb_count_split(X, size, 0.7, np.random.default_rng(3))
    a2, b2 = ds.nb_count_split(X, size, 0.7, np.random.default_rng(3))
    assert np.array_equal((a1 + b1).toarray(), X.toarray())
    assert np.array_equal(a1.toarray(), a2.toarray()) and np.array_equal(
        b1.toarray(), b2.toarray()
    )
    for part in (a1, b1):
        assert part.data.min() >= 0 and np.all(part.data == np.rint(part.data))
    share = a1.sum() / X.sum()
    assert 0.65 < share < 0.75


def test_nb_size_separates_poisson_from_overdispersed_counts():
    rng = np.random.default_rng(1)
    coords = rng.uniform(size=(500, 2))
    pois = sp.csr_matrix(rng.poisson(5, size=(500, 30)).astype(float))
    nb = sp.csr_matrix(rng.negative_binomial(1, 1 / 6, size=(500, 30)).astype(float))
    assert np.median(ds.estimate_nb_size(pois, coords)) > 10
    assert np.median(ds.estimate_nb_size(nb, coords)) < 3


def test_heldout_deviance_prefers_the_true_partition():
    adata = _tissue(seed=2)
    X = adata.layers["counts"]
    size = ds.estimate_nb_size(X, adata.obsm["spatial"])
    train, test = ds.nb_count_split(X, size, 0.7, np.random.default_rng(0))
    score = ds.HeldOutDeviance(train, test, np.arange(X.shape[1]), 0.3 / 0.7)
    truth = adata.obs["band"].values
    shuffled = np.random.default_rng(0).permutation(truth)
    assert score(truth) < score(shuffled)
    assert score(truth) < score(np.zeros(len(truth)))


def test_candidates_start_with_the_call_and_keep_granularity():
    coords = np.random.default_rng(0).uniform(size=(50, 2))
    for method, fixed in [
        ("leiden", "resolution"),
        ("louvain", "resolution"),
        ("banksy", "banksy_cluster_resolution"),
        ("spagcn", "n_domains"),
        ("stagate", "n_domains"),
        ("graphst", "n_domains"),
    ]:
        params = SpatialDomainParameters(method=method)
        cands = ds.candidate_overrides(params, coords)
        assert cands[0] == {}
        assert all(fixed not in c for c in cands)
        keys = {ds._resolved_key(params, c) for c in cands}
        assert len(keys) == len(cands)
    counts = {
        m: len(ds.candidate_overrides(SpatialDomainParameters(method=m), coords))
        for m in ("leiden", "spagcn", "stagate", "graphst", "banksy")
    }
    assert counts == {
        "leiden": 15,
        "spagcn": 5,
        "stagate": 5,
        "graphst": 12,
        "banksy": 18,
    }
    with pytest.raises(ParameterError):
        ds.candidate_overrides(SpatialDomainParameters(method="aestetik"), coords)


@pytest.mark.asyncio
async def test_selection_end_to_end_is_deterministic_and_keeps_domain_count():
    adata = _tissue(seed=4)
    params = SpatialDomainParameters(
        method="leiden", resolution=0.3, parameter_selection="count_split"
    )
    results = []
    for _ in range(2):
        ctx = _Ctx(adata.copy())
        res = await identify_spatial_domains("d", ctx, params)
        results.append((res, ctx.adata))
    (r1, a1), (r2, a2) = results
    assert r1.parameter_selection is not None

    def _stable(brief):
        return {k: v for k, v in brief.items() if k != "runtime_s"}

    assert _stable(r1.parameter_selection) == _stable(r2.parameter_selection)
    assert np.array_equal(a1.obs[r1.domain_key].values, a2.obs[r2.domain_key].values)
    import json

    record = json.loads(r1.statistics["parameter_selection"])
    table = record["candidates"]
    assert len(table) == 15
    k_call = record["call_domain_count_on_training_share"]
    chosen = [row for row in table if row["chosen"]]
    assert len(chosen) == 1 and abs(chosen[0]["n_domains_found"] - k_call) <= 1
    assert chosen[0]["deviance"] == min(
        row["deviance"] for row in table if row["eligible"]
    )
    # the record survives an H5AD round trip
    meta = a1.uns[f"{r1.domain_key}_metadata"]
    assert isinstance(meta["statistics"]["parameter_selection"], str)


@pytest.mark.asyncio
async def test_default_call_does_not_select():
    adata = _tissue(seed=5)
    ctx = _Ctx(adata.copy())
    res = await identify_spatial_domains(
        "d", ctx, SpatialDomainParameters(method="leiden")
    )
    assert res.parameter_selection is None
    assert "parameter_selection" not in res.statistics


@pytest.mark.asyncio
async def test_selection_requires_integer_counts():
    adata = _tissue(seed=6)
    del adata.layers["counts"]
    ctx = _Ctx(adata)
    with pytest.raises(DataError, match="integer counts"):
        await identify_spatial_domains(
            "d",
            ctx,
            SpatialDomainParameters(method="leiden", parameter_selection="count_split"),
        )


@pytest.mark.asyncio
@pytest.mark.parametrize("normalization", ["log", "pearson_residuals"])
async def test_selection_replays_recorded_preprocessing(normalization):
    from chatspatial.models.data import PreprocessingParameters
    from chatspatial.tools.preprocessing import preprocess_data

    raw = _tissue(seed=7)
    counts = ad.AnnData(
        raw.layers["counts"].copy(), obs=raw.obs.copy(), var=raw.var[[]].copy()
    )
    counts.obsm["spatial"] = raw.obsm["spatial"].copy()
    ctx = _Ctx(counts)
    await preprocess_data(
        "d", ctx, PreprocessingParameters(normalization=normalization, n_hvgs=40)
    )
    assert "parameters" in ctx.adata.uns["preprocessing"]
    res = await identify_spatial_domains(
        "d",
        ctx,
        SpatialDomainParameters(method="leiden", parameter_selection="count_split"),
    )
    import json

    record = json.loads(res.statistics["parameter_selection"])
    assert record["train_fold_preprocessing"].startswith("preprocess_data replay")
    assert normalization in record["train_fold_preprocessing"]
    assert record["n_candidates"] == 15


@pytest.mark.asyncio
async def test_selection_tolerates_non_baseline_candidate_failure_and_resets_memo():
    from chatspatial.utils.exceptions import ProcessingError

    adata = _tissue(seed=8)
    X = adata.layers["counts"]
    size = ds.estimate_nb_size(X, adata.obsm["spatial"])
    folds = ds.nb_count_split(X, size, 0.7, np.random.default_rng(11))
    params = SpatialDomainParameters(method="spagcn", parameter_selection="count_split")
    calls: list[float] = []

    async def _backend(fold, cand, _ctx):
        assert ds.TRAINING_MEMO.get() is not None
        calls.append(cand.spagcn_p)
        if cand.spagcn_p == 0.9:
            raise RuntimeError("synthetic candidate failure")
        return fold.obs["band"].to_numpy()

    outcome = await ds.select_parameters_count_split(
        adata,
        params,
        _Ctx(adata),
        run_backend=_backend,
        refine=lambda labels, _fold, _thr: labels,
        folds=folds,
    )
    assert ds.TRAINING_MEMO.get() is None
    assert len(calls) == 5
    assert (outcome.table["status"].str.startswith("failed:")).sum() == 1
    assert outcome.summary["n_eligible"] == 4

    async def _failing_baseline(_fold, _cand, _ctx):
        raise RuntimeError("baseline failed")

    with pytest.raises(ProcessingError, match="call's own configuration failed"):
        await ds.select_parameters_count_split(
            adata,
            params,
            _Ctx(adata),
            run_backend=_failing_baseline,
            refine=lambda labels, _fold, _thr: labels,
            folds=folds,
        )
    assert ds.TRAINING_MEMO.get() is None
