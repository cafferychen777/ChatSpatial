"""Strength parameters of the Harmony, BBKNN and Scanorama integration backends."""

from __future__ import annotations

import sys
from types import ModuleType, SimpleNamespace

import anndata as ad
import numpy as np
import pytest
from pydantic import ValidationError

from chatspatial.models.data import IntegrationParameters
from chatspatial.tools import integration as integration_mod
from chatspatial.tools.integration import integrate_multiple_samples

pytestmark = pytest.mark.unit


# ---------------------------------------------------------------------------
# Schema
# ---------------------------------------------------------------------------


def test_defaults_match_backend_defaults():
    params = IntegrationParameters()
    # harmonypy uses theta=2, bbknn neighbors_within_batch=3 and scanorama
    # knn=20, sigma=15 when the arguments are omitted.
    assert params.harmony_theta == 2.0
    assert params.bbknn_neighbors_within_batch == 3
    assert params.scanorama_knn == 20
    assert params.scanorama_sigma == 15.0


@pytest.mark.parametrize(
    "kwargs",
    [
        {"harmony_theta": 0.0},
        {"harmony_theta": 10.0},
        {"bbknn_neighbors_within_batch": 1},
        {"bbknn_neighbors_within_batch": 50},
        {"scanorama_knn": 1},
        {"scanorama_knn": 100},
        {"scanorama_sigma": 0.5},
        {"scanorama_sigma": 100.0},
    ],
)
def test_bounds_accept_edges(kwargs):
    params = IntegrationParameters(**kwargs)
    ((name, value),) = kwargs.items()
    assert getattr(params, name) == value


@pytest.mark.parametrize(
    "kwargs",
    [
        {"harmony_theta": -0.1},
        {"harmony_theta": 10.5},
        {"harmony_theta": float("inf")},
        {"harmony_theta": "strong"},
        {"bbknn_neighbors_within_batch": 0},
        {"bbknn_neighbors_within_batch": 51},
        {"bbknn_neighbors_within_batch": 3.5},
        {"scanorama_knn": 0},
        {"scanorama_knn": 101},
        {"scanorama_knn": 20.5},
        {"scanorama_sigma": 0.0},
        {"scanorama_sigma": -1.0},
        {"scanorama_sigma": 101.0},
    ],
)
def test_bounds_and_types_rejected(kwargs):
    with pytest.raises(ValidationError):
        IntegrationParameters(**kwargs)


def test_method_specific_fields_are_documented_for_the_caller():
    schema = IntegrationParameters.model_json_schema()["properties"]
    assert schema["harmony_theta"]["description"].endswith("Harmony only.")
    assert schema["bbknn_neighbors_within_batch"]["description"].endswith("BBKNN only.")
    assert schema["scanorama_knn"]["description"].endswith("Scanorama only.")
    assert schema["scanorama_sigma"]["description"].endswith("Scanorama only.")
    assert schema["harmony_theta"]["minimum"] == 0.0
    assert schema["harmony_theta"]["maximum"] == 10.0
    assert schema["scanorama_sigma"]["exclusiveMinimum"] == 0.0


# ---------------------------------------------------------------------------
# Each value reaches its backend call (mocked backends)
# ---------------------------------------------------------------------------


def _mocked_input(monkeypatch: pytest.MonkeyPatch, captured: dict) -> ad.AnnData:
    rng = np.random.default_rng(0)
    adata = ad.AnnData(rng.uniform(0.1, 3.0, size=(40, 60)).astype(np.float32))
    adata.obs["batch"] = np.repeat(["b1", "b2"], 20)
    adata.var["highly_variable"] = True

    monkeypatch.setattr("scanpy.tl.umap", lambda *_a, **_k: None)
    monkeypatch.setattr(
        "scanpy.pp.neighbors", lambda adata, **kwargs: captured.update(nbrs=kwargs)
    )
    monkeypatch.setattr(
        integration_mod,
        "store_analysis_metadata",
        lambda _adata, **kwargs: captured.update(metadata=kwargs),
    )
    monkeypatch.setattr(
        integration_mod, "require", lambda name, **_k: sys.modules[name]
    )
    return adata


def _install_fake_backends(monkeypatch: pytest.MonkeyPatch, captured: dict) -> None:
    harmonypy = ModuleType("harmonypy")

    def run_harmony(data_mat, **kwargs):
        captured["harmony"] = kwargs
        return SimpleNamespace(Z_corr=np.asarray(data_mat).T)

    harmonypy.run_harmony = run_harmony

    bbknn = ModuleType("bbknn")
    bbknn.bbknn = lambda adata, **kwargs: captured.update(bbknn=kwargs)

    def scanorama_integrate(adata, key, **kwargs):
        captured["scanorama"] = kwargs
        adata.obsm[kwargs["adjusted_basis"]] = np.asarray(adata.obsm["X_pca"])

    monkeypatch.setitem(sys.modules, "harmonypy", harmonypy)
    monkeypatch.setitem(sys.modules, "bbknn", bbknn)
    monkeypatch.setitem(sys.modules, "scanorama", ModuleType("scanorama"))
    monkeypatch.setattr("scanpy.external.pp.scanorama_integrate", scanorama_integrate)


@pytest.mark.parametrize(
    ("method", "fields", "expected"),
    [
        ("harmony", {"harmony_theta": 4.5}, {"theta": 4.5}),
        (
            "bbknn",
            {"bbknn_neighbors_within_batch": 7},
            {"neighbors_within_batch": 7},
        ),
        (
            "scanorama",
            {"scanorama_knn": 35, "scanorama_sigma": 5.0},
            {"knn": 35, "sigma": 5.0},
        ),
    ],
)
def test_values_reach_backend_and_provenance(monkeypatch, method, fields, expected):
    captured: dict = {}
    adata = _mocked_input(monkeypatch, captured)
    _install_fake_backends(monkeypatch, captured)

    params = IntegrationParameters(method=method, n_pcs=5, **fields)
    integrate_multiple_samples(
        adata, method=method, batch_key="batch", n_pcs=5, params=params
    )

    call = captured[method]
    for key, value in expected.items():
        assert call[key] == value
    assert (
        captured["metadata"]["parameters"] | expected
        == captured["metadata"]["parameters"]
    )


@pytest.mark.parametrize(
    ("method", "expected"),
    [
        ("harmony", {"theta": 2.0}),
        ("bbknn", {"neighbors_within_batch": 3}),
        ("scanorama", {"knn": 20, "sigma": 15.0}),
    ],
)
def test_missing_params_fall_back_to_schema_defaults(monkeypatch, method, expected):
    captured: dict = {}
    adata = _mocked_input(monkeypatch, captured)
    _install_fake_backends(monkeypatch, captured)

    integrate_multiple_samples(adata, method=method, batch_key="batch", n_pcs=5)

    call = captured[method]
    assert {key: call[key] for key in expected} == expected


def test_other_methods_fields_are_ignored(monkeypatch):
    """Method-prefixed fields apply to their method only, as scvi_* fields do."""
    captured: dict = {}
    adata = _mocked_input(monkeypatch, captured)
    _install_fake_backends(monkeypatch, captured)

    params = IntegrationParameters(
        method="bbknn", harmony_theta=9.0, scanorama_knn=50, n_pcs=5
    )
    integrate_multiple_samples(
        adata, method="bbknn", batch_key="batch", n_pcs=5, params=params
    )

    assert captured["bbknn"]["neighbors_within_batch"] == 3
    assert "harmony" not in captured and "scanorama" not in captured
    recorded = captured["metadata"]["parameters"]
    assert "theta" not in recorded and "knn" not in recorded


# ---------------------------------------------------------------------------
# Behavior with the real backends on a tiny two-batch dataset
# ---------------------------------------------------------------------------


def _two_batches(seed: int = 0, n_per_batch: int = 120, n_genes: int = 60):
    """Three shared cell types; the second batch carries a gene-wise shift."""
    rng = np.random.default_rng(seed)
    centers = rng.normal(0, 1.5, size=(3, n_genes))
    parts = []
    for b, shift_scale in enumerate([0.0, 1.0]):
        shift = rng.normal(0, 1.0, size=n_genes) * shift_scale
        types = rng.integers(0, 3, size=n_per_batch)
        x = centers[types] + shift + rng.normal(0, 0.5, size=(n_per_batch, n_genes))
        part = ad.AnnData(np.log1p(np.exp(x)).astype(np.float32))
        part.obs_names = [f"b{b}_c{i}" for i in range(n_per_batch)]
        part.var_names = [f"g{j}" for j in range(n_genes)]
        part.var["highly_variable"] = True
        part.obs["cell_type"] = [f"t{t}" for t in types]
        parts.append(part)
    return parts


def _integrate(monkeypatch, method: str, **fields) -> ad.AnnData:
    # UMAP is not what these tests measure and dominates their runtime.
    monkeypatch.setattr("scanpy.tl.umap", lambda *_a, **_k: None)
    params = IntegrationParameters(method=method, n_pcs=15, **fields)
    return integrate_multiple_samples(
        _two_batches(),
        batch_key="batch",
        method=method,
        n_pcs=15,
        params=params,
        sample_keys=["s1", "s2"],
    )


def _batch_entropy(embedding: np.ndarray, batches: np.ndarray, k: int = 15) -> float:
    """Mean entropy of batch labels among each cell's k nearest neighbours."""
    from sklearn.neighbors import NearestNeighbors

    index = NearestNeighbors(n_neighbors=k + 1).fit(embedding)
    neighbors = index.kneighbors(embedding, return_distance=False)[:, 1:]
    labels = np.unique(batches)
    entropies = []
    for row in batches[neighbors]:
        p = np.array([(row == label).mean() for label in labels])
        p = p[p > 0]
        entropies.append(float(-(p * np.log(p)).sum()))
    return float(np.mean(entropies))


def _drop_kwargs(monkeypatch, target, attribute: str, names: tuple[str, ...]):
    """Call the real backend without the given arguments (its own defaults)."""
    original = getattr(target, attribute)

    def call(*args, **kwargs):
        for name in names:
            kwargs.pop(name)
        return original(*args, **kwargs)

    monkeypatch.setattr(target, attribute, call)


def test_harmony_default_theta_reproduces_backend_default(monkeypatch):
    harmonypy = pytest.importorskip("harmonypy")
    ours = _integrate(monkeypatch, "harmony").obsm["X_pca_harmony"]
    _drop_kwargs(monkeypatch, harmonypy, "run_harmony", ("theta",))
    backend = _integrate(monkeypatch, "harmony").obsm["X_pca_harmony"]
    np.testing.assert_array_equal(ours, backend)


def test_bbknn_default_neighbors_reproduce_backend_default(monkeypatch):
    bbknn = pytest.importorskip("bbknn")
    ours = _integrate(monkeypatch, "bbknn").obsp["connectivities"].toarray()
    _drop_kwargs(monkeypatch, bbknn, "bbknn", ("neighbors_within_batch",))
    backend = _integrate(monkeypatch, "bbknn").obsp["connectivities"].toarray()
    np.testing.assert_array_equal(ours, backend)


def test_scanorama_default_knn_sigma_reproduce_backend_default(monkeypatch):
    pytest.importorskip("scanorama")
    import scanpy.external as sce

    ours = _integrate(monkeypatch, "scanorama").obsm["X_scanorama"]
    _drop_kwargs(monkeypatch, sce.pp, "scanorama_integrate", ("knn", "sigma"))
    backend = _integrate(monkeypatch, "scanorama").obsm["X_scanorama"]
    np.testing.assert_array_equal(ours, backend)


def test_larger_harmony_theta_mixes_batches_more(monkeypatch):
    pytest.importorskip("harmonypy")
    entropy = {}
    for theta in (0.0, 2.0, 8.0):
        out = _integrate(monkeypatch, "harmony", harmony_theta=theta)
        entropy[theta] = _batch_entropy(
            out.obsm["X_pca_harmony"], out.obs["batch"].to_numpy()
        )
    # Two batches: entropy ranges from 0 (unmixed) to ln 2 (fully mixed).
    assert entropy[8.0] > entropy[0.0] + 0.2
    assert entropy[0.0] <= entropy[2.0] <= entropy[8.0]


def test_bbknn_graph_degree_follows_neighbors_within_batch(monkeypatch):
    pytest.importorskip("bbknn")
    degree = {}
    for k in (2, 3, 6):
        out = _integrate(monkeypatch, "bbknn", bbknn_neighbors_within_batch=k)
        distances = out.obsp["distances"]
        degree[k] = float(np.diff(distances.indptr).mean())
        # Each cell keeps k neighbours per batch, itself excluded.
        assert degree[k] == pytest.approx(2 * k - 1)
    assert degree[2] < degree[3] < degree[6]


def test_scanorama_knn_and_sigma_change_the_embedding(monkeypatch):
    pytest.importorskip("scanorama")
    base = _integrate(monkeypatch, "scanorama").obsm["X_scanorama"]
    wider = _integrate(monkeypatch, "scanorama", scanorama_knn=60).obsm["X_scanorama"]
    smoother = _integrate(monkeypatch, "scanorama", scanorama_sigma=2.0).obsm[
        "X_scanorama"
    ]
    assert not np.allclose(base, wider)
    assert not np.allclose(base, smoother)
