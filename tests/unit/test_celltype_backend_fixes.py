"""Regression tests for annotation, deconvolution and integration backend fixes."""

from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from chatspatial.tools.deconvolution.base import prepare_deconvolution


class RecordingCtx:
    def __init__(self) -> None:
        self.warnings: list[str] = []

    async def warning(self, msg: str) -> None:
        self.warnings.append(msg)

    async def info(self, msg: str) -> None:
        return None


def _counts_pair(n_ref: int = 90, n_spots: int = 30, n_genes: int = 40):
    rng = np.random.default_rng(0)
    genes = [f"g{i}" for i in range(n_genes)]
    reference = ad.AnnData(rng.poisson(3, (n_ref, n_genes)).astype(np.float32))
    reference.var_names = genes
    reference.obs_names = [f"cell_{i}" for i in range(n_ref)]
    spatial = ad.AnnData(rng.poisson(6, (n_spots, n_genes)).astype(np.float32))
    spatial.var_names = genes
    spatial.obs_names = [f"spot_{i}" for i in range(n_spots)]
    spatial.obsm["spatial"] = rng.uniform(0, 100, (n_spots, 2))
    return spatial, reference


# ---------------------------------------------------------------------------
# Deconvolution: unlabeled reference cells
# ---------------------------------------------------------------------------


@pytest.mark.asyncio
async def test_prepare_deconvolution_excludes_unlabeled_reference_cells():
    spatial, reference = _counts_pair()
    labels = np.array(["A"] * 30 + ["B"] * 30 + ["C"] * 30, dtype=object)
    labels[:5] = None
    reference.obs["ct"] = pd.Categorical(labels)
    ctx = RecordingCtx()

    data = await prepare_deconvolution(
        spatial, reference, "ct", ctx, min_common_genes=5
    )

    assert sorted(data.cell_types) == ["A", "B", "C"]
    assert data.reference.n_obs == 85
    assert not data.reference.obs["ct"].isna().any()
    assert any("5 of 90 reference cells" in w for w in ctx.warnings)
    # The managed reference is untouched.
    assert reference.n_obs == 90


@pytest.mark.asyncio
async def test_prepare_deconvolution_counts_only_labeled_types_for_minimum():
    from chatspatial.utils.exceptions import DataError

    spatial, reference = _counts_pair()
    labels = np.array(["A"] * 90, dtype=object)
    labels[:10] = None
    reference.obs["ct"] = labels

    with pytest.raises(DataError, match="at least 2 cell types, found 1"):
        await prepare_deconvolution(
            spatial, reference, "ct", RecordingCtx(), min_common_genes=5
        )


@pytest.mark.asyncio
async def test_tangram_deconvolution_has_no_nan_cell_type():
    pytest.importorskip("tangram")
    from chatspatial.tools.deconvolution import tangram as tangram_backend

    spatial, reference = _counts_pair()
    labels = np.array(["A"] * 30 + ["B"] * 30 + ["C"] * 30, dtype=object)
    labels[:5] = None
    reference.obs["ct"] = labels
    data = await prepare_deconvolution(
        spatial, reference, "ct", RecordingCtx(), min_common_genes=5
    )

    proportions, _stats = tangram_backend.deconvolve(data, n_epochs=5)

    assert sorted(proportions.columns) == ["A", "B", "C"]


# ---------------------------------------------------------------------------
# Tangram annotation: every mapping argument must exist in tangram-sc
# ---------------------------------------------------------------------------


def test_tangram_mapping_arguments_are_accepted_by_tangram():
    import inspect

    tg = pytest.importorskip("tangram")
    from chatspatial.models.data import AnnotationParameters
    from chatspatial.tools.annotation import _tangram_mapping_arguments

    fields = AnnotationParameters.model_fields
    optional = {"tangram_lambda_r": 0.4}
    if "tangram_lambda_neighborhood" in fields:
        optional["tangram_lambda_neighborhood"] = 0.2
    params = AnnotationParameters(
        method="tangram",
        tangram_mode="clusters",
        cluster_label="ct",
        **optional,
    )
    arguments = _tangram_mapping_arguments(params, device="cpu", cluster_label="ct")

    accepted = inspect.signature(tg.map_cells_to_space).parameters
    assert set(arguments) <= set(accepted), set(arguments) - set(accepted)


# ---------------------------------------------------------------------------
# Tangram deconvolution: unsupported modes are refused, not run as "cells"
# ---------------------------------------------------------------------------


@pytest.mark.asyncio
async def test_tangram_deconvolution_refuses_constrained_mode():
    from pydantic import ValidationError

    from chatspatial.models.data import DeconvolutionParameters
    from chatspatial.tools.deconvolution import tangram as tangram_backend
    from chatspatial.utils.exceptions import ParameterError

    with pytest.raises(ValidationError):
        DeconvolutionParameters(
            method="tangram", cell_type_key="ct", tangram_mode="constrained"
        )

    spatial, reference = _counts_pair()
    reference.obs["ct"] = ["A"] * 45 + ["B"] * 45
    data = await prepare_deconvolution(
        spatial, reference, "ct", RecordingCtx(), min_common_genes=5
    )
    with pytest.raises(ParameterError, match="constrained"):
        tangram_backend.deconvolve(data, mode="constrained", n_epochs=5)


# ---------------------------------------------------------------------------
# CARD: an unknown card_sample_key is an error, not a silent single sample
# ---------------------------------------------------------------------------


@pytest.mark.asyncio
async def test_card_rejects_unknown_sample_key(monkeypatch):
    from chatspatial.tools.deconvolution import card as card_backend
    from chatspatial.utils.exceptions import ParameterError

    def _r_reached(*_args, **_kwargs):
        raise AssertionError("CARD reached R with an unknown sample key")

    monkeypatch.setattr(card_backend, "validate_r_environment", _r_reached)
    spatial, reference = _counts_pair()
    reference.obs["ct"] = ["A"] * 45 + ["B"] * 45
    data = await prepare_deconvolution(
        spatial, reference, "ct", RecordingCtx(), min_common_genes=5
    )

    with pytest.raises(ParameterError, match="card_sample_key 'donor'"):
        card_backend.deconvolve(data, sample_key="donor")


# ---------------------------------------------------------------------------
# CellAssign: the model sees counts even when they live in layers["counts"]
# ---------------------------------------------------------------------------


def _fake_cellassign(monkeypatch, seen: dict, predictions: str = "frame"):
    import sys
    from types import ModuleType, SimpleNamespace

    from chatspatial.tools import annotation as ann

    class _FakeCellAssign:
        @staticmethod
        def setup_anndata(*_args, **_kwargs):
            return None

        def __init__(self, adata_subset, marker_gene_matrix, **_kwargs):
            seen["X"] = adata_subset.X
            seen["genes"] = list(adata_subset.var_names)
            self._n = adata_subset.n_obs
            self._types = list(marker_gene_matrix.columns)

        def train(self, **_kwargs):
            return None

        def predict(self):
            rng = np.random.default_rng(1)
            probs = rng.dirichlet(np.ones(len(self._types)), size=self._n)
            if predictions == "frame":
                return pd.DataFrame(probs, columns=self._types)
            return probs.argmax(axis=1)

    external = ModuleType("scvi.external")
    external.CellAssign = _FakeCellAssign
    monkeypatch.setitem(sys.modules, "scvi.external", external)
    monkeypatch.setattr(
        ann,
        "validate_scvi_tools",
        lambda *_a, **_k: SimpleNamespace(external=external),
    )
    return ann


@pytest.mark.asyncio
async def test_cellassign_models_counts_layer_not_normalized_x(monkeypatch):
    from chatspatial.models.data import AnnotationParameters

    seen: dict = {}
    ann = _fake_cellassign(monkeypatch, seen)
    rng = np.random.default_rng(0)
    counts = rng.poisson(4, (50, 12)).astype(np.float32)
    adata = ad.AnnData(np.log1p(counts / counts.sum(1, keepdims=True) * 1e4))
    adata.var_names = [f"gene_{i}" for i in range(12)]
    adata.obs_names = [f"cell_{i}" for i in range(50)]
    adata.layers["counts"] = counts

    params = AnnotationParameters(
        method="cellassign",
        marker_genes={"B": ["gene_3", "gene_1"], "T": ["gene_7"]},
    )
    await ann._annotate_with_cellassign(
        adata, params, RecordingCtx(), "cell_type_cellassign", "confidence_cellassign"
    )

    assert seen["genes"] == ["gene_3", "gene_1", "gene_7"]
    np.testing.assert_array_equal(np.asarray(seen["X"]), counts[:, [3, 1, 7]])


def test_predicted_class_confidence_equals_per_cell_loop():
    from chatspatial.tools.annotation import _predicted_class_confidence

    rng = np.random.default_rng(3)
    types = ["B cell", "T/NK", "Mono"]
    probs = pd.DataFrame(rng.dirichlet(np.ones(3), size=400), columns=types)
    probs.iloc[0] = [0.0005, 0.4995, 0.5]  # rounding boundary
    labels = probs.idxmax(axis=1).to_numpy(dtype=object)
    labels[::7] = "absent"

    expected = np.full(len(labels), np.nan)
    for i, label in enumerate(labels):
        if label in probs.columns:
            expected[i] = round(float(probs.iloc[i][label]), 3)
    got = _predicted_class_confidence(probs, pd.Categorical(labels), digits=3)
    np.testing.assert_array_equal(got, expected)

    array = probs.to_numpy()
    expected_array = np.array(
        [round(float(row[row.argmax()]), 3) for row in array], dtype=float
    )
    np.testing.assert_array_equal(
        _predicted_class_confidence(array, None, digits=3), expected_array
    )


# ---------------------------------------------------------------------------
# mLLMCellType: cluster names map back exactly
# ---------------------------------------------------------------------------


@pytest.mark.asyncio
@pytest.mark.parametrize("with_unclustered", [False, True])
async def test_mllmcelltype_maps_labels_containing_cluster_prefix(
    monkeypatch, with_unclustered
):
    from types import SimpleNamespace

    from chatspatial.models.data import AnnotationParameters
    from chatspatial.tools import annotation as ann

    seen: dict = {}

    def _annotate_clusters(marker_genes, **_kwargs):
        seen["keys"] = sorted(marker_genes)
        return {key: f"type of {key}" for key in marker_genes}

    fake = SimpleNamespace(annotate_clusters=_annotate_clusters)
    monkeypatch.setattr(ann, "require", lambda *_a, **_k: fake)

    rng = np.random.default_rng(0)
    adata = ad.AnnData(rng.poisson(3, (60, 30)).astype(np.float32))
    adata.var_names = [f"gene_{i}" for i in range(30)]
    clusters = np.array(["Cluster_1"] * 20 + ["Cluster_2"] * 20 + ["3"] * 20, object)
    if with_unclustered:
        clusters[:2] = None
    adata.obs["domain"] = pd.Categorical(clusters)

    params = AnnotationParameters(method="mllmcelltype", cluster_label="domain")
    ctx = RecordingCtx()
    await ann._annotate_with_mllmcelltype(adata, params, ctx, "out", "conf")

    assert seen["keys"] == ["Cluster_3", "Cluster_Cluster_1", "Cluster_Cluster_2"]
    out = adata.obs["out"].astype(str)
    assert (out[2:20] == "type of Cluster_Cluster_1").all()
    assert (out[40:] == "type of Cluster_3").all()
    assert (
        out[:2] == ("Unknown" if with_unclustered else "type of Cluster_Cluster_1")
    ).all()


# ---------------------------------------------------------------------------
# SPOTlight: spotlight_weight_id names the marker weight column it reads
# ---------------------------------------------------------------------------


def _r_package_available(package: str) -> bool:
    import shutil
    import subprocess

    rscript = shutil.which("Rscript")
    if rscript is None:
        return False
    probe = subprocess.run(
        [rscript, "-e", f"quit(status = !requireNamespace('{package}', quietly=TRUE))"],
        capture_output=True,
        check=False,
    )
    return probe.returncode == 0


@pytest.mark.asyncio
async def test_spotlight_honors_custom_weight_id():
    pytest.importorskip("rpy2")
    if not _r_package_available("SPOTlight"):
        pytest.skip("R package SPOTlight is not installed")
    from chatspatial.tools.deconvolution import spotlight as spotlight_backend

    rng = np.random.default_rng(0)
    n_genes, n_types = 120, 3
    profiles = rng.gamma(0.5, 2.0, (n_types, n_genes))
    for k in range(n_types):
        profiles[k, k * 10 : (k + 1) * 10] = 20
    labels = np.repeat([f"T{k}" for k in range(n_types)], 40)
    reference = ad.AnnData(
        rng.poisson(profiles[np.repeat(np.arange(n_types), 40)]).astype(np.float32)
    )
    reference.var_names = [f"g{i}" for i in range(n_genes)]
    reference.obs_names = [f"c{i}" for i in range(len(labels))]
    reference.obs["ct"] = labels
    mix = rng.dirichlet(np.ones(n_types), 25)
    spatial = ad.AnnData(rng.poisson(mix @ profiles * 5).astype(np.float32))
    spatial.var_names = reference.var_names
    spatial.obs_names = [f"s{i}" for i in range(25)]
    spatial.obsm["spatial"] = rng.uniform(0, 100, (25, 2))
    data = await prepare_deconvolution(
        spatial,
        reference,
        "ct",
        RecordingCtx(),
        require_int_dtype=True,
        require_counts=True,
        min_common_genes=5,
    )

    proportions, _stats = spotlight_backend.deconvolve(data, weight_id="weight")

    assert proportions.shape == (25, n_types)


def test_spotlight_sparse_counts_reach_r_as_the_dense_integer_matrix():
    pytest.importorskip("rpy2")
    from scipy import sparse

    from chatspatial.tools.deconvolution import spotlight as spotlight_backend
    from chatspatial.utils.dependency_manager import validate_r_environment

    rng = np.random.default_rng(2)
    dense = rng.poisson(0.4, (37, 23)).astype(np.int32)
    dense[:, 5] = 0  # an empty gene
    dense[4] = 0  # an empty cell
    matrix = sparse.csr_matrix(dense)
    r_env = validate_r_environment(None)
    ro = r_env.robjects

    with r_env.local_context(numpy=True) as r_context:
        r_context["spatial_counts"] = spotlight_backend._counts_for_r(matrix, ro)
        r_context["reference_counts"] = spotlight_backend._counts_for_r(dense, ro)
        ro.r(spotlight_backend._R_INTEGER_COUNTS)
        from_sparse = np.asarray(ro.r("spatial_counts"))
        from_dense = np.asarray(ro.r("reference_counts"))
        storage = list(
            ro.r("c(storage.mode(spatial_counts), storage.mode(reference_counts))")
        )

    assert storage == ["integer", "integer"]
    np.testing.assert_array_equal(from_sparse, dense.T)
    np.testing.assert_array_equal(from_dense, dense.T)


# ---------------------------------------------------------------------------
# Scanorama: batches whose cells are interleaved
# ---------------------------------------------------------------------------


def _scanorama_input(batches):
    rng = np.random.default_rng(5)
    n = len(batches)
    combined = ad.AnnData(rng.normal(size=(n, 20)).astype(np.float32))
    combined.obs_names = [f"cell_{i}" for i in range(n)]
    combined.obs["batch"] = pd.Categorical(batches)
    shift = np.where(np.asarray(batches) == "b", 3.0, 0.0)[:, None]
    combined.obsm["X_pca"] = (rng.normal(size=(n, 10)) + shift).astype(np.float32)
    return combined


def test_scanorama_handles_interleaved_batches():
    pytest.importorskip("scanorama")
    from chatspatial.tools.integration import _integrate_scanorama

    rng = np.random.default_rng(0)
    batches = list(rng.choice(["a", "b"], size=120))
    interleaved = _scanorama_input(batches)

    # Expected: the same cells stored batch by batch (first-appearance order).
    codes, _ = pd.factorize(np.asarray(batches))
    grouping = np.argsort(codes, kind="stable")
    grouped = interleaved[grouping].copy()
    _integrate_scanorama(grouped, "batch", 10, knn=10, sigma=15.0)
    expected = np.empty_like(grouped.obsm["X_scanorama"])
    expected[grouping] = grouped.obsm["X_scanorama"]

    _integrate_scanorama(interleaved, "batch", 10, knn=10, sigma=15.0)

    np.testing.assert_allclose(
        interleaved.obsm["X_scanorama"], expected, rtol=1e-6, atol=1e-7
    )


# ---------------------------------------------------------------------------
# annotate_cell_types: the reference is shared read-only, not deep-copied
# ---------------------------------------------------------------------------


class _DatasetCtx(RecordingCtx):
    def __init__(self, datasets):
        super().__init__()
        self.datasets = datasets

    async def get_adata(self, data_id):
        return self.datasets[data_id]

    async def set_adata(self, data_id, adata):
        self.datasets[data_id] = adata


@pytest.mark.asyncio
async def test_annotation_shares_reference_matrices_but_isolates_metadata(
    monkeypatch,
):
    from chatspatial.models.data import AnnotationParameters
    from chatspatial.tools import annotation as ann
    from chatspatial.utils.adata_utils import ensure_unique_var_names

    spatial, reference = _counts_pair()
    reference.var_names = ["dup"] * 2 + list(reference.var_names[2:])
    reference.obs["ct"] = ["A"] * 45 + ["B"] * 45
    reference.layers["counts"] = reference.X.copy()
    reference.raw = reference.copy()
    seen = {}

    async def _fake_tangram(adata, params, ctx, output_key, confidence_key, ref, **_):
        seen["shares_x"] = ref.X is reference.X
        seen["shares_counts"] = ref.layers["counts"] is reference.layers["counts"]
        ensure_unique_var_names(ref)  # what the scANVI and SingleR paths do
        ref.obs["_scvi_labels"] = 0
        ref.uns["_scvi_uuid"] = "x"
        ref.layers["new"] = ref.X
        adata.obs[output_key] = "A"
        return ann.AnnotationMethodOutput(["A"], {"A": adata.n_obs}, {})

    monkeypatch.setattr(ann, "_annotate_with_tangram", _fake_tangram)
    import chatspatial.utils.results_export as results_export

    monkeypatch.setattr(
        results_export, "export_analysis_result", lambda *_a, **_k: None
    )
    ctx = _DatasetCtx({"q": spatial, "ref": reference})
    params = AnnotationParameters(
        method="tangram", reference_data_id="ref", cell_type_key="ct"
    )

    await ann.annotate_cell_types("q", ctx, params)

    assert seen == {"shares_x": True, "shares_counts": True}
    assert ctx.datasets["ref"] is reference
    assert list(reference.var_names[:2]) == ["dup", "dup"]
    assert "_scvi_labels" not in reference.obs
    assert "_scvi_uuid" not in reference.uns
    assert {k for k in reference.layers if k is not None} == {"counts"}


@pytest.mark.asyncio
async def test_prepare_deconvolution_workspaces_hold_only_what_backends_read():
    spatial, reference = _counts_pair()
    reference.obs["ct"] = ["A"] * 45 + ["B"] * 45
    reference.var["highly_variable"] = True
    for adata in (spatial, reference):
        adata.layers["counts"] = adata.X.copy()
        adata.raw = adata.copy()
        adata.obsp["connectivities"] = np.eye(adata.n_obs)
    spatial.uns["spatial"] = {"lib": {"images": {}}}

    data = await prepare_deconvolution(
        spatial, reference, "ct", RecordingCtx(), min_common_genes=5
    )

    for workspace, source in ((data.spatial, spatial), (data.reference, reference)):
        assert workspace.raw is None
        assert not workspace.layers
        assert not workspace.obsp
        np.testing.assert_array_equal(np.asarray(workspace.X), source.layers["counts"])
        assert workspace.X is not source.layers["counts"]
    assert "highly_variable" in data.reference.var  # Tangram reads it
    np.testing.assert_array_equal(data.spatial.obsm["spatial"], spatial.obsm["spatial"])
    assert data.spatial.obsm["spatial"] is not spatial.obsm["spatial"]


# ---------------------------------------------------------------------------
# Deconvolution results: a rerun does not leave the previous run's columns
# ---------------------------------------------------------------------------


@pytest.mark.asyncio
async def test_rerun_with_other_cell_types_drops_stale_proportion_columns(
    monkeypatch,
):
    import chatspatial.tools.deconvolution as deconv

    monkeypatch.setattr(deconv, "export_analysis_result", lambda *_a, **_k: None)

    class _Ctx(RecordingCtx):
        async def set_adata(self, _data_id, _adata):
            return None

    adata, _reference = _counts_pair()
    adata.obs["deconvolution_flashdeconv_keep_me"] = 1.0  # not a cell type column
    first = pd.DataFrame(0.5, index=adata.obs_names, columns=["A", "B"])
    await deconv._store_results(adata, first, {}, "flashdeconv", "d", _Ctx())
    second = pd.DataFrame(0.5, index=adata.obs_names, columns=["B", "C"])
    await deconv._store_results(adata, second, {}, "flashdeconv", "d", _Ctx())

    columns = {
        c for c in adata.obs.columns if c.startswith("deconvolution_flashdeconv")
    }
    assert columns == {
        "deconvolution_flashdeconv_B",
        "deconvolution_flashdeconv_C",
        "deconvolution_flashdeconv_keep_me",
    }


# ---------------------------------------------------------------------------
# scType: vectorized assignment equals the per-cell rule
# ---------------------------------------------------------------------------


def _sctype_per_cell(scores_df):
    from chatspatial.tools.annotation import _softmax

    labels, confidence = [], []
    for column in scores_df.columns:
        cell_scores = scores_df[column]
        if cell_scores.isna().all():
            labels.append("Unknown")
            confidence.append(0.0)
            continue
        best = cell_scores.idxmax()
        if cell_scores.loc[best] > 0:
            labels.append(str(best))
            probabilities = _softmax(cell_scores.values)
            confidence.append(float(probabilities[cell_scores.index.get_loc(best)]))
        else:
            labels.append("Unknown")
            confidence.append(0.0)
    return labels, confidence


def test_sctype_assignment_equals_per_cell_rule():
    from chatspatial.tools.annotation import _assign_sctype_celltypes

    rng = np.random.default_rng(0)
    values = rng.normal(size=(12, 3000)) * rng.choice([0.5, 3, 30], size=(1, 3000))
    values[rng.random(values.shape) < 0.05] = np.nan
    values[:, 0] = np.nan
    values[:, 1] = -1.0
    values[0, 2] = np.inf
    values[:, 3] = 0.0
    values[1, 4] = -np.inf
    values[:, 5] = 1e3
    scores = pd.DataFrame(
        values,
        index=[f"Type {i}" for i in range(12)],
        columns=[f"cell_{i}" for i in range(3000)],
    )

    assert _assign_sctype_celltypes(scores, None) == _sctype_per_cell(scores)


# ---------------------------------------------------------------------------
# Published candidates share the source matrices; the source stays unchanged
# ---------------------------------------------------------------------------


def _preprocessed_like(prefix: str, n: int = 40, seed: int = 0):
    from scipy import sparse

    rng = np.random.default_rng(seed)
    counts = sparse.csr_matrix(rng.poisson(3, (n, 30)).astype(np.float32))
    adata = ad.AnnData(np.log1p(counts.toarray()))
    adata.var_names = [f"g{i}" for i in range(30)]
    adata.obs_names = [f"{prefix}{i}" for i in range(n)]
    adata.raw = ad.AnnData(counts, var=adata.var.copy(), obs=adata.obs.copy())
    adata.obsm["spatial"] = rng.uniform(0, 100, (n, 2))
    adata.obs["domain"] = pd.Categorical(np.arange(n) % 4)
    return adata


def _snapshot(adata):
    return {
        "obs": set(adata.obs.columns),
        "obsm": set(adata.obsm),
        "uns": set(adata.uns),
        "X": np.asarray(adata.X).copy(),
        "raw": adata.raw.X.toarray().copy(),
    }


def _assert_unchanged(adata, snapshot):
    assert set(adata.obs.columns) == snapshot["obs"]
    assert set(adata.obsm) == snapshot["obsm"]
    assert set(adata.uns) == snapshot["uns"]
    np.testing.assert_array_equal(np.asarray(adata.X), snapshot["X"])
    np.testing.assert_array_equal(adata.raw.X.toarray(), snapshot["raw"])


@pytest.mark.asyncio
async def test_annotation_candidate_shares_query_matrices(monkeypatch):
    import chatspatial.utils.results_export as results_export
    from chatspatial.models.data import AnnotationParameters
    from chatspatial.tools.annotation import annotate_cell_types

    monkeypatch.setattr(
        results_export, "export_analysis_result", lambda *_a, **_k: None
    )
    query = _preprocessed_like("q")
    before = _snapshot(query)
    ctx = _DatasetCtx({"q": query})
    params = AnnotationParameters(
        method="marker_score",
        cluster_label="domain",
        marker_genes={"A": ["g1", "g2"], "B": ["g5"]},
    )

    result = await annotate_cell_types("q", ctx, params)

    published = ctx.datasets["q"]
    assert published is not query and published.X is query.X
    assert result.output_key in published.obs
    _assert_unchanged(query, before)


@pytest.mark.asyncio
async def test_deconvolution_candidate_shares_spatial_matrices(monkeypatch):
    pytest.importorskip("flashdeconv")
    import chatspatial.tools.deconvolution as deconv
    from chatspatial.models.data import DeconvolutionParameters

    monkeypatch.setattr(deconv, "export_analysis_result", lambda *_a, **_k: None)
    spatial = _preprocessed_like("s", n=40)
    reference = _preprocessed_like("c", n=60, seed=1)
    reference.obs["ct"] = ["A"] * 30 + ["B"] * 30
    before = _snapshot(spatial)
    ctx = _DatasetCtx({"sp": spatial, "ref": reference})
    params = DeconvolutionParameters(
        method="flashdeconv", reference_data_id="ref", cell_type_key="ct"
    )
    monkeypatch.setattr(
        deconv,
        "prepare_deconvolution",
        _min_genes(deconv.prepare_deconvolution),
    )

    result = await deconv.deconvolve_spatial_data("sp", ctx, params)

    published = ctx.datasets["sp"]
    assert published is not spatial and published.X is spatial.X
    assert result.proportions_key in published.obsm
    _assert_unchanged(spatial, before)


def _min_genes(prepare):
    async def _prepare(*args, **kwargs):
        kwargs["min_common_genes"] = 5
        return await prepare(*args, **kwargs)

    return _prepare


@pytest.mark.asyncio
async def test_registration_candidates_share_slice_matrices(monkeypatch):
    pytest.importorskip("paste")
    from chatspatial.models.data import RegistrationParameters
    from chatspatial.tools import spatial_registration as reg

    monkeypatch.setattr(reg, "export_analysis_result", lambda *_a, **_k: None)
    source, target = _preprocessed_like("a"), _preprocessed_like("b", seed=1)
    snapshots = (_snapshot(source), _snapshot(target))

    class _Ctx(_DatasetCtx):
        async def set_adatas(self, mapping):
            self.datasets.update(mapping)

    ctx = _Ctx({"a": source, "b": target})
    await reg.register_spatial_slices_mcp(
        "a", "b", ctx, RegistrationParameters(paste_numItermax=10)
    )

    for key, original, snapshot in (
        ("a", source, snapshots[0]),
        ("b", target, snapshots[1]),
    ):
        published = ctx.datasets[key]
        assert published is not original and published.X is original.X
        assert "spatial_registered" in published.obsm
        _assert_unchanged(original, snapshot)


def test_pooling_from_raw_counts_leaves_the_samples_raw_unchanged():
    from chatspatial.tools.integration import concatenate_samples_without_correction

    first, second = _preprocessed_like("a"), _preprocessed_like("b", seed=1)
    raw_before = [first.raw.X.toarray().copy(), second.raw.X.toarray().copy()]

    combined = concatenate_samples_without_correction(
        [first, second], batch_key="batch", sample_keys=["a", "b"]
    )

    np.testing.assert_array_equal(
        combined.layers["counts"].toarray(), np.vstack(raw_before)
    )
    np.testing.assert_array_equal(first.raw.X.toarray(), raw_before[0])
    np.testing.assert_array_equal(second.raw.X.toarray(), raw_before[1])


def _integration_sample(prefix: str, seed: int):
    import scanpy as sc
    from scipy import sparse

    rng = np.random.default_rng(seed)
    counts = sparse.csr_matrix(rng.poisson(2, (80, 120)).astype(np.float32))
    adata = ad.AnnData(counts.copy())
    adata.var_names = [f"g{i}" for i in range(120)]
    adata.obs_names = [f"{prefix}{i}" for i in range(80)]
    adata.layers["counts"] = counts
    adata.raw = adata.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    adata.var["highly_variable"] = np.arange(120) < 60
    return adata


def test_classical_integration_keeps_the_pooled_raw_without_touching_inputs():
    pytest.importorskip("harmonypy")
    from chatspatial.tools.integration import integrate_multiple_samples

    samples = [_integration_sample("a", 0), _integration_sample("b", 1)]
    raw_before = [s.raw.X.toarray().copy() for s in samples]

    combined = integrate_multiple_samples(
        samples, method="harmony", n_pcs=10, sample_keys=["a", "b"]
    )

    assert combined.raw is not None and combined.raw.n_vars == 120
    assert combined.raw.n_obs == combined.n_obs == 160
    np.testing.assert_array_equal(combined.raw.X.toarray(), np.vstack(raw_before))
    for sample, before in zip(samples, raw_before, strict=True):
        assert sample.raw is not None
        np.testing.assert_array_equal(sample.raw.X.toarray(), before)


def test_classical_integration_of_a_merged_input_keeps_its_raw():
    pytest.importorskip("harmonypy")
    from chatspatial.tools.integration import integrate_multiple_samples

    merged = ad.concat(
        [_integration_sample("a", 0), _integration_sample("b", 1)],
        label="batch",
        keys=["a", "b"],
        index_unique=":",
    )
    merged.raw = ad.concat(
        [
            _integration_sample("a", 0).raw.to_adata(),
            _integration_sample("b", 1).raw.to_adata(),
        ],
        index_unique=":",
        keys=["a", "b"],
    )
    merged.var["highly_variable"] = np.arange(120) < 60

    integrate_multiple_samples(merged, method="harmony", n_pcs=10)

    assert merged.raw is not None  # the caller's dataset is not stripped


# ---------------------------------------------------------------------------
# Tangram: the same input maps the same way in every process
# ---------------------------------------------------------------------------

_TANGRAM_RUN = r"""
import asyncio, sys, warnings
warnings.filterwarnings("ignore")
import numpy as np, anndata as ad
from chatspatial.tools.deconvolution.base import prepare_deconvolution
from chatspatial.tools.deconvolution import tangram as backend

class Ctx:
    async def warning(self, m): pass

rng = np.random.default_rng(0)
genes = [f"gene_{i}" for i in range(80)]
ref = ad.AnnData(rng.poisson(3, (90, 80)).astype(np.float32))
ref.var_names = genes
ref.obs_names = [f"c{i}" for i in range(90)]
ref.obs["ct"] = ["A"] * 30 + ["B"] * 30 + ["C"] * 30
sp = ad.AnnData(rng.poisson(6, (30, 80)).astype(np.float32))
sp.var_names = genes
sp.obs_names = [f"s{i}" for i in range(30)]
sp.obsm["spatial"] = rng.uniform(0, 100, (30, 2))
data = asyncio.run(prepare_deconvolution(sp, ref, "ct", Ctx(), min_common_genes=5))
np.random.seed(7)
before = np.random.get_state()[1].copy()
proportions, _ = backend.deconvolve(data, n_epochs=20)
assert np.array_equal(np.random.get_state()[1], before), "global RNG was reseeded"
np.save(sys.argv[1], proportions.to_numpy())
"""


def test_tangram_deconvolution_is_reproducible_across_processes(tmp_path):
    import os
    import subprocess
    import sys
    from pathlib import Path

    pytest.importorskip("tangram")
    script = tmp_path / "run.py"
    script.write_text(_TANGRAM_RUN)
    # A script's sys.path starts at its own directory, so without this the
    # child imports whichever chatspatial is installed, not the tree under test.
    repo_root = str(Path(__file__).resolve().parents[2])
    python_path = os.pathsep.join(
        p for p in (repo_root, os.environ.get("PYTHONPATH", "")) if p
    )
    results = []
    for hash_seed in ("1", "2"):
        out = tmp_path / f"p{hash_seed}.npy"
        env = {**os.environ, "PYTHONHASHSEED": hash_seed, "PYTHONPATH": python_path}
        completed = subprocess.run(
            [sys.executable, str(script), str(out)],
            env=env,
            capture_output=True,
            text=True,
            check=False,
            timeout=300,
        )
        assert completed.returncode == 0, completed.stderr[-2000:]
        results.append(np.load(out))
    np.testing.assert_array_equal(results[0], results[1])


# ---------------------------------------------------------------------------
# Seeds: scANVI trains under a fixed scvi-tools seed; seeds are reported
# ---------------------------------------------------------------------------


def test_scvi_seed_sets_and_restores_process_random_state():
    import random
    from types import SimpleNamespace

    torch = pytest.importorskip("torch")
    from chatspatial.tools.annotation import SCVI_RANDOM_SEED, _scvi_seed

    class _Settings:
        _seed = None

        @property
        def seed(self):
            return self._seed

        @seed.setter
        def seed(self, value):  # like scvi's setter: seed_everything(value)
            random.seed(value)
            np.random.seed(value)
            torch.manual_seed(value)
            self._seed = value

    fake_scvi = SimpleNamespace(settings=_Settings())
    np.random.seed(123)
    expected_next = np.random.get_state()[1].copy()
    inside = []
    for _ in range(2):
        with _scvi_seed(fake_scvi, SCVI_RANDOM_SEED):
            assert fake_scvi.settings.seed == SCVI_RANDOM_SEED
            inside.append((np.random.rand(), torch.rand(1).item(), random.random()))
    assert inside[0] == inside[1]  # the seeded draws replay
    assert fake_scvi.settings.seed is None
    np.testing.assert_array_equal(np.random.get_state()[1], expected_next)


def test_scanvi_training_epochs_honor_explicit_n_epochs():
    from chatspatial.models.data import AnnotationParameters
    from chatspatial.tools.annotation import _scanvi_training_epochs
    from chatspatial.utils.exceptions import ParameterError

    base = {"method": "scanvi", "reference_data_id": "ref", "cell_type_key": "ct"}
    assert _scanvi_training_epochs(AnnotationParameters(**base)) == 20
    assert _scanvi_training_epochs(AnnotationParameters(**base, n_epochs=50)) == 50
    assert (
        _scanvi_training_epochs(AnnotationParameters(**base, scanvi_scanvi_epochs=30))
        == 30
    )
    with pytest.raises(ParameterError, match="both set"):
        _scanvi_training_epochs(
            AnnotationParameters(**base, n_epochs=50, scanvi_scanvi_epochs=30)
        )


@pytest.mark.asyncio
async def test_annotation_reports_the_tangram_seed(monkeypatch):
    import chatspatial.utils.results_export as results_export
    from chatspatial.models.data import AnnotationParameters
    from chatspatial.tools import annotation as ann

    monkeypatch.setattr(
        results_export, "export_analysis_result", lambda *_a, **_k: None
    )

    async def _fake_tangram(adata, params, ctx, output_key, confidence_key, ref, **_):
        adata.obs[output_key] = "A"
        return ann.AnnotationMethodOutput(["A"], {"A": adata.n_obs}, {})

    monkeypatch.setattr(ann, "_annotate_with_tangram", _fake_tangram)
    spatial, reference = _counts_pair()
    reference.obs["ct"] = ["A"] * 45 + ["B"] * 45
    ctx = _DatasetCtx({"q": spatial, "ref": reference})
    params = AnnotationParameters(
        method="tangram", reference_data_id="ref", cell_type_key="ct"
    )

    result = await ann.annotate_cell_types("q", ctx, params)

    assert result.random_seed == ann.TANGRAM_RANDOM_SEED
    metadata = ctx.datasets["q"].uns["annotation_tangram_ref_metadata"]
    assert metadata["parameters"]["random_seed"] == ann.TANGRAM_RANDOM_SEED


@pytest.mark.asyncio
async def test_deconvolution_reports_the_tangram_seed(monkeypatch):
    import chatspatial.tools.deconvolution as deconv
    from chatspatial.tools.annotation import TANGRAM_RANDOM_SEED

    monkeypatch.setattr(deconv, "export_analysis_result", lambda *_a, **_k: None)

    class _Ctx(RecordingCtx):
        async def set_adata(self, _data_id, _adata):
            return None

    adata, _reference = _counts_pair()
    proportions = pd.DataFrame(0.5, index=adata.obs_names, columns=["A", "B"])
    result = await deconv._store_results(
        adata, proportions, {"random_seed": TANGRAM_RANDOM_SEED}, "tangram", "d", _Ctx()
    )

    assert result.random_seed == TANGRAM_RANDOM_SEED
    assert (
        adata.uns["deconvolution_tangram_metadata"]["parameters"]["random_seed"]
        == TANGRAM_RANDOM_SEED
    )


@pytest.mark.asyncio
async def test_mllmcelltype_single_mode_applies_cluster_cache_and_verbosity(
    monkeypatch,
):
    from types import SimpleNamespace

    from chatspatial.models.data import AnnotationParameters
    from chatspatial.tools import annotation as ann

    calls: dict = {}

    def _annotate_clusters(marker_genes, **kwargs):
        calls["single"] = (sorted(marker_genes), kwargs)
        return {key: "T" for key in marker_genes}

    def _consensus(marker_genes, **kwargs):
        calls["consensus"] = kwargs
        return {"consensus": {key: "T" for key in kwargs["clusters_to_analyze"]}}

    fake = SimpleNamespace(
        annotate_clusters=_annotate_clusters,
        interactive_consensus_annotation=_consensus,
    )
    monkeypatch.setattr(ann, "require", lambda *_a, **_k: fake)
    rng = np.random.default_rng(0)
    adata = ad.AnnData(rng.poisson(3, (60, 30)).astype(np.float32))
    adata.var_names = [f"gene_{i}" for i in range(30)]
    adata.obs["domain"] = pd.Categorical(np.repeat(["1", "2", "3"], 20))

    params = AnnotationParameters(
        method="mllmcelltype",
        cluster_label="domain",
        mllm_clusters_to_analyze=["1", "3"],
        mllm_force_rerun=True,
        mllm_verbose=True,
    )
    await ann._annotate_with_mllmcelltype(adata, params, RecordingCtx(), "out", "c")

    keys, kwargs = calls["single"]
    assert keys == ["Cluster_1", "Cluster_3"]
    assert kwargs["use_cache"] is False
    assert kwargs["log_level"] == "INFO"
    assert (adata.obs["out"].astype(str)[20:40] == "Unknown").all()

    quiet = AnnotationParameters(method="mllmcelltype", cluster_label="domain")
    await ann._annotate_with_mllmcelltype(adata, quiet, RecordingCtx(), "out", "c")
    assert calls["single"][1]["log_level"] == "WARNING"
    assert calls["single"][1]["use_cache"] is True

    consensus = AnnotationParameters(
        method="mllmcelltype",
        cluster_label="domain",
        mllm_use_consensus=True,
        mllm_models=["m1", "m2"],
        mllm_clusters_to_analyze=["2"],
    )
    await ann._annotate_with_mllmcelltype(adata, consensus, RecordingCtx(), "out", "c")
    assert calls["consensus"]["clusters_to_analyze"] == ["Cluster_2"]


# ---------------------------------------------------------------------------
# Every scvi-tools model trains under the fixed seed and reports it
# ---------------------------------------------------------------------------


class _SeedRecordingSettings:
    def __init__(self):
        self._seed = None

    @property
    def seed(self):
        return self._seed

    @seed.setter
    def seed(self, value):
        self._seed = value


def _install_fake_scvi(monkeypatch):
    import sys
    from types import ModuleType

    fake = ModuleType("scvi")
    fake.settings = _SeedRecordingSettings()
    monkeypatch.setitem(sys.modules, "scvi", fake)
    return fake


@pytest.mark.asyncio
async def test_stereoscope_trains_under_the_scvi_seed(monkeypatch):
    pytest.importorskip("torch")
    import sys
    from types import ModuleType

    from chatspatial.tools.deconvolution import stereoscope
    from chatspatial.tools.model_seeds import SCVI_RANDOM_SEED

    fake = _install_fake_scvi(monkeypatch)
    seen = []

    class _RNA:
        @staticmethod
        def setup_anndata(*_a, **_k):
            return None

        def __init__(self, _ref):
            return None

        def train(self, **_k):
            seen.append(fake.settings.seed)

    class _Spatial(_RNA):
        @classmethod
        def from_rna_model(cls, spatial, _rna):
            inst = cls(None)
            inst._n = spatial.n_obs
            return inst

        def get_proportions(self):
            return np.tile([0.5, 0.5], (self._n, 1))

    external = ModuleType("scvi.external")
    external.RNAStereoscope, external.SpatialStereoscope = _RNA, _Spatial
    monkeypatch.setitem(sys.modules, "scvi.external", external)
    monkeypatch.setattr(stereoscope, "require_module", lambda *_a, **_k: external)
    spatial, reference = _counts_pair()
    reference.obs["ct"] = ["A"] * 45 + ["B"] * 45
    data = await prepare_deconvolution(
        spatial, reference, "ct", RecordingCtx(), min_common_genes=5
    )

    _proportions, stats = stereoscope.deconvolve(data, n_epochs=4)

    assert seen == [SCVI_RANDOM_SEED, SCVI_RANDOM_SEED]
    assert fake.settings.seed is None
    assert stats["random_seed"] == SCVI_RANDOM_SEED


def test_scvi_integration_trains_under_the_scvi_seed(monkeypatch):
    pytest.importorskip("torch")
    from types import SimpleNamespace

    from chatspatial.tools import integration
    from chatspatial.tools.model_seeds import SCVI_RANDOM_SEED

    fake = _install_fake_scvi(monkeypatch)
    seen = []

    class _SCVI:
        @staticmethod
        def setup_anndata(*_a, **_k):
            return None

        def __init__(self, adata, **_k):
            self._n = adata.n_obs

        def train(self, **_k):
            seen.append(fake.settings.seed)

        def get_latent_representation(self):
            return np.random.default_rng(0).normal(size=(self._n, 3))

    fake.model = SimpleNamespace(SCVI=_SCVI)
    monkeypatch.setattr(integration, "require", lambda *_a, **_k: fake)
    first, second = _integration_sample("a", 0), _integration_sample("b", 1)
    combined = ad.concat([first, second], label="batch", keys=["a", "b"])
    combined.layers["counts"] = ad.concat(
        [first.raw.to_adata(), second.raw.to_adata()]
    ).X

    integration.integrate_with_scvi(combined, batch_key="batch", n_epochs=2)

    assert seen == [SCVI_RANDOM_SEED]
    assert fake.settings.seed is None


def test_destvi_deterministic_option_is_scoped_and_wired():
    torch = pytest.importorskip("torch")
    from chatspatial.models.data import DeconvolutionParameters
    from chatspatial.tools.deconvolution import METHOD_REGISTRY
    from chatspatial.tools.deconvolution.destvi import _deterministic_torch

    before = torch.are_deterministic_algorithms_enabled()
    with _deterministic_torch(torch, True):
        assert torch.are_deterministic_algorithms_enabled()
    assert torch.are_deterministic_algorithms_enabled() == before
    with _deterministic_torch(torch, False):
        assert torch.are_deterministic_algorithms_enabled() == before

    params = DeconvolutionParameters(
        method="destvi", cell_type_key="ct", destvi_deterministic=True
    )
    kwargs = METHOD_REGISTRY["destvi"].extract_kwargs(params)
    assert kwargs["deterministic"] is True
    assert (
        METHOD_REGISTRY["destvi"].extract_kwargs(
            DeconvolutionParameters(method="destvi", cell_type_key="ct")
        )["deterministic"]
        is False
    )
