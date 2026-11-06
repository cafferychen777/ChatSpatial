"""visualize_data must leave the managed dataset exactly as it found it.

Scanpy, scVelo, CellRank and infercnvpy plotting functions write into the
object they draw (categorical conversion, ``uns`` colors, cached embeddings,
recomputed PCA metadata). Those writes must stay on a per-plot working copy.
"""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

from chatspatial.models.data import VisualizationParameters
from chatspatial.tools.visualization import main as viz_main


class _Ctx:
    def __init__(self, adata):
        self._adata = adata

    async def get_adata(self, _data_id: str):
        return self._adata

    async def info(self, _msg: str) -> None:
        return None

    async def warning(self, _msg: str) -> None:
        return None


def _snapshot(adata: ad.AnnData) -> dict:
    return {
        "obs_dtypes": {k: str(v) for k, v in adata.obs.dtypes.items()},
        "obs_cols": list(adata.obs.columns),
        "uns": set(adata.uns),
        "obsm": set(adata.obsm),
        "obsp": set(adata.obsp),
        "layers": set(adata.layers),
        "var_cols": list(adata.var.columns),
        "pca_marker": adata.uns.get("pca", {}).get("marker"),
        "nested": dict(adata.uns.get("nested", {})),
    }


@pytest.fixture
def trajectory_adata() -> ad.AnnData:
    rng = np.random.default_rng(0)
    n = 120
    adata = ad.AnnData(X=rng.poisson(2, (n, 12)).astype(np.float32))
    adata.var_names = [f"g{i}" for i in range(12)]
    adata.obsm["spatial"] = rng.random((n, 2)) * 100
    adata.obsm["X_umap"] = rng.random((n, 2))
    adata.obs["cell_type"] = np.array(list("abc"), dtype=object)[rng.integers(0, 3, n)]
    adata.obs["palantir_pseudotime"] = rng.random(n)
    adata.obs["palantir_entropy"] = rng.random(n)
    adata.obsm["palantir_branch_probs"] = pd.DataFrame(
        rng.dirichlet([1, 1], n), index=adata.obs_names, columns=["F1", "F2"]
    )
    adata.uns["pca"] = {"marker": "expression"}
    adata.uns["nested"] = {"k": 0}
    return adata


@pytest.mark.parametrize(
    "plot_type,subtype",
    [
        ("trajectory", "pseudotime"),
        ("trajectory", "palantir"),
        ("expression", "heatmap"),
        ("expression", "dotplot"),
        ("expression", "violin"),
    ],
)
async def test_visualize_data_does_not_mutate_dataset(
    trajectory_adata, tmp_path, plot_type, subtype
):
    before = _snapshot(trajectory_adata)
    extra = {}
    if plot_type == "expression":
        extra = {"feature": ["g0", "g1", "g2"], "cluster_key": "cell_type"}
    params = VisualizationParameters(
        plot_type=plot_type,
        subtype=subtype,
        output_path=str(tmp_path / f"{plot_type}_{subtype}.png"),
        **extra,
    )

    await viz_main.visualize_data("d1", _Ctx(trajectory_adata), params)

    assert _snapshot(trajectory_adata) == before
    assert plt.get_fignums() == []


async def test_handler_writes_stay_on_the_plot_copy(
    trajectory_adata, tmp_path, monkeypatch
):
    source = trajectory_adata
    before = _snapshot(source)
    seen = {}

    async def _writer(adata, _params, _ctx):
        seen["same_object"] = adata is source
        seen["shares_x"] = adata.X is source.X
        adata.obs["cell_type"] = adata.obs["cell_type"].astype("category")
        adata.obs["tmp"] = 1.0
        adata.uns["cell_type_colors"] = ["#000000"] * 3
        adata.uns["pca"] = {"marker": "cnv"}
        adata.uns["nested"]["k"] = 1
        adata.obsm["velocity_umap"] = np.zeros((adata.n_obs, 2))
        return plt.figure()

    monkeypatch.setitem(viz_main.PLOT_HANDLERS, "trajectory", _writer)
    await viz_main.visualize_data(
        "d1",
        _Ctx(source),
        VisualizationParameters(
            plot_type="trajectory", output_path=str(tmp_path / "w.png")
        ),
    )

    assert seen == {"same_object": False, "shares_x": True}
    assert _snapshot(source) == before


async def test_cnv_heatmap_keeps_the_expression_pca_metadata(
    trajectory_adata, tmp_path
):
    pytest.importorskip("infercnvpy")
    import scipy.sparse as sp

    adata = trajectory_adata
    rng = np.random.default_rng(1)
    adata.obs["cnv_clusters"] = rng.choice(["0", "1", "2"], adata.n_obs)
    adata.obsm["X_cnv"] = sp.csr_matrix(rng.normal(0, 0.2, (adata.n_obs, 60)))
    adata.uns["cnv"] = {"chr_pos": {"chr1": 0, "chr2": 30}}
    before = _snapshot(adata)

    await viz_main.visualize_data(
        "d1",
        _Ctx(adata),
        VisualizationParameters(
            plot_type="cnv", subtype="heatmap", output_path=str(tmp_path / "cnv.png")
        ),
    )

    assert _snapshot(adata) == before
    assert adata.uns["pca"] == {"marker": "expression"}
