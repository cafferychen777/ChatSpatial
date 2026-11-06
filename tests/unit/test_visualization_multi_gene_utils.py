"""Unit tests for multi-gene and LR visualization contracts."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pytest

from chatspatial.models.data import VisualizationParameters
from chatspatial.tools.visualization import multi_gene as viz_mg
from chatspatial.utils.exceptions import ProcessingError


class DummyCtx:
    def __init__(self):
        self.infos: list[str] = []
        self.warnings: list[str] = []

    async def info(self, msg: str):
        self.infos.append(msg)

    async def warning(self, msg: str):
        self.warnings.append(msg)


@pytest.mark.asyncio
async def test_spatial_interaction_visualization_validates_pairs_and_wraps_errors(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = minimal_spatial_adata.copy()
    with pytest.raises(ProcessingError, match="No ligand-receptor pairs provided"):
        await viz_mg.create_spatial_interaction_visualization(
            adata,
            VisualizationParameters(plot_type="interaction", lr_pairs=None),
            context=DummyCtx(),
        )

    monkeypatch.setattr(
        viz_mg,
        "require_spatial_coords",
        lambda _a: (_ for _ in ()).throw(ValueError("bad spatial")),
    )
    with pytest.raises(ValueError, match="bad spatial"):
        await viz_mg.create_spatial_interaction_visualization(
            adata,
            VisualizationParameters(
                plot_type="interaction", lr_pairs=[("gene_0", "gene_1")]
            ),
            context=DummyCtx(),
        )


@pytest.mark.asyncio
async def test_spatial_interaction_visualization_success_and_missing_gene_warning(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    adata = minimal_spatial_adata.copy()
    rng = np.random.default_rng(42)
    monkeypatch.setattr(viz_mg, "require_spatial_coords", lambda _a: _a.obsm["spatial"])

    def _expr(_adata, gene):
        if gene == "gene_0":
            out = np.zeros(_adata.n_obs)
            out[:15] = rng.uniform(2.0, 3.0, 15)
            return out
        if gene == "gene_1":
            out = np.zeros(_adata.n_obs)
            out[10:35] = rng.uniform(2.0, 3.0, 25)
            return out
        return np.zeros(_adata.n_obs)

    monkeypatch.setattr(viz_mg, "get_gene_expression", _expr)
    ctx = DummyCtx()
    fig = await viz_mg.create_spatial_interaction_visualization(
        adata,
        VisualizationParameters(
            plot_type="interaction",
            lr_pairs=[("gene_0", "gene_1"), ("missing", "gene_1")],
        ),
        context=ctx,
    )
    assert "Ligand-Receptor" in fig.axes[0].get_title()
    assert any("not found in expression data" in msg for msg in ctx.warnings)
    fig.clf()


@pytest.mark.asyncio
async def test_interaction_links_spread_over_ligand_cells_and_stay_local():
    import anndata as ad

    rng = np.random.default_rng(0)
    n = 1200
    coords = rng.random((n, 2)) * 1000
    X = rng.poisson(1.0, (n, 2)).astype(np.float32)
    adata = ad.AnnData(X=X)
    adata.var_names = ["LIG", "REC"]
    adata.obsm["spatial"] = coords

    fig = await viz_mg.create_spatial_interaction_visualization(
        adata,
        VisualizationParameters(
            plot_type="interaction", lr_pairs=[("LIG", "REC")], figure_size=[5, 4]
        ),
    )
    try:
        ax = fig.axes[0]
        links = [line.get_xydata() for line in ax.lines]
        assert 0 < len(links) <= 50
        origins = {tuple(link[0]) for link in links}
        # The links start from many ligand cells, not one row of a distance
        # matrix, and join near neighbours rather than cells across the tissue.
        assert len(origins) == len(links)
        lengths = [np.linalg.norm(link[1] - link[0]) for link in links]
        assert max(lengths) < 60
        assert ax.yaxis_inverted()
        np.testing.assert_allclose(fig.get_size_inches(), [5, 4])
    finally:
        plt.close(fig)


def test_nearest_lr_links_skips_self_matches():
    coords = np.array([[0.0, 0.0], [1.0, 0.0], [10.0, 0.0]])
    links = viz_mg._nearest_lr_links(
        coords, np.array([0, 2]), np.array([0, 1]), max_links=5
    )
    assert links == [(0, 1), (2, 1)]
