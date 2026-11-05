"""Visualization parameters must reach the drawing code.

Covers three wiring faults: tissue-image fields that no plot read, multi-panel
spatial plots whose gene panels were flipped back upright by a second
``invert_yaxis()`` toggle, and ``figure_size`` being dropped by the expression
heatmap, dot plot and violin plot.
"""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import pytest  # noqa: E402
from matplotlib.image import AxesImage  # noqa: E402

from chatspatial.models.data import VisualizationParameters  # noqa: E402
from chatspatial.tools.visualization import expression as expr  # noqa: E402
from chatspatial.tools.visualization import feature as feat  # noqa: E402
from chatspatial.tools.visualization import multi_gene  # noqa: E402
from chatspatial.tools.visualization.core import (  # noqa: E402
    draw_tissue_image,
    plot_spatial_feature,
)

pytestmark = pytest.mark.unit


@pytest.fixture(autouse=True)
def _close_figures():
    yield
    plt.close("all")


@pytest.fixture
def adata_with_image(minimal_spatial_adata):
    adata = minimal_spatial_adata
    adata.obs["cluster"] = pd.Categorical(
        np.where(np.arange(adata.n_obs) % 2 == 0, "a", "b")
    )
    # Full-resolution coordinates span 0-100; a hires image at scale 0.5
    # is 50x50 pixels and must be stretched back to cover 0-100.
    adata.uns["spatial"] = {
        "lib": {
            "images": {"hires": np.full((50, 50, 3), 0.5)},
            "scalefactors": {
                "spot_diameter_fullres": 5.0,
                "tissue_hires_scalef": 0.5,
            },
        }
    }
    return adata


def _images(ax):
    return [child for child in ax.get_children() if isinstance(child, AxesImage)]


def _data_axes(fig):
    return [ax for ax in fig.axes if ax.collections and ax.get_visible()]


# ---------------------------------------------------------------------------
# show_tissue_image / alpha_img
# ---------------------------------------------------------------------------


def test_tissue_image_drawn_in_fullres_frame_with_alpha_img(adata_with_image):
    fig, ax = plt.subplots()
    params = VisualizationParameters(alpha_img=0.7)

    assert draw_tissue_image(adata_with_image, ax, params) is True

    (image,) = _images(ax)
    assert image.get_alpha() == pytest.approx(0.7)
    # 50 px at scale 0.5 spans 100 full-resolution pixels, top-left origin.
    assert image.get_extent() == pytest.approx([0, 100, 100, 0])


def test_tissue_image_falls_back_to_lowres(adata_with_image):
    lib = adata_with_image.uns["spatial"]["lib"]
    lib["images"] = {"lowres": np.zeros((10, 20, 3))}
    lib["scalefactors"] = {"tissue_lowres_scalef": 0.1}
    _, ax = plt.subplots()

    assert draw_tissue_image(adata_with_image, ax, VisualizationParameters())
    assert _images(ax)[0].get_extent() == pytest.approx([0, 200, 100, 0])


@pytest.mark.parametrize(
    "case",
    ["flag_off", "other_key", "two_libraries", "no_scalefactor"],
)
def test_tissue_image_skipped_when_it_cannot_be_registered(adata_with_image, case):
    params = VisualizationParameters()
    spatial_key = "spatial"
    if case == "flag_off":
        params = VisualizationParameters(show_tissue_image=False)
    elif case == "other_key":
        spatial_key = "spatial_registered"
    elif case == "two_libraries":
        adata_with_image.uns["spatial"]["lib2"] = adata_with_image.uns["spatial"]["lib"]
    elif case == "no_scalefactor":
        del adata_with_image.uns["spatial"]["lib"]["scalefactors"][
            "tissue_hires_scalef"
        ]
    _, ax = plt.subplots()

    assert draw_tissue_image(adata_with_image, ax, params, spatial_key) is False
    assert _images(ax) == []


def test_plot_spatial_feature_draws_image_and_keeps_image_orientation(
    adata_with_image,
):
    _, ax = plt.subplots()
    plot_spatial_feature(
        adata_with_image, ax, feature="gene_0", params=VisualizationParameters()
    )
    assert len(_images(ax)) == 1
    assert ax.yaxis_inverted()


@pytest.mark.asyncio
@pytest.mark.parametrize("feature", ["gene_0", "cluster", ["gene_0", "cluster"]])
async def test_feature_plots_draw_tissue_image(adata_with_image, feature):
    fig = await feat.create_feature_visualization(
        adata_with_image,
        VisualizationParameters(feature=feature, show_colorbar=False),
    )
    for ax in _data_axes(fig):
        assert len(_images(ax)) == 1
        assert ax.yaxis_inverted()


@pytest.mark.asyncio
async def test_feature_plot_without_image_when_disabled(adata_with_image):
    fig = await feat.create_feature_visualization(
        adata_with_image,
        VisualizationParameters(feature="gene_0", show_tissue_image=False),
    )
    assert all(_images(ax) == [] for ax in fig.axes)


# ---------------------------------------------------------------------------
# Orientation: every spatial panel uses image-pixel orientation
# ---------------------------------------------------------------------------


@pytest.mark.asyncio
@pytest.mark.parametrize(
    "feature",
    [
        "gene_0",
        ["gene_0", "gene_1"],
        ["cluster", "gene_0"],
        ["gene_0^gene_1"],
    ],
)
async def test_feature_spatial_panels_share_orientation(minimal_spatial_adata, feature):
    minimal_spatial_adata.obs["cluster"] = pd.Categorical(
        ["a", "b"] * (minimal_spatial_adata.n_obs // 2)
    )
    fig = await feat.create_feature_visualization(
        minimal_spatial_adata,
        VisualizationParameters(feature=feature, show_colorbar=False),
    )
    spatial_axes = _data_axes(fig)
    # The LR layout adds a third, non-spatial ligand-vs-receptor panel.
    if isinstance(feature, list) and "^" in feature[0]:
        spatial_axes = spatial_axes[:2]
    assert spatial_axes
    assert all(ax.yaxis_inverted() for ax in spatial_axes)


@pytest.mark.asyncio
async def test_multi_gene_spatial_panels_share_orientation(minimal_spatial_adata):
    fig = await multi_gene.create_multi_gene_visualization(
        minimal_spatial_adata,
        VisualizationParameters(feature=["gene_0", "gene_1"], show_colorbar=False),
    )
    axes = _data_axes(fig)
    assert len(axes) == 2
    assert all(ax.yaxis_inverted() for ax in axes)


@pytest.mark.asyncio
async def test_lr_pair_spatial_panels_share_orientation(minimal_spatial_adata):
    fig = await multi_gene.create_lr_pairs_visualization(
        minimal_spatial_adata,
        VisualizationParameters(lr_pairs=[("gene_0", "gene_1")], show_colorbar=False),
    )
    ligand_ax, receptor_ax = _data_axes(fig)[:2]
    assert ligand_ax.yaxis_inverted()
    assert receptor_ax.yaxis_inverted()


# ---------------------------------------------------------------------------
# figure_size reaches the scanpy expression plots
# ---------------------------------------------------------------------------


@pytest.fixture
def expression_adata(minimal_spatial_adata):
    return minimal_spatial_adata


@pytest.mark.asyncio
@pytest.mark.parametrize(
    ("subtype", "scanpy_name"),
    [("heatmap", "heatmap"), ("dotplot", "dotplot")],
)
async def test_figure_size_reaches_scanpy_expression_plot(
    expression_adata, monkeypatch, subtype, scanpy_name
):
    captured: dict = {}

    def _fake(*_args, **kwargs):
        captured.update(kwargs)
        plt.figure()

    monkeypatch.setattr(expr.sc.pl, scanpy_name, _fake)
    await expr.create_expression_visualization(
        expression_adata,
        VisualizationParameters(
            plot_type="expression",
            subtype=subtype,
            cluster_key="group",
            feature=["gene_0", "gene_1"],
            figure_size=(7, 3),
        ),
    )
    assert captured["figsize"] == (7, 3)


@pytest.mark.asyncio
async def test_figure_size_applies_to_violin(expression_adata):
    fig = await expr.create_expression_visualization(
        expression_adata,
        VisualizationParameters(
            plot_type="expression",
            subtype="violin",
            cluster_key="group",
            feature=["gene_0"],
            figure_size=(7, 3),
        ),
    )
    assert tuple(fig.get_size_inches()) == pytest.approx((7, 3))
