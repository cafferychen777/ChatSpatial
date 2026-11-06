"""CNV reads every gene of adata.raw when X holds only highly variable genes.

The default preprocessing keeps all genes in X and only flags the highly
variable ones, so the default path must be unchanged; after subsample_genes,
X holds only the flagged genes and raw still holds the rest.
"""

from __future__ import annotations

import asyncio
import warnings

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scanpy as sc

from chatspatial.models.data import CNVParameters
from chatspatial.tools import cnv_analysis as cnv

pytestmark = pytest.mark.unit

infercnvpy = pytest.importorskip("infercnvpy")

N_GENES = 300
N_CELLS = 120


class _Ctx:
    def __init__(self, adata):
        self.adata = adata
        self.warnings: list[str] = []

    async def get_adata(self, _id):
        return self.adata

    async def set_adata(self, _id, adata):
        self.adata = adata

    async def info(self, _msg):
        return None

    async def warning(self, msg):
        self.warnings.append(msg)


def _positions(n: int) -> pd.DataFrame:
    chromosome = np.array(["chr1", "chr2", "chr3"])[np.arange(n) * 3 // n]
    start = (np.arange(n) % (n // 3)) * 10_000 + 1
    return pd.DataFrame(
        {"chromosome": pd.Categorical(chromosome), "start": start, "end": start + 5_000}
    )


def _counts() -> ad.AnnData:
    """Counts with a chr2 gain in the 'tumor' cells."""
    rng = np.random.default_rng(0)
    rate = np.full((N_CELLS, N_GENES), 3.0)
    tumor = np.arange(N_CELLS) >= N_CELLS // 2
    rate[np.ix_(tumor, np.arange(N_GENES // 3, 2 * N_GENES // 3))] *= 2.5
    adata = ad.AnnData(rng.poisson(rate).astype(np.float32))
    adata.var_names = [f"G{i}" for i in range(N_GENES)]
    adata.obs_names = [f"c{i}" for i in range(N_CELLS)]
    adata.var = pd.concat(
        [adata.var, _positions(N_GENES).set_index(adata.var_names)], axis=1
    )
    adata.obs["cell_type"] = np.where(tumor, "tumor", "normal")
    return adata


def _preprocessed(subset_to_hvgs: bool, positions_in_raw: bool = True) -> ad.AnnData:
    counts = _counts()
    if not positions_in_raw:
        counts.var = counts.var.drop(columns=["chromosome", "start", "end"])
    adata = counts.copy()
    adata.raw = counts
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    hvg = np.zeros(N_GENES, dtype=bool)
    hvg[::3] = True  # 100 flagged genes, spread over the three chromosomes
    adata.var["highly_variable"] = hvg
    if not positions_in_raw:
        adata.var = pd.concat(
            [adata.var, _positions(N_GENES).set_index(adata.var_names)], axis=1
        )
    if subset_to_hvgs:
        adata = adata[:, hvg].copy()
    return adata


def _params(**kwargs) -> CNVParameters:
    return CNVParameters(
        reference_key="cell_type",
        reference_categories=["normal"],
        window_size=20,
        step=5,
        **kwargs,
    )


def _run(adata, params):
    ctx = _Ctx(adata)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        result = asyncio.run(cnv.infer_cnv("d", ctx, params))
    return ctx, result


def _reference_x_cnv(log_expression: ad.AnnData) -> np.ndarray:
    work = log_expression.copy()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        infercnvpy.tl.infercnv(
            work,
            reference_key="cell_type",
            reference_cat=["normal"],
            window_size=20,
            step=5,
            exclude_chromosomes=None,
        )
    X = work.obsm["X_cnv"]
    return X.toarray() if hasattr(X, "toarray") else np.asarray(X)


def _log_normalized(counts: ad.AnnData) -> ad.AnnData:
    view = counts.copy()
    sc.pp.normalize_total(view, target_sum=1e4)
    sc.pp.log1p(view)
    return view


def _dense(matrix) -> np.ndarray:
    return matrix.toarray() if hasattr(matrix, "toarray") else np.asarray(matrix)


def test_hvg_only_x_uses_every_raw_gene():
    adata = _preprocessed(subset_to_hvgs=True)
    assert adata.n_vars == 100 and adata.raw.n_vars == N_GENES

    ctx, result = _run(adata, _params())

    assert result.n_genes_analyzed == N_GENES
    assert result.statistics["gene_scope"] == "adata.raw.var_names"
    assert any("all 300 genes in adata.raw" in w for w in ctx.warnings)
    expected = _reference_x_cnv(_log_normalized(_counts()))
    np.testing.assert_allclose(_dense(ctx.adata.obsm["X_cnv"]), expected, rtol=1e-5)
    # The published dataset keeps its own genes.
    assert ctx.adata.n_vars == 100


def test_default_all_gene_x_is_unchanged():
    adata = _preprocessed(subset_to_hvgs=False)
    ctx, result = _run(adata, _params())

    assert result.n_genes_analyzed == N_GENES
    assert "gene_scope" not in result.statistics
    assert not any("highly variable" in w for w in ctx.warnings)
    expected = _reference_x_cnv(_log_normalized(_counts()))
    np.testing.assert_allclose(_dense(ctx.adata.obsm["X_cnv"]), expected, rtol=1e-5)


def test_hvg_only_x_without_raw_positions_falls_back_with_a_warning():
    adata = _preprocessed(subset_to_hvgs=True, positions_in_raw=False)
    ctx, result = _run(adata, _params(gene_positions="provided"))

    assert result.n_genes_analyzed == 100
    assert any("could not be used" in w for w in ctx.warnings)
