"""Name-based steps explain why they find nothing on Ensembl gene names."""

from __future__ import annotations

from types import SimpleNamespace

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from chatspatial import server
from chatspatial.models.data import CellCommunicationParameters, PreprocessingParameters
from chatspatial.spatial_mcp_adapter import ToolContext
from chatspatial.utils.exceptions import ProcessingError


def _ensembl_counts(n_obs: int = 120, n_vars: int = 300) -> ad.AnnData:
    rng = np.random.default_rng(0)
    adata = ad.AnnData(rng.poisson(3.0, (n_obs, n_vars)).astype(np.float32))
    adata.var_names = [f"ENSG{i:011d}" for i in range(n_vars)]
    adata.obs_names = [f"spot_{i}" for i in range(n_obs)]
    adata.obsm["spatial"] = rng.random((n_obs, 2))
    adata.obs["cluster"] = pd.Categorical(np.repeat(["a", "b", "c"], n_obs // 3))
    return adata


@pytest.mark.unit
@pytest.mark.asyncio
async def test_mito_qc_warning_names_ensembl_ids(reset_data_manager):
    data_id = await reset_data_manager.create_dataset(_ensembl_counts())

    result = await server.preprocess_data(data_id, PreprocessingParameters())

    assert any(
        "Mitochondrial QC is unavailable" in w and "Ensembl IDs" in w
        for w in result.warnings
    )


@pytest.mark.unit
@pytest.mark.asyncio
async def test_requested_mito_filter_warning_names_ensembl_ids(reset_data_manager):
    data_id = await reset_data_manager.create_dataset(_ensembl_counts())

    result = await server.preprocess_data(
        data_id, PreprocessingParameters(filter_mito_pct=20.0)
    )

    assert any(
        "mitochondrial QC is unavailable" in w and "Ensembl IDs" in w
        for w in result.warnings
    )


@pytest.mark.unit
@pytest.mark.asyncio
async def test_liana_failure_names_ensembl_ids(
    reset_data_manager, monkeypatch: pytest.MonkeyPatch
):
    import chatspatial.tools.cell_communication as ccc

    def failing(*_args, **_kwargs):
        raise ValueError("missing resource elements exceeded")

    fake_liana = SimpleNamespace(
        mt=SimpleNamespace(rank_aggregate=failing),
        method=SimpleNamespace(rank_aggregate=failing),
        ut=SimpleNamespace(spatial_neighbors=failing),
    )
    monkeypatch.setattr(ccc, "require", lambda *_a, **_k: fake_liana)
    monkeypatch.setattr(
        ccc,
        "_run_liana_cluster_analysis",
        lambda *_a, **_k: failing(),
    )
    monkeypatch.setattr(
        ccc,
        "_run_liana_spatial_analysis",
        lambda *_a, **_k: failing(),
    )
    adata = _ensembl_counts()
    data_id = await reset_data_manager.create_dataset(adata)
    ctx = ToolContext(_data_manager=reset_data_manager)
    params = CellCommunicationParameters(species="human", cell_type_key="cluster")

    with pytest.raises(ProcessingError, match="Ensembl IDs"):
        await ccc._analyze_communication_liana(adata, params, ctx)
    assert any("Ensembl IDs" in w for w in ctx.warnings)
    assert data_id
