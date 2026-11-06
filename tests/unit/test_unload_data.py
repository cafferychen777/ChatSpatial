"""unload_data removes a dataset from server memory."""

from __future__ import annotations

import gc
import tracemalloc

import anndata as ad
import numpy as np
import pytest

from chatspatial import server
from chatspatial.models.data import DifferentialExpressionParameters
from chatspatial.utils.exceptions import DataNotFoundError


def _adata(n_obs: int = 50, n_vars: int = 20) -> ad.AnnData:
    rng = np.random.default_rng(0)
    return ad.AnnData(rng.poisson(1.0, (n_obs, n_vars)).astype(np.float32))


@pytest.mark.unit
@pytest.mark.asyncio
async def test_unload_releases_the_dataset_memory(reset_data_manager):
    keep_id = await reset_data_manager.create_dataset(_adata())
    gc.collect()
    tracemalloc.start()
    try:
        big = ad.AnnData(np.ones((25_000, 2_000), dtype=np.float32))  # 200 MB
        big.layers["counts"] = big.X.copy()  # another 200 MB
        big_id = await reset_data_manager.create_dataset(big)
        del big
        loaded, _ = tracemalloc.get_traced_memory()

        result = await server.unload_data(big_id)
        released, _ = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()

    assert loaded > 380e6
    assert loaded - released > 380e6
    assert result.data_id == big_id
    assert result.remaining_data_ids == [keep_id]
    assert not reset_data_manager.dataset_exists(big_id)


@pytest.mark.unit
@pytest.mark.asyncio
async def test_unloaded_id_fails_cleanly_and_others_are_unaffected(
    reset_data_manager,
):
    first = _adata()
    first.obs["group"] = np.repeat(["a", "b"], 25)
    first_id = await reset_data_manager.create_dataset(first)
    second_id = await reset_data_manager.create_dataset(_adata())

    await server.unload_data(second_id)

    with pytest.raises(DataNotFoundError, match=second_id):
        await server.find_markers(
            second_id, DifferentialExpressionParameters(group_key="group")
        )
    with pytest.raises(DataNotFoundError, match=second_id):
        await server.unload_data(second_id)
    assert reset_data_manager._dataset_locks == {}

    result = await server.find_markers(
        first_id, DifferentialExpressionParameters(group_key="group")
    )
    assert result.data_id == first_id
    stored = await reset_data_manager.get_dataset(first_id)
    assert stored["adata"].n_obs == 50


@pytest.mark.unit
@pytest.mark.asyncio
async def test_unload_unknown_id_reports_it(reset_data_manager):
    with pytest.raises(DataNotFoundError, match="data_404"):
        await server.unload_data("data_404")
