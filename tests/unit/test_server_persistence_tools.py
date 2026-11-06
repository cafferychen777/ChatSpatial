"""Server-level contracts for export_data and reload_data."""

from __future__ import annotations

import asyncio
import time

import anndata as ad
import numpy as np
import pytest

import chatspatial.utils.persistence as persistence
from chatspatial import server
from chatspatial.utils.exceptions import DataNotFoundError


def _small_adata() -> ad.AnnData:
    adata = ad.AnnData(np.ones((4, 3), dtype=np.float32))
    adata.obs_names = [f"cell_{i}" for i in range(4)]
    return adata


async def _ticks_while(coroutine) -> tuple[object, int]:
    """Run a coroutine and count how often the event loop got control."""
    ticks = 0
    done = asyncio.Event()

    async def ticker() -> None:
        nonlocal ticks
        while not done.is_set():
            ticks += 1
            await asyncio.sleep(0.01)

    task = asyncio.create_task(ticker())
    try:
        result = await coroutine
    finally:
        done.set()
        await task
    return result, ticks


@pytest.mark.unit
@pytest.mark.asyncio
async def test_export_data_writes_off_the_event_loop(
    reset_data_manager, monkeypatch: pytest.MonkeyPatch, tmp_path
):
    data_id = await reset_data_manager.create_dataset(_small_adata())
    target = tmp_path / "out.h5ad"

    def slow_export(data_id, adata, path=None, **_kwargs):
        time.sleep(0.3)
        return target

    monkeypatch.setattr(persistence, "export_adata", slow_export)
    result, ticks = await _ticks_while(server.export_data(data_id, str(target)))

    assert str(target.resolve()) in result
    assert ticks >= 10


@pytest.mark.unit
@pytest.mark.asyncio
async def test_reload_data_reads_off_the_event_loop(
    reset_data_manager, monkeypatch: pytest.MonkeyPatch, tmp_path
):
    data_id = await reset_data_manager.create_dataset(_small_adata())

    def slow_load(data_id, path=None):
        time.sleep(0.3)
        return _small_adata()

    monkeypatch.setattr(persistence, "load_adata_from_active", slow_load)
    result, ticks = await _ticks_while(
        server.reload_data(data_id, str(tmp_path / "edited.h5ad"))
    )

    assert "reloaded: 4 cells" in result
    assert ticks >= 10


@pytest.mark.unit
@pytest.mark.asyncio
async def test_reload_data_rejects_unknown_id_before_reading(
    reset_data_manager, monkeypatch: pytest.MonkeyPatch, tmp_path
):
    calls: list[object] = []

    def recording_load(data_id, path=None):
        calls.append(path)
        return _small_adata()

    monkeypatch.setattr(persistence, "load_adata_from_active", recording_load)
    with pytest.raises(DataNotFoundError):
        await server.reload_data("data_404", str(tmp_path / "x.h5ad"))
    assert calls == []


@pytest.mark.unit
@pytest.mark.asyncio
async def test_export_data_reports_converted_columns(reset_data_manager, tmp_path):
    import pandas as pd

    adata = _small_adata()
    adata.obs["mixed"] = pd.Series([1, "a", None, 2], index=adata.obs_names)
    data_id = await reset_data_manager.create_dataset(adata)

    result = await server.export_data(data_id, str(tmp_path / "mixed.h5ad"))

    assert "Warnings:" in result
    assert "['mixed']" in result
    stored = (await reset_data_manager.get_dataset(data_id))["adata"]
    assert stored.obs["mixed"].dtype == object
