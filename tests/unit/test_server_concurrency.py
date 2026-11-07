"""Tool bodies run off the MCP event loop, with per-dataset serialization."""

from __future__ import annotations

import asyncio
import threading
import time

import anndata as ad
import numpy as np
import pandas as pd
import pytest

import chatspatial.tools.preprocessing as preprocessing_module
from chatspatial import server
from chatspatial.models.analysis import PreprocessingResult
from chatspatial.models.data import (
    DifferentialExpressionParameters,
    PreprocessingParameters,
)
from chatspatial.utils import async_utils


def _adata(seed: int = 0) -> ad.AnnData:
    rng = np.random.default_rng(seed)
    adata = ad.AnnData(rng.poisson(2.0, (60, 30)).astype(np.float32))
    adata.obs_names = [f"cell_{i}" for i in range(adata.n_obs)]
    adata.var_names = [f"gene_{i}" for i in range(adata.n_vars)]
    adata.obs["group"] = pd.Categorical(np.repeat(["a", "b", "c"], 20))
    return adata


def _recording_preprocess(events: list, duration: float = 0.4):
    async def fake(data_id, ctx, params):
        events.append(("start", data_id, time.perf_counter()))
        await ctx.info(f"working on {data_id}")
        time.sleep(duration)  # synchronous compute, as in the real tools
        events.append(("end", data_id, time.perf_counter()))
        return PreprocessingResult(
            data_id=data_id, n_cells=1, n_genes=1, n_hvgs=0, clusters=0
        )

    return fake


def _interval(events, data_id):
    start = next(t for kind, d, t in events if kind == "start" and d == data_id)
    end = next(t for kind, d, t in events if kind == "end" and d == data_id)
    return start, end


@pytest.fixture(autouse=True)
def headless_plotting(monkeypatch: pytest.MonkeyPatch):
    # Other tests may import pyplot with a GUI backend, which pins tool bodies
    # to the session loop; these tests exercise the worker-thread path.
    monkeypatch.setattr(async_utils, "_gui_matplotlib_backend_active", lambda: False)


@pytest.fixture
def threadsafe_numba(monkeypatch: pytest.MonkeyPatch):
    monkeypatch.setattr(async_utils, "numba_parallel_is_threadsafe", lambda: True)


@pytest.mark.unit
@pytest.mark.asyncio
async def test_tool_body_does_not_block_the_session_loop(
    reset_data_manager, monkeypatch: pytest.MonkeyPatch
):
    events: list = []
    monkeypatch.setattr(
        preprocessing_module, "preprocess_data", _recording_preprocess(events)
    )
    data_id = await reset_data_manager.create_dataset(_adata())

    ticks = 0
    done = asyncio.Event()

    async def ticker():
        nonlocal ticks
        while not done.is_set():
            ticks += 1
            await asyncio.sleep(0.01)

    tick_task = asyncio.create_task(ticker())
    await server.preprocess_data(data_id, PreprocessingParameters())
    done.set()
    await tick_task

    assert ticks >= 15


@pytest.mark.unit
@pytest.mark.asyncio
async def test_calls_on_different_datasets_overlap(
    reset_data_manager, monkeypatch: pytest.MonkeyPatch, threadsafe_numba
):
    events: list = []
    monkeypatch.setattr(
        preprocessing_module, "preprocess_data", _recording_preprocess(events)
    )
    first = await reset_data_manager.create_dataset(_adata(0))
    second = await reset_data_manager.create_dataset(_adata(1))

    await asyncio.gather(
        server.preprocess_data(first, PreprocessingParameters()),
        server.preprocess_data(second, PreprocessingParameters()),
    )

    first_start, first_end = _interval(events, first)
    second_start, second_end = _interval(events, second)
    assert second_start < first_end and first_start < second_end


@pytest.mark.unit
@pytest.mark.asyncio
async def test_calls_on_the_same_dataset_serialize(
    reset_data_manager, monkeypatch: pytest.MonkeyPatch, threadsafe_numba
):
    events: list = []
    monkeypatch.setattr(
        preprocessing_module, "preprocess_data", _recording_preprocess(events, 0.2)
    )
    data_id = await reset_data_manager.create_dataset(_adata())

    await asyncio.gather(
        server.preprocess_data(data_id, PreprocessingParameters()),
        server.preprocess_data(data_id, PreprocessingParameters()),
    )

    kinds = [kind for kind, _, _ in events]
    assert kinds == ["start", "end", "start", "end"]


@pytest.mark.unit
@pytest.mark.asyncio
async def test_bodies_serialize_when_numba_threads_are_unsafe(
    reset_data_manager, monkeypatch: pytest.MonkeyPatch
):
    monkeypatch.setattr(async_utils, "numba_parallel_is_threadsafe", lambda: False)
    events: list = []
    monkeypatch.setattr(
        preprocessing_module, "preprocess_data", _recording_preprocess(events, 0.2)
    )
    first = await reset_data_manager.create_dataset(_adata(0))
    second = await reset_data_manager.create_dataset(_adata(1))

    await asyncio.gather(
        server.preprocess_data(first, PreprocessingParameters()),
        server.preprocess_data(second, PreprocessingParameters()),
    )

    first_start, first_end = _interval(events, first)
    second_start, second_end = _interval(events, second)
    assert first_end <= second_start or second_end <= first_start


@pytest.mark.unit
@pytest.mark.asyncio
async def test_cancelled_call_keeps_the_dataset_lock_until_the_body_ends(
    reset_data_manager, monkeypatch: pytest.MonkeyPatch, threadsafe_numba
):
    events: list = []
    monkeypatch.setattr(
        preprocessing_module, "preprocess_data", _recording_preprocess(events, 0.4)
    )
    data_id = await reset_data_manager.create_dataset(_adata())

    first = asyncio.create_task(
        server.preprocess_data(data_id, PreprocessingParameters())
    )
    await asyncio.sleep(0.1)
    first.cancel()
    second = asyncio.create_task(
        server.preprocess_data(data_id, PreprocessingParameters())
    )
    with pytest.raises(asyncio.CancelledError):
        await first
    await second

    kinds = [kind for kind, _, _ in events]
    assert kinds == ["start", "end", "start", "end"]


class _RecordingMCPContext:
    def __init__(self) -> None:
        self.calls: list[tuple[float, str, int, asyncio.AbstractEventLoop]] = []

    async def report_progress(self, progress, total=None, message=None):
        self.calls.append(
            (progress, message, threading.get_ident(), asyncio.get_running_loop())
        )


@pytest.mark.unit
@pytest.mark.asyncio
async def test_progress_notifications_reach_the_session_loop(
    reset_data_manager, monkeypatch: pytest.MonkeyPatch
):
    events: list = []
    monkeypatch.setattr(
        preprocessing_module, "preprocess_data", _recording_preprocess(events, 0.05)
    )
    data_id = await reset_data_manager.create_dataset(_adata())
    context = _RecordingMCPContext()

    await server.preprocess_data(data_id, PreprocessingParameters(), context)

    assert [message for _, message, _, _ in context.calls] == [f"working on {data_id}"]
    _, _, thread_id, loop = context.calls[0]
    assert thread_id == threading.get_ident()
    assert loop is asyncio.get_running_loop()


@pytest.mark.unit
@pytest.mark.asyncio
async def test_offloaded_result_matches_direct_tool_call(reset_data_manager):
    from chatspatial.spatial_mcp_adapter import ToolContext
    from chatspatial.tools.differential import differential_expression

    params = DifferentialExpressionParameters(group_key="group", n_top_genes=5)
    served_id = await reset_data_manager.create_dataset(_adata())
    direct_id = await reset_data_manager.create_dataset(_adata())

    served = await server.find_markers(served_id, params)
    direct = await differential_expression(
        direct_id, ToolContext(_data_manager=reset_data_manager), params
    )

    served_dump = served.model_dump(exclude={"data_id"})
    direct_dump = direct.model_dump(exclude={"data_id"})
    assert served_dump == direct_dump
    served_adata = (await reset_data_manager.get_dataset(served_id))["adata"]
    direct_adata = (await reset_data_manager.get_dataset(direct_id))["adata"]
    served_keys = sorted(served_adata.uns.keys())
    assert served_keys == sorted(direct_adata.uns.keys())


@pytest.mark.unit
@pytest.mark.asyncio
async def test_gui_backend_keeps_tool_bodies_on_the_session_thread(
    reset_data_manager, monkeypatch: pytest.MonkeyPatch
):
    monkeypatch.setattr(async_utils, "_gui_matplotlib_backend_active", lambda: True)
    threads: list[int] = []

    async def fake(data_id, ctx, params):
        threads.append(threading.get_ident())
        return PreprocessingResult(
            data_id=data_id, n_cells=1, n_genes=1, n_hvgs=0, clusters=0
        )

    monkeypatch.setattr(preprocessing_module, "preprocess_data", fake)
    data_id = await reset_data_manager.create_dataset(_adata())

    await server.preprocess_data(data_id, PreprocessingParameters())

    assert threads == [threading.get_ident()]


@pytest.mark.unit
@pytest.mark.asyncio
async def test_headless_tool_bodies_run_on_a_worker_thread(
    reset_data_manager, monkeypatch: pytest.MonkeyPatch
):
    threads: list[int] = []

    async def fake(data_id, ctx, params):
        threads.append(threading.get_ident())
        return PreprocessingResult(
            data_id=data_id, n_cells=1, n_genes=1, n_hvgs=0, clusters=0
        )

    monkeypatch.setattr(preprocessing_module, "preprocess_data", fake)
    data_id = await reset_data_manager.create_dataset(_adata())

    await server.preprocess_data(data_id, PreprocessingParameters())

    assert threads and threads[0] != threading.get_ident()
