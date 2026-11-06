"""Async boundaries for synchronous scientific-computing operations."""

from __future__ import annotations

import asyncio
import contextvars
import threading
from collections.abc import Awaitable, Callable, Coroutine
from contextlib import suppress
from functools import lru_cache
from multiprocessing.connection import Connection
from typing import Any, ParamSpec, TypeVar

import anyio
import cloudpickle

P = ParamSpec("P")
T = TypeVar("T")

# Event loop that serves the MCP session while a tool body runs on a worker
# loop. Progress notifications must be sent from this loop.
_SESSION_LOOP: contextvars.ContextVar[asyncio.AbstractEventLoop | None] = (
    contextvars.ContextVar("chatspatial_session_loop", default=None)
)

# Serializes tool bodies when concurrent threads are unsafe (see below).
_TOOL_BODY_LOCK = threading.Lock()

# Held while code seeds and draws from NumPy's process-global RNG, so that two
# concurrent tool bodies cannot interleave their draws.
GLOBAL_RNG_LOCK = threading.RLock()


@lru_cache(maxsize=1)
def numba_parallel_is_threadsafe() -> bool:
    """Whether Numba can run parallel kernels from several threads at once.

    Numba's ``workqueue`` threading layer aborts the whole process when two
    threads launch parallel kernels concurrently; the ``tbb`` and ``omp``
    layers are thread-safe. Scanpy and its dependencies use parallel kernels,
    so concurrent tool bodies are only allowed when a thread-safe layer exists.
    """
    import importlib
    import os

    layer = os.environ.get("NUMBA_THREADING_LAYER", "default").lower()
    if layer == "workqueue":
        return False
    for module in ("numba.np.ufunc.tbbpool", "numba.np.ufunc.omppool"):
        try:
            importlib.import_module(module)
        except Exception:
            continue
        return True
    return False


def session_loop() -> asyncio.AbstractEventLoop | None:
    """Return the MCP session loop when called from an offloaded tool body."""
    return _SESSION_LOOP.get()


async def run_on_session_loop(coroutine: Coroutine[Any, Any, T]) -> T:
    """Await a coroutine on the MCP session loop from any tool-body loop."""
    loop = _SESSION_LOOP.get()
    try:
        running = asyncio.get_running_loop()
    except RuntimeError:  # pragma: no cover - always called from a coroutine
        running = None
    if loop is None or loop is running:
        return await coroutine
    future = asyncio.run_coroutine_threadsafe(coroutine, loop)
    return await asyncio.wrap_future(future)


def _gui_matplotlib_backend_active() -> bool:
    """Whether pyplot is bound to a GUI backend, which only works on the main thread.

    The server selects Agg at start-up. A caller that imported pyplot with an
    interactive backend first (macosx, Qt, Tk) cannot plot from a worker thread.
    """
    import sys

    matplotlib = sys.modules.get("matplotlib")
    if matplotlib is None:
        return False
    try:
        backend = str(matplotlib.get_backend()).lower()
    except Exception:  # pragma: no cover - defensive against exotic backends
        return False
    try:
        from matplotlib.backends import BackendFilter, backend_registry

        interactive = backend_registry.list_builtin(BackendFilter.INTERACTIVE)
    except ImportError:  # Matplotlib < 3.9
        from matplotlib import rcsetup

        interactive = getattr(rcsetup, "interactive_bk", [])
    return backend in {str(name).lower() for name in interactive}


async def run_coroutine_off_loop(
    coroutine_factory: Callable[[], Awaitable[T]],
) -> T:
    """Run an async tool body on its own event loop in a worker thread.

    Most analysis code is synchronous even inside ``async def`` tools, so
    running it on the session loop stalls every other MCP request, progress
    notification and ping for the full computation. The body gets a private
    loop on a worker thread instead; :func:`run_on_session_loop` routes its
    progress notifications back. Context variables are propagated.

    Cancellation does not abandon the thread: the caller keeps waiting until
    the body has finished, so a dataset lock held around this call is never
    released while the body still mutates the dataset.
    """
    if _gui_matplotlib_backend_active():
        # Keep the historical in-loop execution: GUI backends refuse to create
        # figures outside the main thread.
        return await coroutine_factory()

    session = asyncio.get_running_loop()
    context = contextvars.copy_context()

    def run_body() -> T:
        _SESSION_LOOP.set(session)

        async def body() -> T:
            return await coroutine_factory()

        if numba_parallel_is_threadsafe():
            return asyncio.run(body())
        with _TOOL_BODY_LOCK:
            return asyncio.run(body())

    future = session.run_in_executor(None, context.run, run_body)
    cancelled: asyncio.CancelledError | None = None
    # The shielded scope stops AnyIO (the MCP SDK's request cancellation)
    # from re-delivering cancellation while we wait; asyncio.shield keeps a
    # plain Task.cancel() from cancelling the thread's future.
    with anyio.CancelScope(shield=True):
        while True:
            try:
                result = await asyncio.shield(future)
                break
            except asyncio.CancelledError as exc:
                if future.done():
                    raise
                cancelled = exc
    if cancelled is not None:
        raise cancelled
    return result


async def run_sync(function: Callable[P, T], /, *args: P.args, **kwargs: P.kwargs) -> T:
    """Run blocking work without occupying the MCP event-loop thread."""
    return await asyncio.to_thread(function, *args, **kwargs)


def _run_pickled_callable(serialized: bytes, sender: Connection) -> None:
    """Execute one cloudpickled callable and return a serialized outcome."""
    try:
        function = cloudpickle.loads(serialized)
        payload = cloudpickle.dumps((True, function(), None))
    except BaseException as exc:  # Child must report backend failures to parent.
        import traceback

        remote_traceback = traceback.format_exc()
        try:
            payload = cloudpickle.dumps((False, exc, remote_traceback))
        except Exception:
            payload = cloudpickle.dumps(
                (
                    False,
                    RuntimeError(f"Worker failed with {type(exc).__name__}: {exc}"),
                    remote_traceback,
                )
            )

    try:
        sender.send_bytes(payload)
    finally:
        sender.close()


async def run_sync_with_timeout(
    function: Callable[[], T],
    /,
    *,
    timeout: float,
    process_name: str = "chatspatial-worker",
) -> T:
    """Run blocking work in a disposable process with a hard timeout."""
    if timeout <= 0:
        raise ValueError("timeout must be greater than zero")

    import multiprocessing

    serialized = await asyncio.to_thread(cloudpickle.dumps, function)
    context = multiprocessing.get_context("spawn")
    receiver, sender = context.Pipe(duplex=False)
    process = context.Process(
        target=_run_pickled_callable,
        args=(serialized, sender),
        name=process_name,
    )
    try:
        process.start()
    except BaseException:
        sender.close()
        receiver.close()
        with suppress(ValueError):
            process.close()
        raise
    sender.close()
    # The spawn start method has already sent the payload to the child. The
    # payload holds every object the callable closes over (often a whole
    # AnnData), so drop it rather than keep a second copy alive in the parent
    # for the full duration of the worker.
    del serialized
    receive_task = asyncio.create_task(asyncio.to_thread(receiver.recv_bytes))

    try:
        payload = await asyncio.wait_for(receive_task, timeout=timeout)
        succeeded, value, remote_traceback = cloudpickle.loads(payload)
        if succeeded:
            return value
        if isinstance(value, BaseException):
            if remote_traceback and hasattr(value, "add_note"):
                value.add_note(f"Worker traceback:\n{remote_traceback}")
            raise value
        raise RuntimeError(f"Worker returned an invalid error payload: {value!r}")
    except (TimeoutError, asyncio.CancelledError):
        if process.is_alive():
            process.terminate()
        raise
    finally:
        receiver.close()
        if not receive_task.done():
            receive_task.cancel()
        with suppress(asyncio.CancelledError, EOFError, OSError):
            await receive_task
        await asyncio.to_thread(process.join, 1.0)
        if process.is_alive():
            process.kill()
            await asyncio.to_thread(process.join)
        process.close()
