"""Tool bodies and blocking work run on threads with a fixed, large stack.

A thread's default stack follows RLIMIT_STACK; with `ulimit -s unlimited`
glibc gives new threads 2 MiB, which OpenBLAS's recursive LU overflows.
"""

from __future__ import annotations

import asyncio
import ctypes
import ctypes.util
import sys
import threading

import pytest

from chatspatial.utils import async_utils as au


def _current_thread_stack_size() -> int:
    libc = ctypes.CDLL(ctypes.util.find_library("c"))
    libc.pthread_self.restype = ctypes.c_void_p
    if sys.platform == "darwin":
        libc.pthread_get_stacksize_np.restype = ctypes.c_size_t
        libc.pthread_get_stacksize_np.argtypes = [ctypes.c_void_p]
        return int(libc.pthread_get_stacksize_np(libc.pthread_self()))
    if not sys.platform.startswith("linux"):
        pytest.skip("stack size query implemented for Linux and macOS")
    attr = ctypes.create_string_buffer(128)  # pthread_attr_t is 56 bytes on x86_64
    libc.pthread_getattr_np.argtypes = [ctypes.c_void_p, ctypes.c_void_p]
    assert libc.pthread_getattr_np(libc.pthread_self(), attr) == 0
    address, size = ctypes.c_void_p(), ctypes.c_size_t()
    libc.pthread_attr_getstack(attr, ctypes.byref(address), ctypes.byref(size))
    libc.pthread_attr_destroy(attr)
    return int(size.value)


@pytest.fixture
def fresh_executors(monkeypatch: pytest.MonkeyPatch):
    """Executors whose threads are started inside the test."""
    executors: dict[str, au.LargeStackThreadPoolExecutor] = {}

    def _executor(role: str = "blocking"):
        if role not in executors:
            executors[role] = au._new_tool_executor(role)
        return executors[role]

    monkeypatch.setattr(au, "tool_executor", _executor)
    # The server selects Agg; with a GUI backend bodies stay on the main thread.
    monkeypatch.setattr(au, "_gui_matplotlib_backend_active", lambda: False)
    yield executors
    for executor in executors.values():
        executor.shutdown(wait=True)


def test_tool_body_and_blocking_threads_get_the_configured_stack(fresh_executors):
    async def main():
        body = await au.run_coroutine_off_loop(
            lambda: asyncio.sleep(0, _current_thread_stack_size())
        )
        blocking = await au.run_sync(_current_thread_stack_size)

        async def nested():
            return await au.run_sync(_current_thread_stack_size)

        nested_blocking = await au.run_coroutine_off_loop(nested)
        return body, blocking, nested_blocking

    body, blocking, nested_blocking = asyncio.run(main())

    assert body >= au.TOOL_THREAD_STACK_SIZE
    assert blocking >= au.TOOL_THREAD_STACK_SIZE
    assert nested_blocking >= au.TOOL_THREAD_STACK_SIZE
    assert set(fresh_executors) == {"body", "blocking"}


def test_other_threads_keep_their_default_stack(fresh_executors):
    before = threading.stack_size()

    asyncio.run(au.run_sync(lambda: None))

    assert threading.stack_size() == before
    seen: dict[str, int] = {}
    thread = threading.Thread(
        target=lambda: seen.setdefault("size", _current_thread_stack_size())
    )
    thread.start()
    thread.join()
    if before == 0:
        assert seen["size"] < au.TOOL_THREAD_STACK_SIZE


def test_run_sync_propagates_context_and_arguments(fresh_executors):
    import contextvars

    var: contextvars.ContextVar[str] = contextvars.ContextVar("v", default="unset")

    def read(prefix, *, suffix):
        return f"{prefix}{var.get()}{suffix}"

    async def main():
        var.set("set")
        return await au.run_sync(read, "<", suffix=">")

    assert asyncio.run(main()) == "<set>"


def test_unknown_executor_role_is_rejected():
    with pytest.raises(ValueError, match="Unknown executor role"):
        au.tool_executor("other")
