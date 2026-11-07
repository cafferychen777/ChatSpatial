"""allocated_cpu_count: the worker count handed to libraries that default to every core."""

from __future__ import annotations

import os

import pytest

from chatspatial.tools import spatial_statistics as st
from chatspatial.utils.device_utils import allocated_cpu_count


@pytest.fixture
def node_with_256_cores(monkeypatch: pytest.MonkeyPatch):
    """A cluster node: 256 cores on the machine, 8 in the process's affinity."""
    monkeypatch.delattr(os, "process_cpu_count", raising=False)
    monkeypatch.setattr(
        os, "sched_getaffinity", lambda _pid: set(range(8)), raising=False
    )
    monkeypatch.setattr(os, "cpu_count", lambda: 256)
    monkeypatch.delenv("SLURM_CPUS_PER_TASK", raising=False)


def test_follows_the_affinity_not_the_machine(node_with_256_cores):
    assert allocated_cpu_count() == 8


@pytest.mark.parametrize(
    ("slurm", "expected"), [("4", 4), ("16", 8), ("0", 8), ("", 8), ("2(x3)", 8)]
)
def test_slurm_cpus_per_task_caps_only_when_smaller_and_valid(
    node_with_256_cores, monkeypatch: pytest.MonkeyPatch, slurm, expected
):
    monkeypatch.setenv("SLURM_CPUS_PER_TASK", slurm)
    assert allocated_cpu_count() == expected


def test_prefers_process_cpu_count_where_python_has_it(
    node_with_256_cores, monkeypatch: pytest.MonkeyPatch
):
    monkeypatch.setattr(os, "process_cpu_count", lambda: 3, raising=False)
    assert allocated_cpu_count() == 3


def test_falls_back_to_cpu_count_without_affinity(monkeypatch: pytest.MonkeyPatch):
    monkeypatch.delattr(os, "process_cpu_count", raising=False)
    monkeypatch.delattr(os, "sched_getaffinity", raising=False)
    monkeypatch.setattr(os, "cpu_count", lambda: None)
    monkeypatch.delenv("SLURM_CPUS_PER_TASK", raising=False)
    assert allocated_cpu_count() == 1
    monkeypatch.setattr(os, "cpu_count", lambda: 12)
    assert allocated_cpu_count() == 12


def test_spatial_statistics_all_cores_means_the_allocation(
    monkeypatch: pytest.MonkeyPatch,
):
    monkeypatch.setattr(st, "allocated_cpu_count", lambda: 8)
    monkeypatch.setattr(os, "cpu_count", lambda: 256)
    assert st._get_optimal_n_jobs(100_000, -1) == 8
    assert st._get_optimal_n_jobs(100_000, 3) == 3
    # The size-based default stays a fixed number: squidpy's permutation
    # p-values depend on the worker count.
    assert st._get_optimal_n_jobs(100_000, None) == 4
    assert st._get_optimal_n_jobs(3_000, None) == 2
    assert st._get_optimal_n_jobs(500, None) == 1
