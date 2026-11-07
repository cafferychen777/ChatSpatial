"""Fixed seeds of the stochastic models ChatSpatial trains.

scvi-tools and Tangram draw initial weights, data splits, minibatch order and
posterior samples from global random generators that nothing seeded, so the
same request gave different results from one run to the next. Each model now
runs under a fixed seed, reported with its results, and the process-wide
generator state is restored afterwards because the MCP server is shared by
every request.
"""

from __future__ import annotations

import os
import random
import sys
from collections.abc import Iterator
from contextlib import contextmanager
from typing import Any, Optional

import numpy as np

# Seed of Tangram's random initial mapping. tangram-sc ignores a falsy
# random_state, so 0 cannot be used.
TANGRAM_RANDOM_SEED = 42

# Seed of scvi-tools training (scANVI, CellAssign, cell2location, Stereoscope,
# DestVI, scVI integration): the value scvi-tools' own tutorials set with
# scvi.settings.seed.
SCVI_RANDOM_SEED = 0


@contextmanager
def scvi_seed(
    scvi_module: Optional[Any] = None, seed: int = SCVI_RANDOM_SEED
) -> Iterator[None]:
    """Run scvi-tools training and sampling under ``scvi.settings.seed = seed``.

    The setter calls lightning's seed_everything, which seeds Python's,
    numpy's and torch's global generators (pyro samples from torch's) for the
    whole server process; their states, the previous setting and
    PL_GLOBAL_SEED are restored on exit. ``scvi_module`` defaults to the
    imported scvi package; without one, or for an object without
    ``settings`` (a test double), the block runs unseeded.
    """
    if scvi_module is None:
        # The backends import scvi-tools (directly or through cell2location)
        # before training; a failing import is theirs to report.
        scvi_module = sys.modules.get("scvi")
    settings = getattr(scvi_module, "settings", None)
    if settings is None:
        yield
        return
    import torch  # noqa: PLC0415 - scvi-tools depends on it

    python_state = random.getstate()
    numpy_state = np.random.get_state()
    torch_state = torch.random.get_rng_state()
    previous_seed = getattr(settings, "_seed", None)
    previous_env = os.environ.get("PL_GLOBAL_SEED")
    settings.seed = seed
    try:
        yield
    finally:
        random.setstate(python_state)
        np.random.set_state(numpy_state)
        torch.random.set_rng_state(torch_state)
        settings._seed = previous_seed
        if previous_env is None:
            os.environ.pop("PL_GLOBAL_SEED", None)
        else:
            os.environ["PL_GLOBAL_SEED"] = previous_env


@contextmanager
def tangram_rng() -> Iterator[None]:
    """Leave numpy's global RNG as it was after a seeded Tangram mapping.

    tangram-sc seeds the initial mapping with np.random.seed(random_state),
    which would otherwise reset the generator for the whole server process.
    """
    state = np.random.get_state()
    try:
        yield
    finally:
        np.random.set_state(state)


def fix_tangram_gene_order(*adatas: Any) -> None:
    """Sort the gene lists pp_adatas stores, which it builds from sets.

    Set order follows Python's per-process string hashing, so without this
    the training genes, and with them the float sums of the mapping, change
    from one server process to the next.
    """
    for adata in adatas:
        for key in ("training_genes", "overlap_genes"):
            if key in adata.uns:
                adata.uns[key] = sorted(adata.uns[key])
