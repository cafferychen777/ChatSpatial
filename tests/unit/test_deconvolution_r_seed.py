"""R deconvolution backends run under a fixed R seed and replay identically.

spacexr draws from R's RNG (Reference() downsampling, and the random sample
of spots run.RCTD fits sigma on), so an unseeded run cannot be replayed to the
same proportions. These tests use the real embedded R session when rpy2 and the
R packages are installed.
"""

from __future__ import annotations

import asyncio
import importlib.util
import inspect
import shutil

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from chatspatial.tools.deconvolution import base
from chatspatial.tools.deconvolution import rctd as rctd_module

pytestmark = pytest.mark.unit


def _r_package_available(package: str) -> bool:
    if shutil.which("R") is None or importlib.util.find_spec("rpy2") is None:
        return False
    try:
        from rpy2.robjects.packages import isinstalled
    except Exception:
        return False
    return bool(isinstalled(package))


requires_rpy2 = pytest.mark.skipif(
    not _r_package_available("stats"), reason="rpy2 and R are required"
)
requires_spacexr = pytest.mark.skipif(
    not _r_package_available("spacexr"), reason="spacexr is not installed"
)


@requires_rpy2
def test_seeded_r_code_is_reproducible_and_restores_the_caller_rng():
    import rpy2.robjects as ro

    ro.r("set.seed(123); invisible(runif(3))")
    caller_state = list(ro.r(".Random.seed"))

    first = list(ro.r(base.seeded_r_code("runif(5)")))
    assert list(ro.r(".Random.seed")) == caller_state
    second = list(ro.r(base.seeded_r_code("runif(5)")))
    assert first == second
    assert first == list(ro.r(f"set.seed({base.R_RANDOM_SEED}); runif(5)"))

    # Restored on failure too, and assignments stay in the calling environment.
    ro.r("set.seed(123); invisible(runif(3))")
    caller_state = list(ro.r(".Random.seed"))
    with pytest.raises(Exception):
        ro.r(base.seeded_r_code("x_seeded <- runif(1); stop('boom')"))
    assert list(ro.r(".Random.seed")) == caller_state
    ro.r(base.seeded_r_code("y_seeded <- runif(1)"))
    assert float(ro.r("y_seeded")[0]) == first[0]


class _Ctx:
    async def warning(self, _msg):
        return None

    async def info(self, _msg):
        return None


def _prepared_rctd_data(n_spots: int = 150) -> base.PreparedDeconvolutionData:
    """Three cell types, 60 genes, 150 spots mixing them."""
    rng = np.random.default_rng(0)
    n_genes, cell_types = 60, ["A", "B", "C"]
    profiles = rng.gamma(0.6, 1.0, size=(len(cell_types), n_genes))
    profiles[0, :15] += 4.0
    profiles[1, 15:30] += 4.0
    profiles[2, 30:45] += 4.0
    profiles /= profiles.sum(axis=1, keepdims=True)
    genes = [f"g{i}" for i in range(n_genes)]

    labels = np.repeat(cell_types, 40)
    reference = ad.AnnData(
        np.vstack(
            [rng.poisson(profiles[cell_types.index(t)] * 400) for t in labels]
        ).astype(np.float32),
        obs=pd.DataFrame(
            {"cell_type": pd.Categorical(labels)},
            index=[f"c{i}" for i in range(labels.size)],
        ),
    )
    reference.var_names = genes

    mix = rng.dirichlet([1.0, 1.0, 1.0], size=n_spots)
    spatial = ad.AnnData(
        rng.poisson(mix @ profiles * 600).astype(np.float32),
        obs=pd.DataFrame(index=[f"s{i}" for i in range(n_spots)]),
    )
    spatial.var_names = genes
    coords = np.column_stack(
        [np.arange(n_spots) % 40, np.arange(n_spots) // 40]
    ).astype(float)
    spatial.obsm["spatial"] = coords
    return base.PreparedDeconvolutionData(
        spatial=spatial,
        reference=reference,
        cell_type_key="cell_type",
        cell_types=cell_types,
        common_genes=genes,
        spatial_coords=coords,
        ctx=_Ctx(),
    )


@requires_spacexr
def test_rctd_r_replays_to_identical_proportions(monkeypatch: pytest.MonkeyPatch):
    import rpy2.robjects as ro

    # The RNG state the RCTD worker starts from decides which spots run.RCTD
    # samples to fit sigma. Record it on the way to the real worker.
    handed: list[list[int]] = []
    run_worker = rctd_module._run_rctd_subprocess

    def _recording_worker(robjects, input_path, *args, **kwargs):
        state = robjects.r(f'readRDS("{input_path}")$random_seed')
        handed.append(list(state))
        return run_worker(robjects, input_path, *args, **kwargs)

    monkeypatch.setattr(rctd_module, "_run_rctd_subprocess", _recording_worker)

    def _run():
        return rctd_module._deconvolve_r(_prepared_rctd_data(), max_cores=1)

    # Different caller RNG states before the two runs, as in a replay.
    ro.r("set.seed(7); invisible(runif(1))")
    first, stats = _run()
    ro.r("set.seed(8); invisible(runif(10))")
    caller_state = list(ro.r(".Random.seed"))
    second, _ = _run()

    pd.testing.assert_frame_equal(first, second, check_exact=True)
    assert stats["r_random_seed"] == base.R_RANDOM_SEED
    assert len(handed) == 2 and handed[0] and handed[0] == handed[1]
    # The shared R session keeps the RNG state it had before the run.
    assert list(ro.r(".Random.seed")) == caller_state


def test_rctd_seeds_the_session_and_hands_the_state_to_the_worker():
    source = inspect.getsource(rctd_module._deconvolve_r)
    assert "seeded_r_code(" in source
    assert "rctd_bundle$random_seed" not in source  # final state not copied back
    assert "input_bundle$random_seed" in rctd_module._RCTD_SUBPROCESS_CODE
    assert base.R_RANDOM_SEED == 42


class _StoreCtx:
    def __init__(self):
        self.updated = {}

    async def set_adata(self, data_id, adata):
        self.updated[data_id] = adata

    async def warning(self, _msg):
        return None


@pytest.mark.parametrize("method", ["card", "spotlight", "rctd", "flashdeconv"])
def test_r_seed_is_visible_in_the_result_and_uns_provenance(method, monkeypatch):
    import chatspatial.tools.deconvolution as deconv

    monkeypatch.setattr(deconv, "export_analysis_result", lambda *_a, **_k: None)
    data = _prepared_rctd_data()
    adata = data.spatial.copy()
    proportions = pd.DataFrame(
        np.full((adata.n_obs, 3), 1 / 3), index=adata.obs_names, columns=["A", "B", "C"]
    )
    stats = {"genes_used": adata.n_vars}
    if method != "flashdeconv":  # a Python backend: no R seed
        stats["r_random_seed"] = base.R_RANDOM_SEED

    result = asyncio.run(
        deconv._store_results(adata, proportions, stats, method, "d", _StoreCtx())
    )

    dumped = result.model_dump()
    metadata = adata.uns[f"deconvolution_{method}_metadata"]
    if method == "flashdeconv":
        assert "random_seed" not in dumped
        assert "r_random_seed" not in metadata["parameters"]
        return
    assert dumped["random_seed"] == base.R_RANDOM_SEED
    assert metadata["parameters"]["r_random_seed"] == base.R_RANDOM_SEED
    if method == "rctd":
        assert adata.uns["rctd_backend"]["r_random_seed"] == base.R_RANDOM_SEED


def test_card_and_spotlight_record_the_r_seed():
    from chatspatial.tools.deconvolution import card, spotlight

    for module in (card, spotlight):
        source = inspect.getsource(module.deconvolve)
        assert "r_random_seed=R_RANDOM_SEED" in source
