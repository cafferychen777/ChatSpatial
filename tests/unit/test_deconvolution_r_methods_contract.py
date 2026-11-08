"""Lightweight contracts for R-based deconvolution modules via mocked rpy2."""

from __future__ import annotations

import os
import subprocess
from contextlib import contextmanager
from dataclasses import replace
from pathlib import Path
from types import ModuleType, SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from chatspatial.tools.deconvolution import card as card_module
from chatspatial.tools.deconvolution import rctd as rctd_module
from chatspatial.tools.deconvolution import spotlight as spotlight_module
from chatspatial.tools.deconvolution.base import PreparedDeconvolutionData
from chatspatial.utils.dependency_manager import REnvironment
from chatspatial.utils.exceptions import (
    DataError,
    DependencyError,
    ParameterError,
    ProcessingError,
)


class DummyCtx:
    async def warning(self, _msg: str):
        return None


def _prepared_data(minimal_spatial_adata) -> PreparedDeconvolutionData:
    spatial = minimal_spatial_adata.copy()
    reference = minimal_spatial_adata.copy()
    reference.obs["cell_type"] = ["A"] * (reference.n_obs // 2) + ["B"] * (
        reference.n_obs - reference.n_obs // 2
    )
    return PreparedDeconvolutionData(
        spatial=spatial,
        reference=reference,
        cell_type_key="cell_type",
        cell_types=["A", "B"],
        common_genes=list(spatial.var_names),
        spatial_coords=spatial.obsm["spatial"],
        ctx=DummyCtx(),
    )


def _install_fake_r_modules(monkeypatch: pytest.MonkeyPatch, ro_r):
    modules = __import__("sys").modules

    class _Converter:
        def __add__(self, _other):
            return self

    @contextmanager
    def _localconverter(_conv):
        yield

    ro_mod = ModuleType("rpy2.robjects")
    ro_mod.globalenv = {}
    ro_mod.default_converter = _Converter()
    ro_mod.StrVector = lambda x: list(x)
    ro_mod.r = ro_r
    ro_mod.conversion = SimpleNamespace(
        py2rpy=lambda x: x,
        rpy2py=lambda x: x,
        localconverter=_localconverter,
    )

    @contextmanager
    def _local_context(*, use_rlock: bool = True):
        del use_rlock
        global_environment = ro_mod.globalenv
        local_environment: dict[str, object] = {}
        ro_mod.globalenv = local_environment
        ro_mod.local_context_calls += 1
        try:
            yield local_environment
        finally:
            ro_mod.last_localenv = local_environment
            ro_mod.globalenv = global_environment
            ro_mod.local_context_exits += 1

    ro_mod.local_context = _local_context
    ro_mod.local_context_calls = 0
    ro_mod.local_context_exits = 0
    ro_mod.last_localenv = None

    pandas2ri_mod = ModuleType("rpy2.robjects.pandas2ri")
    pandas2ri_mod.converter = _Converter()
    numpy2ri_mod = ModuleType("rpy2.robjects.numpy2ri")
    numpy2ri_mod.converter = _Converter()

    conversion_mod = ModuleType("rpy2.robjects.conversion")
    conversion_mod.localconverter = _localconverter

    class _RLock:
        def __enter__(self):
            return None

        def __exit__(self, *_args):
            return False

    rinterface_lib_mod = ModuleType("rpy2.rinterface_lib")
    rinterface_lib_mod.openrlib = SimpleNamespace(rlock=_RLock())

    rpy2_mod = ModuleType("rpy2")
    anndata2ri_mod = ModuleType("anndata2ri")
    anndata2ri_mod.converter = _Converter()

    monkeypatch.setitem(modules, "rpy2", rpy2_mod)
    monkeypatch.setitem(modules, "rpy2.robjects", ro_mod)
    monkeypatch.setitem(modules, "rpy2.robjects.pandas2ri", pandas2ri_mod)
    monkeypatch.setitem(modules, "rpy2.robjects.numpy2ri", numpy2ri_mod)
    monkeypatch.setitem(modules, "rpy2.robjects.conversion", conversion_mod)
    monkeypatch.setitem(modules, "rpy2.rinterface_lib", rinterface_lib_mod)
    monkeypatch.setitem(modules, "anndata2ri", anndata2ri_mod)

    environment = REnvironment(
        robjects=ro_mod,
        pandas2ri=pandas2ri_mod,
        numpy2ri=numpy2ri_mod,
        packages=SimpleNamespace(importr=lambda _package: object()),
        conversion=conversion_mod,
        openrlib=rinterface_lib_mod.openrlib,
        anndata2ri=anndata2ri_mod,
    )
    for target_module in (rctd_module, card_module, spotlight_module):
        monkeypatch.setattr(
            target_module,
            "validate_r_environment",
            lambda *_args, **_kwargs: environment,
        )

    monkeypatch.setattr(
        rctd_module,
        "_run_rctd_subprocess",
        lambda _robjects, _input, output, _log, _mode: Path(output).touch(),
    )
    return environment


@pytest.mark.parametrize(
    "target_module",
    [rctd_module, card_module, spotlight_module],
)
def test_r_deconvolution_methods_preserve_dependency_errors(
    target_module,
    minimal_spatial_adata,
    monkeypatch: pytest.MonkeyPatch,
):
    data = _prepared_data(minimal_spatial_adata)
    _install_fake_r_modules(monkeypatch, ro_r=lambda _code: None)
    monkeypatch.setattr(
        target_module,
        "validate_r_environment",
        lambda *_args, **_kwargs: (_ for _ in ()).throw(
            DependencyError("R runtime unavailable")
        ),
    )

    with pytest.raises(DependencyError, match="R runtime unavailable"):
        target_module.deconvolve(data)


@pytest.mark.parametrize(
    ("target_module", "failure_marker", "error_message"),
    [
        (rctd_module, "puck <- SpatialRNA", "RCTD deconvolution failed"),
        (card_module, "CARD_obj <- createCARDObject", "CARD deconvolution failed"),
        (
            spotlight_module,
            "sce <- SingleCellExperiment",
            "SPOTlight deconvolution failed",
        ),
    ],
)
def test_r_deconvolution_failure_does_not_leak_request_objects_to_globalenv(
    target_module,
    failure_marker: str,
    error_message: str,
    minimal_spatial_adata,
    monkeypatch: pytest.MonkeyPatch,
):
    data = _prepared_data(minimal_spatial_adata)

    def _ro_r(code: str):
        if failure_marker in code:
            raise RuntimeError("R backend failed")
        return None

    environment = _install_fake_r_modules(monkeypatch, ro_r=_ro_r)
    environment.robjects.globalenv["sentinel"] = "keep"

    with pytest.raises(ProcessingError, match=error_message):
        target_module.deconvolve(data)

    assert environment.robjects.globalenv == {"sentinel": "keep"}
    assert environment.robjects.local_context_calls == 1
    assert environment.robjects.local_context_exits == 1


def test_rctd_mode_multi_parameter_guard_before_heavy_execution(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    data = _prepared_data(minimal_spatial_adata)
    _install_fake_r_modules(monkeypatch, ro_r=lambda _code: None)

    with pytest.raises(ParameterError, match="MAX_MULTI_TYPES"):
        rctd_module.deconvolve(data, mode="multi", max_multi_types=2)


def test_rctd_invalid_mode_fails_before_dependency_loading(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    data = _prepared_data(minimal_spatial_adata)
    monkeypatch.setattr(
        rctd_module,
        "validate_r_environment",
        lambda *_args, **_kwargs: pytest.fail("dependency loading must not run"),
    )

    with pytest.raises(ParameterError, match="Invalid RCTD mode 'unsupported'"):
        rctd_module.deconvolve(data, mode="unsupported")


def test_rctd_subprocess_routes_worker_output_to_request_log(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
):
    rscript = tmp_path / "Rscript"
    rscript.touch()
    input_path = tmp_path / "input.rds"
    input_path.touch()
    output_path = tmp_path / "output.rds"
    log_path = tmp_path / "rctd.log"
    captured: dict[str, object] = {}

    class _R:
        def __call__(self, expression: str):
            if expression == ".libPaths()":
                return ["/r/library", "/r/site-library"]
            return [str(rscript)]

    def _run(command, **kwargs):
        captured["command"] = command
        captured.update(kwargs)
        kwargs["stdout"].write("worker output\n")
        output_path.touch()
        return SimpleNamespace(returncode=0)

    monkeypatch.setattr(rctd_module.subprocess, "run", _run)

    rctd_module._run_rctd_subprocess(
        SimpleNamespace(r=_R()),
        input_path,
        output_path,
        log_path,
        "full",
    )

    command = captured["command"]
    assert command[:3] == [str(rscript), "--vanilla", "-e"]
    assert command[4:] == [
        str(input_path),
        str(output_path),
        "full",
        "/r/library",
        "/r/site-library",
    ]
    assert captured["stdin"] == subprocess.DEVNULL
    assert captured["stderr"] == subprocess.STDOUT
    assert captured["check"] is False
    assert log_path.read_text(encoding="utf-8") == "worker output\n"
    # spacexr's PSOCK clusters listen on R_PARALLEL_PORT, chosen per run.
    assert int(captured["env"]["R_PARALLEL_PORT"]) > 0
    assert captured["env"]["PATH"] == os.environ["PATH"]


def test_free_tcp_port_returns_a_port_that_can_be_bound():
    import socket

    ports = {rctd_module.free_tcp_port() for _ in range(5)}
    assert all(0 < port < 65536 for port in ports)
    port = ports.pop()
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as sock:
        sock.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
        sock.bind(("", port))
        sock.listen()


def _subprocess_paths(tmp_path: Path):
    rscript = tmp_path / "Rscript"
    rscript.touch()
    input_path = tmp_path / "input.rds"
    input_path.touch()

    class _R:
        def __call__(self, expression: str):
            return [] if expression == ".libPaths()" else [str(rscript)]

    return SimpleNamespace(r=_R()), input_path


def test_rctd_subprocess_retries_a_port_clash_with_a_new_port(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
):
    robjects, input_path = _subprocess_paths(tmp_path)
    output_path = tmp_path / "output.rds"
    log_path = tmp_path / "rctd.log"
    ports = iter([11730, 41001])
    monkeypatch.setattr(rctd_module, "free_tcp_port", lambda: next(ports))
    seen: list[str] = []

    def _run(_command, **kwargs):
        seen.append(kwargs["env"]["R_PARALLEL_PORT"])
        if len(seen) == 1:
            kwargs["stdout"].write(
                "Error in socketConnection(...) : cannot open the connection\n"
                "In addition: Warning message:\n  port 11730 cannot be opened\n"
            )
            return SimpleNamespace(returncode=1)
        kwargs["stdout"].write("worker output\n")
        output_path.touch()
        return SimpleNamespace(returncode=0)

    monkeypatch.setattr(rctd_module.subprocess, "run", _run)

    rctd_module._run_rctd_subprocess(
        robjects, input_path, output_path, log_path, "full"
    )

    assert seen == ["11730", "41001"]
    assert log_path.read_text(encoding="utf-8") == "worker output\n"


def test_rctd_subprocess_does_not_retry_other_failures_or_endless_clashes(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
):
    robjects, input_path = _subprocess_paths(tmp_path)
    output_path = tmp_path / "output.rds"
    log_path = tmp_path / "rctd.log"
    calls: list[int] = []

    def _run_other(_command, **kwargs):
        calls.append(1)
        kwargs["stdout"].write("Error: reference has too few cells\n")
        return SimpleNamespace(returncode=1)

    monkeypatch.setattr(rctd_module.subprocess, "run", _run_other)
    with pytest.raises(ProcessingError, match="too few cells"):
        rctd_module._run_rctd_subprocess(
            robjects, input_path, output_path, log_path, "full"
        )
    assert len(calls) == 1

    calls.clear()

    def _run_clash(_command, **kwargs):
        calls.append(1)
        kwargs["stdout"].write("  port 11730 cannot be opened\n")
        return SimpleNamespace(returncode=1)

    monkeypatch.setattr(rctd_module.subprocess, "run", _run_clash)
    with pytest.raises(ProcessingError, match="port 11730 cannot be opened"):
        rctd_module._run_rctd_subprocess(
            robjects, input_path, output_path, log_path, "full"
        )
    assert len(calls) == rctd_module._RCTD_PORT_ATTEMPTS


def test_rctd_subprocess_surfaces_bounded_failure_log(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
):
    rscript = tmp_path / "Rscript"
    rscript.touch()
    input_path = tmp_path / "input.rds"
    input_path.touch()
    output_path = tmp_path / "output.rds"
    log_path = tmp_path / "rctd.log"

    class _R:
        def __call__(self, expression: str):
            return [] if expression == ".libPaths()" else [str(rscript)]

    def _run(_command, **kwargs):
        kwargs["stdout"].write("x" * 5000 + "\nworker failed\n")
        return SimpleNamespace(returncode=7)

    monkeypatch.setattr(rctd_module.subprocess, "run", _run)

    with pytest.raises(ProcessingError) as error:
        rctd_module._run_rctd_subprocess(
            SimpleNamespace(r=_R()),
            input_path,
            output_path,
            log_path,
            "full",
        )

    message = str(error.value)
    assert "RCTD R subprocess exited with status 7" in message
    assert message.endswith("worker failed")
    assert len(message) < 4100


def test_rctd_failure_removes_request_private_files(
    minimal_spatial_adata,
    monkeypatch: pytest.MonkeyPatch,
):
    data = _prepared_data(minimal_spatial_adata)
    _install_fake_r_modules(monkeypatch, ro_r=lambda _code: None)
    temp_roots: list[Path] = []

    def _fail(_robjects, input_path, _output_path, _log_path, _mode):
        temp_roots.append(input_path.parent)
        raise ProcessingError("worker failed")

    monkeypatch.setattr(rctd_module, "_run_rctd_subprocess", _fail)

    with pytest.raises(ProcessingError, match="worker failed"):
        rctd_module.deconvolve(data, mode="full")

    assert len(temp_roots) == 1
    assert not temp_roots[0].exists()


def test_rctd_extract_results_full_mode_with_fake_r(monkeypatch: pytest.MonkeyPatch):
    def _ro_r(code: str):
        if code.strip() == "as.matrix(weights_matrix)":
            return np.array([[0.7, 0.3], [0.2, 0.8]])
        if code.strip() == "cell_type_names":
            return ["A", "B"]
        if code.strip() == "spot_names":
            return ["s1", "s2"]
        return None

    environment = _install_fake_r_modules(monkeypatch, ro_r=_ro_r)
    out = rctd_module._extract_rctd_results("full", environment.robjects)
    assert list(out.index) == ["s1", "s2"]
    assert list(out.columns) == ["A", "B"]
    assert out.shape == (2, 2)


def test_rctd_extract_results_doublet_mode_with_fake_r(monkeypatch: pytest.MonkeyPatch):
    def _ro_r(code: str):
        if code.strip() == "as.matrix(weights_matrix)":
            return np.array([[1.0, 0.0], [0.3, 0.7]])
        if code.strip() == "cell_type_names":
            return ["A", "B"]
        if code.strip() == "spot_names":
            return ["s1", "s2"]
        return None

    environment = _install_fake_r_modules(monkeypatch, ro_r=_ro_r)
    out = rctd_module._extract_rctd_results("doublet", environment.robjects)
    assert out.shape == (2, 2)
    assert np.isclose(out.loc["s1", "A"], 1.0)


def test_rctd_extract_results_multi_mode_with_fake_r(monkeypatch: pytest.MonkeyPatch):
    def _ro_r(code: str):
        if code.strip() == "as.matrix(weights_matrix)":
            return np.array([[0.4, 0.6]])
        if code.strip() == "cell_type_names":
            return ["A", "B"]
        if code.strip() == "spot_names":
            return ["s1"]
        return None

    environment = _install_fake_r_modules(monkeypatch, ro_r=_ro_r)
    out = rctd_module._extract_rctd_results("multi", environment.robjects)
    assert out.shape == (1, 2)
    assert np.isclose(out.loc["s1", "B"], 0.6)


def test_spotlight_wraps_runtime_errors_as_processing_error(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    data = _prepared_data(minimal_spatial_adata)

    def _ro_r(code: str):
        if "library(SPOTlight)" in code:
            raise RuntimeError("R init failed")
        return None

    _install_fake_r_modules(monkeypatch, ro_r=_ro_r)

    with pytest.raises(ProcessingError, match="SPOTlight deconvolution failed"):
        spotlight_module.deconvolve(data)


def test_spotlight_missing_spatial_coords_preserves_data_error(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    data = replace(_prepared_data(minimal_spatial_adata), spatial_coords=None)

    _install_fake_r_modules(monkeypatch, ro_r=lambda _code: None)

    with pytest.raises(DataError, match="requires spatial coordinates"):
        spotlight_module.deconvolve(data)


def test_spotlight_success_casts_counts_and_returns_stats(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    data = _prepared_data(minimal_spatial_adata)
    data.spatial.X = data.spatial.X.astype(np.float32)
    data.reference.X = data.reference.X.astype(np.float64)
    data.reference.obs["cell_type"] = ["A/B"] * (data.reference.n_obs // 2) + [
        "B C"
    ] * (data.reference.n_obs - data.reference.n_obs // 2)

    def _ro_r(code: str):
        text = code.strip()
        if "SPOTlight(" in text:
            ro_mod = __import__("sys").modules["rpy2.robjects"]
            ro_mod.globalenv["last_spotlight_code"] = code
        if text == "spotlight_result$mat":
            return np.array([[0.9, 0.1], [0.4, 0.6]], dtype=float)
        if text == "rownames(spotlight_result$mat)":
            return ["s1", "s2"]
        if text == "colnames(spotlight_result$mat)":
            return ["A/B", "B C"]
        return None

    _install_fake_r_modules(monkeypatch, ro_r=_ro_r)

    proportions, stats = spotlight_module.deconvolve(
        data,
        n_top_genes=1234,
        nmf_model="std",
        min_prop=0.05,
        scale=False,
        weight_id="weight_col",
    )

    import rpy2.robjects as ro

    localenv = ro.last_localenv
    assert ro.globalenv == {}
    assert localenv["spatial_counts"].dtype == np.int32
    assert localenv["reference_counts"].dtype == np.int32
    assert localenv["cell_types"][0] == "A/B"
    assert localenv["cell_types"][-1] == "B C"
    assert localenv["n_top_genes"] == 1234
    assert "verbose = FALSE" in localenv["last_spotlight_code"]
    assert proportions.shape == (2, 2)
    assert list(proportions.columns) == ["A/B", "B C"]
    assert stats["method"] == "SPOTlight"
    assert stats["n_top_genes"] == 1234
    assert stats["nmf_model"] == "std"
    assert stats["min_prop"] == pytest.approx(0.05)


def test_spotlight_passthrough_processing_error(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    data = _prepared_data(minimal_spatial_adata)

    _install_fake_r_modules(monkeypatch, ro_r=lambda _code: None)
    monkeypatch.setattr(
        spotlight_module,
        "to_dense",
        lambda *_args, **_kwargs: (_ for _ in ()).throw(
            ProcessingError("dense failed")
        ),
    )

    with pytest.raises(ProcessingError, match="dense failed"):
        spotlight_module.deconvolve(data)


def test_rctd_deconvolve_filters_rare_types_and_raises_when_insufficient_types(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    data = _prepared_data(minimal_spatial_adata)
    data.reference.obs["cell_type"] = ["A"] * (data.reference.n_obs - 1) + ["B"]

    _install_fake_r_modules(monkeypatch, ro_r=lambda _code: None)

    with (
        pytest.warns(UserWarning, match="Filtering 1 rare types"),
        pytest.raises(DataError, match="RCTD requires at least 2 cell types"),
    ):
        rctd_module.deconvolve(data, mode="full")


def test_rctd_deconvolve_raises_for_negative_proportions(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    data = _prepared_data(minimal_spatial_adata)
    _install_fake_r_modules(monkeypatch, ro_r=lambda _code: None)

    bad = pd.DataFrame(
        {"A": [0.5, -0.1], "B": [0.5, 1.1]},
        index=["s1", "s2"],
    )
    monkeypatch.setattr(
        rctd_module, "_extract_rctd_results", lambda _mode, _robjects: bad
    )

    with pytest.raises(ProcessingError, match="negative values"):
        rctd_module.deconvolve(data, mode="full")


def test_rctd_renames_slash_labels_for_spacexr_and_reports_original_labels(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    # spacexr::check_cell_types rejects "/", which atlas labels such as
    # "L2/3 IT" contain; "A_B" already exists, so the R name must not reuse it.
    data = _prepared_data(minimal_spatial_adata)
    data.reference.obs["cell_type"] = ["A/B"] * 30 + ["A_B"] * 30
    _install_fake_r_modules(monkeypatch, ro_r=lambda _code: None)
    monkeypatch.setattr(
        rctd_module,
        "_extract_rctd_results",
        lambda _mode, _robjects: pd.DataFrame(
            np.tile([0.6, 0.4], (data.spatial.n_obs, 1)),
            index=data.spatial.obs_names,
            columns=["A_B_2", "A_B"],
        ),
    )

    proportions, stats = rctd_module.deconvolve(data, mode="full")

    import rpy2.robjects as ro

    assert ro.globalenv == {}
    assert set(ro.last_localenv["cell_types_vec"]) == {"A_B_2", "A_B"}
    assert proportions.columns.tolist() == ["A/B", "A_B"]
    np.testing.assert_allclose(proportions["A/B"], 0.6)
    assert stats["cell_types"] == ["A/B", "A_B"]
    assert stats["cell_types_renamed_for_spacexr"] == {"A/B": "A_B_2"}


def test_sanitize_rctd_cell_types_is_reversible_and_leaves_safe_names():
    labels = pd.Series(["L2/3 IT", "L5 ET", "L2/3 IT", "L2_3 IT", "a/b/c"])

    r_labels, from_r = rctd_module.sanitize_rctd_cell_types(labels)

    assert not any("/" in name for name in r_labels)
    assert r_labels.nunique() == labels.nunique()
    assert r_labels.map(from_r).tolist() == labels.tolist()
    assert from_r["L5 ET"] == "L5 ET"
    assert from_r["L2_3 IT"] == "L2_3 IT"
    assert from_r["a_b_c"] == "a/b/c"


def test_rctd_restores_spots_spacexr_dropped_as_filtered_zero_rows(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    # create.RCTD drops spots below UMI_min, so spacexr returns fewer rows.
    data = _prepared_data(minimal_spatial_adata)
    _install_fake_r_modules(monkeypatch, ro_r=lambda _code: None)
    kept = data.spatial.obs_names[2:]
    monkeypatch.setattr(
        rctd_module,
        "_extract_rctd_results",
        lambda _mode, _robjects: pd.DataFrame(
            np.tile([0.3, 0.1], (len(kept), 1)), index=kept, columns=["A", "B"]
        ),
    )

    proportions, stats = rctd_module.deconvolve(data, mode="full")

    assert proportions.index.tolist() == data.spatial.obs_names.tolist()
    assert proportions.iloc[:2].to_numpy().sum() == 0.0
    np.testing.assert_allclose(proportions.iloc[2:].sum(axis=1), 1.0)
    assert stats["n_filtered_spots"] == 2
    status = stats["_backend_outputs"]["obs"]["rctd_status"]
    assert status.tolist() == ["filtered"] * 2 + ["analyzed"] * len(kept)


def test_rctd_rejects_spot_ids_outside_the_spatial_dataset(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    data = _prepared_data(minimal_spatial_adata)
    _install_fake_r_modules(monkeypatch, ro_r=lambda _code: None)
    monkeypatch.setattr(
        rctd_module,
        "_extract_rctd_results",
        lambda _mode, _robjects: pd.DataFrame(
            [[0.5, 0.5]], index=["not-a-spot"], columns=["A", "B"]
        ),
    )

    with pytest.raises(ProcessingError, match="not in the spatial dataset"):
        rctd_module.deconvolve(data, mode="full")


def test_rctd_deconvolve_warns_on_nan_and_returns_stats(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    data = _prepared_data(minimal_spatial_adata)
    _install_fake_r_modules(monkeypatch, ro_r=lambda _code: None)

    out_df = pd.DataFrame(
        {"A": [0.7, np.nan], "B": [0.3, 0.6]},
        index=data.spatial.obs_names[:2],
    )
    monkeypatch.setattr(
        rctd_module, "_extract_rctd_results", lambda _mode, _robjects: out_df
    )

    with pytest.warns(UserWarning, match="NaN values"):
        proportions, stats = rctd_module.deconvolve(data, mode="full")

    assert proportions.shape == (data.spatial.n_obs, 2)
    assert stats["method"] == "RCTD-full"


def test_rctd_deconvolve_without_spatial_coords_raises_error(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    """RCTD must fail-fast when spatial coordinates are missing."""
    data = replace(_prepared_data(minimal_spatial_adata), spatial_coords=None)

    _install_fake_r_modules(monkeypatch, ro_r=lambda _code: None)

    with pytest.raises(DataError, match="RCTD requires real spatial coordinates"):
        rctd_module.deconvolve(data, mode="full")


def test_card_wraps_runtime_errors_as_processing_error(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    data = _prepared_data(minimal_spatial_adata)

    def _ro_r(code: str):
        if "library(CARD)" in code:
            raise RuntimeError("CARD load failed")
        return None

    _install_fake_r_modules(monkeypatch, ro_r=_ro_r)

    with pytest.raises(ProcessingError, match="CARD deconvolution failed"):
        card_module.deconvolve(data)


def test_card_success_with_fake_r_outputs(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    data = _prepared_data(minimal_spatial_adata)

    def _ro_r(code: str):
        text = code.strip()
        if text == "rownames(CARD_obj@Proportion_CARD)":
            return ["s1", "s2"]
        if text == "colnames(CARD_obj@Proportion_CARD)":
            return ["A", "B"]
        if text == "CARD_obj@Proportion_CARD":
            return np.array([[0.7, 0.3], [0.2, 0.8]])
        return None

    _install_fake_r_modules(monkeypatch, ro_r=_ro_r)

    proportions, stats = card_module.deconvolve(data)

    assert proportions.shape == (2, 2)
    assert list(proportions.columns) == ["A", "B"]
    assert stats["method"] == "CARD"
    assert stats["device"] == "CPU"
    assert stats["common_genes"] == len(data.common_genes)


def test_card_raises_error_without_spatial_coords(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    """CARD must fail-fast when spatial coordinates are missing."""
    data = replace(_prepared_data(minimal_spatial_adata), spatial_coords=None)

    _install_fake_r_modules(monkeypatch, ro_r=lambda _code: None)

    with pytest.raises(DataError, match="CARD requires real spatial coordinates"):
        card_module.deconvolve(data)


def test_card_uses_reference_sample_info(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    data = _prepared_data(minimal_spatial_adata)
    data.reference.obs["sample_id"] = [f"s{i % 3}" for i in range(data.reference.n_obs)]

    def _ro_r(code: str):
        text = code.strip()
        if text == "rownames(CARD_obj@Proportion_CARD)":
            return ["s1", "s2"]
        if text == "colnames(CARD_obj@Proportion_CARD)":
            return ["A", "B"]
        if text == "CARD_obj@Proportion_CARD":
            return np.array([[0.7, 0.3], [0.2, 0.8]])
        return None

    _install_fake_r_modules(monkeypatch, ro_r=_ro_r)

    proportions, _stats = card_module.deconvolve(data, sample_key="sample_id")

    import rpy2.robjects as ro

    assert ro.globalenv == {}
    sc_meta = ro.last_localenv["sc_meta"]
    assert sc_meta["sampleInfo"].tolist() == data.reference.obs["sample_id"].tolist()
    assert proportions.shape == (2, 2)


def test_card_re_raises_processing_error_without_wrapping(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    data = _prepared_data(minimal_spatial_adata)

    def _ro_r(code: str):
        text = code.strip()
        if text == "rownames(CARD_obj@Proportion_CARD)":
            return ["s1", "s2"]
        if text == "colnames(CARD_obj@Proportion_CARD)":
            return ["A", "B"]
        if text == "CARD_obj@Proportion_CARD":
            return np.array([[0.7, 0.3], [0.2, 0.8]])
        return None

    _install_fake_r_modules(monkeypatch, ro_r=_ro_r)
    monkeypatch.setattr(
        card_module,
        "create_deconvolution_stats",
        lambda *_a, **_k: (_ for _ in ()).throw(ProcessingError("stats failed")),
    )

    with pytest.raises(ProcessingError, match="stats failed"):
        card_module.deconvolve(data)


def test_card_success_with_imputation_adds_imputation_statistics(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    data = _prepared_data(minimal_spatial_adata)

    def _ro_r(code: str):
        text = code.strip()
        if text == "rownames(CARD_obj@Proportion_CARD)":
            return ["s1", "s2"]
        if text == "colnames(CARD_obj@Proportion_CARD)":
            return ["A", "B"]
        if text == "CARD_obj@Proportion_CARD":
            return np.array([[0.6, 0.4], [0.1, 0.9]])
        if text == "rownames(CARD_impute@refined_prop)":
            return ["1x2", "3x4"]
        if text == "colnames(CARD_impute@refined_prop)":
            return ["A", "B"]
        if text == "CARD_impute@refined_prop":
            return np.array([[0.5, 0.5], [0.8, 0.2]])
        return None

    _install_fake_r_modules(monkeypatch, ro_r=_ro_r)

    proportions, stats = card_module.deconvolve(
        data,
        imputation=True,
        NumGrids=500,
        ineibor=5,
    )

    assert proportions.shape == (2, 2)
    assert "imputation" in stats
    assert stats["imputation"]["enabled"] is True
    assert stats["imputation"]["n_imputed_locations"] == 2
    assert stats["imputation"]["resolution_increase"] == "1.0x"


def test_normalize_rctd_weights_matches_spacexr_normalize_weights():
    raw = pd.DataFrame(
        {"A": [0.30, 0.90, 0.0], "B": [0.18, 0.15, 0.0]},
        index=["s1", "s2", "filtered"],
    )
    normalized, record = rctd_module.normalize_rctd_weights(raw, source="test")

    # spacexr::normalize_weights = sweep(weights, 1, rowSums(weights), "/")
    np.testing.assert_allclose(normalized.loc["s1"].to_numpy(), [0.625, 0.375])
    np.testing.assert_allclose(normalized.loc["s2"].sum(), 1.0)
    assert normalized.loc["filtered"].tolist() == [0.0, 0.0]
    assert record["n_spots_normalized"] == 2
    assert record["n_zero_weight_spots"] == 1
    assert record["raw_row_sum_min"] == pytest.approx(0.48)
    assert record["raw_row_sum_max"] == pytest.approx(1.05)
    assert raw.loc["s1", "A"] == 0.30  # input is not mutated


@pytest.mark.parametrize("mode", ["full", "doublet", "multi"])
def test_rctd_returns_per_spot_proportions_and_records_normalization(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch, mode: str
):
    data = _prepared_data(minimal_spatial_adata)
    _install_fake_r_modules(monkeypatch, ro_r=lambda _code: None)
    monkeypatch.setattr(rctd_module, "_run_rctd_subprocess", lambda *_a: None)
    # Unnormalized full-mode weights as spacexr returns them (row sums 0.48-1.05).
    raw = pd.DataFrame(
        np.tile([[0.30, 0.18], [0.90, 0.15]], (data.spatial.n_obs // 2, 1)),
        index=data.spatial.obs_names,
        columns=["A", "B"],
    )
    monkeypatch.setattr(rctd_module, "_extract_rctd_results", lambda *_a: raw)

    proportions, stats = rctd_module.deconvolve(data, mode=mode, max_multi_types=1)

    np.testing.assert_allclose(proportions.sum(axis=1), 1.0)
    record = stats["weights_normalization"]
    assert record["rule"].startswith("per-spot sum-to-one")
    assert record["source"] == rctd_module._RCTD_WEIGHT_SOURCES[mode]
    assert record["raw_row_sum_min"] == pytest.approx(0.48)


def test_rctd_doublet_extraction_fills_reject_spots_from_full_fit():
    calls: list[str] = []

    def _ro_r(code: str):
        calls.append(code)
        return None

    ro = SimpleNamespace(r=_ro_r, conversion=SimpleNamespace(rpy2py=lambda x: x))
    rctd_module._extract_rctd_results("doublet", ro)
    assert calls[0] == rctd_module._RCTD_DOUBLET_EXTRACTION_CODE
    assert "full_weights <- as.matrix(results$weights)" in calls[0]
    assert "weights_matrix[full_rows, ] <- full_weights[" in calls[0]


def test_rctd_reports_filtered_rare_types_to_the_client(
    minimal_spatial_adata, monkeypatch: pytest.MonkeyPatch
):
    # warnings.warn never reaches the MCP client, so the dropped cell types
    # must travel in the statistics that _store_results forwards to ctx.
    data = _prepared_data(minimal_spatial_adata)
    data.reference.obs["cell_type"] = ["A"] * 28 + ["B"] * 27 + ["C"] * 5
    _install_fake_r_modules(monkeypatch, ro_r=lambda _code: None)
    monkeypatch.setattr(
        rctd_module,
        "_extract_rctd_results",
        lambda _mode, _robjects: pd.DataFrame(
            np.tile([0.6, 0.4], (data.spatial.n_obs, 1)),
            index=data.spatial.obs_names,
            columns=["A", "B"],
        ),
    )

    with pytest.warns(UserWarning, match="Filtering 1 rare types"):
        _proportions, stats = rctd_module.deconvolve(data, mode="full")

    assert any("['C']" in message for message in stats["_ctx_warnings"])
