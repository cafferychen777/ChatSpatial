"""Both RCTD backends report the same main proportions in every mode."""

from __future__ import annotations

import io
import shutil
import subprocess
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from chatspatial.tools.deconvolution import rctd as rctd_module
from chatspatial.tools.deconvolution import rctd_python
from chatspatial.tools.deconvolution.rctd import normalize_rctd_weights

requires_r = pytest.mark.skipif(
    shutil.which("Rscript") is None, reason="Rscript not found"
)

CELL_TYPES = ["A", "B", "C"]
SPOTS = [f"s{i}" for i in range(1, 8)]
FULL = np.array(
    [
        [0.1, 0.2, 0.3],
        [0.2, 0.2, 0.2],
        [0.4, 0.0, 0.4],
        [0.0, 0.1, 0.8],
        [0.3, 0.3, 0.3],
        [0.5, 0.4, 0.0],
        [0.2, 0.6, 0.1],
    ]
)
# reject=0, singlet=1, doublet_certain=2, doublet_uncertain=3; -1 = unresolved
SPOT_CLASS = np.array([2, 1, 0, 3, 2, -1, 2])
FIRST = np.array([0, 1, 0, -1, 2, 0, 1])
SECOND = np.array([1, 0, 2, 2, -1, 1, 1])  # s7: second type equals the first
PAIR = np.array(
    [[0.7, 0.3], [0.9, 0.1], [0.5, 0.5], [0.6, 0.4], [0.8, 0.2], [0.5, 0.5], [0.6, 0.4]]
)


def _r_vector(values, labels=None):
    if labels is None:
        return "c(" + ", ".join(repr(float(v)) for v in values) + ")"
    names = [labels[i] if 0 <= i < len(labels) else "NA" for i in values]
    return "c(" + ", ".join("NA" if n == "NA" else f'"{n}"' for n in names) + ")"


def _run_r(code: str) -> pd.DataFrame:
    completed = subprocess.run(
        [
            "Rscript",
            "--vanilla",
            "-e",
            code + "\nwrite.csv(weights_matrix, stdout())\n",
        ],
        capture_output=True,
        text=True,
        check=False,
        timeout=60,
    )
    assert completed.returncode == 0, completed.stderr
    return pd.read_csv(io.StringIO(completed.stdout), index_col=0)


def _python_main(result, mode: str) -> np.ndarray:
    return rctd_python._mode_weights(result, mode, FULL.copy())


def _normalized(values: np.ndarray) -> np.ndarray:
    frame = pd.DataFrame(values, index=SPOTS, columns=CELL_TYPES)
    return normalize_rctd_weights(frame, source="test")[0].to_numpy()


@requires_r
def test_doublet_mode_main_proportions_match_between_backends():
    classes = ["reject", "singlet", "doublet_certain", "doublet_uncertain"]
    spot_class_r = (
        "c("
        + ", ".join(f'"{classes[c]}"' if c >= 0 else "NA" for c in SPOT_CLASS)
        + ")"
    )
    r_setup = f"""
setClass("FakeRCTD", representation(results = "list", cell_type_info = "list"))
cell_types <- c("A", "B", "C")
spots <- paste0("s", 1:7)
results_df <- data.frame(
    spot_class = factor({spot_class_r}, levels = c("reject", "singlet", "doublet_certain", "doublet_uncertain")),
    first_type = factor({_r_vector(FIRST, CELL_TYPES)}, levels = cell_types),
    second_type = factor({_r_vector(SECOND, CELL_TYPES)}, levels = cell_types),
    row.names = spots
)
weights_doublet <- matrix({_r_vector(PAIR.ravel())}, ncol = 2, byrow = TRUE,
    dimnames = list(spots, c("first_type", "second_type")))
full <- matrix({_r_vector(FULL.ravel())}, ncol = 3, byrow = TRUE,
    dimnames = list(spots, cell_types))
myRCTD <- new("FakeRCTD",
    results = list(results_df = results_df, weights = full,
                   weights_doublet = weights_doublet),
    cell_type_info = list(renorm = list(NULL, cell_types)))
"""
    r_weights = _run_r(r_setup + rctd_module._RCTD_DOUBLET_EXTRACTION_CODE)
    result = SimpleNamespace(
        spot_class=SPOT_CLASS,
        first_type=FIRST,
        second_type=SECOND,
        weights_doublet=PAIR,
    )

    python_weights = _python_main(result, "doublet")

    assert r_weights.columns.tolist() == CELL_TYPES
    np.testing.assert_allclose(python_weights, r_weights.to_numpy())
    np.testing.assert_allclose(
        _normalized(python_weights), _normalized(r_weights.to_numpy())
    )


@requires_r
def test_multi_mode_main_proportions_match_between_backends():
    indices = np.array([[0, 2], [1, -1], [2, 0], [0, 1], [2, -1], [1, 2], [0, -1]])
    sub = np.array(
        [
            [0.6, 0.4],
            [1.0, 0.0],
            [0.7, 0.3],
            [0.5, 0.5],
            [1.0, 0.0],
            [0.2, 0.8],
            [1.0, 0.0],
        ]
    )
    spot_lists = []
    for row_indices, row_sub in zip(indices, sub, strict=True):
        keep = row_indices >= 0
        types = ", ".join(f'"{CELL_TYPES[i]}"' for i in row_indices[keep])
        weights = ", ".join(repr(float(w)) for w in row_sub[keep])
        spot_lists.append(
            f"list(cell_type_list = c({types}), sub_weights = c({weights}))"
        )
    r_setup = f"""
setClass("FakeRCTD", representation(results = "list", cell_type_info = "list",
    spatialRNA = "list"))
setClass("FakePuck", representation(counts = "matrix"))
counts <- matrix(0, nrow = 1, ncol = 7, dimnames = list("g", paste0("s", 1:7)))
myRCTD <- new("FakeRCTD",
    results = list({", ".join(spot_lists)}),
    cell_type_info = list(renorm = list(NULL, c("A", "B", "C"))),
    spatialRNA = list())
myRCTD <- list(results = myRCTD@results, cell_type_info = myRCTD@cell_type_info,
    spatialRNA = new("FakePuck", counts = counts))
"""
    code = rctd_module._RCTD_MULTI_EXTRACTION_CODE.replace("myRCTD@", "myRCTD$")
    code = code.replace("myRCTD$spatialRNA$counts", "myRCTD$spatialRNA@counts")
    r_weights = _run_r(r_setup + code)
    result = SimpleNamespace(cell_type_indices=indices, sub_weights=sub)

    python_weights = _python_main(result, "multi")

    np.testing.assert_allclose(python_weights, r_weights.to_numpy())


def test_rctd_python_doublet_main_proportions_follow_spacexr_definition(
    monkeypatch,
):
    """End to end through deconvolve: main result = doublet definition, full fit in obsm."""
    import anndata as ad

    from chatspatial.tools.deconvolution.base import PreparedDeconvolutionData

    class _Ctx:
        async def warning(self, _m):
            return None

    rng = np.random.default_rng(0)
    spatial = ad.AnnData(rng.poisson(5, (7, 10)).astype(np.float32))
    spatial.obs_names = SPOTS
    reference = ad.AnnData(rng.poisson(5, (90, 10)).astype(np.float32))
    reference.obs["ct"] = ["A"] * 30 + ["B"] * 30 + ["C"] * 30
    data = PreparedDeconvolutionData(
        spatial=spatial,
        reference=reference,
        cell_type_key="ct",
        cell_types=CELL_TYPES,
        common_genes=[str(g) for g in spatial.var_names],
        spatial_coords=rng.uniform(0, 1, (7, 2)),
        ctx=_Ctx(),
    )
    result = SimpleNamespace(
        weights=FULL,
        cell_type_names=CELL_TYPES,
        pixel_mask=np.ones(7, bool),
        spot_class=SPOT_CLASS,
        first_type=FIRST,
        second_type=SECOND,
        weights_doublet=PAIR,
        first_class=np.zeros(7, bool),
        second_class=np.zeros(7, bool),
        min_score=np.zeros(7),
        singlet_score=np.zeros(7),
    )
    module = SimpleNamespace(
        Reference=lambda *_a, **_k: SimpleNamespace(cell_type_names=CELL_TYPES),
        RCTDConfig=lambda **kw: kw,
        run_rctd=lambda *_a, **_k: result,
        SPOT_CLASS_NAMES=["reject", "singlet", "doublet_certain", "doublet_uncertain"],
    )
    monkeypatch.setattr(rctd_python, "require", lambda *_a, **_k: module)
    monkeypatch.setattr(rctd_python, "_ensure_likelihood_cache", lambda _m: None)

    proportions, stats = rctd_python.deconvolve(data, mode="doublet")

    expected = _normalized(_python_main(result, "doublet"))
    np.testing.assert_allclose(proportions.to_numpy(), expected)
    np.testing.assert_allclose(proportions.loc["s2"].to_numpy(), [0.0, 1.0, 0.0])
    np.testing.assert_allclose(
        stats["_backend_outputs"]["obsm"]["rctd_full_weights"], FULL
    )
    assert "weights_doublet" in stats["weights_normalization"]["source"]
