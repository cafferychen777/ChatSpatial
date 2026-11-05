"""Run the RCTD doublet extraction R code on a small hand-built result object."""

from __future__ import annotations

import io
import shutil
import subprocess

import numpy as np
import pandas as pd
import pytest

from chatspatial.tools.deconvolution import rctd as rctd_module

_FAKE_RCTD = r"""
setClass("FakeRCTD", representation(results = "list", cell_type_info = "list"))
cell_types <- c("A", "B", "C")
spots <- paste0("s", 1:6)
classes <- c("reject", "singlet", "doublet_certain", "doublet_uncertain")
results_df <- data.frame(
    spot_class = factor(
        c("doublet_certain", "singlet", "reject",
          "doublet_uncertain", "doublet_certain", NA),
        levels = classes
    ),
    first_type = factor(c("A", "B", "A", NA, "C", "A"), levels = cell_types),
    second_type = factor(c("B", "A", "C", "C", NA, "B"), levels = cell_types),
    row.names = spots
)
weights_doublet <- matrix(
    c(0.7, 0.3, 0.9, 0.1, 0.5, 0.5, 0.6, 0.4, 0.8, 0.2, 0.5, 0.5),
    ncol = 2, byrow = TRUE,
    dimnames = list(spots, c("first_type", "second_type"))
)
full <- matrix(
    c(0.1, 0.2, 0.3,  0.2, 0.2, 0.2,  0.4, 0.0, 0.4,
      0.0, 0.1, 0.8,  0.3, 0.3, 0.3,  0.5, 0.4, 0.0),
    ncol = 3, byrow = TRUE, dimnames = list(spots, cell_types)
)
myRCTD <- new(
    "FakeRCTD",
    results = list(
        results_df = results_df, weights = full, weights_doublet = weights_doublet
    ),
    cell_type_info = list(renorm = list(NULL, cell_types))
)
"""


requires_r = pytest.mark.skipif(
    shutil.which("Rscript") is None, reason="Rscript not found"
)


def _run_extraction(setup: str) -> subprocess.CompletedProcess:
    code = (
        _FAKE_RCTD
        + setup
        + rctd_module._RCTD_DOUBLET_EXTRACTION_CODE
        + "\nwrite.csv(weights_matrix, stdout())\n"
    )
    return subprocess.run(
        ["Rscript", "--vanilla", "-e", code],
        capture_output=True,
        text=True,
        check=False,
        timeout=60,
    )


# spacexr builds whose gather_results uses sapply() (e.g. RemoteSha 33d375cc)
# store character labels and name the second column "scond_type".
_SCOND_TYPE_BUILD = r"""
df <- myRCTD@results$results_df
df$first_type <- as.character(df$first_type)
df$scond_type <- as.character(df$second_type)
df$second_type <- NULL
myRCTD@results$results_df <- df
"""


@requires_r
@pytest.mark.parametrize("setup", ["", _SCOND_TYPE_BUILD], ids=["second", "scond"])
def test_doublet_extraction_tolerates_unresolved_types_in_real_r(setup: str):
    completed = _run_extraction(setup)
    assert completed.returncode == 0, completed.stderr

    weights = pd.read_csv(io.StringIO(completed.stdout), index_col=0)
    full = np.array(
        [
            [0.1, 0.2, 0.3],
            [0.2, 0.2, 0.2],
            [0.4, 0.0, 0.4],
            [0.0, 0.1, 0.8],
            [0.3, 0.3, 0.3],
            [0.5, 0.4, 0.0],
        ]
    )
    expected = np.array(
        [
            [0.7, 0.3, 0.0],  # doublet: first/second weights on their types
            [0.0, 1.0, 0.0],  # singlet: all weight on the first type
            full[2],  # reject: full fit
            full[3],  # doublet with NA first type: full fit, no R error
            full[4],  # doublet with NA second type: full fit
            full[5],  # NA spot class: full fit
        ]
    )
    assert weights.columns.tolist() == ["A", "B", "C"]
    np.testing.assert_allclose(weights.to_numpy(), expected)


@requires_r
def test_doublet_extraction_stops_when_type_columns_are_missing_in_real_r():
    # Without the second-type column the doublet spots cannot be resolved;
    # returning all-zero rows would look like a result, so R must stop.
    completed = _run_extraction(
        "df <- myRCTD@results$results_df\n"
        "df$second_type <- NULL\n"
        "myRCTD@results$results_df <- df\n"
    )
    assert completed.returncode != 0
    assert "lacks spot_class/first_type/second_type" in completed.stderr
