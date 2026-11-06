"""Audit fixes in cell communication and enrichment.

Autocrine loops are checked on hand-built CellChat matrices.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from chatspatial.tools import cell_communication as ccc

pytestmark = pytest.mark.unit


# ---------------------------------------------------------------------------
# CellChat autocrine loops: significant diagonal entries, strongest first
# ---------------------------------------------------------------------------


def test_cellchat_autocrine_loops_need_significance_and_rank_by_strength():
    lr_pairs = ["L1^R1", "L2^R2", "L3^R3", "L4^R4"]
    prob = np.zeros((2, 2, 4))
    pval = np.ones((2, 2, 4))
    prob[0, 0] = [0.2, 0.9, 0.0, 0.4]
    pval[0, 0] = [0.01, 0.30, 0.01, 0.02]  # L2 not significant, L3 no prob
    prob[1, 1, 0] = 0.5
    pval[1, 1, 0] = 0.01
    prob[0, 1, 2] = 5.0  # strong and significant, but not autocrine
    pval[0, 1, 2] = 0.0
    storage = ccc.CCCStorage(
        method="cellchat_r",
        analysis_type="cluster",
        species="human",
        database="CellChatDB.human",
        lr_pairs=lr_pairs,
        results=pd.DataFrame({"interaction_name": lr_pairs}),
        method_data={"prob_matrix": prob, "pval_matrix": pval},
    )

    ccc._integrate_autocrine_detection(storage, n_top=10)

    # L1: 0.2 + 0.5 = 0.7, L4: 0.4.
    assert storage.autocrine.top_pairs == ["L1^R1", "L4^R4"]
    assert storage.autocrine.n_loops == 2
