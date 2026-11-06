"""Audit fixes in cell communication and enrichment.

Autocrine loops are checked on hand-built CellChat matrices, ORA p-values
against scipy's Fisher exact test, and each speed change against the code it
replaced, which must produce the same output.
"""

from __future__ import annotations

import csv

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp
from scipy import stats

from chatspatial.tools import cell_communication as ccc
from chatspatial.tools import enrichment as enr
from chatspatial.utils.adata_utils import to_dense

pytestmark = pytest.mark.unit


# ---------------------------------------------------------------------------
# ORA: contingency counts without scanning the background per gene set
# ---------------------------------------------------------------------------


def test_ora_pvalues_match_fisher_exact_on_explicit_sets():
    rng = np.random.default_rng(0)
    genes = [f"G{i}" for i in range(300)]
    adata = ad.AnnData(rng.poisson(1, size=(20, 300)).astype(np.float32))
    adata.var_names = genes
    query = genes[:40]
    gene_sets = {
        "enriched": genes[:15] + genes[200:215],
        "random": list(rng.choice(genes, 25, replace=False)),
        "partly_absent": genes[30:50] + [f"ABSENT{i}" for i in range(10)],
    }

    result = enr.perform_ora(
        adata, gene_sets, gene_list=query, min_size=5, max_size=500
    )

    assert result.n_gene_sets == len(gene_sets)
    background = set(genes)
    query_set = set(query)
    for name, members in gene_sets.items():
        gs = set(members) & background
        a = len(query_set & gs)
        b = len(query_set - gs)
        c = len(gs - query_set)
        d = len(background - query_set - gs)
        _, expected = stats.fisher_exact([[a, b], [c, d]], alternative="greater")
        stored = adata.uns["ora_results"].set_index("pathway").loc[name, "pvalue"]
        assert stored == expected


# ---------------------------------------------------------------------------
# LIANA pair labels: same strings as the per-row f-string they replace
# ---------------------------------------------------------------------------


def test_liana_pair_labels_match_row_formatting():
    liana_res = pd.DataFrame(
        {
            "ligand_complex": pd.Categorical(["CXCL12", "HLA-A", "CXCL12"]),
            "receptor_complex": ["CXCR4", "KIR2DL1", "ACKR3_CXCR4"],
            "magnitude_rank": [0.3, 0.1, 0.2],
        },
        index=[5, 5, 2],
    )
    expected = [
        f"{row['ligand_complex']}^{row['receptor_complex']}"
        for _, row in liana_res.iterrows()
    ]
    assert ccc._liana_pair_labels(liana_res) == expected


# ---------------------------------------------------------------------------
# CellPhoneDB counts file: byte-identical to the per-gene csv writer
# ---------------------------------------------------------------------------


def _legacy_cellphonedb_counts(path, X, var_names, cell_codes) -> None:
    """The writer this replaced, kept as the reference."""
    with open(path, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow([""] + cell_codes)
        X_csc = X.tocsc() if sp.issparse(X) else X
        for i, gene_name in enumerate(var_names):
            gene_expression = to_dense(X_csc[:, i]).flatten()
            writer.writerow([gene_name] + list(gene_expression))


@pytest.mark.parametrize("dtype", [np.float32, np.float64])
@pytest.mark.parametrize("layout", ["csr", "csc", "dense"])
def test_cellphonedb_counts_file_is_byte_identical(tmp_path, dtype, layout):
    rng = np.random.default_rng(7)
    dense = rng.poisson(0.4, size=(37, 23)).astype(dtype)
    dense = np.log1p(dense * rng.uniform(1, 50, size=(37, 1)).astype(dtype))
    dense[0, 0] = -0.0
    if layout == "dense":
        X = dense
    else:
        X = sp.csr_matrix(dense) if layout == "csr" else sp.csc_matrix(dense)
        # An explicitly stored zero must still be written as zero.
        X = X.tolil()
        X[1, 2] = 0.0
        X = X.tocsr() if layout == "csr" else X.tocsc()
    # Names the csv module has to quote go through it unchanged.
    var_names = pd.Index([f"GENE{i}" for i in range(20)] + ['QUOTE"D', "TAB\tBED", ""])
    cells = [f"cell{i}" for i in range(37)]

    ccc._write_cellphonedb_counts(str(tmp_path / "new.txt"), X, var_names, cells)
    _legacy_cellphonedb_counts(str(tmp_path / "old.txt"), X, var_names, cells)

    assert (tmp_path / "new.txt").read_bytes() == (tmp_path / "old.txt").read_bytes()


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
