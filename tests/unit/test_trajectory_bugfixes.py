"""Regression tests for trajectory auto-root selection."""

from __future__ import annotations

import numpy as np
import pandas as pd

from chatspatial.tools.trajectory import (
    TRAJECTORY_ROOT_KEY,
    compute_dpt_trajectory,
    infer_pseudotime_palantir,
)


class TestPalantirAutoRoot:
    """Issue 5a: Palantir auto root should use abs() for sign invariance."""

    def test_auto_root_uses_abs_of_first_dc(self, minimal_spatial_adata):
        """Auto-selected root cell should be based on abs(DC1),
        making it invariant to eigenvector sign flips."""
        adata = minimal_spatial_adata.copy()

        # Pre-compute PCA so Palantir doesn't fail
        import scanpy as sc

        sc.pp.normalize_total(adata)
        sc.pp.log1p(adata)
        sc.pp.pca(adata)

        # Mock palantir to capture which start_cell is passed
        captured = {}

        class FakeDmRes(dict):
            pass

        def fake_run_diffusion_maps(pca_df, n_components=10):
            # Create fake eigenvectors where the largest absolute value
            # is negative (cell_2 has -0.9, cell_0 has +0.5)
            n = len(pca_df)
            evecs = np.zeros((n, n_components))
            # Make cell at index 2 have the largest absolute value
            # but with negative sign
            evecs[2, 0] = -0.9
            evecs[0, 0] = 0.5
            evecs[1, 0] = 0.3
            res = FakeDmRes()
            res["EigenVectors"] = evecs
            return res

        class FakePalantirResult:
            def __init__(self, n):
                self.pseudotime = pd.Series(np.linspace(0, 1, n), index=adata.obs_names)
                self.branch_probs = pd.DataFrame(np.ones((n, 1)), index=adata.obs_names)

        def fake_run_palantir(ms_data, start_cell, num_waypoints=500):
            captured["start_cell"] = start_cell
            return FakePalantirResult(len(ms_data))

        import types

        fake_palantir = types.ModuleType("palantir")
        fake_palantir.utils = types.SimpleNamespace(
            run_diffusion_maps=fake_run_diffusion_maps,
            determine_multiscale_space=lambda result: pd.DataFrame(
                result["EigenVectors"], index=adata.obs_names
            ),
        )
        fake_palantir.core = types.SimpleNamespace(run_palantir=fake_run_palantir)
        infer_pseudotime_palantir(
            adata,
            root_cells=None,
            palantir_module=fake_palantir,
        )

        # With abs(), cell_2 should be selected (|-0.9| > |0.5|)
        assert (
            captured["start_cell"] == "cell_2"
        ), f"Expected cell_2 (largest abs DC1), got {captured['start_cell']}"
        # The root the caller warns about must be recorded, not just logged.
        assert adata.uns[TRAJECTORY_ROOT_KEY] == "cell_2"

    def test_explicit_root_skips_auto_selection(self, minimal_spatial_adata):
        """When root_cells is provided, auto-selection is skipped."""
        adata = minimal_spatial_adata.copy()

        import scanpy as sc

        sc.pp.normalize_total(adata)
        sc.pp.log1p(adata)
        sc.pp.pca(adata)

        captured = {}

        class FakeDmRes(dict):
            pass

        def fake_run_diffusion_maps(pca_df, n_components=10):
            n = len(pca_df)
            evecs = np.zeros((n, n_components))
            evecs[0, 0] = 1.0
            res = FakeDmRes()
            res["EigenVectors"] = evecs
            return res

        class FakePalantirResult:
            def __init__(self, n):
                self.pseudotime = pd.Series(np.linspace(0, 1, n), index=adata.obs_names)
                self.branch_probs = pd.DataFrame(np.ones((n, 1)), index=adata.obs_names)

        def fake_run_palantir(ms_data, start_cell, num_waypoints=500):
            captured["start_cell"] = start_cell
            return FakePalantirResult(len(ms_data))

        import types

        fake_palantir = types.ModuleType("palantir")
        fake_palantir.utils = types.SimpleNamespace(
            run_diffusion_maps=fake_run_diffusion_maps,
            determine_multiscale_space=lambda result: pd.DataFrame(
                result["EigenVectors"], index=adata.obs_names
            ),
        )
        fake_palantir.core = types.SimpleNamespace(run_palantir=fake_run_palantir)
        infer_pseudotime_palantir(
            adata,
            root_cells=["cell_5"],
            palantir_module=fake_palantir,
        )
        assert captured["start_cell"] == "cell_5"


class TestDPTAutoRoot:
    """Issue 5b: DPT auto root should use diffusion map, not index 0."""

    def test_auto_root_uses_diffmap(self, minimal_spatial_adata):
        """DPT auto-root should pick cell with max abs(DC1)
        from X_diffmap, not just index 0."""
        adata = minimal_spatial_adata.copy()

        import scanpy as sc

        sc.pp.normalize_total(adata)
        sc.pp.log1p(adata)
        sc.pp.pca(adata)
        sc.pp.neighbors(adata)
        sc.tl.diffmap(adata)

        # Manually set diffmap so cell at index 3 has largest abs value
        n_comps = adata.obsm["X_diffmap"].shape[1]
        adata.obsm["X_diffmap"] = np.zeros((adata.n_obs, n_comps), dtype=np.float64)
        adata.obsm["X_diffmap"][3, 1] = -2.5  # largest absolute DC1 (column 1)
        adata.obsm["X_diffmap"][0, 1] = 1.0  # smaller absolute
        adata.obsm["X_diffmap"][5, 0] = 9.0  # steady state (column 0) is ignored

        compute_dpt_trajectory(adata, root_cells=None)

        assert (
            adata.uns["iroot"] == 3
        ), f"Expected iroot=3 (largest abs DC1), got {adata.uns['iroot']}"
        assert adata.uns[TRAJECTORY_ROOT_KEY] == adata.obs_names[3]

    def test_auto_root_fallback_without_diffmap(
        self, minimal_spatial_adata, monkeypatch
    ):
        """If X_diffmap is somehow missing, fall back to index 0."""
        adata = minimal_spatial_adata.copy()

        import scanpy as sc

        sc.pp.normalize_total(adata)
        sc.pp.log1p(adata)
        sc.pp.pca(adata)
        sc.pp.neighbors(adata)
        sc.tl.diffmap(adata)

        # Remove diffmap to test fallback (but it will be recomputed
        # by ensure_diffmap; so we monkeypatch ensure_diffmap to not
        # recompute, simulating the edge case)
        from chatspatial.tools import trajectory as traj_mod

        monkeypatch.setattr(traj_mod, "ensure_diffmap", lambda adata: None)
        if "X_diffmap" in adata.obsm:
            del adata.obsm["X_diffmap"]

        compute_dpt_trajectory(adata, root_cells=None)

        assert adata.uns["iroot"] == 0
        assert adata.uns[TRAJECTORY_ROOT_KEY] == adata.obs_names[0]


def test_spatial_similarity_kernel_matches_the_dense_formula():
    from scipy.sparse import csr_matrix
    from scipy.spatial.distance import pdist, squareform

    from chatspatial.tools.trajectory import _spatial_similarity_kernel

    coords = np.random.default_rng(0).random((60, 2)) * 500
    distances = squareform(pdist(coords))
    expected = csr_matrix(np.exp(-distances / distances.mean()))

    kernel = _spatial_similarity_kernel(coords)

    assert kernel.shape == expected.shape
    np.testing.assert_array_equal(kernel.indptr, expected.indptr)
    np.testing.assert_array_equal(kernel.indices, expected.indices)
    np.testing.assert_array_equal(kernel.data, expected.data)
    assert kernel.has_canonical_format


def test_spatial_similarity_kernel_rejects_degenerate_coordinates():
    from chatspatial.tools.trajectory import _spatial_similarity_kernel

    assert _spatial_similarity_kernel(np.ones((5, 2))) is None


def test_dpt_auto_root_sits_at_an_end_of_the_trajectory():
    import anndata as ad
    import scanpy as sc
    from scipy.stats import spearmanr

    from chatspatial.tools.trajectory import compute_dpt_trajectory

    # A linear trajectory, denser in the middle: the steady-state component
    # (X_diffmap[:, 0]) peaks mid-way, DC1 at an end.
    rng = np.random.default_rng(4)
    n = 600
    t = np.concatenate([rng.random(n // 2), 0.5 + 0.12 * rng.standard_normal(n // 2)])
    t = t.clip(0, 1)
    centers = np.linspace(0, 1, 10)
    X = 1 / (1 + np.exp(-(t[:, None] - centers[None, :]) * 12))
    X = X + 0.03 * rng.standard_normal((n, 10))
    adata = ad.AnnData(X=X.astype(np.float32))
    sc.pp.pca(adata, n_comps=5)
    sc.pp.neighbors(adata, n_neighbors=15)

    compute_dpt_trajectory(adata)

    root_time = t[adata.uns["iroot"]]
    assert min(root_time, 1 - root_time) < 0.05
    rho = spearmanr(adata.obs["dpt_pseudotime"], t)[0]
    assert abs(rho) > 0.95
