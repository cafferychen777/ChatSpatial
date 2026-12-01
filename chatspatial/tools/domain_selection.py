"""Label-free selection of spatial-domain nuisance parameters by count splitting.

``identify_spatial_domains(parameter_selection="count_split")`` holds the
domain granularity of the call fixed (``n_domains`` for SpaGCN, STAGATE and
GraphST, the resolution for Leiden, Louvain and BANKSY) and chooses the
remaining, nuisance parameters from a small fixed grid without annotations:

1. The integer counts are split into a training share (70%) and an independent
   test share (30%) of every count. The split is negative-binomial count
   splitting (Neufeld et al., arXiv:2307.12985): each count is divided by a
   beta-binomial draw whose concentration is the gene's NB size, so that the
   two shares are independent NB counts when the data are NB. The size is
   estimated once from the counts with a local spatial mean, which absorbs
   tissue structure without clustering.
2. The preprocessing recorded for the dataset is re-run on the training share.
3. Every candidate configuration is fitted on the training share.
4. Each partition is scored on the test share by the Poisson deviance of the
   held-out counts, with per-domain expression profiles estimated on the
   training share and scaled to the test depth. Lower is better.
5. Candidates whose domain count differs from the call's own configuration by
   more than one are not eligible, so the selection cannot change the
   granularity. The chosen configuration is then fitted on the full data.

Nothing here reads annotations. The rule (split share, NB splitting, Poisson
deviance on the training share's highly variable genes, fixed granularity) was
fixed by leave-one-donor-out evaluation on the 12 DLPFC sections, where it was
chosen for each held-out donor.
"""

from __future__ import annotations

import logging
import time
from contextvars import ContextVar
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Any, Awaitable, Callable, cast

import numpy as np
import pandas as pd
import scipy.sparse as sp

from ..utils.adata_utils import get_raw_data_source, get_spatial_key
from ..utils.exceptions import DataError, ParameterError, ProcessingError

if TYPE_CHECKING:
    from ..models.data import SpatialDomainParameters
    from ..spatial_mcp_adapter import ToolContext

logger = logging.getLogger(__name__)

# Training results shared by the candidates of one selection (GraphST trains
# once; its candidates differ only in clustering and refinement). Unset outside
# a selection, so ordinary calls never reuse anything.
TRAINING_MEMO: ContextVar[dict | None] = ContextVar(
    "domain_selection_memo", default=None
)

TRAIN_SHARE = 0.7
# Pseudo-counts per domain, spread by the global training profile, so a gene
# with no training counts in a domain does not give an infinite deviance.
PROFILE_PSEUDOCOUNT = 10.0
# Candidates may differ from the call's own domain count by at most this.
DOMAIN_COUNT_TOLERANCE = 1
# Local spatial mean for the NB size estimate: k nearest spots, then the
# per-gene overdispersion is regularized by its median within bins of mean.
_SIZE_NEIGHBORS = 6
_SIZE_BINS = 20
_HVG_FALLBACK = 2000

# Nuisance grids. The granularity parameter of each method is never varied.
# The values are those of the parameter-robustness grid derived from the
# schema (Experiment A), restricted to the call's granularity; BANKSY's grid
# is a reduced factorial of that grid to keep the cost practical.
_GRIDS: dict[str, list[dict[str, Any]]] = {
    "leiden": [
        {"cluster_n_neighbors": k, "cluster_spatial_weight": w}
        for k in (None, 8, 30)
        for w in (None, 0.1, 0.5, 0.7, 0.9)
    ],
    "spagcn": [{"spagcn_p": p} for p in (0.1, 0.3, 0.5, 0.7, 0.9)],
    "stagate": [
        {"stagate_rad_cutoff": f} for f in (None, 0.25, 0.5, 2.0, 4.0)
    ],  # factors of the call's radius (None = the call's radius itself)
    "graphst": [
        {
            "graphst_clustering_method": m,
            "graphst_refinement": refine,
            "graphst_radius": radius,
        }
        for m in ("mclust", "leiden", "louvain")
        for refine, radius in ((False, 50), (True, 25), (True, 50), (True, 100))
    ],
    "banksy": [
        {"banksy_lambda": lam, "banksy_num_neighbours": k, "banksy_max_m": m}
        for lam in (0.2, 0.5, 0.9)
        for k in (8, 15, 30)
        for m in (0, 1)
    ],
}
_GRIDS["louvain"] = _GRIDS["leiden"]


# --------------------------------------------------------------------------- splitting
def estimate_nb_size(counts: Any, coords: np.ndarray) -> np.ndarray:
    """Per-gene negative-binomial size from moments around a local spatial mean.

    mu_ig = n_i * mean_j(x_jg / n_j) over the nearest spots j != i;
    phi_g = sum((x - mu)^2 - mu) / sum(mu^2), clipped to [1e-3, 20] and replaced
    by its median within quantile bins of log mean expression.
    """
    from sklearn.neighbors import NearestNeighbors

    X = sp.csr_matrix(counts, dtype=np.float64)
    n_obs = X.shape[0]
    depth = np.asarray(X.sum(axis=1)).ravel()
    depth[depth == 0] = 1.0
    k = min(_SIZE_NEIGHBORS, n_obs - 1)
    _, idx = NearestNeighbors(n_neighbors=k + 1).fit(coords).kneighbors(coords)
    rows = np.repeat(np.arange(n_obs), k)
    W = sp.csr_matrix(
        (np.full(rows.size, 1.0 / k), (rows, idx[:, 1:].ravel())), shape=(n_obs, n_obs)
    )
    mu = sp.csr_matrix(sp.diags(depth) @ (W @ (sp.diags(1.0 / depth) @ X)))
    sx2 = np.asarray(X.multiply(X).sum(axis=0)).ravel()
    sxmu = np.asarray(X.multiply(mu).sum(axis=0)).ravel()
    smu2 = np.asarray(mu.multiply(mu).sum(axis=0)).ravel()
    smu = np.asarray(mu.sum(axis=0)).ravel()
    gmean = np.asarray(X.mean(axis=0)).ravel()
    with np.errstate(divide="ignore", invalid="ignore"):
        phi = (sx2 - 2 * sxmu + smu2 - smu) / smu2
    phi[~(smu2 > 0)] = np.nan
    phi = np.clip(phi, 1e-3, 20.0)
    ok = np.isfinite(phi) & (gmean > 0)
    size = np.full(X.shape[1], 1e3)  # genes without counts: effectively Poisson
    if ok.any():
        log_mean = np.log(gmean[ok])
        edges = np.quantile(log_mean, np.linspace(0, 1, _SIZE_BINS + 1))
        bins = np.clip(
            np.searchsorted(edges, log_mean, side="right") - 1, 0, _SIZE_BINS - 1
        )
        smoothed = phi[ok].copy()
        for b in range(_SIZE_BINS):
            in_bin = bins == b
            if in_bin.any():
                smoothed[in_bin] = np.median(phi[ok][in_bin])
        size[ok] = 1.0 / smoothed
    return size


def nb_count_split(
    counts: Any, size: np.ndarray, train_share: float, rng: np.random.Generator
) -> tuple[sp.csr_matrix, sp.csr_matrix]:
    """Split integer counts into training and test shares that sum to ``counts``.

    Each count x of gene g is divided by Binomial(x, p) with
    p ~ Beta(train_share * size_g, (1 - train_share) * size_g).
    """
    X = sp.csr_matrix(counts)
    X.sum_duplicates()
    x = np.rint(X.data).astype(np.int64)
    r = np.asarray(size, dtype=float)[X.indices]
    p = rng.beta(train_share * r, (1.0 - train_share) * r)
    train = rng.binomial(x, p)
    test = x - train
    out = []
    for part in (train, test):
        M = sp.csr_matrix(
            (part.astype(np.float64), X.indices.copy(), X.indptr.copy()), shape=X.shape
        )
        M.eliminate_zeros()
        out.append(M)
    return out[0], out[1]


# --------------------------------------------------------------------------- scoring
class HeldOutDeviance:
    """Poisson deviance of held-out counts under a partition (per entry; lower is better).

    mu_ig = s_i * ratio * p_{k(i) g}, with s_i the training count of spot i over
    the scored genes, ratio = test share / training share, and p_k the training
    profile of domain k shrunk toward the global training profile.
    """

    def __init__(self, train: Any, test: Any, genes: np.ndarray, ratio: float):
        self.train = sp.csr_matrix(train[:, genes], dtype=np.float64)
        self.test = sp.csr_matrix(test[:, genes], dtype=np.float64)
        self.ratio = ratio
        self.depth = np.asarray(self.train.sum(axis=1)).ravel()
        self.global_profile = np.asarray(self.train.sum(axis=0)).ravel() / max(
            self.depth.sum(), 1.0
        )
        data = self.test.data
        self.xlogx = float((data * np.log(data)).sum())
        self.total = float(data.sum())
        self.test_coo = self.test.tocoo()
        self.n_entries = self.train.shape[0] * self.train.shape[1]

    def __call__(self, labels: Any) -> float:
        _, codes = np.unique(np.asarray(labels).astype(str), return_inverse=True)
        n_domains = int(codes.max()) + 1
        Z = sp.csr_matrix(
            (np.ones(codes.size), (codes, np.arange(codes.size))),
            shape=(n_domains, codes.size),
        )
        sums = np.asarray((Z @ self.train).todense())
        profiles = (sums + PROFILE_PSEUDOCOUNT * self.global_profile[None, :]) / (
            sums.sum(axis=1, keepdims=True) + PROFILE_PSEUDOCOUNT
        )
        expected_depth = self.depth * self.ratio
        coo = self.test_coo
        mu_nz = expected_depth[coo.row] * profiles[codes[coo.row], coo.col]
        sum_mu = float((expected_depth * profiles[codes].sum(axis=1)).sum())
        deviance = 2.0 * (
            self.xlogx - float((coo.data * np.log(mu_nz)).sum()) - self.total + sum_mu
        )
        return deviance / self.n_entries


# --------------------------------------------------------------------------- candidates
def candidate_overrides(
    params: "SpatialDomainParameters", coords: np.ndarray
) -> list[dict]:
    """Parameter overrides of every candidate; the call's own configuration first."""
    method = params.method
    if method not in _GRIDS:
        raise ParameterError(
            f"parameter_selection='count_split' is not available for method='{method}'. "
            f"Supported: {', '.join(sorted(_GRIDS))}."
        )
    grid = _GRIDS[method]
    if method == "stagate":
        from .spatial_domains import _stagate_auto_radius

        base = (
            params.stagate_rad_cutoff
            if params.stagate_rad_cutoff is not None
            else _stagate_auto_radius(np.asarray(coords))
        )
        grid = [
            {
                "stagate_rad_cutoff": (
                    params.stagate_rad_cutoff if f is None else round(f * base, 6)
                )
            }
            for f in (row["stagate_rad_cutoff"] for row in _GRIDS["stagate"])
        ]
    out: list[dict] = [{}]
    seen = {_resolved_key(params, {})}
    for overrides in grid:
        key = _resolved_key(params, overrides)
        if key not in seen:
            seen.add(key)
            out.append(overrides)
    return out


def _resolved_key(params: "SpatialDomainParameters", overrides: dict) -> str:
    """Identity of a candidate after Optional defaults are resolved."""
    effective = {**params.model_dump(), **overrides}
    if effective.get("cluster_spatial_weight") is None:
        effective["cluster_spatial_weight"] = 0.3
    if effective.get("cluster_n_neighbors") is None:
        effective["cluster_n_neighbors"] = 15
    if not effective.get("graphst_refinement"):
        effective["graphst_radius"] = None
    return repr(sorted(effective.items()))


# --------------------------------------------------------------------------- train fold
class _QuietContext:
    """Context for the candidate fits: private data store, collected warnings."""

    def __init__(self, ctx: "ToolContext"):
        self._ctx = ctx
        self._data: dict[str, Any] = {}
        self.warnings: list[str] = []

    def __getattr__(self, name: str) -> Any:
        return getattr(self._ctx, name)

    async def get_adata(self, data_id: str) -> Any:
        return self._data[data_id]

    async def set_adata(self, data_id: str, adata: Any) -> None:
        self._data[data_id] = adata

    async def warning(self, msg: str) -> None:
        self.warnings.append(str(msg)[:300])

    async def info(self, msg: str) -> None:
        return None

    async def error(self, msg: str) -> None:
        return None

    def debug(self, msg: str) -> None:
        return None

    def log_config(self, title: str, config: dict) -> None:
        return None


@dataclass
class _Counts:
    matrix: sp.csr_matrix
    var_names: pd.Index
    source: str
    has_raw: bool
    has_counts_layer: bool


def _integer_counts(adata: Any) -> _Counts:
    try:
        source = get_raw_data_source(
            adata,
            prefer_complete_genes=True,
            require_integer_counts=True,
            copy_raw=False,
        )
    except DataError as exc:
        raise DataError(
            "parameter_selection='count_split' splits the integer counts of every "
            "spot, and no integer counts were found in adata.raw, "
            "layers['counts'] or X. Load the unnormalized counts (preprocess_data "
            "keeps them in adata.raw and layers['counts']), or run without "
            "parameter_selection."
        ) from exc
    return _Counts(
        matrix=sp.csr_matrix(source.X),
        var_names=pd.Index(source.var_names.astype(str)),
        source=source.source,
        has_raw=adata.raw is not None,
        has_counts_layer="counts" in adata.layers,
    )


def _train_fold_shell(adata: Any, counts: _Counts, train: sp.csr_matrix) -> Any:
    """Training-share AnnData over the count genes, with the spatial context only."""
    import anndata as ad

    spatial_key = get_spatial_key(adata)
    uns = {k: adata.uns[k] for k in ("spatial",) if k in adata.uns}
    shell = ad.AnnData(
        X=train.copy(),
        obs=adata.obs.copy(),
        var=pd.DataFrame(index=counts.var_names.copy()),
        obsm={spatial_key: np.asarray(adata.obsm[spatial_key]).copy()},
        uns=uns,
    )
    if spatial_key != "spatial":
        shell.obsm["spatial"] = shell.obsm[spatial_key]
    return shell


async def _preprocess_train_fold(
    adata: Any, counts: _Counts, train: sp.csr_matrix, ctx: "ToolContext"
) -> tuple[Any, str]:
    """Re-run the dataset's preprocessing on the training share.

    preprocess_data records its parameters in uns['preprocessing']['parameters'];
    they are replayed with every spot and gene filter switched off, so the
    training share keeps the spots and genes of the dataset. Without a record,
    the log-normalization recipe is matched to the data (target sum, number of
    highly variable genes). Embeddings and the neighbour graph are rebuilt with
    the dimensions stored on the dataset.
    """
    import scanpy as sc

    shell = _train_fold_shell(adata, counts, train)
    record = (adata.uns.get("preprocessing") or {}).get("parameters")
    if isinstance(record, str):
        import json

        record = json.loads(record)
    if record:
        from ..models.data import PreprocessingParameters
        from .preprocessing import preprocess_data

        replay = dict(record)
        replay.update(
            filter_genes_min_cells=None,
            filter_cells_min_genes=None,
            subsample_spots=None,
            subsample_genes=None,
            use_scrublet=False,
            filter_mito_pct=None,
            remove_mito_genes=False,
            remove_ribo_genes=False,
        )
        quiet = _QuietContext(ctx)
        await quiet.set_adata("train", shell)
        await preprocess_data(
            "train", cast("ToolContext", quiet), PreprocessingParameters(**replay)
        )
        fold = await quiet.get_adata("train")
        recipe = f"preprocess_data replay (normalization={replay.get('normalization')})"
    else:
        fold = shell
        fold.layers["counts"] = fold.X.copy()
        target = _log_target_sum(adata)
        sc.pp.normalize_total(fold, target_sum=target)
        sc.pp.log1p(fold)
        recipe = f"normalize_total(target_sum={target:g}) + log1p"
    # Same genes and order as the dataset.
    genes = adata.var_names[adata.var_names.isin(fold.var_names)]
    fold = fold[:, genes].copy()
    if counts.has_raw and fold.raw is None:
        import anndata as ad

        fold.raw = ad.AnnData(
            X=train.copy(), var=pd.DataFrame(index=counts.var_names.copy())
        )
    if counts.has_counts_layer or "counts" not in fold.layers:
        col = counts.var_names.get_indexer(fold.var_names)
        fold.layers["counts"] = train[:, col].copy()

    if "highly_variable" in adata.var.columns and not record:
        # Without a record, the dataset's number of highly variable genes is
        # re-selected on the training share (seurat_v3 on its counts).
        n_top = int(adata.var["highly_variable"].sum())
        if n_top < fold.n_vars:
            _highly_variable(fold, n_top)
        else:
            fold.var["highly_variable"] = True
    elif "highly_variable" not in adata.var.columns and "highly_variable" in fold.var:
        del fold.var["highly_variable"]
    if "X_pca" in adata.obsm:
        n_comps = min(adata.obsm["X_pca"].shape[1], fold.n_obs - 1, fold.n_vars - 1)
        use_hvg = "highly_variable" in fold.var.columns
        sc.pp.pca(
            fold, n_comps=n_comps, mask_var="highly_variable" if use_hvg else None
        )
    if "neighbors" in adata.uns and "X_pca" in fold.obsm:
        nb = adata.uns["neighbors"].get("params", {})
        sc.pp.neighbors(
            fold,
            n_neighbors=int(nb.get("n_neighbors", 15)),
            n_pcs=nb.get("n_pcs"),
            use_rep=(
                nb.get("use_rep", "X_pca")
                if nb.get("use_rep") in fold.obsm
                else "X_pca"
            ),
        )
    return fold, recipe


def _log_target_sum(adata: Any) -> float:
    """Library size of the stored log-normalization, read back from adata.X."""
    X = adata.X
    if "log1p" in adata.uns:
        sample = X[: min(adata.n_obs, 500)]
        sample = sample.toarray() if sp.issparse(sample) else np.asarray(sample)
        totals = np.expm1(sample).sum(axis=1)
        totals = totals[totals > 0]
        if totals.size:
            return float(np.round(np.median(totals)))
    return 1e4


def _highly_variable(fold: Any, n_top: int) -> None:
    import scanpy as sc

    try:
        sc.pp.highly_variable_genes(
            fold, n_top_genes=n_top, flavor="seurat_v3", layer="counts"
        )
    except Exception:  # scikit-misc missing or degenerate genes
        sc.pp.highly_variable_genes(fold, n_top_genes=n_top)


# --------------------------------------------------------------------------- selection
@dataclass
class SelectionOutcome:
    params: "SpatialDomainParameters"
    summary: dict[str, Any]
    table: pd.DataFrame = field(repr=False)

    def to_json(self) -> str:
        """Summary plus the full candidate table, as one JSON string."""
        import json

        table = self.table.astype(object).where(self.table.notna(), None)
        return json.dumps(
            {**self.summary, "candidates": table.to_dict(orient="records")},
            default=str,
        )

    def brief(self) -> dict[str, Any]:
        """What the caller needs to read the outcome (returned to the agent)."""
        ok = self.table[self.table.status == "ok"]
        return {
            "rule": "count_split",
            "chosen_overrides": {
                k: v for k, v in self.summary["chosen_overrides"].items()
            },
            "kept_call_configuration": self.summary["kept_call_configuration"],
            "n_candidates": self.summary["n_candidates"],
            "n_eligible": self.summary["n_eligible"],
            "heldout_deviance_chosen": float(ok.loc[ok.chosen, "deviance"].iloc[0]),
            "heldout_deviance_call": float(
                ok.loc[ok.candidate == 0, "deviance"].iloc[0]
            ),
            "runtime_s": self.summary["runtime_s"],
        }


RunBackend = Callable[[Any, "SpatialDomainParameters", Any], Awaitable[Any]]


async def _fit_candidates(
    fold: Any,
    base: "SpatialDomainParameters",
    candidates: list[dict[str, Any]],
    quiet: _QuietContext,
    run_backend: RunBackend,
    refine: Callable[..., Any],
    params: "SpatialDomainParameters",
    score: HeldOutDeviance,
) -> list[dict[str, Any]]:
    rows = []
    for i, overrides in enumerate(candidates):
        cand = base.model_copy(update=overrides)
        row: dict[str, Any] = {
            "candidate": i,
            **{k: overrides.get(k) for k in overrides},
        }
        t1 = time.time()
        try:
            labels = np.asarray(await run_backend(fold, cand, quiet)).astype(str)
            if params.refine_domains:
                labels = refine(labels, fold, params.refinement_threshold)
            row.update(
                n_domains_found=len(set(labels)), deviance=score(labels), status="ok"
            )
        except Exception as exc:  # recorded; the candidate is not eligible
            row.update(
                n_domains_found=None, deviance=np.nan, status=f"failed: {exc}"[:200]
            )
        row["runtime_s"] = round(time.time() - t1, 2)
        rows.append(row)
    return rows


async def select_parameters_count_split(
    adata: Any,
    params: "SpatialDomainParameters",
    ctx: "ToolContext",
    run_backend: RunBackend,
    refine: Callable[[np.ndarray, Any, float], np.ndarray],
    folds: tuple[sp.csr_matrix, sp.csr_matrix] | None = None,
) -> SelectionOutcome:
    """Choose the nuisance parameters of ``params`` by count splitting.

    Args:
        run_backend: fits one configuration on an AnnData and returns its labels.
        refine: the package's label refinement (labels, adata, threshold).
        folds: precomputed (training, test) counts over the count genes; used by
            validation code to reproduce a given split.
    """
    t0 = time.time()
    spatial_key = get_spatial_key(adata)
    coords = np.asarray(adata.obsm[spatial_key], dtype=float)
    counts = _integer_counts(adata)
    if folds is None:
        size = estimate_nb_size(counts.matrix, coords)
        rng = np.random.default_rng(params.parameter_selection_seed)
        train, test = nb_count_split(counts.matrix, size, TRAIN_SHARE, rng)
    else:
        train, test = (sp.csr_matrix(f) for f in folds)
    fold, recipe = await _preprocess_train_fold(adata, counts, train, ctx)
    if "highly_variable" in fold.var.columns:
        scored = fold.var_names[fold.var["highly_variable"].values.astype(bool)]
    else:
        tmp = fold.copy()
        _highly_variable(tmp, min(_HVG_FALLBACK, tmp.n_vars))
        scored = tmp.var_names[tmp.var["highly_variable"].values.astype(bool)]
    score = HeldOutDeviance(
        train,
        test,
        counts.var_names.get_indexer(scored),
        (1 - TRAIN_SHARE) / TRAIN_SHARE,
    )

    base = params.model_copy(update={"parameter_selection": "none"})
    candidates = candidate_overrides(params, coords)
    quiet = _QuietContext(ctx)
    memo_token = TRAINING_MEMO.set({})
    try:
        rows = await _fit_candidates(
            fold, base, candidates, quiet, run_backend, refine, params, score
        )
    finally:
        TRAINING_MEMO.reset(memo_token)
    table = pd.DataFrame(rows)
    ok = table.status == "ok"
    if not ok.iloc[0]:
        raise ProcessingError(
            "parameter_selection='count_split': the call's own configuration failed "
            f"on the training share ({table.status.iloc[0]}), so no comparison was made."
        )
    k_call = int(table.n_domains_found.iloc[0])
    table["eligible"] = ok & (
        (table.n_domains_found - k_call).abs() <= DOMAIN_COUNT_TOLERANCE
    )
    eligible = table[table.eligible]
    best = int(eligible.sort_values(["deviance", "candidate"]).candidate.iloc[0])
    table["chosen"] = table.candidate == best
    chosen_overrides = candidates[best]
    chosen = params.model_copy(
        update={**chosen_overrides, "parameter_selection": "none"}
    )
    summary = {
        "rule": (
            f"negative-binomial count split ({TRAIN_SHARE:.0%} training share, seed "
            f"{params.parameter_selection_seed}); held-out Poisson deviance on the "
            f"training share's {len(scored)} highly variable genes; domain count held "
            f"within ±{DOMAIN_COUNT_TOLERANCE} of the call's configuration"
        ),
        "counts_source": counts.source,
        "train_fold_preprocessing": recipe,
        "n_candidates": int(len(table)),
        "n_eligible": int(table.eligible.sum()),
        "call_domain_count_on_training_share": k_call,
        "chosen_candidate": best,
        "chosen_overrides": {k: v for k, v in chosen_overrides.items()},
        "kept_call_configuration": best == 0,
        "runtime_s": round(time.time() - t0, 1),
        "n_candidate_warnings": len(quiet.warnings),
    }
    logger.info("count-split selection: %s", summary)
    return SelectionOutcome(params=chosen, summary=summary, table=table)
