"""
Embedding computation tools for spatial transcriptomics data.

This module provides explicit control over dimensionality reduction and clustering
computations. While analysis tools compute these lazily using ensure_* functions,
users can use this tool to control computation parameters directly.
"""

from typing import Literal

from pydantic import Field

from ..models.analysis import EmbeddingResult
from ..models.base import StrictParameters
from ..spatial_mcp_adapter import ToolContext
from ..utils.adata_utils import (
    annotation_candidate,
    get_spatial_key,
    store_analysis_metadata,
)
from ..utils.compute import (
    LARGE_LEIDEN_N_OBS,
    ensure_diffmap,
    ensure_leiden,
    ensure_louvain,
    ensure_neighbors,
    ensure_pca,
    ensure_spatial_neighbors,
    ensure_umap,
    has_neighbors,
)
from ..utils.exceptions import DataNotFoundError
from ..utils.results_export import export_analysis_result


class EmbeddingParameters(StrictParameters):
    """Parameters for embedding computation."""

    # What to compute
    compute_pca: bool = Field(
        default=True,
        description="Compute PCA dimensionality reduction",
    )
    compute_neighbors: bool = Field(
        default=True,
        description="Compute k-NN neighbor graph (requires PCA)",
    )
    compute_umap: bool = Field(
        default=True,
        description=(
            "Compute UMAP embedding (requires neighbors). Visualization only: "
            "the clustering, PCA, neighbour and spatial graphs never read it. "
            "It runs single-threaded so a seed reproduces it, which takes tens "
            "of minutes above ~100k cells; set False to skip it."
        ),
    )
    compute_clustering: bool = Field(
        default=True,
        description="Compute Leiden clustering (requires neighbors)",
    )
    compute_diffmap: bool = Field(
        default=False,
        description="Compute diffusion map for trajectory analysis (requires neighbors)",
    )
    compute_spatial_neighbors: bool = Field(
        default=True,
        description="Compute spatial neighborhood graph for spatial analysis",
    )

    # PCA parameters
    n_pcs: int = Field(
        default=30,
        ge=2,
        le=100,
        description="Number of principal components",
    )
    use_highly_variable: bool = Field(
        default=True,
        description="Use only highly variable genes for PCA",
    )

    # Neighbor graph parameters
    n_neighbors: int = Field(
        default=15,
        ge=2,
        le=100,
        description="Number of neighbors for k-NN graph",
    )

    # UMAP parameters
    umap_min_dist: float = Field(
        default=0.5,
        ge=0.0,
        le=1.0,
        description="UMAP minimum distance parameter",
    )

    # Clustering parameters
    clustering_method: Literal["leiden", "louvain"] = Field(
        default="leiden",
        description="Clustering algorithm",
    )
    leiden_flavor: Literal["leidenalg", "igraph"] = Field(
        default="leidenalg",
        description=(
            "Leiden implementation (clustering_method='leiden' only). "
            "'leidenalg' is scanpy's default call (directed graph, iterated to "
            "convergence) and reproduces earlier results; above ~100k cells it "
            "can run for an hour or more. 'igraph' uses scanpy's recommended "
            "igraph settings (2 iterations, undirected graph), is much faster "
            "and recommended above ~100k cells, but gives a different "
            "partition than 'leidenalg'."
        ),
    )
    clustering_resolution: float = Field(
        default=1.0,
        ge=0.1,
        le=2.0,
        description="Clustering resolution (higher = more clusters)",
    )
    clustering_key: str = Field(
        default="leiden",
        description=(
            "Key to store clustering results in adata.obs. "
            "Unset: same as clustering_method ('leiden' or 'louvain')."
        ),
    )

    # Diffusion map parameters
    diffmap_n_comps: int = Field(
        default=15,
        ge=2,
        le=50,
        description="Number of diffusion components",
    )

    # Spatial neighbor parameters
    spatial_coord_type: Literal["grid", "generic"] = Field(
        default="generic",
        description="Coordinate type: 'grid' for Visium hexagonal, 'generic' for others",
    )
    spatial_n_neighs: int = Field(
        default=6,
        ge=1,
        le=30,
        description="Number of spatial neighbors (for generic coord_type)",
    )
    spatial_n_rings: int = Field(
        default=1,
        ge=1,
        le=3,
        description="Number of rings (for grid coord_type)",
    )

    # Force recomputation
    force: bool = Field(
        default=False,
        description="Force recomputation even if results already exist",
    )

    # Random seed
    random_state: int = Field(
        default=0,
        description="Random seed for reproducibility",
    )


_SPATIAL_OBSP_KEYS = ("spatial_connectivities", "spatial_distances")

# Measured on Xenium breast after default preprocessing (arseven, 8 CPUs):
# leidenalg Leiden had not finished after 2 h 40 min (job cancelled at 3 h,
# peak RSS 13.7 GiB); with leiden_flavor='igraph', PCA, neighbours and Leiden
# together took 141 s.
_LEIDENALG_LARGE_EXAMPLE = (
    " (more than 2.5 hours on 527,000 Xenium cells, where leiden_flavor="
    "'igraph' finished PCA, neighbours and Leiden in under 2.5 minutes)"
)


def _clear_requested_embeddings(
    adata,
    params: EmbeddingParameters,
    *,
    needs_neighbors: bool,
) -> None:
    """Remove only outputs selected for forced recomputation."""
    if (params.compute_pca or needs_neighbors) and "X_pca" in adata.obsm:
        del adata.obsm["X_pca"]
        adata.uns.pop("pca", None)
    if needs_neighbors:
        adata.uns.pop("neighbors", None)
        adata.obsp.pop("connectivities", None)
        adata.obsp.pop("distances", None)
    if params.compute_umap:
        adata.obsm.pop("X_umap", None)
    if params.compute_clustering and params.clustering_key in adata.obs:
        adata.obs.pop(params.clustering_key)
    if params.compute_diffmap:
        adata.obsm.pop("X_diffmap", None)
    if params.compute_spatial_neighbors:
        for key in _SPATIAL_OBSP_KEYS:
            adata.obsp.pop(key, None)
        adata.uns.pop("spatial_neighbors", None)


async def _set_aside_stale_clustering(
    adata, params: EmbeddingParameters, ctx: ToolContext
) -> None:
    """Move a clustering preprocess_data flagged as stale out of the way.

    preprocess_data keeps a ``leiden``/``louvain`` column it has no record of
    (it may be curated) but lists it in
    ``uns['preprocessing']['stale_clusterings']`` when it rewrote X. Reusing it
    as "already exists" would report labels of the old expression, so it is
    kept as ``<key>_before_preprocess`` and the key is recomputed.
    """
    preprocessing = adata.uns.get("preprocessing")
    if not isinstance(preprocessing, dict):
        return
    stale = [str(key) for key in preprocessing.get("stale_clusterings", [])]
    key = params.clustering_key
    if key not in stale or key not in adata.obs:
        return
    backup = f"{key}_before_preprocess"
    adata.obs[backup] = adata.obs[key].copy()
    del adata.obs[key]
    adata.uns["preprocessing"] = {
        **preprocessing,
        "stale_clusterings": [other for other in stale if other != key],
    }
    await ctx.warning(
        f"obs['{key}'] predates preprocess_data, which rewrote X, so it was "
        f"not reused: it is kept as obs['{backup}'] and obs['{key}'] is "
        "recomputed."
    )


async def _warn_large_dataset_steps(
    adata, params: EmbeddingParameters, ctx: ToolContext
) -> None:
    """Say ahead of time which steps will be slow on a very large dataset."""
    if adata.n_obs <= LARGE_LEIDEN_N_OBS:
        return
    if params.compute_umap and "X_umap" not in adata.obsm:
        await ctx.warning(
            f"UMAP on {adata.n_obs:,} cells runs single-threaded so the seed "
            "reproduces it and takes tens of minutes. It is for visualization "
            "only: no clustering, graph or spatial result reads it. Set "
            "compute_umap=False to skip it."
        )
    if (
        params.compute_clustering
        and params.clustering_method == "leiden"
        and params.leiden_flavor == "leidenalg"
        and params.clustering_key not in adata.obs
    ):
        await ctx.warning(
            f"Leiden with leiden_flavor='leidenalg' on {adata.n_obs:,} cells "
            f"may take hours{_LEIDENALG_LARGE_EXAMPLE}. "
            "leiden_flavor='igraph' is much faster, with a different partition."
        )


def _compute_clustering(
    adata,
    params: EmbeddingParameters,
    computed: list[str],
    skipped: list[str],
) -> tuple[int | None, bool]:
    """Compute the requested cluster labels.

    Returns:
        The number of clusters (None when no labels exist) and whether this
        call produced the labels rather than finding them already stored.
    """
    if params.clustering_method == "leiden":
        created = ensure_leiden(
            adata,
            resolution=params.clustering_resolution,
            key_added=params.clustering_key,
            random_state=params.random_state,
            flavor=params.leiden_flavor,
        )
    else:
        created = ensure_louvain(
            adata,
            resolution=params.clustering_resolution,
            key_added=params.clustering_key,
            random_state=params.random_state,
        )
    if params.clustering_key not in adata.obs:
        skipped.append(f"{params.clustering_key} (missing; clustering not computed)")
        return None, False

    n_clusters = int(adata.obs[params.clustering_key].nunique())
    if created:
        method_name = params.clustering_method.capitalize()
        computed.append(f"{method_name} clustering ({n_clusters} clusters)")
    else:
        skipped.append(f"{params.clustering_key} (already exists)")
    return n_clusters, bool(created)


async def _compute_spatial_neighbors(
    adata,
    params: EmbeddingParameters,
    ctx: ToolContext,
    computed: list[str],
    skipped: list[str],
    previous_obsp: dict,
    previous_metadata,
    had_metadata: bool,
) -> None:
    """Compute the optional spatial graph transactionally."""
    try:
        detected_key = get_spatial_key(adata) or "spatial"
        created = ensure_spatial_neighbors(
            adata,
            coord_type=params.spatial_coord_type,
            n_neighs=params.spatial_n_neighs,
            n_rings=params.spatial_n_rings,
            spatial_key=detected_key,
        )
    except (DataNotFoundError, ValueError) as exc:
        for key in _SPATIAL_OBSP_KEYS:
            adata.obsp.pop(key, None)
        adata.obsp.update(previous_obsp)
        if had_metadata:
            adata.uns["spatial_neighbors"] = previous_metadata
        else:
            adata.uns.pop("spatial_neighbors", None)
        await ctx.warning(f"Could not compute spatial neighbors: {exc}")
        skipped.append(f"spatial neighbors (error: {exc})")
        return

    target = computed if created else skipped
    target.append(
        "spatial neighbors" if created else "spatial neighbors (already exists)"
    )


def _store_embedding_metadata(
    adata,
    data_id: str,
    params: EmbeddingParameters,
    *,
    clustering_created: bool,
    computed: list[str],
    skipped: list[str],
    n_clusters: int | None,
    pca_variance_ratio: float | None,
) -> None:
    """Store and export clustering provenance for labels this call produced.

    Labels found already stored were made by an earlier call (or came with the
    data) under parameters this call does not know. Recording this call's
    resolution for them would describe a clustering that was never run, so
    their existing provenance is left as it is.
    """
    if not clustering_created or params.clustering_key not in adata.obs:
        return

    actual_n_pcs = params.n_pcs
    actual_n_neighbors = params.n_neighbors
    pca_params = adata.uns.get("pca", {}).get("params", {})
    if hasattr(pca_params, "get"):
        actual_n_pcs = pca_params.get("n_comps", actual_n_pcs)
    neighbor_params = adata.uns.get("neighbors", {}).get("params", {})
    if hasattr(neighbor_params, "get"):
        actual_n_neighbors = neighbor_params.get("n_neighbors", actual_n_neighbors)

    analysis_name = f"embeddings_{params.clustering_method}"
    store_analysis_metadata(
        adata,
        analysis_name=analysis_name,
        method=params.clustering_method,
        parameters={
            "n_pcs": actual_n_pcs,
            "n_neighbors": actual_n_neighbors,
            "clustering_resolution": params.clustering_resolution,
            "clustering_key": params.clustering_key,
            **(
                {"leiden_flavor": params.leiden_flavor}
                if params.clustering_method == "leiden"
                and params.leiden_flavor != "leidenalg"
                else {}
            ),
        },
        results_keys={"obs": [params.clustering_key]},
        statistics={
            "n_clusters": n_clusters,
            "pca_variance_ratio": pca_variance_ratio,
            "computed": computed,
            "skipped": skipped,
        },
    )
    export_analysis_result(adata, data_id, analysis_name)


async def compute_embeddings(
    data_id: str,
    ctx: ToolContext,
    params: EmbeddingParameters | None = None,
) -> EmbeddingResult:
    """Compute dimensionality reduction, clustering, and neighbor graphs.

    This tool provides explicit control over embedding computations.
    Analysis tools compute these lazily, but you can use this tool to:
    - Control computation parameters (n_pcs, n_neighbors, resolution)
    - Force recomputation with different parameters
    - Compute specific embeddings without running full preprocessing

    Args:
        data_id: Dataset ID
        ctx: Tool context
        params: Embedding computation parameters

    Returns:
        Summary of computed embeddings
    """
    if params is None:
        params = EmbeddingParameters()
    # The default key names the default algorithm. Louvain labels written to
    # obs['leiden'] mislabel the column, and an existing Leiden column made a
    # Louvain request report the old Leiden clusters as "already exists".
    if "clustering_key" not in params.model_fields_set:
        params = params.model_copy(update={"clustering_key": params.clustering_method})

    source_adata = await ctx.get_adata(data_id)
    # Embeddings, graphs and labels are added beside the expression, which
    # nothing here writes into, so the candidate shares the source matrices.
    adata = annotation_candidate(source_adata)
    computed = []
    skipped = []

    # Spatial-neighbor computation is intentionally optional. Preserve its
    # previous complete state so a backend that writes some keys before raising
    # cannot turn a non-fatal warning into committed graph corruption.
    previous_spatial_obsp = {
        key: adata.obsp[key] for key in _SPATIAL_OBSP_KEYS if key in adata.obsp
    }
    had_spatial_neighbors_metadata = "spatial_neighbors" in adata.uns
    previous_spatial_neighbors_metadata = adata.uns.get("spatial_neighbors")

    # UMAP, clustering, and diffusion maps all depend on the neighbor graph,
    # which in turn depends on PCA.
    needs_neighbors = any(
        (
            params.compute_neighbors,
            params.compute_umap,
            params.compute_clustering,
            params.compute_diffmap,
        )
    )

    if params.compute_clustering:
        await _set_aside_stale_clustering(adata, params, ctx)

    # Handle force recomputation by removing existing results
    if params.force:
        _clear_requested_embeddings(adata, params, needs_neighbors=needs_neighbors)

    # 1. PCA
    if params.compute_pca:
        if ensure_pca(
            adata,
            n_comps=params.n_pcs,
            use_highly_variable=params.use_highly_variable,
            random_state=params.random_state,
        ):
            computed.append("PCA")
        else:
            skipped.append("PCA (already exists)")

    # 2. Neighbors (required by UMAP, clustering, and diffusion maps)
    if needs_neighbors:
        had_pca = "X_pca" in adata.obsm
        if not had_pca and not has_neighbors(adata):
            # A PCA computed only as the graph's dependency still follows the
            # requested gene set; ensure_neighbors' own fallback would always
            # mask to the highly variable genes.
            ensure_pca(
                adata,
                n_comps=params.n_pcs,
                use_highly_variable=params.use_highly_variable,
                random_state=params.random_state,
            )
        neighbors_computed = ensure_neighbors(
            adata,
            n_neighbors=params.n_neighbors,
            n_pcs=params.n_pcs,
            random_state=params.random_state,
        )
        if not params.compute_pca and not had_pca and "X_pca" in adata.obsm:
            computed.append("PCA (dependency)")
        if neighbors_computed:
            computed.append(
                "neighbors" if params.compute_neighbors else "neighbors (dependency)"
            )
        elif params.compute_neighbors:
            skipped.append("neighbors (already exists)")

    await _warn_large_dataset_steps(adata, params, ctx)

    # 3. UMAP (requires neighbors)
    if params.compute_umap:
        if ensure_umap(
            adata,
            min_dist=params.umap_min_dist,
            random_state=params.random_state,
        ):
            computed.append("UMAP")
        else:
            skipped.append("UMAP (already exists)")

    # 4. Clustering (requires neighbors)
    n_clusters = None
    clustering_created = False
    if params.compute_clustering:
        n_clusters, clustering_created = _compute_clustering(
            adata, params, computed, skipped
        )

    # 5. Diffusion map (requires neighbors)
    if params.compute_diffmap:
        if ensure_diffmap(adata, n_comps=params.diffmap_n_comps):
            computed.append("diffusion map")
        else:
            skipped.append("diffusion map (already exists)")

    # 6. Spatial neighbors
    if params.compute_spatial_neighbors:
        await _compute_spatial_neighbors(
            adata,
            params,
            ctx,
            computed,
            skipped,
            previous_spatial_obsp,
            previous_spatial_neighbors_metadata,
            had_spatial_neighbors_metadata,
        )

    # Get PCA variance ratio if available
    pca_variance_ratio = None
    if "pca" in adata.uns and "variance_ratio" in adata.uns["pca"]:
        pca_variance_ratio = float(adata.uns["pca"]["variance_ratio"].sum())

    # Store metadata and export results (only if clustering was computed)
    # Note: Only clustering results are exported as CSV - PCA/UMAP coordinates
    # are too large for CSV export and are better accessed via adata directly
    _store_embedding_metadata(
        adata,
        data_id,
        params,
        clustering_created=clustering_created,
        computed=computed,
        skipped=skipped,
        n_clusters=n_clusters,
        pca_variance_ratio=pca_variance_ratio,
    )

    result = EmbeddingResult(
        data_id=data_id,
        computed=computed,
        skipped=skipped,
        n_clusters=n_clusters,
        pca_variance_ratio=pca_variance_ratio,
    )
    await ctx.set_adata(data_id, adata)
    return result
