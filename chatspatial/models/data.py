"""
Data models for spatial transcriptomics analysis.
"""

from __future__ import annotations

from typing import Annotated, Literal, Optional, Union

from pydantic import Field, field_validator, model_validator
from typing_extensions import Self

from .base import FiniteModel, StrictParameters

PositiveInt = Annotated[int, Field(gt=0)]
IntPair = Annotated[list[PositiveInt], Field(min_length=2, max_length=2)]
FloatPair = Annotated[list[float], Field(min_length=2, max_length=2)]
StringPair = Annotated[list[str], Field(min_length=2, max_length=2)]

# Gene classes excluded by name (rules in chatspatial/utils/gene_classes.py).
GeneClass = Literal["immunoglobulin", "ribosomal", "mitochondrial", "hla"]

# =============================================================================
# Spatial Data Type Definitions (Single Source of Truth)
# =============================================================================

# Actual platform types for storage - these are the only valid final states
# - visium: 10x Visium spatial transcriptomics (spot-based, ~55μm resolution)
# - xenium: 10x Xenium in situ (single-cell resolution, imaging-based)
# - slide_seq: Slide-seq/Slide-seqV2 (bead-based, ~10μm resolution)
# - merfish: MERFISH imaging-based (single-cell resolution)
# - seqfish: seqFISH/seqFISH+ (single-cell resolution)
# - generic: General spatial data (h5ad files, unknown platforms)
SpatialPlatform = Literal[
    "visium", "xenium", "slide_seq", "merfish", "seqfish", "generic"
]


class ColumnInfo(FiniteModel):
    """Metadata column information for dataset profiling"""

    name: str
    dtype: Literal["categorical", "numerical"]
    n_unique: int
    sample_values: Optional[list[str]] = None  # Sample values for categorical
    range: Optional[FloatPair] = None  # Value range for numerical


class SpatialDataset(FiniteModel):
    """Spatial transcriptomics dataset model with comprehensive metadata profile"""

    id: str
    name: str
    data_type: SpatialPlatform  # Only valid platform types, never "auto" or "h5ad"
    description: Optional[str] = None

    # Basic statistics
    n_cells: int = 0
    n_genes: int = 0
    spatial_coordinates_available: bool = False
    tissue_image_available: bool = False

    # Metadata profiles - let LLM interpret the structure
    obs_columns: Optional[list[ColumnInfo]] = None  # Cell-level metadata
    var_columns: Optional[list[ColumnInfo]] = None  # Gene-level metadata
    obsm_keys: Optional[list[str]] = None  # Multi-dimensional data keys
    uns_keys: Optional[list[str]] = None  # Unstructured data keys

    # Gene expression profiles
    top_highly_variable_genes: Optional[list[str]] = None
    top_expressed_genes: Optional[list[str]] = None
    warnings: list[str] = Field(
        default_factory=list,
        description="Changes made while loading, such as gene-name conversion.",
        exclude_if=lambda value: not value,
    )


class PreprocessingParameters(StrictParameters):
    """Preprocessing parameters model"""

    # Data filtering and subsampling parameters (user controlled)
    filter_genes_min_cells: Optional[int] = Field(
        default=3, gt=0, description="Filter genes expressed in fewer than N cells."
    )
    filter_cells_min_genes: Optional[int] = Field(
        default=30, gt=0, description="Filter cells expressing fewer than N genes."
    )
    subsample_spots: Optional[int] = Field(
        default=None,
        gt=0,
        le=50000,
        description="Subsample to N spots. None = no subsampling.",
    )
    subsample_genes: Optional[int] = Field(
        default=None,
        gt=0,
        le=50000,
        description="Keep top N variable genes. None = keep all.",
    )
    subsample_random_seed: int = 42

    # ========== Scrublet Doublet Detection ==========
    # Scrublet detects doublets (artificial cell pairs) common in droplet-based single-cell data.
    # Recommended for single-cell resolution platforms (CosMx, MERFISH, Xenium).
    # NOT recommended for spot-based platforms (Visium) where each spot contains multiple cells.
    use_scrublet: bool = Field(
        default=False,
        description="Enable Scrublet doublet detection. Recommended for single-cell resolution data.",
    )
    scrublet_expected_doublet_rate: float = Field(
        default=0.05,
        ge=0.01,
        le=0.5,
        description="Expected doublet rate. 0.05 (5%) for ~10k cells. Scale with cell count.",
    )
    scrublet_threshold: Optional[float] = Field(
        default=None,
        ge=0.0,
        le=1.0,
        description="Doublet score threshold. None=auto-detect (recommended). HGSOC paper used 0.21.",
    )
    scrublet_sim_doublet_ratio: float = Field(
        default=2.0,
        ge=1.0,
        le=10.0,
        description="Ratio of simulated doublets to observed cells.",
    )
    scrublet_n_prin_comps: int = Field(
        default=30,
        ge=5,
        le=100,
        description="Number of principal components for doublet detection.",
    )
    scrublet_filter_doublets: bool = Field(
        default=True,
        description="Remove predicted doublets from dataset after detection.",
    )

    # ========== Mitochondrial and Ribosomal Gene Filtering ==========
    filter_mito_pct: Optional[float] = Field(
        default=None,
        ge=0.0,
        le=100.0,
        description=(
            "Remove spots whose mitochondrial percentage exceeds this threshold. "
            "Default None: the percentage is computed and summarized in "
            "qc_metrics (median, 90th percentile, spots above 10/20/30/50%) but "
            "no spot is removed. Thresholds depend on the tissue (about 20 for "
            "many tissues, 30-50 for brain, neurons and muscle); set one after "
            "inspecting the reported distribution."
        ),
    )
    remove_mito_genes: bool = Field(
        default=True,
        description="Exclude mitochondrial genes from HVG selection. Set False if studying mito biology.",
    )
    remove_ribo_genes: bool = Field(
        default=False,
        description="Exclude ribosomal genes from HVG selection. Usually not needed.",
    )

    # Normalization and scaling parameters
    normalization: Literal["log", "sct", "pearson_residuals", "none", "scvi"] = Field(
        default="pearson_residuals",
        description="Normalization method. 'pearson_residuals' (default, recommended): analytic Pearson residuals for variance stabilization (Lause et al. 2021), pure Python, no external dependencies. 'log': traditional log1p normalization. 'sct': SCTransform via R (requires R + sctransform package). 'scvi': scVI-based normalization, includes batch modeling if batch_key exists.",
    )
    scale: bool = Field(
        default=False,
        description="Scale to unit variance before PCA. Usually not needed for spatial data.",
    )
    n_hvgs: int = Field(
        default=2000,
        gt=0,
        le=5000,
        description="Number of highly variable genes to select. Not used by 'sct' (see sct_var_features_n); panels under 100 genes keep all genes unless subsample_genes is set.",
    )

    # ========== Normalization Control Parameters ==========
    normalize_target_sum: Optional[float] = Field(
        default=None,
        ge=1.0,
        le=1e8,
        description="Target counts per cell for normalization='log' only. None=median, 1e4=Visium, 1e6=MERFISH/Xenium.",
    )

    scale_max_value: Optional[float] = Field(
        default=10.0,
        ge=1.0,
        le=100.0,
        description="Max value for clipping after scaling (in std devs). None=no clipping.",
    )

    # SCTransform preprocessing parameters (requires R + sctransform package via rpy2)
    # Installation: install R's sctransform package and ChatSpatial's r-backends extra.
    sct_var_features_n: int = Field(
        default=3000,
        ge=100,
        le=10000,
        description="Number of variable features for SCTransform.",
    )
    sct_method: Literal["offset", "fix-slope"] = Field(
        default="fix-slope",
        description="SCTransform version. 'fix-slope' (v2, recommended) or 'offset' (v1).",
    )
    sct_exclude_poisson: bool = Field(
        default=True,
        description="Exclude Poisson genes from SCTransform regularization. Always on for sct_method='fix-slope' (v2).",
    )
    sct_n_cells: Optional[int] = Field(
        default=5000,
        ge=100,
        description="Cells for parameter estimation. None=all cells (better for small datasets).",
    )

    # scVI preprocessing parameters - architecture
    # (activated via normalization="scvi", no separate toggle needed)
    scvi_n_hidden: int = 128
    scvi_n_latent: int = 10
    scvi_n_layers: int = 1
    scvi_dropout_rate: float = 0.1
    scvi_gene_likelihood: Literal["zinb", "nb", "poisson"] = "zinb"

    # scVI preprocessing parameters - training (user-configurable)
    scvi_max_epochs: Annotated[int, Field(gt=0, le=2000)] = Field(
        default=400,
        description="Training epochs for scVI. Increase to 600-800 for large datasets without early stopping.",
    )
    scvi_early_stopping: bool = Field(
        default=True,
        description="Enable early stopping. Set False for debugging or exact epoch control.",
    )
    scvi_early_stopping_patience: Annotated[int, Field(gt=0, le=100)] = Field(
        default=20,
        description="Epochs to wait before early stopping. Increase (30-50) for noisy data, decrease (10-15) for speed.",
    )
    scvi_train_size: Annotated[float, Field(gt=0.5, le=1.0)] = Field(
        default=0.9,
        description="Training data fraction (rest for validation). 1.0 disables validation and early stopping.",
    )

    batch_key: str = Field(
        default="batch", description="Key name for batch information in obs."
    )


class DifferentialExpressionParameters(StrictParameters):
    """Differential expression analysis parameters model.

    This model encapsulates all parameters for differential expression analysis,
    following the unified (data_id, ctx, params) signature pattern.
    """

    group_key: str = Field(
        ...,
        description="Grouping column in adata.obs. Common: 'leiden', 'cell_type', 'seurat_clusters'.",
    )

    group1: Optional[str] = Field(
        None,
        description="First group for comparison. None=find markers for all groups (one-vs-rest); with 'pydeseq2', None compares the first two groups alphabetically.",
    )

    group2: Optional[str] = Field(
        None,
        description="Second group. None/'rest'=compare against all others. Requires group1.",
    )

    method: Literal[
        "wilcoxon", "t-test", "t-test_overestim_var", "logreg", "pydeseq2"
    ] = Field(
        "wilcoxon",
        description="Statistical method. 'pydeseq2' requires sample_key for pseudobulk analysis.",
    )

    sample_key: Optional[str] = Field(
        None,
        description="Sample column for pseudobulk aggregation. Required for 'pydeseq2'. Common: 'sample', 'patient_id', 'batch'.",
    )

    n_top_genes: Annotated[int, Field(gt=0, le=500)] = Field(
        50,
        description="Top DE genes to return per group.",
    )

    pseudocount: Annotated[float, Field(gt=0, le=100)] = Field(
        1.0,
        description="Pseudocount for the log2FC of a group1 comparison (Scanpy methods). Lower (0.1-0.5) for low-expression sensitivity, higher (1-10) for sparse data.",
    )

    min_cells: Annotated[int, Field(gt=0, le=1000)] = Field(
        3,
        description="Minimum cells per compared group (Scanpy methods). Increase to 10-30 for more robust results.",
    )

    exclude_gene_classes: list[GeneClass] = Field(
        default_factory=list,
        description=(
            "Gene classes removed before testing, so they are never reported as markers: "
            "immunoglobulin (IGH/IGK/IGL V, D, J and constant genes, JCHAIN, IGLL1, IGLL5), "
            "ribosomal (RPL*/RPS* except RPS6K* and RPS19BP1), mitochondrial (MT-*), "
            "hla (HLA-*, mouse H2-*). Same rules as analyze_cnv; case-insensitive."
        ),
    )
    exclude_gene_patterns: list[str] = Field(
        default_factory=list,
        description=(
            "Gene-name wildcard patterns removed before testing "
            "(case-sensitive, e.g. ['IGH*', 'MALAT1'])."
        ),
    )


class VisualizationParameters(StrictParameters):
    """Visualization parameters model"""

    feature: Optional[Union[str, list[str]]] = Field(
        None,
        description="Single feature or list of features (accepts both 'feature' and 'features')",
    )  # Single feature or list of features

    @model_validator(mode="before")
    @classmethod
    def preprocess_params(cls, data):
        """
        Preprocess visualization parameters to handle different input formats.

        Handles:
        - None: Returns empty dict
        - str: Converts to feature parameter (supports "gene:CCL21" and "CCL21" formats)
        - dict: Normalizes features/feature naming
        """
        # Handle None input
        if data is None:
            return {}

        # Handle string format parameters (shorthand for feature)
        if isinstance(data, str):
            if data.startswith("gene:"):
                feature = data.split(":", 1)[1]
                return {"feature": feature, "plot_type": "feature"}
            else:
                return {"feature": data, "plot_type": "feature"}

        # Handle dict format - normalize features/feature naming
        if isinstance(data, dict):
            data_copy = data.copy()
            # Handle 'features' as alias for 'feature'
            if "features" in data_copy and "feature" not in data_copy:
                data_copy["feature"] = data_copy.pop("features")
            return data_copy

        # For other types (e.g., VisualizationParameters instances), return as-is
        return data

    # Refactored plot_type: 10 unified types (from original 19)
    # - feature: spatial/UMAP feature visualization (basis='spatial'|'umap')
    # - expression: heatmap/violin/dotplot/correlation (subtype='heatmap'|'violin'|'dotplot'|'correlation')
    # - deconvolution: cell type proportions (subtype='spatial_multi'|'pie'|'dominant'|'imputation')
    # - communication: cell-cell communication (subtype='spatial'|'dotplot'|'tileplot'|'circle_plot')
    # - interaction: spatial ligand-receptor pairs
    # - trajectory: pseudotime/fate analysis (subtype='pseudotime'|'circular'|'fate_map'|'gene_trends'|'fate_heatmap'|'palantir')
    # - velocity: RNA velocity (subtype='stream'|'phase'|'proportions'|'heatmap'|'paga')
    # - statistics: spatial statistics (subtype='neighborhood'|'co_occurrence'|'ripley'|'moran'|'centrality'|'getis_ord')
    # - enrichment: pathway enrichment (subtype='barplot'|'dotplot'|'heatmap'|'network')
    # - cnv: copy number variation (subtype='heatmap'|'spatial')
    # - integration: batch integration quality
    plot_type: Literal[
        "feature",  # Unified spatial/UMAP feature visualization
        "expression",  # Heatmap, violin, dotplot, gene correlation
        "deconvolution",  # Cell type proportions with subtypes
        "communication",  # Cell-cell communication patterns
        "interaction",  # Spatial ligand-receptor pairs
        "trajectory",  # Pseudotime and fate analysis
        "velocity",  # RNA velocity visualization
        "statistics",  # Spatial statistics (Moran's I, etc.)
        "enrichment",  # Pathway/gene set enrichment
        "cnv",  # Copy number variation
        "integration",  # Batch integration quality
    ] = "feature"
    colormap: str = Field(
        "coolwarm",
        description=(
            "Colormap for continuous values. Categorical features automatically use "
            "a qualitative palette; set a qualitative palette such as 'tab20' to "
            "override that selection."
        ),
    )

    # Unified subtype parameter for plot_types with multiple visualization modes
    subtype: Optional[str] = Field(
        None,
        description=(
            "Visualization subtype. Options by plot_type:\n"
            "- expression: 'heatmap'|'violin'|'dotplot'|'correlation'\n"
            "- deconvolution: 'spatial_multi'|'pie'|'dominant'|'diversity'|'umap'|'imputation'\n"
            "- communication: 'spatial'|'dotplot'|'tileplot'|'circle_plot'\n"
            "- trajectory: 'pseudotime'|'circular'|'fate_map'|'gene_trends'|'fate_heatmap'|'palantir'\n"
            "- velocity: 'stream'|'phase'|'proportions'|'heatmap'|'paga'\n"
            "- statistics: 'neighborhood'|'co_occurrence'|'ripley'|'moran'|'centrality'|'getis_ord' (required)\n"
            "- enrichment: 'barplot'|'dotplot'|'enrichment_plot' (result tables); "
            "'spatial'|'violin'|'spatial_score'|'spatial_correlogram'|"
            "'spatial_variogram'|'spatial_cross_correlation' (score columns)\n"
            "- cnv: 'heatmap'|'spatial'\n"
            "- integration: 'batch'|'cluster'|'highlight'"
        ),
    )
    cluster_key: Optional[str] = Field(
        None,
        description="Cluster/cell type column. Required for heatmap, violin, dotplot.",
    )

    # Multi-gene visualization parameters
    panel_layout: Optional[IntPair] = None  # [rows, cols] - auto-determined if None

    # GridSpec subplot spacing parameters (for multi-panel plots)
    subplot_wspace: float = Field(
        0.3,
        ge=-0.3,
        le=1.0,
        description=(
            "Horizontal subplot spacing as a fraction of axis width. The default "
            "leaves room for y-axis tick labels; lower it for tighter panels once "
            "axes are hidden."
        ),
    )
    subplot_hspace: float = Field(
        0.3,
        ge=0.0,
        le=1.0,
        description="Vertical subplot spacing. Lower for tighter, higher for looser.",
    )

    # Colorbar parameters (for spatial plots with make_axes_locatable)
    colorbar_pad: float = Field(
        0.02,
        ge=0.0,
        le=0.2,
        description="Distance between subplot and colorbar.",
    )
    colorbar_size: str = Field(
        "3%",
        description="Colorbar width as percentage (e.g., '3%', '5%').",
    )

    # Ligand-receptor pair parameters
    lr_pairs: Optional[list[StringPair]] = None  # List of [ligand, receptor] pairs
    lr_database: str = Field(
        "cellchat",
        description=(
            "Reserved. Not read by any plot: ligand-receptor pairs come from "
            "lr_pairs, 'LIGAND^RECEPTOR' feature entries, or stored "
            "communication results."
        ),
    )
    plot_top_pairs: int = Field(
        6,
        gt=0,
        le=100,
        description="Top LR pairs to display. Use higher values (e.g., 50) for chord diagrams.",
    )

    # Gene correlation parameters
    correlation_method: Literal["pearson", "spearman", "kendall"] = "pearson"
    show_correlation_stats: bool = True

    # Figure parameters
    figure_size: Optional[IntPair] = None  # [width, height] - auto-determined if None
    dpi: int = Field(300, gt=0)  # Publication quality (Nature/Cell standard)
    alpha: float = Field(0.9, ge=0.0, le=1.0)
    spot_size: Optional[float] = Field(
        None,
        gt=0.0,
        description="Spot size in pixels. None=auto. Set manually: 50 for dense, 150 for sparse.",
    )
    alpha_img: float = Field(
        0.3,
        ge=0.0,
        le=1.0,
        description=(
            "Background image opacity (0=hidden, 1=opaque). Applies when "
            "show_tissue_image draws an image."
        ),
    )
    show_tissue_image: bool = Field(
        True,
        description=(
            "Show the tissue histology image behind spatial plots. Drawn only for "
            "raw 'spatial' coordinates of a single library with a hires or lowres "
            "image and its scale factor. False for a clean coordinate system."
        ),
    )

    # Color parameters
    vmin: Optional[float] = None  # Minimum value for color scale
    vmax: Optional[float] = None  # Maximum value for color scale
    color_scale: Literal["linear", "log", "sqrt"] = "linear"  # Color scaling

    # Display parameters
    title: Optional[str] = None
    show_legend: bool = True
    show_colorbar: bool = True
    show_axes: bool = True
    add_gene_labels: bool = True  # Whether to add gene names as labels

    # Coordinate basis for feature visualization
    basis: Optional[str] = Field(
        "spatial",
        description=(
            "Coordinate basis for feature/interaction visualization:\n"
            "- 'spatial': Spatial coordinates (default)\n"
            "- 'umap': UMAP coordinates\n"
            "- 'pca': PCA coordinates (trajectory only)"
        ),
    )

    # GSEA visualization parameters
    gsea_results_key: str = "gsea_results"  # Key in adata.uns for GSEA results
    n_top_pathways: int = 10  # Number of top pathways to show in barplot

    # Analysis method selection
    analysis_method: Optional[str] = Field(
        None,
        description=(
            "Analysis method to retrieve results for "
            "(e.g., CCC method name). If None, uses the latest result."
        ),
    )

    # Batch/integration parameters
    batch_key: str = Field(
        "batch", description="Key in adata.obs for batch/sample identifier"
    )

    # Dotplot visualization parameters
    dotplot_dendrogram: bool = Field(
        False,
        description="Whether to show dendrogram for gene clustering in dotplot",
    )
    dotplot_swap_axes: bool = Field(
        False,
        description="Swap axes to show genes on x-axis and groups on y-axis",
    )
    dotplot_standard_scale: Optional[Literal["var", "group"]] = Field(
        None,
        description=(
            "Standardize expression in dotplot and heatmap. 'var'=per gene, "
            "'group'=per cluster. When unset, dotplot uses raw means and heatmap "
            "uses 'var'."
        ),
    )
    dotplot_dot_max: Optional[float] = Field(
        None,
        ge=0.0,
        le=1.0,
        description="Maximum dot size fraction. None=use observed max.",
    )
    dotplot_dot_min: Optional[float] = Field(
        None,
        ge=0.0,
        le=1.0,
        description="Minimum dot size fraction. None=use observed min.",
    )
    dotplot_smallest_dot: float = Field(
        0.0,
        ge=0.0,
        le=50.0,
        description="Dot size when fraction=0. Default 0 hides unexpressed genes.",
    )
    dotplot_var_groups: Optional[dict[str, list[str]]] = Field(
        None,
        description="Group genes by category. Example: {'T cells': ['CD3D', 'CD4']}.",
    )

    # Deconvolution visualization parameters
    n_cell_types: Annotated[
        int,
        Field(
            gt=0,
            le=10,
            description="Top cell types to show in deconvolution.",
        ),
    ] = 4
    deconv_method: Optional[str] = Field(
        None,
        description="Deconvolution method (e.g., 'cell2location', 'rctd'). Auto-selected if only one exists.",
    )
    min_proportion_threshold: float = Field(
        0.3,
        ge=0.0,
        le=1.0,
        description="Threshold for 'pure' vs 'mixed' spots in dominant_type plot.",
    )
    show_mixed_spots: bool = Field(
        True,
        description="Mark mixed spots in dominant_type visualization.",
    )
    pie_scale: float = Field(
        0.4,
        gt=0.0,
        le=2.0,
        description="Scale factor for pie charts in scatterpie.",
    )
    scatterpie_alpha: float = Field(
        1.0,
        ge=0.0,
        le=1.0,
        description="Pie chart transparency (0=transparent, 1=opaque).",
    )
    # Export options (unified in visualize_data, no separate save tool needed)
    output_path: Optional[str] = Field(
        None,
        description="Save path. If provided, saves to this path instead of default ./visualizations/.",
    )
    output_format: Literal["png", "pdf", "svg", "eps", "tiff", "jpg"] = Field(
        "png",
        description="Output format. 'pdf'/'svg' for vector graphics (publication).",
    )

    @field_validator("colorbar_size")
    @classmethod
    def validate_colorbar_size(cls, value: str) -> str:
        """Require the percentage format accepted by axes-grid dividers."""
        if not value.endswith("%"):
            raise ValueError("colorbar_size must be a percentage such as '3%'")
        try:
            percentage = float(value[:-1])
        except ValueError as exc:
            raise ValueError("colorbar_size must be a percentage such as '3%'") from exc
        if not 0 < percentage <= 100:
            raise ValueError("colorbar_size percentage must be in (0, 100]")
        return value

    @model_validator(mode="after")
    def validate_conditional_parameters(self) -> Self:
        """Validate parameter dependencies and provide helpful error messages."""

        # Statistics validation - subtype is required
        if self.plot_type == "statistics" and (
            not self.subtype
            or (isinstance(self.subtype, str) and not self.subtype.strip())
        ):
            available_types = [
                "neighborhood",
                "co_occurrence",
                "ripley",
                "moran",
                "centrality",
                "getis_ord",
            ]
            # ValueError is correct here - Pydantic framework converts it to ValidationError
            # This is a parameter validation error (semantically ParameterError)
            raise ValueError(
                f"Parameter dependency error: subtype is required when plot_type='statistics'.\n"
                f"Available subtypes: {', '.join(available_types)}\n"
                f"Example usage: VisualizationParameters(plot_type='statistics', subtype='neighborhood')"
            )

        # Deconvolution - set default subtype if not provided
        if self.plot_type == "deconvolution" and not self.subtype:
            self.subtype = "spatial_multi"

        # Expression - set default subtype if not provided
        if self.plot_type == "expression" and not self.subtype:
            self.subtype = "heatmap"

        # CNV - set default subtype if not provided
        if self.plot_type == "cnv" and not self.subtype:
            self.subtype = "heatmap"

        # Velocity - set default subtype if not provided
        if self.plot_type == "velocity" and not self.subtype:
            self.subtype = "stream"

        # Enrichment - set default subtype if not provided
        if self.plot_type == "enrichment" and not self.subtype:
            self.subtype = "barplot"

        # Trajectory - set default subtype if not provided
        if self.plot_type == "trajectory" and not self.subtype:
            self.subtype = "pseudotime"

        # Integration - set default subtype if not provided
        if self.plot_type == "integration" and not self.subtype:
            self.subtype = "batch"

        return self


class AnnotationParameters(StrictParameters):
    """Cell type annotation parameters model"""

    method: Literal[
        "tangram",
        "scanvi",
        "cellassign",
        "mllmcelltype",
        "sctype",
        "singler",
        "marker_score",
        "threshold",
    ] = Field(
        default="tangram",
        description=(
            "tangram/scanvi: require reference_data_id. cellassign: requires marker_genes. "
            "singler: uses celldex reference. marker_score: labels the groups of cluster_label "
            "(e.g. spatial domains) by marker_genes scores. threshold: labels observations by "
            "a cutoff on a numeric obs column (e.g. a deconvolved proportion)."
        ),
    )
    marker_genes: Optional[dict[str, list[str]]] = Field(
        default=None,
        description=(
            "Label -> marker genes. Required for cellassign and marker_score. "
            "For marker_score the order matters: labels are assigned in the given order."
        ),
    )
    reference_data_id: Optional[str] = (
        None  # For Tangram method - ID of reference single-cell dataset
    )
    training_genes: Optional[list[str]] = (
        None  # For Tangram method - genes to use for mapping
    )
    n_epochs: int = (
        100  # Tangram mapping epochs; scANVI uses it for SCANVI training only when set explicitly (else scanvi_scanvi_epochs)
    )
    tangram_mode: Literal["cells", "clusters"] = (
        "cells"  # Tangram mapping mode: 'cells' (cell-level) or 'clusters' (cluster-level)
    )
    cluster_label: Optional[str] = Field(
        default=None,
        description=(
            "Categorical obs column with cluster or domain labels (e.g. 'spatial_domains_leiden'). "
            "Required for mllmcelltype and marker_score."
        ),
    )
    cell_type_key: Optional[str] = Field(
        default=None,
        description="Cell type column in reference data. Required for tangram, scanvi, singler.",
    )

    # Tangram-specific parameters (aligned with scvi.external.Tangram API)
    tangram_density_prior: Literal["rna_count_based", "uniform"] = (
        "rna_count_based"  # Density prior for mapping
    )
    tangram_use_gpu: bool = False  # Whether to use GPU/MPS acceleration
    tangram_learning_rate: float = 0.1  # Learning rate for optimization
    tangram_compute_validation: bool = False  # Whether to compute validation metrics
    tangram_project_genes: bool = False  # Whether to project gene expression

    # Tangram regularization parameters (optional)
    tangram_lambda_r: Optional[float] = (
        None  # Regularization parameter for entropy term in Tangram loss
    )

    # General parameters for batch effect and data handling
    batch_key: Optional[str] = None  # For batch effect correction

    # scANVI parameters (scvi-tools semi-supervised label transfer)
    scanvi_n_hidden: int = Field(
        default=128,
        description="Hidden units per layer.",
    )
    scanvi_n_latent: int = Field(
        default=10,
        description="Latent space dimensions. Use 3-5 for small datasets to avoid NaN.",
    )
    scanvi_n_layers: int = Field(
        default=1,
        description="Hidden layers. Use 2 for large integration.",
    )
    scanvi_dropout_rate: float = Field(
        default=0.1,
        description="Dropout rate. Use 0.2-0.3 for small datasets.",
    )
    scanvi_unlabeled_category: str = Field(
        default="Unknown",
        description="Label for unlabeled cells.",
    )

    # SCVI pretraining parameters
    scanvi_use_scvi_pretrain: bool = Field(
        default=True,
        description="SCVI pretraining. Set False if NaN errors on small datasets.",
    )
    scanvi_scvi_epochs: int = Field(default=200, description="SCVI pretraining epochs.")
    scanvi_scanvi_epochs: int = Field(
        default=20,
        description="SCANVI training epochs after pretraining. Increase to 50-100 for complex datasets.",
    )
    scanvi_n_samples_per_label: int = Field(
        default=100,
        description="Samples per label for semi-supervised training.",
    )

    # Query training parameters
    scanvi_query_epochs: int = Field(
        default=100,
        description="Query training epochs. Use 50 for small datasets.",
    )
    scanvi_check_val_every_n_epoch: int = Field(
        default=10, description="Validation check frequency."
    )

    # CellAssign parameters
    cellassign_n_hidden: int = 100
    cellassign_learning_rate: float = 0.001
    cellassign_max_iter: int = 200

    # mLLMCellType parameters
    mllm_n_marker_genes: int = Field(
        default=20,
        gt=0,
        le=50,
        description="Number of marker genes per cluster for LLM annotation.",
    )
    mllm_species: Literal["human", "mouse"] = "human"
    mllm_tissue: Optional[str] = None
    mllm_provider: Literal[
        "openai",
        "anthropic",
        "gemini",
        "deepseek",
        "qwen",
        "zhipu",
        "stepfun",
        "minimax",
        "grok",
        "openrouter",
    ] = "openai"
    mllm_model: Optional[str] = None
    mllm_api_key: Optional[str] = None
    mllm_additional_context: Optional[str] = None
    mllm_use_cache: bool = True
    mllm_base_urls: Optional[Union[str, dict[str, str]]] = None
    mllm_verbose: bool = False
    mllm_force_rerun: bool = False

    # Multi-model consensus parameters (interactive_consensus_annotation)
    mllm_use_consensus: bool = False  # Whether to use multi-model consensus
    mllm_models: Optional[list[Union[str, dict[str, str]]]] = (
        None  # List of models for consensus
    )
    mllm_api_keys: Optional[dict[str, str]] = None  # Dict mapping provider to API key
    mllm_consensus_threshold: float = 0.7  # Agreement threshold for consensus
    mllm_entropy_threshold: float = 1.0  # Entropy threshold for controversy detection
    mllm_max_discussion_rounds: int = 3  # Maximum discussion rounds
    mllm_consensus_model: Optional[Union[str, dict[str, str]]] = (
        None  # Model for consensus checking
    )
    mllm_clusters_to_analyze: Optional[list[str]] = None  # Specific clusters to analyze

    # ScType parameters
    sctype_tissue: Optional[str] = (
        None  # Tissue type (supported: "Adrenal", "Brain", "Eye", "Heart", "Hippocampus", "Immune system", "Intestine", "Kidney", "Liver", "Lung", "Muscle", "Pancreas", "Placenta", "Spleen", "Stomach", "Thymus")
    )
    sctype_db_: Optional[str] = (
        None  # Custom database path (if None, uses default ScTypeDB)
    )
    sctype_scaled: bool = True  # Whether input data is scaled
    sctype_custom_markers: Optional[dict[str, dict[str, list[str]]]] = (
        None  # Custom markers: {"CellType": {"positive": [...], "negative": [...]}}
    )
    sctype_use_cache: bool = True  # Whether to cache results to avoid repeated R calls
    sctype_allow_remote: bool = Field(
        default=False,
        description="Allow scType to load remote R scripts and the default remote marker database for this call.",
    )
    sctype_allow_runtime_r_install: bool = Field(
        default=False,
        description="Allow scType to install missing R packages at runtime for this call.",
    )

    # SingleR parameters (for enhanced marker_genes method)
    singler_reference: Optional[str] = Field(
        default=None,
        description="Celldex reference. Human: 'hpca' (default). Mouse: 'immgen' (default).",
    )
    singler_integrated: bool = Field(
        default=False,
        description="Whether to use integrated annotation with multiple references",
    )
    singler_fine_tune: bool = Field(
        default=True,
        description="Whether to perform fine-tuning step in SingleR annotation (refines labels based on marker genes)",
    )
    n_threads: int = 4  # Number of threads for parallel processing

    # marker_score parameters (labels groups of cluster_label by marker scores).
    # A group's score for a label is the mean log-normalized expression
    # (log1p of counts scaled to 10,000 per observation) of the label's marker
    # genes over the group's observations.
    marker_score_n_top: Annotated[int, Field(ge=1, le=50)] = Field(
        default=2,
        description="marker_score: number of top-scoring groups assigned to each label.",
    )
    marker_score_exclusion: Literal["rank_then_drop", "drop_then_rank"] = Field(
        default="rank_then_drop",
        description=(
            "marker_score: handling of groups already given an earlier label. "
            "'rank_then_drop': take the top marker_score_n_top groups by this label's score, "
            "then drop those already labeled (the label may get fewer groups). "
            "'drop_then_rank': remove labeled groups first, then take the top groups of the rest."
        ),
    )
    marker_score_unassigned_label: str = Field(
        default="Other",
        min_length=1,
        description="marker_score: label for groups that no label claims.",
    )

    # threshold parameters (labels observations by a cutoff on a numeric obs column)
    threshold_key: Optional[str] = Field(
        default=None,
        description=(
            "threshold: numeric obs column to compare with threshold_value. deconvolve_data "
            "writes one proportion column per cell type, named deconvolution_<method>_<cell type>."
        ),
    )
    threshold_value: Optional[float] = Field(
        default=None,
        description="threshold: cutoff compared with threshold_key. Required for threshold.",
    )
    threshold_comparison: Literal[">=", ">", "<=", "<"] = Field(
        default=">=",
        description="threshold: an observation passes when <value> <comparison> threshold_value.",
    )
    threshold_pass_label: str = Field(
        default="pass",
        min_length=1,
        description="threshold: label for observations that pass the comparison.",
    )
    threshold_fail_label: str = Field(
        default="fail",
        min_length=1,
        description="threshold: label for observations that fail the comparison.",
    )
    output_key: Optional[str] = Field(
        default=None,
        description=(
            "marker_score/threshold: obs column that receives the labels. "
            "Default: cell_type_marker_score or cell_type_threshold."
        ),
    )

    @model_validator(mode="after")
    def _validate_rule_based_methods(self) -> Self:
        if self.method == "marker_score":
            if not self.cluster_label:
                raise ValueError("method='marker_score' requires cluster_label.")
            if not self.marker_genes:
                raise ValueError(
                    "method='marker_score' requires marker_genes (label -> genes)."
                )
            empty = [label for label, genes in self.marker_genes.items() if not genes]
            if empty:
                raise ValueError(f"marker_genes has labels without genes: {empty}.")
            if self.marker_score_unassigned_label in self.marker_genes:
                raise ValueError(
                    "marker_score_unassigned_label must differ from the marker_genes labels."
                )
        elif self.method == "threshold":
            if not self.threshold_key:
                raise ValueError("method='threshold' requires threshold_key.")
            if self.threshold_value is None:
                raise ValueError("method='threshold' requires threshold_value.")
            if self.threshold_pass_label == self.threshold_fail_label:
                raise ValueError(
                    "threshold_pass_label and threshold_fail_label must differ."
                )
        return self


class SpatialStatisticsParameters(StrictParameters):
    """Spatial statistics parameters model"""

    analysis_type: Literal[
        "neighborhood",
        "co_occurrence",
        "ripley",
        "moran",
        "local_moran",
        "geary",
        "centrality",
        "getis_ord",
        "bivariate_moran",
        "join_count",
        "local_join_count",
        "network_properties",
        "spatial_centrality",
    ] = Field(
        default="neighborhood",
        description=(
            "Gene-based (no cluster_key): moran, local_moran, geary, getis_ord, bivariate_moran. "
            "Group-based (requires cluster_key): neighborhood, co_occurrence, ripley, "
            "join_count, local_join_count, centrality, spatial_centrality, network_properties."
        ),
    )
    cluster_key: Optional[str] = Field(
        default=None,
        description="Cluster column. Required for neighborhood, co_occurrence, ripley, join_count analyses.",
    )
    n_neighbors: Annotated[int, Field(gt=0)] = Field(
        8,
        description=(
            "k of the spatial k-NN graph. moran, geary, local_moran, "
            "neighborhood, centrality, network_properties and "
            "spatial_centrality reuse a stored spatial graph unless n_neighbors "
            "is set; getis_ord, bivariate_moran, join_count and "
            "local_join_count always build a k-NN graph with this k; "
            "co_occurrence and ripley use distances and ignore it."
        ),
    )

    # Unified gene selection parameter (NEW)
    genes: Optional[list[str]] = Field(
        None,
        description="Specific genes to analyze. If None, uses HVG or defaults based on analysis type",
    )
    n_top_genes: Annotated[int, Field(gt=0, le=500)] = Field(
        20,
        description=(
            "Number of top HVGs to analyze when genes is None (default 20, up "
            "to 500). local_moran tests 5 unless n_top_genes is set."
        ),
    )
    gene_selection: Literal["hvg", "all"] = Field(
        "hvg",
        description=(
            "Genes analyzed when genes is None. 'hvg': top n_top_genes highly variable genes. "
            "'all': every gene of the expression matrix (moran and geary only); the per-gene "
            "table (rank, statistic, p, FDR q) is stored in adata.uns[results_key], and only "
            "the top genes are returned."
        ),
    )

    # Parallel processing parameters
    n_jobs: Optional[int] = Field(
        1,
        description="Parallel jobs. 1=none, None=auto, -1=all allocated CPUs.",
    )
    backend: Literal["loky", "threading", "multiprocessing"] = Field(
        "threading",
        description="Parallelization backend.",
    )

    # Neighborhood enrichment specific parameters
    neighborhood_n_perms: Annotated[int, Field(gt=0, le=10000)] = Field(
        100,
        description="Permutations for neighborhood enrichment. Use 1000+ for publication.",
    )

    # Moran's I specific parameters
    moran_n_perms: Annotated[int, Field(gt=0, le=10000)] = Field(
        10,
        description=(
            "Permutations for global Moran's I and Geary's C (local_moran uses "
            "local_moran_permutations). Use 100+ for publication."
        ),
    )
    moran_two_tailed: bool = Field(
        False,
        description="Two-tailed normal-approximation p-values for moran and geary.",
    )

    # Local Moran's I (LISA) specific parameters
    local_moran_permutations: Annotated[int, Field(gt=0, le=9999)] = Field(
        999,
        description="Permutations for p-value. Use 9999 for publication quality.",
    )
    local_moran_alpha: Annotated[float, Field(gt=0.0, lt=1.0)] = Field(
        0.05,
        description="Significance level. 0.01 (conservative), 0.05 (standard), 0.10 (exploratory).",
    )
    local_moran_fdr_correction: bool = Field(
        True,
        description="Apply FDR correction. Set False for exploratory analysis.",
    )

    # Getis-Ord Gi* specific parameters
    getis_ord_correction: Literal["bonferroni", "fdr_bh", "none"] = Field(
        "fdr_bh",
        description=(
            "Multiple testing correction across spots. 'fdr_bh' (recommended), "
            "'bonferroni', 'none'. Permutation p-values (999 permutations) cannot "
            "pass Bonferroni once a section has more than about "
            "1000 x getis_ord_alpha spots."
        ),
    )
    getis_ord_alpha: Annotated[float, Field(gt=0.0, le=1.0)] = Field(
        0.05,
        description="Significance level for hotspot detection.",
    )
    local_join_count_alpha: Annotated[float, Field(gt=0.0, le=1.0)] = Field(
        default=0.05,
        description=("Significance level for Local Join Count (default: 0.05)."),
    )

    # Co-occurrence specific parameters
    co_occurrence_interval: Optional[int] = Field(
        50,
        description="Distance intervals for co-occurrence. Lower=faster, higher=finer resolution.",
    )

    # Bivariate Moran's I specific parameters
    gene_pairs: Optional[list[StringPair]] = Field(
        None, description="Gene pairs for bivariate analysis"
    )

    @model_validator(mode="after")
    def _validate_gene_selection(self) -> Self:
        if self.gene_selection == "all":
            if self.analysis_type not in ("moran", "geary"):
                raise ValueError(
                    "gene_selection='all' applies to moran and geary; per-spot "
                    "analyses write columns per gene and need an explicit genes list."
                )
            if self.genes is not None:
                raise ValueError("Use either genes or gene_selection='all', not both.")
        return self


class RNAVelocityParameters(StrictParameters):
    """RNA velocity analysis parameters model"""

    # Velocity computation method selection
    method: Literal["scvelo", "velovi"] = Field(
        default="scvelo",
        description="REQUIRES 'spliced' and 'unspliced' layers (from velocyto/kallisto/STARsolo).",
    )

    # scVelo specific parameters
    scvelo_mode: Literal["deterministic", "stochastic", "dynamical"] = Field(
        default="stochastic",
        description="'dynamical' mode REQUIRED for CellRank gene_trends visualization.",
    )
    n_pcs: int = Field(
        default=30,
        gt=0,
        le=100,
        description="Principal components for velocity computation.",
    )
    basis: str = Field(
        "spatial",
        description=(
            "Reserved. Not read by velocity analysis; choose the plotting basis "
            "with visualize_data(basis=...)."
        ),
    )

    # Preprocessing parameters for velocity computation
    min_shared_counts: int = Field(
        default=30, gt=0, description="Minimum shared counts for gene filtering."
    )
    n_top_genes: int = Field(
        default=2000, gt=0, description="Number of top variable genes to retain."
    )
    n_neighbors: int = Field(
        default=30, gt=0, description="Neighbors for moments computation."
    )

    # VELOVI specific parameters
    velovi_n_hidden: int = Field(default=128, gt=0)
    velovi_n_latent: int = Field(default=10, gt=0)
    velovi_n_layers: int = Field(default=1, gt=0)
    velovi_n_epochs: int = Field(default=1000, gt=0)
    velovi_dropout_rate: float = Field(default=0.1, ge=0.0, lt=1.0)
    velovi_learning_rate: float = Field(default=1e-3, gt=0.0)
    velovi_use_gpu: bool = False


class TrajectoryParameters(StrictParameters):
    """Trajectory analysis parameters model"""

    method: Literal["cellrank", "palantir", "dpt"] = Field(
        default="cellrank",
        description="'cellrank' requires velocity data. 'palantir'/'dpt' work without velocity.",
    )
    spatial_weight: float = Field(
        default=0.5,
        ge=0.0,
        le=1.0,
        description="Weight for spatial kernel in CellRank (0=no spatial, 1=spatial only). Only used with method='cellrank'.",
    )
    root_cells: Optional[list[str]] = Field(
        default=None,
        description="Starting cell for trajectory inference (palantir/dpt); only the first entry is used. Palantir starts from the diffusion-boundary cell nearest to it.",
    )

    # CellRank specific parameters
    cellrank_kernel_weights: FloatPair = Field(default_factory=lambda: [0.8, 0.2])
    cellrank_n_states: int = Field(
        default=5, gt=0, le=20, description="Number of macrostates for CellRank."
    )
    cellrank_stability_threshold: float = Field(
        default=0.96,
        gt=0.0,
        le=1.0,
        description=(
            "Minimum macrostate stability for a state to count as terminal "
            "(CellRank only). Lower it when no macrostate is stable enough; "
            "otherwise the run falls back to macrostate-based pseudotime."
        ),
    )

    # Palantir specific parameters
    palantir_n_diffusion_components: int = Field(
        default=10, gt=0, le=50, description="Diffusion components for Palantir."
    )
    palantir_n_waypoints: int = Field(
        default=500, gt=0, description="Number of waypoints for Palantir."
    )

    @model_validator(mode="after")
    def _validate_kernel_weights(self) -> "TrajectoryParameters":
        vk, ck = self.cellrank_kernel_weights
        if vk < 0 or ck < 0:
            raise ValueError(
                f"cellrank_kernel_weights must be non-negative, got ({vk}, {ck})"
            )
        total = vk + ck
        if total <= 0:
            raise ValueError(
                f"cellrank_kernel_weights must sum to > 0, got ({vk}, {ck})"
            )
        # Normalize to sum to 1 if they don't already
        if abs(total - 1.0) > 1e-6:
            self.cellrank_kernel_weights = [vk / total, ck / total]
        return self

    # Fallback control
    # Removed: allow_fallback_to_dpt - No longer doing automatic fallbacks
    # LLMs should explicitly choose which method to use


class IntegrationParameters(StrictParameters):
    """Sample integration parameters model"""

    method: Literal["harmony", "bbknn", "scanorama", "scvi"] = Field(
        default="harmony",
        description="Integration method. 'scvi' requires scvi-tools and supports GPU.",
    )
    batch_key: str = "batch"
    batch_correction: bool = Field(
        default=True,
        description=(
            "False: concatenate the samples without batch correction (method and n_pcs "
            "are ignored; inputs need not be preprocessed). Keeps the genes shared by all "
            "samples, their counts (layers['counts'], else X, else adata.raw) in "
            "layers['counts'], X = log1p of counts scaled to 10,000 "
            "per observation, every obs column and the spatial coordinates; batch_key "
            "holds the source dataset ID. Use it to pool sections, e.g. for cell communication."
        ),
    )
    n_pcs: int = Field(
        default=30, gt=0, le=100, description="Principal components for integration."
    )
    align_spatial: bool = True
    reference_batch: Optional[str] = None

    # Classical method strength parameters
    harmony_theta: float = Field(
        2.0,
        ge=0.0,
        le=10.0,
        description=(
            "Diversity penalty. Higher mixes batches more strongly; 0 disables "
            "the penalty. Harmony only."
        ),
    )
    bbknn_neighbors_within_batch: int = Field(
        3,
        ge=1,
        le=50,
        description=(
            "Neighbors taken from each batch per cell, so a cell has this many "
            "times the batch count neighbors. Raise for large samples. BBKNN only."
        ),
    )
    scanorama_knn: int = Field(
        20,
        ge=1,
        le=100,
        description="Nearest neighbors used to match cells across batches. Scanorama only.",
    )
    scanorama_sigma: float = Field(
        15.0,
        gt=0.0,
        le=100.0,
        description=(
            "Gaussian kernel sharpness for smoothing correction vectors. Higher "
            "makes each cell's correction more local; lower averages over more "
            "matched cells. Scanorama only."
        ),
    )

    # Common scvi-tools parameters
    use_gpu: bool = False
    n_epochs: Optional[int] = Field(default=None, gt=0)

    # scVI integration parameters
    scvi_n_hidden: int = Field(128, gt=0)
    scvi_n_latent: int = Field(10, gt=0)
    scvi_n_layers: int = Field(1, gt=0)
    scvi_dropout_rate: float = Field(0.1, ge=0.0, lt=1.0)
    scvi_gene_likelihood: Literal["zinb", "nb", "poisson"] = "zinb"


class DeconvolutionParameters(StrictParameters):
    """Spatial deconvolution parameters model"""

    method: Literal[
        "flashdeconv",
        "cell2location",
        "rctd",
        "destvi",
        "stereoscope",
        "spotlight",
        "tangram",
        "card",
    ] = Field(
        default="flashdeconv",
        description="All methods require reference_data_id and cell_type_key.",
    )

    reference_data_id: Optional[str] = Field(
        default=None,
        description="REQUIRED: ID of loaded single-cell reference dataset.",
    )

    cell_type_key: str = Field(
        description="REQUIRED: Column in reference data with cell type labels.",
    )

    # Universal GPU parameter
    use_gpu: bool = Field(
        False,
        description="GPU acceleration. Supported by cell2location, destvi, stereoscope, tangram.",
    )

    # Cell2location specific parameters
    cell2location_ref_model_epochs: Annotated[int, Field(gt=0)] = Field(
        250,
        description="Reference model training epochs. Cell2location only.",
    )
    cell2location_n_epochs: Annotated[int, Field(gt=0)] = Field(
        30000,
        description="Spatial mapping model epochs. Cell2location only.",
    )
    cell2location_n_cells_per_spot: Annotated[int, Field(gt=0)] = Field(
        30,
        description="Expected cells per spot. 30 for Visium, 5-10 for MERFISH. Cell2location only.",
    )
    cell2location_detection_alpha: Annotated[float, Field(gt=0)] = Field(
        20.0,
        description="RNA detection sensitivity. 20 for high variability, 200 for low. Cell2location only.",
    )

    # Batch and covariate correction for cell2location
    cell2location_batch_key: Optional[str] = Field(
        None,
        description="Batch column for batch effect correction. Cell2location only.",
    )
    cell2location_categorical_covariate_keys: Optional[list[str]] = Field(
        None,
        description="Categorical covariate columns for batch correction. Cell2location only.",
    )

    # Gene filtering parameters (Cell2location-specific preprocessing)
    cell2location_apply_gene_filtering: bool = Field(
        True,
        description="Apply permissive gene filtering (different from HVG). Cell2location only.",
    )
    cell2location_gene_filter_cell_count_cutoff: int = Field(
        5,
        ge=0,
        description="Minimum cells expressing a gene. Cell2location only.",
    )
    cell2location_gene_filter_cell_percentage_cutoff2: float = Field(
        0.03,
        ge=0.0,
        le=1.0,
        description="Minimum cell percentage for gene filtering. Cell2location only.",
    )
    cell2location_gene_filter_nonz_mean_cutoff: float = Field(
        1.12,
        ge=0.0,
        description="Minimum non-zero mean expression. Cell2location only.",
    )

    # Phase 2: Training enhancement parameters (Cell2location)
    cell2location_ref_model_lr: Annotated[float, Field(gt=0)] = Field(
        0.002,
        description="Reference model learning rate. Cell2location only.",
    )
    cell2location_lr: Annotated[float, Field(gt=0)] = Field(
        0.002,
        description="Model learning rate. Cell2location only.",
    )
    cell2location_ref_model_train_size: Annotated[float, Field(gt=0, le=1)] = Field(
        1.0,
        description="Fraction of reference data for training. Cell2location only.",
    )
    cell2location_train_size: Annotated[float, Field(gt=0, le=1)] = Field(
        1.0,
        description="Fraction of spatial data for training. Cell2location only.",
    )
    # Phase 3: Runtime optimization parameters (Cell2location)
    cell2location_early_stopping: bool = Field(
        False,
        description="Enable early stopping. Cell2location only.",
    )
    cell2location_early_stopping_patience: Annotated[int, Field(gt=0)] = Field(
        45,
        description="Epochs to wait before stopping. Cell2location only.",
    )
    cell2location_early_stopping_threshold: Annotated[float, Field(ge=0)] = Field(
        0.0,
        description="Minimum relative change for improvement. Cell2location only.",
    )
    cell2location_use_aggressive_training: bool = Field(
        False,
        description="Use aggressive training for >50k locations. Cell2location only.",
    )
    cell2location_validation_size: Annotated[float, Field(gt=0, lt=1)] = Field(
        0.1,
        description="Validation set fraction. Required if early_stopping=True. Cell2location only.",
    )

    # SPOTlight specific parameters
    spotlight_n_top_genes: Annotated[int, Field(gt=0, le=500)] = Field(
        50,
        description="Marker genes per cell type for SPOTlight deconvolution.",
    )
    spotlight_nmf_model: Literal["ns"] = Field(
        "ns",
        description="NMF model type (only 'ns' supported). SPOTlight only.",
    )
    spotlight_min_prop: Annotated[float, Field(ge=0, le=1)] = Field(
        0.01,
        description="Minimum cell type proportion threshold. SPOTlight only.",
    )
    spotlight_scale: bool = Field(
        True,
        description="Scale/normalize data. SPOTlight only.",
    )
    spotlight_weight_id: str = Field(
        "mean.AUC",
        description="Marker gene weight column. SPOTlight only.",
    )

    # DestVI parameters
    destvi_n_epochs: Annotated[int, Field(gt=0)] = Field(
        2000,
        description=(
            "Base epochs: CondSCVI trains max(400, n/5) and DestVI max(200, n/10) "
            "(400 + 200 at the default). DestVI only."
        ),
    )
    destvi_n_hidden: int = Field(128, gt=0)
    destvi_n_latent: int = Field(10, gt=0)
    destvi_n_layers: int = Field(1, gt=0)
    destvi_dropout_rate: float = Field(0.1, ge=0.0, lt=1.0)
    destvi_learning_rate: float = Field(1e-3, gt=0.0)

    # DestVI advanced parameters (official scvi-tools defaults)
    destvi_train_size: Annotated[float, Field(gt=0.0, le=1.0)] = Field(
        default=0.9,
        description="Training data fraction. DestVI only.",
    )
    destvi_vamp_prior_p: Annotated[int, Field(ge=1)] = Field(
        default=15,
        description="Number of VampPrior components. DestVI only.",
    )
    destvi_l1_reg: Annotated[float, Field(ge=0.0)] = Field(
        default=10.0,
        description="L1 regularization for sparsity. DestVI only.",
    )
    destvi_deterministic: bool = Field(
        default=False,
        description=(
            "Train with torch deterministic algorithms so repeated runs give "
            "identical proportions; seeded runs otherwise differ slightly "
            "between runs (multithreaded CPU reductions). DestVI only."
        ),
    )

    # Stereoscope parameters
    stereoscope_n_epochs: int = Field(150000, gt=0)
    stereoscope_learning_rate: float = Field(0.01, gt=0.0)
    stereoscope_batch_size: int = Field(128, gt=0)

    # RCTD specific parameters
    rctd_backend: Literal["r", "python"] = Field(
        "r",
        description="RCTD implementation. 'r' preserves the spacexr backend; 'python' uses rctd-py.",
    )
    rctd_mode: Literal["full", "doublet", "multi"] = Field(
        "full",
        description="'doublet' for high-res (Slide-seq, MERFISH), 'full' for low-res (Visium), 'multi' for constrained mixing.",
    )
    rctd_max_cores: int = Field(
        default=4, gt=0, le=16, description="Maximum CPU cores for R-based methods."
    )
    rctd_confidence_threshold: float = Field(
        default=10.0,
        gt=0,
        description="Cell type assignment confidence (higher = more stringent).",
    )
    rctd_doublet_threshold: float = Field(
        default=25.0,
        gt=0,
        description="Doublet detection threshold (doublet/multi modes).",
    )
    rctd_max_multi_types: Annotated[int, Field(ge=2, le=10)] = Field(
        4,
        description="Max cell types per spot in multi mode. 4-6 for Visium, 2-3 for higher resolution.",
    )
    rctd_device: Literal["auto", "cpu", "cuda"] = Field(
        "auto",
        description="Compute device for the rctd-py backend. Ignored by the R backend.",
    )
    rctd_batch_size: Union[PositiveInt, Literal["auto"]] = Field(
        "auto",
        description="Spot batch size for the rctd-py backend, or 'auto'.",
    )
    rctd_dtype: Literal["float64", "float32"] = Field(
        "float64",
        description="Numerical precision for the rctd-py backend.",
    )
    rctd_sigma_override: Optional[PositiveInt] = Field(
        None,
        description="Optional fixed sigma for rctd-py. None estimates sigma from the data.",
    )
    # CARD specific parameters
    card_minCountGene: Annotated[int, Field(gt=0)] = Field(
        100,
        description="Minimum total counts per spot; CARD drops spots below it. CARD only.",
    )
    card_minCountSpot: Annotated[int, Field(gt=0)] = Field(
        5,
        description="Keep genes expressed in more than this many spots. CARD only.",
    )
    card_sample_key: Optional[str] = Field(
        None,
        description="Reference column of sample IDs; CARD averages cell-type profiles across samples. CARD only.",
    )
    card_imputation: bool = Field(
        False,
        description="Enable spatial imputation for higher resolution. CARD only.",
    )
    card_NumGrids: Annotated[int, Field(gt=0)] = Field(
        2000,
        description="Grid points for imputation. 2000 (standard), 5000 (high-res), 10000 (ultra). CARD only.",
    )
    card_ineibor: Annotated[int, Field(gt=0)] = Field(
        10,
        description="Neighbors for imputation smoothing. Higher = smoother. CARD only.",
    )

    # Tangram specific parameters
    tangram_n_epochs: Annotated[int, Field(gt=0)] = Field(
        1000,
        description="Spatial mapping epochs. Tangram only.",
    )
    tangram_mode: Literal["cells", "clusters"] = Field(
        "cells",
        description="'cells' maps each reference cell; 'clusters' maps cell-type means. Tangram only.",
    )
    tangram_learning_rate: Annotated[float, Field(gt=0)] = Field(
        0.1,
        description="Optimizer learning rate. Tangram only.",
    )
    tangram_density_prior: Literal["rna_count_based", "uniform"] = Field(
        "rna_count_based",
        description="'rna_count_based' weights by RNA counts, 'uniform' for equal weights. Tangram only.",
    )

    # FlashDeconv specific parameters (DEFAULT METHOD - ultra-fast, atlas-scale)
    flashdeconv_sketch_dim: Annotated[int, Field(gt=0, le=2048)] = Field(
        512,
        description="Bucket count used to compute deterministic gene weights. FlashDeconv only.",
    )
    flashdeconv_lambda_spatial: Literal["auto"] | Annotated[float, Field(ge=0)] = Field(
        "auto",
        description="Spatial regularization: auto adapts to the data scale; 0 disables smoothing. FlashDeconv only.",
    )
    flashdeconv_n_hvg: Annotated[int, Field(gt=0, le=5000)] = Field(
        2000,
        description="Number of HVGs. FlashDeconv only.",
    )
    flashdeconv_n_markers_per_type: Annotated[int, Field(gt=0, le=500)] = Field(
        50,
        description="Marker genes per cell type. FlashDeconv only.",
    )


class SpatialDomainParameters(StrictParameters):
    """Spatial domain identification parameters model"""

    method: Literal[
        "spagcn", "leiden", "louvain", "stagate", "graphst", "banksy", "aestetik"
    ] = Field(
        default="spagcn",
        description="'spagcn' uses histology. 'banksy' uses spatial feature augmentation. 'stagate'/'graphst' use deep learning. 'aestetik' fuses precomputed expression and morphology embeddings.",
    )
    n_domains: int = Field(
        default=7,
        gt=0,
        le=50,
        description=(
            "Number of spatial domains to identify. Used by spagcn, stagate, "
            "graphst (unless graphst_n_clusters is set) and aestetik with "
            "kmeans/bgm. Ignored by leiden, louvain and banksy, which are "
            "controlled by a resolution."
        ),
    )

    # SpaGCN specific parameters
    spagcn_s: float = Field(
        default=1.0, gt=0.0, description="Histology weight in SpaGCN."
    )
    spagcn_b: int = Field(
        default=49, gt=0, description="Spot area for color intensity extraction."
    )
    spagcn_p: float = Field(
        default=0.5,
        ge=0.0,
        le=1.0,
        description="Neighborhood expression contribution fraction.",
    )
    spagcn_use_histology: bool = True
    spagcn_random_seed: int = 100
    spagcn_compat: Literal["spagcn-1.2.7", "modern"] = Field(
        default="spagcn-1.2.7",
        description=(
            "SpaGCN model behavior. 'spagcn-1.2.7' reproduces the published "
            "SpaGCN 1.2.7 results (fixed cluster centers, Louvain "
            "initialization). 'modern' trains the cluster centers with the "
            "DEC Student's t kernel; the default hyperparameters were tuned "
            "for 1.2.7 and give different domains."
        ),
    )

    # General clustering parameters
    resolution: float = Field(
        default=0.5,
        gt=0.0,
        le=5.0,
        description=(
            "Clustering resolution (higher = more domains). Used by leiden, "
            "louvain and aestetik with leiden/louvain. Not used by graphst, "
            "which searches the resolution that yields n_domains, or by "
            "banksy (see banksy_cluster_resolution)."
        ),
    )
    use_highly_variable: bool = Field(
        default=True,
        description=(
            "Restrict the input to adata.var['highly_variable'] genes when that "
            "column exists (all methods)."
        ),
    )
    refine_domains: bool = Field(
        default=True,
        description=(
            "Post-process the labels of any method by relabelling a spot to "
            "the majority label of its 10 nearest spots when the share of "
            "differing neighbours reaches refinement_threshold. Stored as an "
            "extra '<domain_key>_refined' column."
        ),
    )
    refinement_threshold: float = Field(
        default=0.5,
        ge=0.0,
        le=1.0,
        description=(
            "Share of the 10 nearest spots that must carry a different label "
            "before refine_domains relabels a spot. Used only when "
            "refine_domains=True."
        ),
    )

    parameter_selection: Literal["none", "count_split"] = Field(
        default="none",
        description=(
            "'count_split' chooses this method's nuisance parameters without "
            "annotations: it splits every integer count into a 70% training "
            "and a 30% test share, fits a small grid of configurations on the "
            "training share and keeps the one whose domains best predict the "
            "held-out counts. The domain count of the call (n_domains, or the "
            "resolution for leiden/louvain/banksy) is held fixed. Needs integer "
            "counts; costs one fit per candidate (5 for spagcn/stagate, 12 "
            "graphst, 15 leiden/louvain, 18 banksy; not aestetik). The "
            "candidate table is returned in parameter_selection."
        ),
    )
    parameter_selection_seed: int = Field(
        default=0,
        ge=0,
        description="Seed of the count split (parameter_selection='count_split' only).",
    )

    # Clustering-specific parameters for leiden/louvain methods
    cluster_n_neighbors: Optional[int] = Field(
        default=None,
        ge=2,
        le=200,
        description=(
            "k of the expression k-NN graph (leiden/louvain only). None reuses "
            "an existing neighbour graph (e.g. from compute_embeddings) or "
            "builds one with k=15; a value rebuilds the graph unless the "
            "stored one already has this k."
        ),
    )
    cluster_leiden_flavor: Literal["leidenalg", "igraph"] = Field(
        default="leidenalg",
        description=(
            "Leiden implementation (leiden only). 'leidenalg' is scanpy's "
            "default call and reproduces earlier results; above ~100k spots it "
            "can run for an hour or more. 'igraph' uses scanpy's recommended "
            "igraph settings (2 iterations, undirected graph), is much faster "
            "and recommended above ~100k spots, but gives a different "
            "partition than 'leidenalg'."
        ),
    )
    cluster_spatial_weight: Optional[float] = Field(
        default=None,
        ge=0.0,
        le=1.0,
        description=(
            "Weight of the spatial graph when combined with the expression "
            "graph (leiden/louvain only). None uses 0.3."
        ),
    )

    # STAGATE specific parameters
    stagate_use_gpu: bool = Field(
        default=True,
        description="Use CUDA/MPS when available, else CPU (stagate only).",
    )
    stagate_rad_cutoff: Optional[float] = Field(
        default=None,
        gt=0.0,
        description=(
            "Radius of the STAGATE spatial graph, as a distance in the units "
            "of obsm['spatial'] (stagate only). None derives it from the spot "
            "spacing (3**0.25 x the median distance to the 6th nearest spot), "
            "which links about 6 neighbours per Visium spot as in STAGATE's "
            "Visium analyses, in array, pixel or micron coordinates alike."
        ),
    )
    stagate_random_seed: Optional[int] = Field(
        default=None,
        ge=0,
        description=(
            "Seed for STAGATE training and its GMM clustering (stagate only). "
            "None uses 42."
        ),
    )

    # GraphST specific parameters
    graphst_use_gpu: bool = Field(
        default=False,
        description="Use CUDA/MPS when available, else CPU (graphst only).",
    )
    graphst_clustering_method: Literal["mclust", "leiden", "louvain"] = Field(
        default="leiden",
        description=(
            "Clustering of GraphST embeddings (graphst only). 'mclust' fits a "
            "Gaussian mixture with the cluster count; 'leiden'/'louvain' search "
            "the resolution that yields the cluster count. 'louvain' requires "
            "the louvain package."
        ),
    )
    graphst_refinement: bool = Field(
        default=True,
        description=(
            "Apply GraphST's own label refinement (majority vote over the "
            "graphst_radius nearest spots) after clustering (graphst only)."
        ),
    )
    graphst_radius: int = Field(
        default=50,
        ge=1,
        le=500,
        description=(
            "Number of nearest spots in GraphST's refinement vote; a count, "
            "not a distance, so it does not depend on coordinate units. Used "
            "only when graphst_refinement=True (graphst only)."
        ),
    )
    graphst_random_seed: int = Field(
        default=42,
        ge=0,
        description=(
            "Seed for GraphST training and clustering (graphst only); "
            "identical calls give identical domains."
        ),
    )
    graphst_n_clusters: Optional[int] = Field(
        default=None,
        gt=0,
        le=50,
        description="Cluster count for GraphST (graphst only). None uses n_domains.",
    )

    # BANKSY specific parameters
    banksy_lambda: float = Field(
        default=0.2,
        ge=0.0,
        le=1.0,
        description="Spatial weight in BANKSY (0=expression only, 1=neighbors only).",
    )
    banksy_num_neighbours: int = Field(
        default=15,
        gt=0,
        le=100,
        description=(
            "Spatial neighbours (k_geom) in BANKSY's neighbourhood kernel. The "
            "Leiden graph on the BANKSY PCA uses 50 neighbours, as in pybanksy."
        ),
    )
    banksy_max_m: int = Field(
        default=1,
        ge=0,
        le=2,
        description="Max azimuthal Gabor filter order (0=NBR only, 1=NBR+AGF).",
    )
    banksy_pca_dims: int = Field(
        default=20, gt=0, le=100, description="PCA dimensions for BANKSY clustering."
    )
    banksy_cluster_resolution: float = Field(
        default=0.5, gt=0.0, description="Leiden resolution for BANKSY clustering."
    )

    # AESTETIK specific parameters
    aestetik_transcriptomics_key: str = Field(
        default="X_pca",
        description="obsm key holding the precomputed expression embedding (AESTETIK only).",
    )
    aestetik_morphology_key: str = Field(
        default="X_pca_morphology",
        description="obsm key holding the precomputed per-spot morphology embedding (AESTETIK only).",
    )
    aestetik_morphology_weight: float = Field(
        default=1.5,
        ge=0.0,
        le=3.0,
        description="Morphology weight in the AESTETIK joint loss.",
    )
    aestetik_window_size: int = Field(
        default=3,
        gt=0,
        le=15,
        description="Odd side length of the AESTETIK neighborhood grid.",
    )
    aestetik_clustering_method: Literal["bgm", "kmeans", "louvain", "leiden"] = Field(
        default="kmeans",
        description="Clustering applied to AESTETIK embeddings. 'kmeans'/'bgm' use n_domains; 'leiden'/'louvain' use resolution.",
    )
    aestetik_latent_dim: int = Field(
        default=16, gt=0, le=512, description="AESTETIK latent embedding dimension."
    )
    aestetik_max_epochs: int = Field(
        default=100, gt=0, le=10000, description="AESTETIK training epochs."
    )
    aestetik_random_seed: int = 2023

    # Simple timeout configuration
    timeout: Optional[int] = Field(
        default=None,
        gt=0,
        le=86400,
        description=(
            "Maximum backend runtime in seconds (all methods except leiden/"
            "louvain, which run in-process). None uses 3600 seconds for "
            "stagate and graphst (neural network training) and 600 seconds "
            "otherwise."
        ),
    )

    @field_validator("aestetik_window_size")
    @classmethod
    def validate_aestetik_window_size(cls, v: int) -> int:
        if v % 2 == 0:
            raise ValueError("aestetik_window_size must be an odd integer")
        return v


class SpatialVariableGenesParameters(StrictParameters):
    """Spatial variable genes identification parameters model"""

    # Method selection
    method: Literal["spatialde", "sparkx", "flashs"] = Field(
        default="flashs",
        description="'flashs' is Python-native and very fast (recommended). 'sparkx' is fast and robust. 'spatialde' uses Gaussian process.",
    )

    # Common parameters for all methods
    n_top_genes: Optional[int] = Field(
        default=None,
        gt=0,
        le=5000,
        description=(
            "Top spatial variable genes to return, ranked by effect size where "
            "the backend reports one. None = all significant. This limits the "
            "output; use max_genes_tested to limit how many genes are tested."
        ),
    )
    spatial_key: str = "spatial"

    # SpatialDE-specific parameters
    spatialde_pi0: Optional[float] = Field(
        default=None,
        gt=0.0,
        le=1.0,
        description="Null hypothesis prior for FDR. None = adaptive (recommended). Higher = more conservative. SpatialDE only.",
    )

    # SPARK-X specific parameters
    sparkx_percentage: float = Field(
        default=0.1,
        gt=0.0,
        le=1.0,
        description=(
            "Keep genes expressed in at least this fraction of spots "
            "(SPARK CreateSPARKObject 'percentage'; sparkx only)."
        ),
    )
    sparkx_min_total_counts: int = Field(
        default=10,
        gt=0,
        description=(
            "Keep spots with more than this many total counts over the kept "
            "genes (SPARK CreateSPARKObject 'min_total_counts', a per-spot "
            "filter; sparkx only)."
        ),
    )
    sparkx_n_cores: int = Field(
        default=1, gt=0, le=16, description="CPU cores for parallel processing."
    )
    sparkx_option: Literal["single", "mixture"] = "mixture"
    sparkx_verbose: bool = False

    # FlashS-specific parameters
    flashs_n_features: int = Field(
        default=500,
        gt=0,
        le=4096,
        description="Number of random Fourier features (FlashS only).",
    )
    flashs_n_scales: int = Field(
        default=7,
        gt=0,
        le=64,
        description="Number of bandwidth scales for multi-scale testing (FlashS only).",
    )
    flashs_min_expressed: int = Field(
        default=5,
        ge=0,
        le=10000,
        description="Minimum expressing spots to test a gene (FlashS only).",
    )
    flashs_adjustment: Literal["bh", "bonferroni", "holm", "by", "storey", "none"] = (
        Field(
            default="bh",
            description="Multiple testing correction method (FlashS only).",
        )
    )
    flashs_random_state: Optional[int] = Field(
        default=0,
        description="Random seed for reproducibility (FlashS only).",
    )

    # Gene filtering parameters
    filter_mt_genes: bool = (
        True  # Filter mitochondrial genes (MT-*) - standard practice
    )
    filter_ribo_genes: bool = (
        False  # Filter ribosomal genes (RPS*, RPL*) - optional, may remove housekeeping
    )
    test_only_hvg: bool = (
        True  # Test only highly variable genes - 2024 best practice for reducing housekeeping dominance
        # Requires preprocessing with HVG detection first; set to False to test all genes (not recommended)
    )
    warn_housekeeping: bool = True  # Warn if >30% of top genes are housekeeping genes
    max_genes_tested: Optional[int] = Field(
        default=None,
        gt=0,
        le=50000,
        description=(
            "Cap on how many genes are tested, applied after the "
            "mitochondrial/ribosomal/HVG filters by keeping the highest-expressed "
            "genes. None = test everything that passes the filters. Use to bound "
            "runtime on slow backends (SpatialDE benchmarks at ~10 min per 14,000 "
            "genes). This limits the input; n_top_genes limits the output."
        ),
    )

    @field_validator("max_genes_tested")
    @classmethod
    def validate_max_genes_tested(cls, v: int | None) -> int | None:
        if v is not None and v <= 0:
            raise ValueError("max_genes_tested must be positive")
        return v

    @field_validator("n_top_genes")
    @classmethod
    def validate_n_top_genes(cls, v: int | None) -> int | None:
        if v is not None and v <= 0:
            raise ValueError("n_top_genes must be positive")
        return v

    @field_validator("sparkx_percentage")
    @classmethod
    def validate_sparkx_percentage(cls, v: float) -> float:
        if not (0 < v < 1):
            raise ValueError("sparkx_percentage must be between 0 and 1")
        return v


class CellCommunicationParameters(StrictParameters):
    """Cell-cell communication analysis parameters model with explicit user control"""

    # ========== Basic Method Selection ==========
    method: Literal["liana", "cellphonedb", "cellchat_r", "fastccc"] = Field(
        default="liana",
        description="fastccc/cellphonedb: human only. liana/cellchat_r: human, mouse, zebrafish.",
    )

    # ========== Species and Resource Control ==========
    species: Literal["human", "mouse", "zebrafish"] = Field(
        description="REQUIRED. fastccc/cellphonedb: human only. mouse/zebrafish: use liana or cellchat_r.",
    )

    # LIANA resource selection (matches actual LIANA+ supported resources)
    liana_resource: Literal[
        "consensus",  # Default: consensus of multiple databases (recommended)
        "mouseconsensus",  # Mouse consensus database
        "baccin2019",  # Baccin et al. 2019 resource
        "cellcall",  # CellCall database
        "cellchatdb",  # CellChat database
        "cellinker",  # CellLinker database
        "cellphonedb",  # CellPhoneDB database (curated, stringent)
        "celltalkdb",  # CellTalkDB database (large)
        "connectomedb2020",  # Connectome database 2020
        "embrace",  # EMBRACE database
        "guide2pharma",  # Guide to Pharmacology
        "hpmr",  # Human Plasma Membrane Receptome
        "icellnet",  # iCellNet database (immune focus)
        "italk",  # iTALK database
        "kirouac2010",  # Kirouac et al. 2010
        "lrdb",  # LRdb database
        "ramilowski2015",  # Ramilowski et al. 2015
    ] = "consensus"  # LR database resource

    # ========== Spatial Analysis Control ==========
    perform_spatial_analysis: bool = (
        True  # Whether to perform spatial bivariate analysis
    )

    # ========== Cell Type Control ==========
    # Cell type key (unified naming with other tools)
    cell_type_key: str  # REQUIRED: Which column to use for cell types. LLM will infer from metadata. Common values: 'cell_type', 'celltype', 'leiden', 'louvain', 'seurat_clusters'

    # ========== Observation Subset ==========
    subset_key: Optional[str] = Field(
        default=None,
        description=(
            "obs column that restricts the analysis to observations whose value is in "
            "subset_categories (e.g. 'tc_le_region'). Set both or neither."
        ),
    )
    subset_categories: Optional[list[str]] = Field(
        default=None,
        description="Values of subset_key to keep, e.g. ['TC', 'LE'].",
    )

    # ========== LIANA Specific Parameters ==========
    liana_local_metric: Literal["cosine", "pearson", "spearman", "jaccard"] = "cosine"
    liana_global_metric: Literal["morans", "lee"] = "morans"
    liana_n_perms: int = Field(
        default=1000, gt=0, description="Permutations for p-value calculation."
    )
    liana_nz_prop: float = Field(
        default=0.2, gt=0.0, le=1.0, description="Minimum expression proportion."
    )
    liana_bandwidth: Optional[int] = Field(
        default=None,
        description=(
            "Gaussian kernel bandwidth, in spatial coordinate units, of a LIANA "
            "spatial graph (li.ut.spatial_neighbors) built for spatial analysis. "
            "None uses the existing adata.obsp['spatial_connectivities']."
        ),
    )
    liana_cutoff: float = Field(
        default=0.1,
        gt=0.0,
        le=1.0,
        description=(
            "Kernel weights below this value are set to 0 in the graph built from "
            "liana_bandwidth. Unused when liana_bandwidth is None."
        ),
    )
    liana_significance_alpha: float = Field(
        default=0.05,
        gt=0.0,
        lt=1.0,
        description=(
            "Significance threshold for LIANA. In cluster mode, filters by "
            "magnitude_rank (RRA consensus rank, p-value-like: lower = more "
            "significant). In spatial mode, used as FDR alpha for "
            "Benjamini-Hochberg correction. 0.01 for stringent, 0.10 for "
            "exploratory."
        ),
    )

    # ========== Expression Filtering Parameters ==========
    min_cells: int = Field(
        default=3,
        ge=0,
        description=(
            "Minimum cells per cell type for the type to be tested. LIANA cluster "
            "analysis only (cellchat_r uses cellchat_min_cells)."
        ),
    )

    # ========== Result Control ==========
    plot_top_pairs: int = Field(
        default=6,
        gt=0,
        le=100,
        description="Top LR pairs to display. Use higher values (e.g., 50) for chord diagrams.",
    )

    # ========== CellPhoneDB Specific Parameters ==========
    cellphonedb_threshold: float = Field(
        default=0.1, gt=0.0, le=1.0, description="Expression threshold."
    )
    cellphonedb_iterations: int = Field(
        default=1000, gt=0, le=10000, description="Statistical permutations."
    )
    cellphonedb_result_precision: int = Field(
        default=3, gt=0, le=5, description="Result decimal precision."
    )
    cellphonedb_pvalue: float = Field(
        default=0.05, gt=0.0, le=1.0, description="P-value significance threshold."
    )
    cellphonedb_use_microenvironments: bool = True
    cellphonedb_spatial_radius: Optional[float] = Field(
        default=None, gt=0.0, description="Spatial radius for microenvironments."
    )
    cellphonedb_debug_seed: Optional[int] = Field(
        default=None,
        ge=0,
        description=(
            "Optional CellPhoneDB testing seed. Enabling it forces single-threaded "
            "permutations because the upstream seed contract is single-thread only."
        ),
    )

    # Multiple testing correction for CellPhoneDB
    # When using minimum p-value across multiple cell type pairs, correction is needed
    # to control false positive rate (e.g., 7 clusters = 49 pairs → FPR 91.9% without correction)
    cellphonedb_correction_method: Literal["fdr_bh", "bonferroni", "sidak", "none"] = (
        "fdr_bh"  # Multiple testing correction method (default: Benjamini-Hochberg FDR)
    )
    # Options:
    # - "fdr_bh": Benjamini-Hochberg FDR (recommended, balances sensitivity & specificity)
    # - "bonferroni": Bonferroni correction (most conservative, controls FWER)
    # - "sidak": Šidák correction (similar to Bonferroni but more accurate for independent tests)
    # - "none": No correction (NOT recommended, leads to ~92% FPR with 7 clusters)

    # ========== CellChat R Specific Parameters ==========
    # These parameters are only used when method="cellchat_r"
    cellchat_db_category: Literal[
        "Secreted Signaling",
        "ECM-Receptor",
        "Cell-Cell Contact",
        "All",
    ] = "All"
    # CellChatDB category to use:
    # - "Secreted Signaling": Ligand-receptor pairs for secreted signaling
    # - "ECM-Receptor": Extracellular matrix-receptor interactions
    # - "Cell-Cell Contact": Direct cell-cell contact interactions
    # - "All": Use all categories (default)

    cellchat_type: Literal["triMean", "truncatedMean", "thresholdedMean", "median"] = (
        "triMean"
    )
    # CellChat expression aggregation method:
    # - "trimean": Tukey's trimean (robust, default, produces fewer interactions)
    # - "truncatedMean": Truncated mean (more interactions, use with trim parameter)

    cellchat_trim: float = Field(
        default=0.1,
        ge=0.0,
        le=0.5,
        description="Trim proportion for truncatedMean method.",
    )

    cellchat_population_size: bool = True

    cellchat_min_cells: int = Field(
        default=10, ge=1, description="Minimum cells per group for filterCommunication."
    )

    cellchat_distance_use: bool = True

    cellchat_interaction_range: float = Field(
        default=250.0, gt=0.0, description="Max ligand diffusion range in microns."
    )

    cellchat_scale_distance: float = Field(
        default=0.01, gt=0.0, description="Scale factor for distance calculation."
    )

    cellchat_contact_knn_k: int = Field(
        default=6,
        ge=1,
        description="Nearest neighbors for contact-dependent signaling.",
    )

    cellchat_contact_range: Optional[float] = Field(
        default=None,
        gt=0.0,
        description="Distance threshold for contact signaling. None = use contact_knn_k.",
    )

    # CellChat spatial conversion factors (platform-specific)
    cellchat_pixel_ratio: Annotated[float, Field(gt=0.0)] = Field(
        default=0.5,
        description="Pixel to micrometer ratio. 0.5 for Visium, 0.18 for CosMx. CellChat only.",
    )

    cellchat_spatial_tol: Annotated[float, Field(gt=0.0)] = Field(
        default=27.5,
        description="Spatial tolerance (half spot diameter). 27.5 for Visium, 5-10 for single-cell. CellChat only.",
    )

    # ========== FastCCC Specific Parameters ==========
    # FastCCC is a permutation-free framework using FFT-based convolution
    # Reference: Nature Communications 2025 (https://github.com/Svvord/FastCCC)
    # Key advantage: Ultra-fast (16M cells in minutes vs hours for permutation methods)

    fastccc_single_unit_summary: Literal["Mean", "Median", "Q3", "Quantile_0.9"] = (
        Field(
            default="Mean",
            description=(
                "Gene expression aggregation. 'Median' for outlier robustness. "
                "FastCCC with fastccc_use_cauchy=False only."
            ),
        )
    )

    fastccc_complex_aggregation: Literal["Minimum", "Average"] = Field(
        default="Minimum",
        description=(
            "Complex subunit aggregation. 'Minimum' ensures all subunits present. "
            "FastCCC with fastccc_use_cauchy=False only."
        ),
    )

    fastccc_lr_combination: Literal["Arithmetic", "Geometric"] = Field(
        default="Arithmetic",
        description=(
            "Ligand-receptor score combination. 'Geometric' is more conservative. "
            "FastCCC with fastccc_use_cauchy=False only."
        ),
    )

    fastccc_min_percentile: Annotated[float, Field(ge=0.0, le=1.0)] = Field(
        default=0.1,
        description="Minimum expression percentile. FastCCC only.",
    )

    fastccc_use_cauchy: bool = Field(
        default=True,
        description=(
            "Combine p-values over all summary, aggregation and combination options "
            "by the Cauchy method (slower, more robust); the three single-option "
            "fields are then unused. FastCCC only."
        ),
    )

    fastccc_pvalue_threshold: Annotated[float, Field(gt=0.0, le=1.0)] = Field(
        default=0.05,
        description="P-value threshold for significance. FastCCC only.",
    )

    fastccc_use_deg: bool = Field(
        default=False,
        description="Filter to DEGs only. FastCCC only.",
    )

    @model_validator(mode="after")
    def _validate_subset(self) -> Self:
        if (self.subset_key is None) != (self.subset_categories is None):
            raise ValueError("Set both subset_key and subset_categories, or neither.")
        if self.subset_categories is not None and not self.subset_categories:
            raise ValueError("subset_categories must name at least one value.")
        return self


class EnrichmentParameters(StrictParameters):
    """Parameters for gene set enrichment analysis"""

    # REQUIRED: Species specification (no default value)
    species: Literal["human", "mouse", "zebrafish"]
    # Must explicitly specify the species for gene set matching:
    # - "human": For human data (genes like CD5L, PTPRC - all uppercase)
    # - "mouse": For mouse data (genes like Cd5l, Ptprc - capitalize format)
    # - "zebrafish": For zebrafish data

    # Method selection
    method: Literal[
        "spatial_enrichmap",
        "pathway_gsea",
        "pathway_ora",
        "pathway_enrichr",
        "pathway_ssgsea",
    ] = Field(
        default="spatial_enrichmap",
        description="'spatial_enrichmap' for spatial patterns. 'pathway_gsea'/'pathway_ora' for standard enrichment.",
    )

    # Gene sets
    gene_sets: Optional[Union[list[str], dict[str, list[str]]]] = (
        None  # Gene sets to analyze
    )
    score_keys: Optional[Union[str, list[str]]] = Field(
        default=None,
        description=(
            "Name of the signature when gene_sets is a single gene list (default "
            "'user_genes'). For pathway_gsea: the adata.var column used as the gene "
            "ranking. A list uses its first element."
        ),
    )

    # Gene set database - choose species-appropriate option
    gene_set_database: Optional[
        Literal[
            "GO_Biological_Process",  # Default (auto-adapts to species)
            "GO_Molecular_Function",  # GO molecular function terms
            "GO_Cellular_Component",  # GO cellular component terms
            "KEGG_Pathways",  # KEGG pathways (species-specific: human=2021, mouse=2019)
            "Reactome_Pathways",  # Reactome pathway database (2022 version)
            "MSigDB_Hallmark",  # MSigDB hallmark gene sets (2020 version)
            "Cell_Type_Markers",  # Cell type marker genes
        ]
    ] = "GO_Biological_Process"

    # Spatial parameters (for spatial_enrichmap)
    spatial_key: str = "spatial"
    n_neighbors: int = Field(
        default=6, gt=0, description="Spatial neighbors for enrichment mapping."
    )
    smoothing: bool = True
    correct_spatial_covariates: bool = True

    # Analysis parameters
    batch_key: Optional[str] = Field(
        default=None,
        description="obs column of batches for per-batch scoring. spatial_enrichmap only.",
    )
    min_genes: int = Field(default=10, gt=0, description="Minimum genes in gene set.")
    max_genes: int = Field(default=500, gt=0, description="Maximum genes in gene set.")

    # Statistical parameters
    pvalue_cutoff: float = Field(
        default=0.05,
        gt=0.0,
        lt=1.0,
        description=(
            "pathway_gsea: FDR q-value cutoff for significant sets (the GSEA "
            "authors suggest 0.25). pathway_enrichr: adjusted p-value cutoff. "
            "pathway_ora: adjusted p-value cutoff for selecting marker genes from "
            "the last find_markers run; pathway significance uses adjusted p < 0.05."
        ),
    )
    adjust_method: Literal["bonferroni", "fdr", "none"] = Field(
        default="fdr",
        description="Multiple-testing correction across gene sets. pathway_ora only.",
    )
    n_permutations: int = Field(
        default=1000, gt=0, description="Permutations for GSEA."
    )
    gsea_reference_group: Optional[str] = Field(
        default=None,
        description=(
            "pathway_gsea signal-to-noise ranking only: the reference level of "
            "the two-group adata.obs['condition'] (or 'group') column. NES > 0 "
            "means enriched in the other group. None = the first category; the "
            "result's comparison field states the direction."
        ),
    )


class CNVParameters(StrictParameters):
    """Copy Number Variation (CNV) analysis parameters model"""

    # Method selection
    method: Literal["infercnvpy", "numbat"] = Field(
        "infercnvpy",
        description="'infercnvpy' for expression-based, 'numbat' requires allele data.",
    )

    # Reference cell specification
    reference_key: str = Field(
        ...,
        description="Column with cell type labels for reference cells.",
    )
    reference_categories: list[str] = Field(
        ...,
        description="Cell types to use as reference (normal) cells.",
    )

    # infercnvpy parameters
    window_size: Annotated[int, Field(gt=0, le=500)] = Field(
        100, description="Genes per CNV window."
    )
    step: Annotated[int, Field(gt=0, le=100)] = Field(
        10, description="Sliding window step size."
    )

    # Analysis options
    exclude_chromosomes: Optional[list[str]] = Field(
        None,
        description=(
            "Chromosomes to exclude, named as in adata.var['chromosome'] (e.g., "
            "['chrX', 'chrY']). None excludes nothing, unlike infercnvpy, whose "
            "default drops chrX and chrY."
        ),
    )
    gene_positions: Literal["auto", "provided", "annotate"] = Field(
        "auto",
        description=(
            "Source of gene chromosome/start/end. 'provided': adata.var columns. "
            "'annotate': bundled Ensembl 110 table for species (GRCh38 or GRCm39), matched "
            "on Ensembl gene ID when var has one, otherwise on gene symbol. "
            "'auto': provided if all three columns exist, otherwise annotate. infercnvpy only."
        ),
    )
    species: Literal["human", "mouse"] = Field(
        "human",
        description="Species of the bundled gene-position table used by gene_positions.",
    )
    exclude_gene_classes: list[GeneClass] = Field(
        default_factory=list,
        description=(
            "Gene classes removed from the CNV input before inference: immunoglobulin "
            "(IGH/IGK/IGL V, D, J and constant genes, JCHAIN, IGLL1, IGLL5), ribosomal "
            "(RPL*/RPS* except RPS6K* and RPS19BP1), mitochondrial (MT-*), hla (HLA-*, "
            "mouse H2-*). Names match case-insensitively. infercnvpy only."
        ),
    )
    exclude_gene_patterns: list[str] = Field(
        default_factory=list,
        description=(
            "Gene-name wildcard patterns removed from the CNV input before inference "
            "(case-sensitive, e.g. ['IGH*', 'MALAT1']). infercnvpy only."
        ),
    )
    query_categories: Optional[list[str]] = Field(
        None,
        description=(
            "Categories of reference_key whose observations are clustered by CNV profile "
            "(cluster_cells=True), e.g. ['tumor_enriched']. Inference still uses every "
            "observation; others get no cnv_clusters label. None clusters all observations."
        ),
    )
    dynamic_threshold: Optional[float] = Field(
        1.5,
        gt=0.0,
        description=(
            "Noise filter: smoothed values below dynamic_threshold times their "
            "standard deviation are set to 0. None disables it. infercnvpy only."
        ),
    )

    # Clustering and visualization options (infercnvpy)
    cluster_cells: bool = Field(False, description="Cluster cells by CNV pattern.")
    dendrogram: bool = Field(
        False,
        description=(
            "Compute a dendrogram of the CNV clusters from the CNV profiles. "
            "Requires cluster_cells=True."
        ),
    )

    # Numbat-specific parameters
    numbat_genome: Literal["hg38", "hg19", "mm10"] = Field(
        "hg38", description="Reference genome. Numbat only."
    )
    numbat_t: Annotated[float, Field(gt=0.0, le=1.0)] = Field(
        1e-5,
        description=(
            "HMM transition probability between copy-number states; larger values "
            "call more, shorter segments (Numbat default 1e-5). Numbat only."
        ),
    )
    numbat_max_entropy: Annotated[float, Field(gt=0.0, le=1.0)] = Field(
        0.8,
        description="Max entropy threshold. 0.8 for spatial, 0.5 for scRNA-seq. Numbat only.",
    )
    numbat_min_cells: Annotated[int, Field(gt=0)] = Field(
        10,
        description=(
            "Minimum cells in a pseudobulk for Numbat to run its HMM on it "
            "(Numbat default 50). Numbat only."
        ),
    )
    numbat_ncores: Annotated[int, Field(gt=0, le=16)] = Field(
        1, description="Number of cores for parallel processing (default: 1)"
    )
    numbat_skip_nj: bool = Field(
        False, description="Skip neighbor-joining tree reconstruction (default: False)"
    )

    @model_validator(mode="after")
    def _validate_infercnvpy_options(self) -> Self:
        if self.method == "numbat" and (
            self.exclude_gene_classes or self.exclude_gene_patterns
        ):
            raise ValueError(
                "exclude_gene_classes and exclude_gene_patterns apply to infercnvpy only."
            )
        if self.query_categories is None:
            return self
        if not self.query_categories:
            raise ValueError("query_categories must name at least one category.")
        if not self.cluster_cells:
            raise ValueError(
                "query_categories applies to CNV clustering; set cluster_cells=True."
            )
        overlap = set(self.query_categories) & set(self.reference_categories)
        if overlap:
            raise ValueError(
                f"query_categories and reference_categories overlap: {sorted(overlap)}."
            )
        return self


class RegistrationParameters(StrictParameters):
    """Spatial registration parameters for aligning multiple tissue slices."""

    method: Literal["paste", "stalign"] = Field(
        "paste",
        description="'paste' for optimal transport, 'stalign' for complex deformations.",
    )
    reference_idx: Optional[int] = Field(
        None,
        ge=0,
        description=(
            "Reference slice for PASTE (0 = source, 1 = target). None = source. "
            "STalign always maps the source onto the target."
        ),
    )

    # PASTE-specific parameters
    paste_alpha: Annotated[float, Field(gt=0, le=1)] = Field(
        0.1,
        description="Spatial vs expression weight. Higher = more spatial. PASTE only.",
    )
    paste_n_components: Annotated[int, Field(gt=0, le=100)] = Field(
        30,
        description=(
            "PCA components for PASTE center alignment, which runs only with "
            "three or more slices; pairwise source-to-target registration "
            "does not use it."
        ),
    )
    paste_numItermax: Annotated[int, Field(gt=0, le=1000)] = Field(
        200,
        description="Maximum iterations for optimal transport solver (default: 200).",
    )

    # STalign-specific parameters
    stalign_image_size: IntPair = Field(
        default_factory=lambda: [128, 128],
        description="Image size for STalign rasterization (height, width).",
    )
    stalign_niter: Annotated[int, Field(gt=0, le=500)] = Field(
        50,
        description=(
            "Number of LDDMM iterations for STalign (default 50 for speed; "
            "STalign's own default is 5000)."
        ),
    )
    stalign_a: Annotated[float, Field(gt=0)] = Field(
        500.0,
        description="Regularization parameter 'a' for STalign (default: 500).",
    )
    stalign_use_expression: bool = Field(
        True,
        description="Use gene expression for STalign intensity (vs uniform).",
    )

    # Common parameters
    use_gpu: bool = Field(
        False,
        description="Use GPU acceleration (PASTE with PyTorch backend, STalign).",
    )


class ConditionComparisonParameters(StrictParameters):
    """Parameters for multi-sample condition comparison analysis.

    This tool compares gene expression between experimental conditions (e.g., Treatment vs Control)
    across multiple biological samples, using proper statistical methods that account for
    sample-level variation.

    Key difference from find_markers:
    - find_markers: Compares cell types/clusters WITHIN a dataset (e.g., T cell vs B cell)
    - compare_conditions: Compares CONDITIONS ACROSS samples (e.g., Treatment vs Control)
    """

    # Required parameters
    condition_key: str = Field(
        ...,
        description="Column with experimental conditions (e.g., 'treatment').",
    )

    condition1: str = Field(
        ...,
        description="First condition (typically experimental/treatment group).",
    )

    condition2: str = Field(
        ...,
        description="Second condition (typically control/reference group).",
    )

    sample_key: str = Field(
        ...,
        description="Column with sample/replicate IDs. Critical for statistical inference.",
    )

    # Optional parameters
    cell_type_key: Optional[str] = Field(
        None,
        description="Cell type column. If provided, analysis is cell type-stratified.",
    )

    method: Literal["pseudobulk"] = Field(
        "pseudobulk",
        description="Pseudobulk aggregation with DESeq2. Requires 2+ samples per condition.",
    )

    n_top_genes: Annotated[int, Field(gt=0, le=500)] = Field(
        50,
        description="Top up- and top down-regulated DEGs to return per comparison.",
    )

    min_cells_per_sample: Annotated[int, Field(gt=0)] = Field(
        10,
        description="Minimum cells per sample for inclusion.",
    )

    min_samples_per_condition: Annotated[int, Field(gt=0)] = Field(
        2,
        description="Minimum samples per condition for DESeq2.",
    )

    padj_threshold: Annotated[float, Field(gt=0, lt=1)] = Field(
        0.05,
        description="Adjusted p-value threshold.",
    )

    log2fc_threshold: Annotated[float, Field(ge=0)] = Field(
        0.0,
        description="Minimum absolute log2 fold change. 0 = no filtering.",
    )
