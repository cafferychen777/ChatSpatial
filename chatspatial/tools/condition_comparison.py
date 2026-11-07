"""
Multi-sample condition comparison analysis for spatial transcriptomics data.

This module implements pseudobulk differential expression analysis for comparing
experimental conditions (e.g., Treatment vs Control) across biological samples.
"""

from typing import TYPE_CHECKING, Optional, Union

if TYPE_CHECKING:
    import anndata as ad

import numpy as np
import pandas as pd
from scipy import sparse

from ..models.analysis import (
    CellTypeComparisonResult,
    ConditionComparisonResult,
    DEGene,
)
from ..models.data import ConditionComparisonParameters
from ..spatial_mcp_adapter import ToolContext
from ..utils import validate_obs_column
from ..utils.adata_utils import (
    annotation_candidate,
    get_raw_data_source,
    shallow_copy_adata,
    store_analysis_metadata,
)
from ..utils.dependency_manager import require_module
from ..utils.device_utils import allocated_cpu_count
from ..utils.exceptions import (
    DataError,
    DependencyError,
    ParameterError,
    ProcessingError,
)
from ..utils.mcp_utils import suppress_output
from ..utils.results_export import export_analysis_result


async def compare_conditions(
    data_id: str,
    ctx: ToolContext,
    params: ConditionComparisonParameters,
) -> ConditionComparisonResult:
    """Compare experimental conditions across multiple biological samples.

    This function performs pseudobulk differential expression analysis using DESeq2.
    It aggregates cells by sample, then compares conditions (e.g., Treatment vs Control).

    Optionally, analysis can be stratified by cell type to identify cell type-specific
    condition effects.

    Args:
        data_id: Dataset ID
        ctx: Tool context for data access and logging
        params: Condition comparison parameters

    Returns:
        ConditionComparisonResult with differential expression results

    Example:
        # Global comparison (all cells)
        compare_conditions(
            data_id="data1",
            condition_key="treatment",
            condition1="Drug",
            condition2="Control",
            sample_key="patient_id"
        )

        # Cell type stratified comparison
        compare_conditions(
            data_id="data1",
            condition_key="treatment",
            condition1="Drug",
            condition2="Control",
            sample_key="patient_id",
            cell_type_key="cell_type"
        )
    """
    # Get data
    adata = await ctx.get_adata(data_id)

    # Validate required columns
    validate_obs_column(adata, params.condition_key, "Condition")
    validate_obs_column(adata, params.sample_key, "Sample")
    if params.cell_type_key is not None:
        validate_obs_column(adata, params.cell_type_key, "Cell type")

    # Validate conditions exist
    unique_conditions = adata.obs[params.condition_key].unique()
    if params.condition1 not in unique_conditions:
        raise ParameterError(
            f"Condition '{params.condition1}' not found in '{params.condition_key}'.\n"
            f"Available conditions: {list(unique_conditions)}"
        )
    if params.condition2 not in unique_conditions:
        raise ParameterError(
            f"Condition '{params.condition2}' not found in '{params.condition_key}'.\n"
            f"Available conditions: {list(unique_conditions)}"
        )

    # Filter to only the two conditions of interest
    mask = adata.obs[params.condition_key].isin([params.condition1, params.condition2])
    adata_filtered = shallow_copy_adata(adata[mask])

    # Detect and drop cells with NaN in sample_key or condition_key
    # groupby silently ignores NaN, which would miscount samples/conditions.
    nan_mask = (
        adata_filtered.obs[params.sample_key].isna()
        | adata_filtered.obs[params.condition_key].isna()
    )
    n_nan = int(nan_mask.sum())
    if n_nan > 0:
        adata_filtered = shallow_copy_adata(adata_filtered[~nan_mask])
        await ctx.warning(
            f"Dropped {n_nan} cells with missing values in "
            f"'{params.sample_key}' or '{params.condition_key}'."
        )
        if adata_filtered.n_obs == 0:
            raise DataError(
                "No cells remain after removing missing values in "
                f"'{params.sample_key}' / '{params.condition_key}'."
            )

    await ctx.info(
        f"Comparing {params.condition1} vs {params.condition2}: "
        f"{adata_filtered.n_obs} cells from {adata_filtered.obs[params.sample_key].nunique()} samples"
    )

    # Get raw counts (required for DESeq2)
    # require_integer_counts=True raises DataError if no integer counts found
    # Read-only: pseudobulk sums slice it and never write in place.
    raw_result = get_raw_data_source(
        adata_filtered,
        prefer_complete_genes=True,
        require_integer_counts=True,
        copy_raw=False,
    )
    raw_X, var_names = raw_result.X, raw_result.var_names

    # Validate each sample maps to exactly one condition, then count per condition
    sample_condition_map = _validate_sample_condition_mapping(
        adata_filtered.obs, params.sample_key, params.condition_key
    )
    n_samples_cond1 = (sample_condition_map == params.condition1).sum()
    n_samples_cond2 = (sample_condition_map == params.condition2).sum()

    await ctx.info(
        f"Sample distribution: {params.condition1}={n_samples_cond1}, "
        f"{params.condition2}={n_samples_cond2}"
    )

    # Check minimum samples requirement
    if n_samples_cond1 < params.min_samples_per_condition:
        raise DataError(
            f"Insufficient samples for {params.condition1}: {n_samples_cond1} "
            f"(minimum: {params.min_samples_per_condition})"
        )
    if n_samples_cond2 < params.min_samples_per_condition:
        raise DataError(
            f"Insufficient samples for {params.condition2}: {n_samples_cond2} "
            f"(minimum: {params.min_samples_per_condition})"
        )

    results_key = f"condition_comparison_{params.condition1}_vs_{params.condition2}"

    # Determine analysis mode
    if params.cell_type_key is None:
        # Global analysis (all cells together)
        result, full_results_df = await _run_global_comparison(
            adata_filtered,
            raw_X,
            var_names,
            ctx,
            params,
            data_id=data_id,
            results_key=results_key,
        )
    else:
        # Cell type stratified analysis
        result, full_results_df = await _run_stratified_comparison(
            adata_filtered,
            raw_X,
            var_names,
            ctx,
            params,
            data_id=data_id,
            n_samples_condition1=int(n_samples_cond1),
            n_samples_condition2=int(n_samples_cond2),
            results_key=results_key,
        )

    # Publish the completed comparison onto a fresh candidate. Pseudobulk
    # computation remains read-only, and metadata/export failures cannot leave
    # half-written summary and gene-level tables in the managed dataset.
    result_adata = annotation_candidate(adata)
    result_adata.uns[results_key] = {
        "comparison": result.comparison,
        "method": result.method,
        "statistics": result.statistics,
    }

    # Store full gene-level DE results as DataFrame for export
    de_results_key = f"{results_key}_de_results"
    uns_keys = [results_key]
    if full_results_df is not None and len(full_results_df) > 0:
        result_adata.uns[de_results_key] = full_results_df
        uns_keys.append(de_results_key)

    # Store metadata for provenance — use comparison-specific analysis_name
    # so multiple comparisons on the same dataset don't overwrite each other's
    # provenance and export index entries.
    analysis_name = results_key  # e.g. "condition_comparison_A_vs_B"
    store_analysis_metadata(
        result_adata,
        analysis_name=analysis_name,
        method="pseudobulk_deseq2",
        parameters={
            "condition_key": params.condition_key,
            "condition1": params.condition1,
            "condition2": params.condition2,
            "sample_key": params.sample_key,
            "cell_type_key": params.cell_type_key,
        },
        results_keys={"uns": uns_keys},
        statistics=result.statistics,
    )

    # Export results for reproducibility
    export_analysis_result(result_adata, data_id, analysis_name)

    await ctx.set_adata(data_id, result_adata)

    return result


def _validate_sample_condition_mapping(
    obs: pd.DataFrame,
    sample_key: str,
    condition_key: str,
) -> pd.Series:
    """Validate that each sample maps to exactly one condition.

    Returns:
        Series mapping sample_id -> condition (one per sample).

    Raises:
        DataError: If any sample has cells with conflicting conditions.
    """
    conditions_per_sample = obs.groupby(sample_key)[condition_key].nunique()
    mixed = conditions_per_sample[conditions_per_sample > 1]
    if len(mixed) > 0:
        examples = ", ".join(f"'{s}'" for s in list(mixed.index[:5]))
        raise DataError(
            f"Samples have cells with multiple conditions in '{condition_key}': "
            f"{examples}. Each sample must belong to exactly one condition. "
            f"Check your metadata or use a different sample_key."
        )
    return obs.groupby(sample_key)[condition_key].first()


def _create_pseudobulk(
    adata: "ad.AnnData",
    raw_X: Union[np.ndarray, sparse.spmatrix],
    var_names: pd.Index,
    sample_key: str,
    condition_key: str,
    cell_type: Optional[str] = None,
    cell_type_key: Optional[str] = None,
    min_cells_per_sample: int = 10,
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, int]]:
    """Create pseudobulk count matrix by aggregating cells per sample.

    Args:
        adata: AnnData object
        raw_X: Raw count matrix
        var_names: Gene names
        sample_key: Column for sample identification
        condition_key: Column for condition
        cell_type: Specific cell type to filter (optional)
        cell_type_key: Column for cell type (required if cell_type is provided)
        min_cells_per_sample: Minimum cells required per sample

    Returns:
        Tuple of (counts_df, metadata_df, cell_counts)
    """
    # Build working obs/count views without mutating or deep-copying AnnData.
    if cell_type is not None and cell_type_key is not None:
        ct_mask = (adata.obs[cell_type_key] == cell_type).to_numpy()
        obs_work = adata.obs.loc[ct_mask, [sample_key, condition_key]]
        raw_X_work = raw_X[ct_mask]
    else:
        obs_work = adata.obs[[sample_key, condition_key]]
        raw_X_work = raw_X

    # Validate and get the unique condition per sample
    sample_condition_map = _validate_sample_condition_mapping(
        obs_work, sample_key, condition_key
    )

    # Group by sample; .indices already provides integer positional indices.
    sample_groups = obs_work.groupby(sample_key).indices

    pseudobulk_data = []
    metadata_list = []
    cell_counts = {}

    for sample_id, int_idx in sample_groups.items():
        n_cells = len(int_idx)
        if n_cells < min_cells_per_sample:
            continue

        # Sum counts (handles both sparse and dense matrices)
        sample_counts = (
            np.asarray(raw_X_work[int_idx].sum(axis=0)).flatten().astype(np.int64)
        )

        # Get validated condition for this sample
        condition = sample_condition_map[sample_id]

        pseudobulk_data.append(sample_counts)
        metadata_list.append(
            {
                "sample_id": sample_id,
                "condition": condition,
            }
        )
        cell_counts[str(sample_id)] = n_cells

    if len(pseudobulk_data) == 0:
        raise DataError(
            f"No samples have >= {min_cells_per_sample} cells. "
            "Try lowering min_cells_per_sample."
        )

    # Create DataFrames
    sample_ids = [m["sample_id"] for m in metadata_list]
    counts_df = pd.DataFrame(
        np.vstack(pseudobulk_data),
        index=sample_ids,
        columns=var_names,
    )
    metadata_df = pd.DataFrame(metadata_list).set_index("sample_id")

    return counts_df, metadata_df, cell_counts


def _run_deseq2(
    counts_df: pd.DataFrame,
    metadata_df: pd.DataFrame,
    condition1: str,
    condition2: str,
    n_top_genes: int = 50,
    padj_threshold: float = 0.05,
    log2fc_threshold: float = 0.0,
) -> tuple[list[DEGene], list[DEGene], int, pd.DataFrame, int, int]:
    """Run DESeq2 analysis on pseudobulk data.

    Args:
        counts_df: Pseudobulk count matrix
        metadata_df: Sample metadata with condition column
        condition1: First condition (experimental)
        condition2: Second condition (reference/control)
        n_top_genes: Number of top genes to return
        padj_threshold: Adjusted p-value threshold for significance
        log2fc_threshold: Log2 fold change threshold

    Returns:
        Tuple of (top_upregulated, top_downregulated, n_significant,
        results_df, n_upregulated, n_downregulated)
    """
    dds = require_module(
        "pydeseq2",
        "pydeseq2.dds",
        feature="Condition comparison with DESeq2",
    )
    ds = require_module(
        "pydeseq2",
        "pydeseq2.ds",
        feature="Condition comparison with DESeq2",
    )
    default_inference = require_module(
        "pydeseq2",
        "pydeseq2.default_inference",
        feature="Condition comparison with DESeq2",
    )
    DeseqDataSet = dds.DeseqDataSet
    DeseqStats = ds.DeseqStats

    # PyDESeq2 otherwise starts one worker per core of the machine, which on a
    # cluster node is far more than the job was allocated. DeseqStats builds
    # its own default inference, so both steps receive this one.
    inference = default_inference.DefaultInference(n_cpus=allocated_cpu_count())

    with suppress_output():
        # Create DESeq2 dataset
        dds = DeseqDataSet(
            counts=counts_df,
            metadata=metadata_df,
            design_factors="condition",
            inference=inference,
        )

        # Run DESeq2 pipeline
        dds.deseq2()

        # Get results (condition1 vs condition2)
        stat_res = DeseqStats(
            dds,
            contrast=["condition", condition1, condition2],
            inference=inference,
        )
        stat_res.summary()

    results_df = stat_res.results_df.dropna(subset=["padj"])

    # Filter by thresholds
    sig_mask = (results_df["padj"] < padj_threshold) & (
        np.abs(results_df["log2FoldChange"]) > log2fc_threshold
    )
    n_significant = sig_mask.sum()

    # Separate upregulated and downregulated
    upregulated = results_df[
        (results_df["padj"] < padj_threshold)
        & (results_df["log2FoldChange"] > log2fc_threshold)
    ].sort_values("padj")

    downregulated = results_df[
        (results_df["padj"] < padj_threshold)
        & (results_df["log2FoldChange"] < -log2fc_threshold)
    ].sort_values("padj")

    # A fold change is only interpretable beside the expression it is a ratio
    # of: doubling a gene at 5 counts and one at 5000 are not the same finding.
    condition_labels = metadata_df["condition"]
    mean_expression = {
        condition: counts_df.loc[(condition_labels == condition).values].mean()
        for condition in (condition1, condition2)
    }

    def _mean_for(condition: str, gene: object) -> Optional[float]:
        series = mean_expression[condition]
        if gene not in series.index:
            return None
        value = float(series[gene])
        return value if np.isfinite(value) else None

    # Convert to DEGene objects (vectorized, 10x faster than iterrows)
    def df_to_degenes(df: pd.DataFrame, n: int) -> list[DEGene]:
        df_head = df.head(n)
        return [
            DEGene(
                gene=str(idx),
                log2fc=lfc,
                pvalue=pv,
                padj=pa,
                mean_expr_condition1=_mean_for(condition1, idx),
                mean_expr_condition2=_mean_for(condition2, idx),
            )
            for idx, lfc, pv, pa in zip(
                df_head.index,
                df_head["log2FoldChange"].values,
                df_head["pvalue"].values,
                df_head["padj"].values,
                strict=True,
            )
        ]

    top_up = df_to_degenes(upregulated, n_top_genes)
    top_down = df_to_degenes(downregulated, n_top_genes)

    n_upregulated = len(upregulated)
    n_downregulated = len(downregulated)

    return (
        top_up,
        top_down,
        int(n_significant),
        results_df,
        n_upregulated,
        n_downregulated,
    )


async def _run_global_comparison(
    adata: "ad.AnnData",
    raw_X: Union[np.ndarray, sparse.spmatrix],
    var_names: pd.Index,
    ctx: ToolContext,
    params: ConditionComparisonParameters,
    data_id: str = "",
    results_key: str = "",
) -> tuple[ConditionComparisonResult, pd.DataFrame]:
    """Run global comparison (all cells, no cell type stratification).

    Args:
        adata: Filtered AnnData object
        raw_X: Raw count matrix
        var_names: Gene names
        ctx: Tool context
        params: Comparison parameters

    Returns:
        Tuple of (ConditionComparisonResult, full gene-level results_df)
    """

    # Create pseudobulk
    counts_df, metadata_df, _cell_counts = _create_pseudobulk(
        adata,
        raw_X,
        var_names,
        sample_key=params.sample_key,
        condition_key=params.condition_key,
        min_cells_per_sample=params.min_cells_per_sample,
    )

    # Check sample distribution
    cond_counts = metadata_df["condition"].value_counts()
    n_cond1 = cond_counts.get(params.condition1, 0)
    n_cond2 = cond_counts.get(params.condition2, 0)

    min_spc = params.min_samples_per_condition
    if n_cond1 < min_spc or n_cond2 < min_spc:
        raise DataError(
            f"DESeq2 requires at least {min_spc} samples per condition. "
            f"Found: {params.condition1}={n_cond1}, {params.condition2}={n_cond2}"
        )

    await ctx.info(
        f"Created {len(counts_df)} pseudobulk samples "
        f"({params.condition1}={n_cond1}, {params.condition2}={n_cond2})"
    )

    # Run DESeq2
    try:
        top_up, top_down, n_significant, results_df, n_up, n_down = _run_deseq2(
            counts_df,
            metadata_df,
            condition1=params.condition1,
            condition2=params.condition2,
            n_top_genes=params.n_top_genes,
            padj_threshold=params.padj_threshold,
            log2fc_threshold=params.log2fc_threshold,
        )
    except DependencyError:
        raise
    except Exception as e:
        raise ProcessingError(f"DESeq2 analysis failed: {e}") from e

    await ctx.info(f"Found {n_significant} significant DE genes")

    # Build result
    comparison = f"{params.condition1} vs {params.condition2}"

    return (
        ConditionComparisonResult(
            data_id=data_id,
            method="pseudobulk",
            comparison=comparison,
            condition_key=params.condition_key,
            condition1=params.condition1,
            condition2=params.condition2,
            sample_key=params.sample_key,
            cell_type_key=None,
            n_samples_condition1=n_cond1,
            n_samples_condition2=n_cond2,
            global_n_significant=n_significant,
            global_top_upregulated=top_up,
            global_top_downregulated=top_down,
            cell_type_results=None,
            results_key=results_key,
            statistics={
                "analysis_type": "global",
                "n_pseudobulk_samples": len(counts_df),
                "n_significant_genes": n_significant,
                "n_upregulated": n_up,
                "n_downregulated": n_down,
            },
        ),
        results_df,
    )


async def _run_stratified_comparison(
    adata: "ad.AnnData",
    raw_X: Union[np.ndarray, sparse.spmatrix],
    var_names: pd.Index,
    ctx: ToolContext,
    params: ConditionComparisonParameters,
    data_id: str = "",
    n_samples_condition1: int = 0,
    n_samples_condition2: int = 0,
    results_key: str = "",
) -> tuple[ConditionComparisonResult, Optional[pd.DataFrame]]:
    """Run cell type stratified comparison.

    Args:
        adata: Filtered AnnData object
        raw_X: Raw count matrix
        var_names: Gene names
        ctx: Tool context
        params: Comparison parameters

    Returns:
        Tuple of (ConditionComparisonResult, combined gene-level results_df or None)
    """

    cell_types = adata.obs[params.cell_type_key].unique()
    await ctx.info(f"Found {len(cell_types)} cell types")

    min_spc = params.min_samples_per_condition
    cell_type_results: list[CellTypeComparisonResult] = []
    per_ct_results_dfs: list[pd.DataFrame] = []
    total_significant = 0

    for ct in cell_types:
        ct_mask = adata.obs[params.cell_type_key] == ct
        n_cells_ct = ct_mask.sum()

        if n_cells_ct < params.min_cells_per_sample * 2:
            await ctx.warning(
                f"Skipping {ct}: only {n_cells_ct} cells "
                f"(need {params.min_cells_per_sample * 2})"
            )
            continue

        try:
            # Create pseudobulk for this cell type
            counts_df, metadata_df, _cell_counts = _create_pseudobulk(
                adata,
                raw_X,
                var_names,
                sample_key=params.sample_key,
                condition_key=params.condition_key,
                cell_type=ct,
                cell_type_key=params.cell_type_key,
                min_cells_per_sample=params.min_cells_per_sample,
            )

            # Check sample distribution
            cond_counts = metadata_df["condition"].value_counts()
            n_cond1 = cond_counts.get(params.condition1, 0)
            n_cond2 = cond_counts.get(params.condition2, 0)

            if n_cond1 < min_spc or n_cond2 < min_spc:
                await ctx.warning(
                    f"Skipping {ct}: insufficient samples "
                    f"({params.condition1}={n_cond1}, {params.condition2}={n_cond2}, "
                    f"minimum={min_spc})"
                )
                continue

            # Run DESeq2
            top_up, top_down, n_significant, results_df, _, _ = _run_deseq2(
                counts_df,
                metadata_df,
                condition1=params.condition1,
                condition2=params.condition2,
                n_top_genes=params.n_top_genes,
                padj_threshold=params.padj_threshold,
                log2fc_threshold=params.log2fc_threshold,
            )

            total_significant += n_significant

            # Collect gene-level results with cell type label
            ct_df = results_df.copy()
            ct_df["cell_type"] = str(ct)
            per_ct_results_dfs.append(ct_df)

            # Count cells per condition for this cell type
            ct_adata = adata[ct_mask]
            n_cells_cond1 = (
                ct_adata.obs[params.condition_key] == params.condition1
            ).sum()
            n_cells_cond2 = (
                ct_adata.obs[params.condition_key] == params.condition2
            ).sum()

            cell_type_results.append(
                CellTypeComparisonResult(
                    cell_type=str(ct),
                    n_cells_condition1=int(n_cells_cond1),
                    n_cells_condition2=int(n_cells_cond2),
                    n_samples_condition1=int(n_cond1),
                    n_samples_condition2=int(n_cond2),
                    n_significant_genes=n_significant,
                    top_upregulated=top_up,
                    top_downregulated=top_down,
                )
            )

            await ctx.info(
                f"{ct}: {n_significant} significant genes "
                f"({len(top_up)} up, {len(top_down)} down)"
            )

        except DependencyError:
            raise
        except Exception as e:
            await ctx.warning(f"Analysis failed for {ct}: {e}")
            continue

    if not cell_type_results:
        raise ProcessingError(
            "No cell types had sufficient samples for DESeq2 analysis. "
            "Try lowering min_cells_per_sample or min_samples_per_condition."
        )

    comparison = f"{params.condition1} vs {params.condition2}"

    # Combine per-cell-type gene-level results into one DataFrame
    combined_df = pd.concat(per_ct_results_dfs, axis=0) if per_ct_results_dfs else None

    return (
        ConditionComparisonResult(
            data_id=data_id,
            method="pseudobulk",
            comparison=comparison,
            condition_key=params.condition_key,
            condition1=params.condition1,
            condition2=params.condition2,
            sample_key=params.sample_key,
            cell_type_key=params.cell_type_key,
            n_samples_condition1=n_samples_condition1,
            n_samples_condition2=n_samples_condition2,
            global_n_significant=None,
            global_top_upregulated=None,
            global_top_downregulated=None,
            cell_type_results=cell_type_results,
            results_key=results_key,
            statistics={
                "analysis_type": "cell_type_stratified",
                "n_cell_types_analyzed": len(cell_type_results),
                "total_significant_hits": total_significant,
                "cell_types_with_de_genes": len(
                    [r for r in cell_type_results if r.n_significant_genes > 0]
                ),
            },
        ),
        combined_df,
    )
