from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from typing import Literal, overload

import numpy as np
import pandas as pd


def _validate_footprint(footprint: Sequence[float]) -> tuple[float, float]:
    """Validate and unpack the (mean_weight, max_weight) footprint pair."""
    if isinstance(footprint, (str, bytes)) or not isinstance(footprint, Sequence):
        raise TypeError("footprint must be a sequence of two numeric weights, e.g. (0.7, 0.3).")
    if len(footprint) != 2:
        raise ValueError(f"footprint must have length 2, got {len(footprint)}.")
    w_mean, w_max = float(footprint[0]), float(footprint[1])
    if not (math.isfinite(w_mean) and math.isfinite(w_max)):
        raise ValueError("footprint weights must be finite numbers.")
    if w_mean < 0 or w_max < 0 or (w_mean == 0 and w_max == 0):
        raise ValueError("footprint weights must be non-negative and not both zero.")
    return w_mean, w_max


def _validate_cell_types(
    matrix: pd.DataFrame,
    cell_types: Mapping[str, Sequence[str]],
    *,
    min_cell_types: int = 1,
) -> list[str]:
    """Validate matrix and cell_types mapping and return deduplicated marker genes."""
    if not isinstance(matrix, pd.DataFrame):
        raise TypeError(f"matrix must be a pandas.DataFrame, got {type(matrix).__name__}.")
    if not isinstance(cell_types, Mapping) or len(cell_types) < min_cell_types:
        raise ValueError(
            f"cell_types must be a mapping with at least {min_cell_types} cell type(s)."
        )

    unique_genes: list[str] = []
    seen: set[str] = set()
    for cell_type, genes in cell_types.items():
        if isinstance(genes, (str, bytes)) or not isinstance(genes, Sequence):
            raise TypeError(
                f"Marker genes for '{cell_type}' must be a sequence of gene names, "
                f"got {type(genes).__name__}."
            )
        if len(genes) == 0:
            raise ValueError(f"Marker gene list for '{cell_type}' must not be empty.")
        for gene in genes:
            if not isinstance(gene, str):
                raise TypeError(
                    f"Marker gene names for '{cell_type}' must be strings, "
                    f"got {type(gene).__name__}."
                )
            if gene not in seen:
                seen.add(gene)
                unique_genes.append(gene)

    missing_genes = [gene for gene in unique_genes if gene not in matrix.columns]
    if missing_genes:
        raise ValueError(f"Marker genes not found in matrix columns: {missing_genes}")

    return unique_genes


def compute_gene_scores(matrix: pd.DataFrame, genes: Sequence[str]) -> pd.DataFrame:
    """Compute rank-based marker gene scores for each cell.

    For each gene, cells are ranked in descending expression order using minimum
    competition ranking (``method='min', ascending=False``). The gene score is
    defined as ``max_rank / rank``, so the lowest-expressing cells receive a
    score of ``1.0`` and the highest-expressing cell(s) receive ``max_rank``.

    Parameters
    ----------
    matrix : pd.DataFrame
        Cell-by-gene expression count matrix (rows = cells, columns = genes).
    genes : Sequence[str]
        Marker gene column names to score.

    Returns
    -------
    pd.DataFrame
        DataFrame of shape ``(n_cells, n_unique_genes)`` containing gene scores.
    """
    if not isinstance(matrix, pd.DataFrame):
        raise TypeError(f"matrix must be a pandas.DataFrame, got {type(matrix).__name__}.")
    if isinstance(genes, (str, bytes)) or not isinstance(genes, Sequence):
        raise TypeError("genes must be a sequence of gene names.")

    unique_genes = list(dict.fromkeys(genes))
    missing = [gene for gene in unique_genes if gene not in matrix.columns]
    if missing:
        raise ValueError(f"Genes not found in matrix columns: {missing}")

    if matrix.empty or not unique_genes:
        return pd.DataFrame(index=matrix.index, columns=unique_genes, dtype=np.float64)

    rankings = matrix[unique_genes].rank(method="min", ascending=False)
    max_ranks = rankings.max(axis=0)
    return rankings.rdiv(max_ranks, axis=1)


def compute_celltype_scores(
    matrix: pd.DataFrame,
    cell_types: Mapping[str, Sequence[str]],
    footprint: Sequence[float] = (0.7, 0.3),
) -> pd.DataFrame:
    """Compute MGEscore for every cell type across all cells.

    For a cell type with a single marker gene, the cell-type score equals that
    gene's score. For multiple marker genes, the score is a weighted combination
    of the mean and maximum marker gene scores:
    ``footprint[0] * mean(scores) + footprint[1] * max(scores)``.

    Parameters
    ----------
    matrix : pd.DataFrame
        Cell-by-gene expression count matrix (rows = cells, columns = genes).
    cell_types : Mapping[str, Sequence[str]]
        Mapping from cell type name to its marker gene list.
    footprint : Sequence[float], default (0.7, 0.3)
        Two-element sequence ``(w_mean, w_max)`` weighting mean and max marker
        scores when a cell type has more than one marker gene.

    Returns
    -------
    pd.DataFrame
        DataFrame of shape ``(n_cells, n_cell_types)`` containing cell-type scores.
    """
    w_mean, w_max = _validate_footprint(footprint)
    unique_genes = _validate_cell_types(matrix, cell_types, min_cell_types=1)
    cluster_names = list(cell_types.keys())

    if matrix.empty:
        return pd.DataFrame(index=matrix.index, columns=cluster_names, dtype=np.float64)

    gene_scores_df = compute_gene_scores(matrix, unique_genes)
    gene_to_idx = {gene: idx for idx, gene in enumerate(unique_genes)}
    gene_scores_arr = gene_scores_df.to_numpy(dtype=np.float64, copy=False)

    n_cells = len(matrix)
    n_clusters = len(cluster_names)
    cluster_scores = np.empty((n_cells, n_clusters), dtype=np.float64)

    for col_idx, cluster_name in enumerate(cluster_names):
        marker_indices = [gene_to_idx[g] for g in cell_types[cluster_name]]
        if len(marker_indices) == 1:
            cluster_scores[:, col_idx] = gene_scores_arr[:, marker_indices[0]]
        else:
            sub = gene_scores_arr[:, marker_indices]
            cluster_scores[:, col_idx] = (
                sub.mean(axis=1) * w_mean + sub.max(axis=1) * w_max
            )

    return pd.DataFrame(cluster_scores, index=matrix.index, columns=cluster_names)


@overload
def define_celltype(
    matrix: pd.DataFrame,
    cell_types: Mapping[str, Sequence[str]],
    footprint: Sequence[float] = ...,
    times: float = ...,
    threshold: float = ...,
    undefined_label: str = ...,
    return_scores: Literal[False] = ...,
) -> pd.Series: ...


@overload
def define_celltype(
    matrix: pd.DataFrame,
    cell_types: Mapping[str, Sequence[str]],
    footprint: Sequence[float] = ...,
    times: float = ...,
    threshold: float = ...,
    undefined_label: str = ...,
    *,
    return_scores: Literal[True],
) -> tuple[pd.Series, pd.DataFrame]: ...


def define_celltype(
    matrix: pd.DataFrame,
    cell_types: Mapping[str, Sequence[str]],
    footprint: Sequence[float] = (0.7, 0.3),
    times: float = 1.5,
    threshold: float = 3,
    undefined_label: str = "Undefined",
    return_scores: bool = False,
) -> pd.Series | tuple[pd.Series, pd.DataFrame]:
    """Assign a cell type label to each cell in an expression matrix.

    A cell is assigned to its highest-scoring cell type if and only if:
    1. ``top1_score > times * top2_score``, and
    2. ``total_gene_counts > threshold``.

    Otherwise, the cell is labeled with ``undefined_label``.

    Parameters
    ----------
    matrix : pd.DataFrame
        Cell-by-gene expression count matrix (rows = cells, columns = genes).
    cell_types : Mapping[str, Sequence[str]]
        Mapping from cell type name to its marker gene list (at least 2 types).
    footprint : Sequence[float], default (0.7, 0.3)
        Weights ``(w_mean, w_max)`` for multi-marker cell-type score aggregation.
    times : float, default 1.5
        Minimum fold-ratio between the highest and second-highest cell-type scores.
    threshold : float, default 3
        Minimum total transcript count across all genes in ``matrix`` (strictly greater).
    undefined_label : str, default 'Undefined'
        Label assigned to cells failing either significance or count criteria.
    return_scores : bool, default False
        If True, return a ``(labels, scores_df)`` tuple instead of only ``labels``.

    Returns
    -------
    pd.Series or tuple[pd.Series, pd.DataFrame]
        Predicted cell type labels indexed by ``matrix.index`` (and optionally
        the full cell-by-cell-type score DataFrame).
    """
    _validate_footprint(footprint)
    _validate_cell_types(matrix, cell_types, min_cell_types=2)
    times_val = float(times)
    if not math.isfinite(times_val) or times_val < 0:
        raise ValueError(f"times must be a finite non-negative number, got {times}.")

    if matrix.empty:
        empty_labels = pd.Series(dtype=object, index=matrix.index, name="cluster")
        if return_scores:
            empty_scores = pd.DataFrame(
                index=matrix.index, columns=list(cell_types.keys()), dtype=np.float64
            )
            return empty_labels, empty_scores
        return empty_labels

    scores_df = compute_celltype_scores(matrix, cell_types, footprint=footprint)
    scores = scores_df.to_numpy(dtype=np.float64, copy=False)

    best_idx = np.argmax(scores, axis=1)
    top2 = np.partition(scores, -2, axis=1)[:, -2:]
    second_max = top2[:, 0]
    first_max = top2[:, 1]

    total_counts = matrix.sum(axis=1, numeric_only=True).to_numpy(dtype=np.float64, copy=False)
    is_significant = (first_max > times_val * second_max) & (total_counts > threshold)

    cluster_names = np.asarray(scores_df.columns.to_list(), dtype=object)
    labels_arr = np.where(is_significant, cluster_names[best_idx], undefined_label)
    labels = pd.Series(labels_arr, index=matrix.index, name="cluster")

    if return_scores:
        return labels, scores_df
    return labels
