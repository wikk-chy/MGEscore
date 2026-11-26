from __future__ import annotations

from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Literal, overload

import pandas as pd

from .utils import define_celltype


@overload
def typing_matrix(
    input_path: str | Path | pd.DataFrame,
    cell_types: Mapping[str, Sequence[str]],
    footprint: Sequence[float] = ...,
    times: float = ...,
    threshold: float = ...,
    index_col: str | None = ...,
    cluster_col: str = ...,
    undefined_label: str = ...,
    return_scores: Literal[False] = ...,
) -> pd.DataFrame: ...


@overload
def typing_matrix(
    input_path: str | Path | pd.DataFrame,
    cell_types: Mapping[str, Sequence[str]],
    footprint: Sequence[float] = ...,
    times: float = ...,
    threshold: float = ...,
    index_col: str | None = ...,
    cluster_col: str = ...,
    undefined_label: str = ...,
    *,
    return_scores: Literal[True],
) -> tuple[pd.DataFrame, pd.DataFrame]: ...


def typing_matrix(
    input_path: str | Path | pd.DataFrame,
    cell_types: Mapping[str, Sequence[str]],
    footprint: Sequence[float] = (0.7, 0.3),
    times: float = 1.5,
    threshold: float = 3,
    index_col: str | None = "cell",
    cluster_col: str = "cluster",
    undefined_label: str = "Undefined",
    return_scores: bool = False,
) -> pd.DataFrame | tuple[pd.DataFrame, pd.DataFrame]:
    """Annotate cell types for a CSV count matrix or an in-memory DataFrame.

    Parameters
    ----------
    input_path : str | Path | pd.DataFrame
        Path to a cell-by-gene CSV file, or an already-loaded ``pd.DataFrame``.
    cell_types : Mapping[str, Sequence[str]]
        Mapping from cell type name to its marker gene list (at least 2 types).
    footprint : Sequence[float], default (0.7, 0.3)
        Weights ``(w_mean, w_max)`` for multi-marker cell-type score aggregation.
    times : float, default 1.5
        Minimum fold-ratio between the highest and second-highest cell-type scores.
    threshold : float, default 3
        Minimum total transcript count across all genes (strictly greater).
    index_col : str | None, default 'cell'
        Column containing cell identifiers. When ``input_path`` is a DataFrame
        whose index already holds cell IDs, this column is optional.
    cluster_col : str, default 'cluster'
        Name of the appended cell-type annotation column.
    undefined_label : str, default 'Undefined'
        Label assigned to cells failing significance or count criteria.
    return_scores : bool, default False
        If True, return ``(annotated_df, scores_df)`` instead of only ``annotated_df``.

    Returns
    -------
    pd.DataFrame or tuple[pd.DataFrame, pd.DataFrame]
        Copy of the input table with ``cluster_col`` appended (and optionally
        the cell-type score DataFrame).
    """
    if isinstance(input_path, pd.DataFrame):
        df = input_path.copy()
        if index_col is not None and index_col in df.columns:
            matrix = df.set_index(index_col)
        else:
            matrix = df
    else:
        path = Path(input_path)
        df = pd.read_csv(path)
        if index_col is not None:
            if index_col not in df.columns:
                raise ValueError(
                    f"Index column '{index_col}' not found in '{path}'. "
                    f"First columns: {list(df.columns[:10])}"
                )
            matrix = df.set_index(index_col)
        else:
            matrix = df

    if return_scores:
        labels, scores_df = define_celltype(
            matrix,
            cell_types,
            footprint=footprint,
            times=times,
            threshold=threshold,
            undefined_label=undefined_label,
            return_scores=True,
        )
        df[cluster_col] = labels.to_numpy()
        return df, scores_df

    labels = define_celltype(
        matrix,
        cell_types,
        footprint=footprint,
        times=times,
        threshold=threshold,
        undefined_label=undefined_label,
        return_scores=False,
    )
    df[cluster_col] = labels.to_numpy()
    return df


def typing_directory(
    input_dir: str | Path,
    output_dir: str | Path,
    cell_types: Mapping[str, Sequence[str]],
    footprint: Sequence[float] = (0.7, 0.3),
    times: float = 1.5,
    threshold: float = 3,
    index_col: str | None = "cell",
    cluster_col: str = "cluster",
    undefined_label: str = "Undefined",
    suffix: str = "-cluster.csv",
    save_scores: bool = False,
) -> dict[str, Path]:
    """Batch-annotate all CSV matrices inside a directory.

    Parameters
    ----------
    input_dir : str | Path
        Directory containing ``*.csv`` cell-by-gene expression matrices.
    output_dir : str | Path
        Directory where annotated CSV files will be written (created if absent).
    cell_types : Mapping[str, Sequence[str]]
        Mapping from cell type name to its marker gene list.
    footprint : Sequence[float], default (0.7, 0.3)
        Weights ``(w_mean, w_max)`` for multi-marker cell-type score aggregation.
    times : float, default 1.5
        Minimum fold-ratio between top-1 and top-2 cell-type scores.
    threshold : float, default 3
        Minimum total transcript count across all genes (strictly greater).
    index_col : str | None, default 'cell'
        Column containing cell identifiers.
    cluster_col : str, default 'cluster'
        Name of the appended cell-type annotation column.
    undefined_label : str, default 'Undefined'
        Label assigned to unclassified cells.
    suffix : str, default '-cluster.csv'
        Output filename suffix appended to each input file's stem.
    save_scores : bool, default False
        If True, also write ``<stem>-scores.csv`` containing cell-type scores.

    Returns
    -------
    dict[str, Path]
        Mapping from input CSV filename to the generated annotated CSV path.
    """
    in_path = Path(input_dir)
    if not in_path.is_dir():
        raise NotADirectoryError(f"Input directory not found: '{in_path}'")

    out_path = Path(output_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    csv_files = sorted(p for p in in_path.glob("*.csv") if p.is_file())
    outputs: dict[str, Path] = {}

    for csv_file in csv_files:
        out_file = out_path / f"{csv_file.stem}{suffix}"
        if save_scores:
            result_df, scores_df = typing_matrix(
                csv_file,
                cell_types,
                footprint=footprint,
                times=times,
                threshold=threshold,
                index_col=index_col,
                cluster_col=cluster_col,
                undefined_label=undefined_label,
                return_scores=True,
            )
            result_df.to_csv(out_file, index=False)
            scores_file = out_path / f"{csv_file.stem}-scores.csv"
            scores_df.to_csv(scores_file, index=True)
        else:
            result_df = typing_matrix(
                csv_file,
                cell_types,
                footprint=footprint,
                times=times,
                threshold=threshold,
                index_col=index_col,
                cluster_col=cluster_col,
                undefined_label=undefined_label,
                return_scores=False,
            )
            result_df.to_csv(out_file, index=False)
        outputs[csv_file.name] = out_file

    return outputs
