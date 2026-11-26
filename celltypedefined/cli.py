from __future__ import annotations

import argparse
import json
from collections.abc import Sequence
from pathlib import Path

from .typingcells import typing_matrix


def _load_markers(markers_path: Path) -> dict[str, list[str]]:
    with markers_path.open("r", encoding="utf-8") as fh:
        data = json.load(fh)
    if not isinstance(data, dict):
        raise ValueError(
            f"Marker file '{markers_path}' must contain a JSON object mapping "
            "cell types to marker gene lists."
        )
    return data


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="mgescore",
        description="MGEscore: Annotate cell types from marker gene expression matrices.",
    )
    parser.add_argument(
        "-i",
        "--input",
        required=True,
        type=Path,
        help="Input CSV file or directory containing CSV count matrices.",
    )
    parser.add_argument(
        "-o",
        "--output",
        required=True,
        type=Path,
        help="Output CSV file (for single-file input) or output directory.",
    )
    parser.add_argument(
        "-m",
        "--markers",
        required=True,
        type=Path,
        help="Path to JSON file mapping cell type names to lists of marker genes.",
    )
    parser.add_argument(
        "--footprint",
        nargs=2,
        type=float,
        default=[0.7, 0.3],
        metavar=("W_MEAN", "W_MAX"),
        help="Weights for mean and max marker scores when a cell type has >1 marker (default: 0.7 0.3).",
    )
    parser.add_argument(
        "--times",
        type=float,
        default=1.5,
        help="Minimum ratio between top-1 and top-2 cell-type scores (default: 1.5).",
    )
    parser.add_argument(
        "--threshold",
        type=float,
        default=3.0,
        help="Minimum total transcript count per cell, strictly greater (default: 3.0).",
    )
    parser.add_argument(
        "--index-col",
        default="cell",
        help="Column name containing cell identifiers (default: cell).",
    )
    parser.add_argument(
        "--cluster-col",
        default="cluster",
        help="Column name for predicted cell types (default: cluster).",
    )
    parser.add_argument(
        "--undefined-label",
        default="Undefined",
        help="Label for cells failing significance or count criteria (default: Undefined).",
    )
    parser.add_argument(
        "--save-scores",
        action="store_true",
        help="Also save cell-by-cell-type MGEscore tables (<stem>-scores.csv).",
    )
    parser.add_argument(
        "--summary",
        action="store_true",
        help="Print predicted cell type counts for each processed file.",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    cell_types = _load_markers(args.markers)
    input_path: Path = args.input
    output_path: Path = args.output

    if input_path.is_dir():
        csv_files = sorted(p for p in input_path.glob("*.csv") if p.is_file())
        if not csv_files:
            parser.error(f"No CSV files found in directory: '{input_path}'")
        output_path.mkdir(parents=True, exist_ok=True)
        file_pairs = [(f, output_path / f"{f.stem}-cluster.csv") for f in csv_files]
    elif input_path.is_file():
        if output_path.is_dir() or output_path.suffix.lower() != ".csv":
            output_path.mkdir(parents=True, exist_ok=True)
            out_file = output_path / f"{input_path.stem}-cluster.csv"
        else:
            output_path.parent.mkdir(parents=True, exist_ok=True)
            out_file = output_path
        file_pairs = [(input_path, out_file)]
    else:
        parser.error(f"Input path does not exist: '{input_path}'")

    for in_file, out_file in file_pairs:
        if args.save_scores:
            result_df, scores_df = typing_matrix(
                in_file,
                cell_types,
                footprint=tuple(args.footprint),
                times=args.times,
                threshold=args.threshold,
                index_col=args.index_col,
                cluster_col=args.cluster_col,
                undefined_label=args.undefined_label,
                return_scores=True,
            )
            result_df.to_csv(out_file, index=False)
            scores_file = out_file.with_name(f"{in_file.stem}-scores.csv")
            scores_df.to_csv(scores_file, index=True)
        else:
            result_df = typing_matrix(
                in_file,
                cell_types,
                footprint=tuple(args.footprint),
                times=args.times,
                threshold=args.threshold,
                index_col=args.index_col,
                cluster_col=args.cluster_col,
                undefined_label=args.undefined_label,
                return_scores=False,
            )
            result_df.to_csv(out_file, index=False)

        print(f"Saved {out_file} ({len(result_df)} cells)")
        if args.summary:
            counts = result_df[args.cluster_col].value_counts()
            for label, count in counts.items():
                print(f"  {label}: {count}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
