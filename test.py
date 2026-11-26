"""Demo script: run MGEscore cell-type annotation on all CSV files in Demo/."""

from __future__ import annotations

from pathlib import Path

from celltypedefined import typing_matrix

CELL_TYPES = {
    "B_cells": ["Cd79a", "Bank1"],
    "T_cells": ["St8sia6"],
    "NK_cells": ["Ccl5", "Gzma"],
    "Neutrophils": ["S100a8", "S100a9", "Retnlg"],
    "Macrophages": ["Kcnip4", "Chil3"],
    "Fibroblasts": ["Col3a1", "Col1a2"],
    "Epithelial_cells": ["Sftpb", "Sftpa1"],
    "Endothelial_cells": ["Prickle2", "Cldn5"],
}


def main() -> None:
    demo_dir = Path("Demo")
    output_dir = Path("results")
    output_dir.mkdir(parents=True, exist_ok=True)

    for csv_path in sorted(demo_dir.glob("*.csv")):
        result_df = typing_matrix(
            csv_path,
            CELL_TYPES,
            footprint=(0.4, 0.6),
            times=1.1,
            threshold=2,
        )
        out_path = output_dir / f"{csv_path.stem}-cluster.csv"
        result_df.to_csv(out_path, index=False)
        print(f"Processed {csv_path.name} -> {out_path} ({len(result_df)} cells)")
        print(result_df["cluster"].value_counts().to_string())
        print()


if __name__ == "__main__":
    main()
