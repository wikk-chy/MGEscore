from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from celltypedefined import (
    compute_celltype_scores,
    compute_gene_scores,
    define_celltype,
    typing_directory,
    typing_matrix,
)
from celltypedefined.cli import main as cli_main

REPO_ROOT = Path(__file__).resolve().parent.parent

DEMO_CELL_TYPES = {
    "B_cells": ["Cd79a", "Bank1"],
    "T_cells": ["St8sia6"],
    "NK_cells": ["Ccl5", "Gzma"],
    "Neutrophils": ["S100a8", "S100a9", "Retnlg"],
    "Macrophages": ["Kcnip4", "Chil3"],
    "Fibroblasts": ["Col3a1", "Col1a2"],
    "Epithelial_cells": ["Sftpb", "Sftpa1"],
    "Endothelial_cells": ["Prickle2", "Cldn5"],
}

CFOS_CELL_TYPES = {
    "OPC": ["Gpr17"],
    "Astrocyte": ["Ntsr2", "Gfap", "Ucma", "Col23a1"],
    "Mural_cells": ["Pdgfrb", "Kcnj8"],
    "Microglia": ["Tmem119", "Cx3cr1", "Mrc1"],
    "Fibroblasts": ["Col1a1"],
    "Inh.neuron": ["Gad1"],
    "Exc.neuron": ["Slc17a6"],
    "Oligodendrocyte": ["Mag"],
    "Wif1+_cells": ["Wif1"],
    "Ependymal": ["Tmem212"],
    "Endothelial_cells": ["Pecam1"],
}


class TestMGEscoreCore(unittest.TestCase):
    def test_gene_and_celltype_scores_exact(self) -> None:
        matrix = pd.DataFrame(
            {
                "G1": [10, 5, 0, 0],
                "G2": [0, 8, 0, 0],
                "G3": [0, 0, 12, 0],
                "Other": [1, 1, 1, 1],
            },
            index=["c0", "c1", "c2", "c3"],
        )
        # Ranks (method='min', ascending=False):
        # G1: [1, 2, 3, 3] -> max=3 -> scores=[3.0, 1.5, 1.0, 1.0]
        # G2: [2, 1, 2, 2] -> max=2 -> scores=[1.0, 2.0, 1.0, 1.0]
        # G3: [2, 2, 1, 2] -> max=2 -> scores=[1.0, 1.0, 2.0, 1.0]
        gene_scores = compute_gene_scores(matrix, ["G1", "G2", "G3"])
        np.testing.assert_allclose(gene_scores["G1"], [3.0, 1.5, 1.0, 1.0])
        np.testing.assert_allclose(gene_scores["G2"], [1.0, 2.0, 1.0, 1.0])
        np.testing.assert_allclose(gene_scores["G3"], [1.0, 1.0, 2.0, 1.0])

        cell_types = {"TypeA": ["G1", "G2"], "TypeB": ["G3"]}
        scores = compute_celltype_scores(matrix, cell_types, footprint=(0.4, 0.6))
        # TypeA c0: 0.4 * mean(3.0, 1.0) + 0.6 * max(3.0, 1.0) = 0.8 + 1.8 = 2.6
        # TypeA c1: 0.4 * mean(1.5, 2.0) + 0.6 * max(1.5, 2.0) = 0.7 + 1.2 = 1.9
        # TypeA c2: 0.4 * 1.0 + 0.6 * 1.0 = 1.0
        # TypeA c3: 1.0
        np.testing.assert_allclose(scores["TypeA"], [2.6, 1.9, 1.0, 1.0])
        np.testing.assert_allclose(scores["TypeB"], [1.0, 1.0, 2.0, 1.0])

        labels, returned_scores = define_celltype(
            matrix, cell_types, footprint=(0.4, 0.6), times=1.5, threshold=2, return_scores=True
        )
        pd.testing.assert_frame_equal(scores, returned_scores)
        # c0: 2.6 > 1.5*1.0 and sum=11 > 2 -> TypeA
        # c1: 1.9 > 1.5*1.0 and sum=14 > 2 -> TypeA
        # c2: 2.0 > 1.5*1.0 and sum=13 > 2 -> TypeB
        # c3: 1.0 <= 1.5*1.0 and sum=1 <= 2 -> Undefined
        self.assertEqual(labels.tolist(), ["TypeA", "TypeA", "TypeB", "Undefined"])

    def test_strict_boundaries_and_total_count_uses_all_genes(self) -> None:
        matrix = pd.DataFrame(
            {
                "A": [1, 0, 0],
                "B": [0, 1, 0],
                "Background": [2, 1, 5],
            },
            index=["c0", "c1", "c2"],
        )
        # A scores: [2, 1, 1], B scores: [1, 2, 1]
        # c0 total=3 (>2), ratio=2.0 (>1.5) -> TypeA
        # c1 total=2 (not >2!) -> Undefined
        # c2 total=5 (>2), ratio=1.0 (not >1.5) -> Undefined
        labels = define_celltype(
            matrix,
            {"TypeA": ["A"], "TypeB": ["B"]},
            times=1.5,
            threshold=2,
        )
        self.assertEqual(labels.tolist(), ["TypeA", "Undefined", "Undefined"])

        # Exact equality on times boundary (2.0 == 2.0 * 1.0) -> Undefined
        labels_exact_times = define_celltype(
            matrix,
            {"TypeA": ["A"], "TypeB": ["B"]},
            times=2.0,
            threshold=0,
        )
        self.assertEqual(labels_exact_times.tolist(), ["Undefined", "Undefined", "Undefined"])

    def test_all_zero_marker_and_shared_marker_and_int_index(self) -> None:
        # Non-contiguous integer index would break old rankings[gene][i] code
        matrix = pd.DataFrame(
            {
                "ZeroGene": [0, 0, 0],
                "Shared": [5, 0, 0],
                "M1": [10, 0, 0],
                "M2": [0, 10, 0],
            },
            index=[100, 205, 310],
        )
        cell_types = {
            "TypeA": ["ZeroGene", "Shared", "M1"],
            "TypeB": ["Shared", "M2"],
        }
        labels = define_celltype(matrix, cell_types, footprint=(0.5, 0.5), times=1.1, threshold=1)
        self.assertEqual(labels.index.tolist(), [100, 205, 310])
        self.assertEqual(labels.loc[205], "TypeB")
        self.assertEqual(labels.loc[310], "Undefined")

    def test_empty_matrix(self) -> None:
        matrix = pd.DataFrame(columns=["A", "B"], dtype=float)
        labels, scores = define_celltype(
            matrix, {"TypeA": ["A"], "TypeB": ["B"]}, return_scores=True
        )
        self.assertEqual(len(labels), 0)
        self.assertEqual(list(scores.columns), ["TypeA", "TypeB"])

    def test_validation_errors(self) -> None:
        matrix = pd.DataFrame({"A": [1, 0], "B": [0, 1]})
        with self.assertRaises(ValueError):
            define_celltype(matrix, {"TypeA": ["A"]})  # <2 cell types
        with self.assertRaises(ValueError):
            define_celltype(matrix, {"TypeA": ["A"], "TypeB": ["MISSING"]})
        with self.assertRaises(ValueError):
            define_celltype(matrix, {"TypeA": [], "TypeB": ["B"]})
        with self.assertRaises(TypeError):
            define_celltype(matrix, {"TypeA": "A", "TypeB": ["B"]})  # type: ignore[dict-item]
        with self.assertRaises(ValueError):
            define_celltype(matrix, {"TypeA": ["A"], "TypeB": ["B"]}, footprint=(0.5,))
        with self.assertRaises(ValueError):
            define_celltype(matrix, {"TypeA": ["A"], "TypeB": ["B"]}, footprint=(-0.1, 1.1))
        with self.assertRaises(ValueError):
            define_celltype(matrix, {"TypeA": ["A"], "TypeB": ["B"]}, times=-1.0)


class TestTypingMatrixAndCLI(unittest.TestCase):
    def test_dataframe_input_not_mutated_and_no_tmp_file(self) -> None:
        df = pd.DataFrame(
            {
                "cell": ["c1", "c2", "c3"],
                "G1": [10, 0, 0],
                "G2": [0, 10, 0],
            }
        )
        original_cols = list(df.columns)
        with tempfile.TemporaryDirectory() as tmpdir:
            csv_path = Path(tmpdir) / "sample.csv"
            df.to_csv(csv_path, index=False)

            res_df = typing_matrix(df, {"A": ["G1"], "B": ["G2"]}, times=1.1, threshold=1)
            res_csv = typing_matrix(csv_path, {"A": ["G1"], "B": ["G2"]}, times=1.1, threshold=1)

            self.assertEqual(list(df.columns), original_cols)
            pd.testing.assert_frame_equal(res_df, res_csv)
            self.assertFalse((Path(tmpdir) / "matrix-cluster-tmp.csv").exists())

    def test_typing_directory_ignores_non_csv_and_cli_runs(self) -> None:
        df = pd.DataFrame(
            {
                "cell": ["c1", "c2", "c3"],
                "G1": [10, 0, 0],
                "G2": [0, 10, 0],
            }
        )
        cell_types = {"TypeA": ["G1"], "TypeB": ["G2"]}
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            in_dir = tmp / "in"
            out_dir = tmp / "out"
            cli_out = tmp / "cli_out"
            in_dir.mkdir()

            df.to_csv(in_dir / "s1.csv", index=False)
            (in_dir / ".DS_Store").write_text("junk", encoding="utf-8")

            outputs = typing_directory(
                in_dir, out_dir, cell_types, times=1.1, threshold=1, save_scores=True
            )
            self.assertEqual(list(outputs.keys()), ["s1.csv"])
            self.assertTrue((out_dir / "s1-cluster.csv").is_file())
            self.assertTrue((out_dir / "s1-scores.csv").is_file())

            # Verify no unnamed extra index column was written
            saved = pd.read_csv(out_dir / "s1-cluster.csv")
            self.assertEqual(list(saved.columns), ["cell", "G1", "G2", "cluster"])

            markers_json = tmp / "markers.json"
            markers_json.write_text(json.dumps(cell_types), encoding="utf-8")
            rc = cli_main(
                [
                    "--input",
                    str(in_dir),
                    "--output",
                    str(cli_out),
                    "--markers",
                    str(markers_json),
                    "--times",
                    "1.1",
                    "--threshold",
                    "1",
                    "--save-scores",
                ]
            )
            self.assertEqual(rc, 0)
            cli_saved = pd.read_csv(cli_out / "s1-cluster.csv")
            pd.testing.assert_frame_equal(saved, cli_saved)


class TestRegressionAgainstExistingResults(unittest.TestCase):
    def test_demo_datasets_exact_match(self) -> None:
        demo_dir = REPO_ROOT / "Demo"
        results_dir = REPO_ROOT / "results"
        if not demo_dir.is_dir() or not results_dir.is_dir():
            self.skipTest("Demo or results directory not present")

        for csv_path in sorted(demo_dir.glob("*.csv")):
            expected_path = results_dir / f"{csv_path.stem}-cluster.csv"
            if not expected_path.is_file():
                continue
            expected = pd.read_csv(expected_path)
            actual = typing_matrix(
                csv_path,
                DEMO_CELL_TYPES,
                footprint=(0.4, 0.6),
                times=1.1,
                threshold=2,
            )
            self.assertEqual(
                actual["cluster"].tolist(),
                expected["cluster"].tolist(),
                msg=f"Mismatch on {csv_path.name}",
            )

    def test_cfos_datasets_exact_match(self) -> None:
        cfos_dir = REPO_ROOT / "_cfos"
        cfos_results_dir = REPO_ROOT / "_cfos_results"
        if not cfos_dir.is_dir() or not cfos_results_dir.is_dir():
            self.skipTest("_cfos or _cfos_results directory not present")

        for csv_path in sorted(cfos_dir.glob("*.csv")):
            expected_path = cfos_results_dir / f"{csv_path.stem}-cluster.csv"
            if not expected_path.is_file():
                continue
            expected = pd.read_csv(expected_path)
            actual = typing_matrix(
                csv_path,
                CFOS_CELL_TYPES,
                footprint=(0.2, 0.8),
                times=1.25,
                threshold=2,
            )
            self.assertEqual(
                actual["cluster"].tolist(),
                expected["cluster"].tolist(),
                msg=f"Mismatch on {csv_path.name}",
            )


if __name__ == "__main__":
    unittest.main()
