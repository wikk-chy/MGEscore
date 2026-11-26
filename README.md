# MGEscore

**Cell Type Definition by Marker Gene Expression**

English | [中文](README_CN.md)

MGEscore is a lightweight, vectorized Python package for rule-based cell type annotation of spatial transcriptomics and single-cell expression count matrices using marker genes.

## Features

- **Fast vectorized scoring**: Uses NumPy and pandas vectorization (only ranks marker genes instead of the full matrix, with zero per-cell Python loops).
- **Clean in-memory execution**: Reads each CSV once and creates no temporary files, making it safe for parallel/batch execution.
- **Flexible API & CLI**: Accepts CSV file paths, directories of CSVs, or in-memory `pandas.DataFrame` objects, plus a ready-to-use command-line interface.
- **Inspectable scores**: Optionally returns or exports the full cell-by-cell-type MGEscore matrix for parameter tuning and quality control.

## Algorithm

Given a cell-by-gene expression matrix $X \in \mathbb{R}^{N \times G}$ and a dictionary mapping each cell type $c \in \{1, \dots, C\}$ to a non-empty list of marker genes $M_c$:

1. **Gene-level rank score**  
   For each marker gene $g$, cells are ranked in descending order of expression using minimum competition ranking (`method='min', ascending=False`), yielding rank $r_{i,g} \ge 1$ for cell $i$. Let $R_g = \max_{1 \le j \le N} r_{j,g}$. The marker gene score is:

   $$s_{i,g} = \frac{R_g}{r_{i,g}} \in [1, R_g]$$

   Cells with the lowest expression (typically `0`) get $s_{i,g} = 1$, while the highest-expressing cell(s) achieve $s_{i,g} = R_g$.

2. **Cell-type score aggregation**  
   With weight pair `footprint` $= (w_{\text{mean}}, w_{\text{max}})$:

   $$S_{i,c} = \begin{cases} s_{i,g}, & \text{if } M_c = \{g\} \\ w_{\text{mean}} \cdot \dfrac{1}{|M_c|}\sum_{g \in M_c} s_{i,g} + w_{\text{max}} \cdot \max_{g \in M_c} s_{i,g}, & \text{if } |M_c| > 1 \end{cases}$$

3. **Significance and count filtering**  
   Let $S_{(1)}$ and $S_{(2)}$ be the highest and second-highest cell-type scores for cell $i$, and let $T_i = \sum_{g=1}^{G} x_{i,g}$ be the cell's total transcript count across all genes in the matrix. Cell $i$ is assigned to $\arg\max_c S_{i,c}$ if and only if:

   $$S_{(1)} > \text{times} \cdot S_{(2)} \quad \text{and} \quad T_i > \text{threshold}$$

   Otherwise, the cell is labeled `Undefined` (configurable via `undefined_label`).

## Installation

Requires Python 3.9+, `numpy`, and `pandas`.

```bash
# Editable install (recommended, also provides the `mgescore` CLI command)
pip install -e .

# Or install dependencies directly
pip install -r requirements.txt
```

## Input Format

Input CSV files should be cell-by-gene count matrices with one cell identifier column (default: `cell`) and one column per gene:

| cell | Agbl1 | Bank1 | Cd79a | Ccl5 | ... |
| --- | ---: | ---: | ---: | ---: | ---: |
| (1.22, 179.81) | 0 | 1 | 0 | 0 | ... |
| (1.34, 167.78) | 0 | 0 | 0 | 0 | ... |

See sample datasets under `Demo/`.

## Quick Start

### 1. Annotate a single CSV file (or DataFrame)

```python
from celltypedefined import typing_matrix

cell_types = {
    "B_cells": ["Cd79a", "Bank1"],
    "T_cells": ["St8sia6"],
    "NK_cells": ["Ccl5", "Gzma"],
    "Neutrophils": ["S100a8", "S100a9", "Retnlg"],
    "Macrophages": ["Kcnip4", "Chil3"],
    "Fibroblasts": ["Col3a1", "Col1a2"],
    "Epithelial_cells": ["Sftpb", "Sftpa1"],
    "Endothelial_cells": ["Prickle2", "Cldn5"],
}

# From a CSV file
annotated_df = typing_matrix(
    "Demo/MS-I-20X.csv",
    cell_types,
    footprint=(0.4, 0.6),
    times=1.1,
    threshold=2,
)
annotated_df.to_csv("results/MS-I-20X-cluster.csv", index=False)

# Also inspect per-cell-type MGEscores
annotated_df, scores_df = typing_matrix(
    "Demo/MS-I-20X.csv",
    cell_types,
    footprint=(0.4, 0.6),
    times=1.1,
    threshold=2,
    return_scores=True,
)
```

You can also pass a `pandas.DataFrame` directly to `typing_matrix` or call `define_celltype(matrix, cell_types, ...)` when working in memory.

### 2. Batch-annotate a directory of CSV files

```python
from celltypedefined import typing_directory

outputs = typing_directory(
    input_dir="Demo",
    output_dir="results",
    cell_types=cell_types,
    footprint=(0.4, 0.6),
    times=1.1,
    threshold=2,
    save_scores=False,
)
```

### 3. Command-Line Interface

Prepare a marker JSON file (e.g., `markers.json`):

```json
{
  "B_cells": ["Cd79a", "Bank1"],
  "T_cells": ["St8sia6"],
  "NK_cells": ["Ccl5", "Gzma"]
}
```

Then run via `mgescore` (after `pip install -e .`) or `python -m celltypedefined`:

```bash
python -m celltypedefined \
  --input Demo \
  --output results \
  --markers markers.json \
  --footprint 0.4 0.6 \
  --times 1.1 \
  --threshold 2 \
  --summary
```

Add `--save-scores` to also export `<stem>-scores.csv` for each input file.

## Parameters

| Parameter | Default | Description |
| --- | --- | --- |
| `input_path` | — | Path to a CSV count matrix or an in-memory `pd.DataFrame`. |
| `cell_types` | — | Dictionary mapping each cell type name to a non-empty list of marker genes (at least 2 cell types). |
| `footprint` | `(0.7, 0.3)` | `(w_mean, w_max)` weights for combining mean and max marker scores when a cell type has multiple markers. Increasing `w_max` emphasizes the strongest single marker; increasing `w_mean` requires broader co-expression across markers. |
| `times` | `1.5` | Minimum ratio `top1_score / top2_score` (strictly greater) required to call a cell type. Higher values produce stricter annotations and more `Undefined` cells. |
| `threshold` | `3` | Minimum total transcript count across all genes in the cell (strictly greater). Filters out low-count background cells. |
| `index_col` | `"cell"` | Cell identifier column name (set to `None` if all columns are gene counts). |
| `cluster_col` | `"cluster"` | Output column name for predicted cell types. |
| `undefined_label` | `"Undefined"` | Label assigned to cells failing the significance or total-count filter. |
| `return_scores` | `False` | When `True`, returns `(annotated_df, scores_df)` with per-cell-type scores. |

## Running Demo & Tests

```bash
# Run demo script on Demo/*.csv
python test.py

# Run unit and regression tests
python -m unittest discover -s tests -v
```

## Project Structure

```text
MGEscore/
├── celltypedefined/
│   ├── __init__.py       # Public package exports
│   ├── utils.py          # Vectorized gene/cell-type scoring and assignment
│   ├── typingcells.py    # Single-file, DataFrame, and directory batch APIs
│   ├── cli.py            # Command-line interface
│   └── __main__.py       # Enables `python -m celltypedefined`
├── Demo/                 # Example spatial transcriptomics count matrices
├── results/              # Example annotated outputs
├── tests/
│   └── test_mgescore.py  # Unit & regression test suite
├── test.py               # Demo runner script
├── pyproject.toml        # Package metadata and CLI entry point
├── requirements.txt      # Minimal runtime dependencies
├── README.md             # English documentation
└── README_CN.md          # Chinese documentation
```
