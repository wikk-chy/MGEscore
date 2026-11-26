# MGEscore

**基于 Marker 基因表达排名的细胞类型注释工具（Cell Type Definition by Marker Gene Expression）**

[English](README.md) | 中文

MGEscore 是一个轻量、全向量化的 Python 工具包，用于根据已知的 Marker 基因集合对空间转录组或单细胞基因表达计数矩阵进行快速细胞类型注释。

## 核心特性

- **全向量化加速**：基于 NumPy / pandas 向量化实现，仅对 Marker 基因计算排名，彻底消除逐细胞 Python 循环，大规模矩阵下速度提升数十至数百倍。
- **纯内存处理，无临时文件**：每个 CSV 仅读取一次，不再生成 `matrix-cluster-tmp.csv` 临时文件，天然支持多进程/并发批处理。
- **灵活的调用方式**：支持 CSV 文件路径、目录批量处理、`pandas.DataFrame` 内存对象以及命令行（CLI）调用。
- **可导出细胞类型打分**：支持 `return_scores=True` / `--save-scores`，便于检查每个细胞在各候选类型上的 MGEscore，辅助参数调优与质控。

## 算法原理

给定细胞 × 基因表达计数矩阵 $X \in \mathbb{R}^{N \times G}$ 以及细胞类型到 Marker 基因列表的映射 $\{c \mapsto M_c\}_{c=1}^{C}$：

1. **基因水平排名打分（Gene Score）**  
   对每个 Marker 基因 $g$，按表达量从高到低进行最小竞争排名（`method='min', ascending=False`），得到细胞 $i$ 的排名 $r_{i,g} \ge 1$。记该基因的最大排名为 $R_g = \max_{1 \le j \le N} r_{j,g}$，则基因打分为：

   $$s_{i,g} = \frac{R_g}{r_{i,g}} \in [1, R_g]$$

   表达量最低（通常为 `0`）的细胞得分为 $1$，表达量最高的细胞得分为 $R_g$。

2. **细胞类型综合打分（Cell-Type Score）**  
   给定权重参数 `footprint` $= (w_{\text{mean}}, w_{\text{max}})$：

   $$S_{i,c} = \begin{cases} s_{i,g}, & \text{若 } M_c = \{g\} \\ w_{\text{mean}} \cdot \dfrac{1}{|M_c|}\sum_{g \in M_c} s_{i,g} + w_{\text{max}} \cdot \max_{g \in M_c} s_{i,g}, & \text{若 } |M_c| > 1 \end{cases}$$

3. **显著性与总表达量过滤**  
   记细胞 $i$ 在所有候选细胞类型中的最高分为 $S_{(1)}$、次高分为 $S_{(2)}$，该细胞在矩阵所有基因上的总转录本计数为 $T_i = \sum_{g=1}^{G} x_{i,g}$。当且仅当满足以下两个条件时，将其注释为最高分对应的细胞类型 $\arg\max_c S_{i,c}$：

   $$S_{(1)} > \text{times} \cdot S_{(2)} \quad \text{且} \quad T_i > \text{threshold}$$

   否则标记为 `Undefined`（可通过 `undefined_label` 自定义）。

## 安装

依赖 Python 3.9+、`numpy` 与 `pandas`。

```bash
# 可编辑安装（推荐，同时注册 `mgescore` 命令行工具）
pip install -e .

# 或直接安装依赖
pip install -r requirements.txt
```

## 输入数据格式

输入为细胞 × 基因计数矩阵 CSV，包含细胞标识列（默认为 `cell`）以及各基因计数列：

| cell | Agbl1 | Bank1 | Cd79a | Ccl5 | ... |
| --- | ---: | ---: | ---: | ---: | ---: |
| (1.22, 179.81) | 0 | 1 | 0 | 0 | ... |
| (1.34, 167.78) | 0 | 0 | 0 | 0 | ... |

示例数据见 `Demo/` 目录。

## 快速上手

### 1. 单文件或 DataFrame 注释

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

# 直接传入 CSV 路径
annotated_df = typing_matrix(
    "Demo/MS-I-20X.csv",
    cell_types,
    footprint=(0.4, 0.6),
    times=1.1,
    threshold=2,
)
annotated_df.to_csv("results/MS-I-20X-cluster.csv", index=False)

# 同时获取各细胞类型的 MGEscore 矩阵
annotated_df, scores_df = typing_matrix(
    "Demo/MS-I-20X.csv",
    cell_types,
    footprint=(0.4, 0.6),
    times=1.1,
    threshold=2,
    return_scores=True,
)
```

也可以直接向 `typing_matrix` 传入已加载的 `pandas.DataFrame`，或使用 `define_celltype(matrix, cell_types, ...)` 直接获取细胞类型 `pd.Series`。

### 2. 批量注释整个目录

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

### 3. 命令行使用（CLI）

先准备 JSON 格式的 Marker 配置文件（如 `markers.json`）：

```json
{
  "B_cells": ["Cd79a", "Bank1"],
  "T_cells": ["St8sia6"],
  "NK_cells": ["Ccl5", "Gzma"]
}
```

使用 `mgescore`（`pip install -e .` 后可用）或 `python -m celltypedefined` 运行：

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

添加 `--save-scores` 可同步导出 `<文件名>-scores.csv` 打分矩阵。

## 参数说明

| 参数 | 默认值 | 说明 |
| --- | --- | --- |
| `input_path` | — | 输入 CSV 文件路径，或已加载的 `pd.DataFrame`。 |
| `cell_types` | — | 细胞类型到 Marker 基因列表的字典（至少包含 2 种细胞类型）。 |
| `footprint` | `(0.7, 0.3)` | 多 Marker 基因聚合权重 `(w_mean, w_max)`。增大 `w_max` 更依赖最显著单个 Marker；增大 `w_mean` 更强调多个 Marker 的共表达。 |
| `times` | `1.5` | 最高分与次高分的最小倍数比（严格大于）。值越大注释越严格，`Undefined` 比例越高。 |
| `threshold` | `3` | 单细胞在所有基因上的最小总计数阈值（严格大于），用于过滤低信号背景细胞。 |
| `index_col` | `"cell"` | 细胞 ID 列名（若矩阵不包含 ID 列可设为 `None`）。 |
| `cluster_col` | `"cluster"` | 输出的细胞类型注释列名。 |
| `undefined_label` | `"Undefined"` | 未通过显著性或计数过滤的细胞标签。 |
| `return_scores` | `False` | 设为 `True` 时返回 `(annotated_df, scores_df)` 二元组。 |

## 运行示例与测试

```bash
# 运行 Demo 示例脚本
python test.py

# 运行单元测试与结果一致性回归测试
python -m unittest discover -s tests -v
```

## 目录结构

```text
MGEscore/
├── celltypedefined/
│   ├── __init__.py       # 包公共接口导出
│   ├── utils.py          # 向量化基因/细胞类型打分与注释核心算法
│   ├── typingcells.py    # 单文件、DataFrame 及目录批处理封装
│   ├── cli.py            # 命令行入口
│   └── __main__.py       # 支持 `python -m celltypedefined`
├── Demo/                 # 示例空间转录组计数矩阵
├── results/              # 示例注释结果
├── tests/
│   └── test_mgescore.py  # 单元测试与回归测试
├── test.py               # 示例运行脚本
├── pyproject.toml        # 打包配置与 CLI 入口声明
├── requirements.txt      # 运行依赖
├── README.md             # 英文文档
└── README_CN.md          # 中文文档
```
