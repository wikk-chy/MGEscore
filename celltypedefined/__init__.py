"""MGEscore: Cell type annotation from marker gene expression matrices."""

from .typingcells import typing_directory, typing_matrix
from .utils import compute_celltype_scores, compute_gene_scores, define_celltype

__all__ = [
    "compute_celltype_scores",
    "compute_gene_scores",
    "define_celltype",
    "typing_directory",
    "typing_matrix",
]
__version__ = "0.2.0"
