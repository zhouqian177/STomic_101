"""pytest 共享 fixture：合成小规模 AnnData（带空间坐标），不依赖网络。"""

from __future__ import annotations

import numpy as np
import pytest
from anndata import AnnData

# 与内置 marker 库重叠的基因名，便于注释测试
_MARKER_GENES = [
    "Slc17a7", "Gad1", "Gad2", "Mbp", "Mog", "Gfap", "Aqp4",
    "Cx3cr1", "P2ry12", "Tmem119", "Cldn5", "Pecam1", "Foxj1", "Ttr",
]


@pytest.fixture
def adata_small() -> AnnData:
    """200 spots × 300 genes 的合成计数矩阵（泊松分布）+ 网格空间坐标。"""
    rng = np.random.RandomState(42)
    X = rng.poisson(3.0, size=(200, 300)).astype(np.float32)
    var_names = [f"Gene{i}" for i in range(300)]
    var_names[: len(_MARKER_GENES)] = _MARKER_GENES
    adata = AnnData(X=X, var={"gene_ids": var_names})
    adata.var_names = var_names
    # 网格状空间坐标
    side = int(np.ceil(np.sqrt(adata.n_obs)))
    coords = np.array([[i // side, i % side] for i in range(adata.n_obs)], dtype=float)
    adata.obsm["spatial"] = coords
    return adata
