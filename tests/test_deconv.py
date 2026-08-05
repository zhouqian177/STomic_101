"""deconv 模块测试（cell2location 反卷积，CPU 小规模快速训练）。"""

from __future__ import annotations

import numpy as np
from anndata import AnnData

from stomics import deconv


def _make_scrna(n_cells: int = 150, n_genes: int = 80, seed: int = 42) -> AnnData:
    """构造合成 scRNA 参考：5 种细胞类型，各类型有 marker 基因偏好。"""
    rng = np.random.RandomState(seed)
    n_types = 5
    cells_per_type = n_cells // n_types
    X = np.zeros((n_cells, n_genes), dtype=np.float32)
    cell_types = []
    for t in range(n_types):
        idx = slice(t * cells_per_type, (t + 1) * cells_per_type)
        # 该类型的前 6 个基因高表达（作为 marker）
        base = rng.poisson(1.0, size=(cells_per_type, n_genes)).astype(np.float32)
        base[:, t * 6 : (t + 1) * 6] += rng.poisson(8.0, size=(cells_per_type, 6))
        X[idx] = base
        cell_types += [f"CT{t}"] * cells_per_type
    adata = AnnData(X=X, obs={"cell_type": cell_types})
    # cell2location 需要原始计数（不做归一化/对数变换）
    return adata


def _make_spatial(n_spots: int = 40, n_genes: int = 80, seed: int = 0) -> AnnData:
    """构造合成空间数据（与参考共享基因）。"""
    rng = np.random.RandomState(seed)
    X = rng.poisson(2.0, size=(n_spots, n_genes)).astype(np.float32)
    adata = AnnData(X=X)
    side = int(np.ceil(np.sqrt(n_spots)))
    adata.obsm["spatial"] = np.array(
        [[i // side, i % side] for i in range(n_spots)], dtype=float
    )
    # cell2location 需要原始计数（不做归一化/对数变换）
    return adata


def test_prepare_reference():
    """RegressionModel 应能估计参考表达谱（regression_weights）。"""
    scrna = _make_scrna(n_cells=100, n_genes=60)
    ref = deconv.prepare_reference(scrna, cell_type_key="cell_type", max_epochs=3)
    assert "regression_weights" in ref.uns


def test_run_deconvolution():
    """Cell2location 反卷积应输出 spot × 细胞类型 的丰度矩阵。"""
    scrna = _make_scrna(n_cells=120, n_genes=60)
    ref = deconv.prepare_reference(scrna, cell_type_key="cell_type", max_epochs=3)
    sp = _make_spatial(n_spots=30, n_genes=60)
    sp = deconv.run_deconvolution(sp, ref, max_epochs=3)
    assert "cell_abundance" in sp.obsm
    abundance = sp.obsm["cell_abundance"]
    n_types = sp.obs["cell_type"].nunique() if "cell_type" in sp.obs else 5
    assert abundance.shape == (sp.n_obs, n_types) or abundance.shape[1] >= 2
    prop_cols = [c for c in sp.obs.columns if c.startswith("prop_")]
    assert len(prop_cols) == abundance.shape[1]
    summary = deconv.deconv_summary(sp)
    assert summary["n_spots"] == sp.n_obs


def test_deconv_requires_reference(adata_small: AnnData):
    """缺少参考表达谱时应报错。"""
    import pytest

    with pytest.raises(ValueError):
        deconv.run_deconvolution(adata_small, adata_small)
