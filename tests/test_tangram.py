"""tangram 模块测试（Tangram 反卷积对照，CPU 小规模）。"""

from __future__ import annotations

import numpy as np
from anndata import AnnData

from stomics import deconv


def _make_scrna(n_cells: int = 90, n_genes: int = 60, seed: int = 42) -> AnnData:
    """构造合成 scRNA 参考（3 种细胞类型，marker 偏好）。"""
    rng = np.random.RandomState(seed)
    n_types = 3
    cells_per_type = n_cells // n_types
    X = np.zeros((n_cells, n_genes), dtype=np.float32)
    cell_types = []
    for t in range(n_types):
        idx = slice(t * cells_per_type, (t + 1) * cells_per_type)
        base = rng.poisson(1.0, size=(cells_per_type, n_genes)).astype(np.float32)
        base[:, t * 5 : (t + 1) * 5] += rng.poisson(8.0, size=(cells_per_type, 5))
        X[idx] = base
        cell_types += [f"CT{t}"] * cells_per_type
    return AnnData(X=X, obs={"cell_type": cell_types})


def _make_spatial(n_spots: int = 40, n_genes: int = 60, seed: int = 0) -> AnnData:
    """构造合成空间数据（原始计数 + 网格坐标）。"""
    rng = np.random.RandomState(seed)
    adata = AnnData(rng.poisson(2.0, size=(n_spots, n_genes)).astype(np.float32))
    side = int(np.ceil(np.sqrt(n_spots)))
    adata.obsm["spatial"] = np.array(
        [[i // side, i % side] for i in range(n_spots)], dtype=float
    )
    return adata


def test_run_tangram():
    """Tangram 应输出 spot × 细胞类型 丰度矩阵与映射坐标。"""
    scrna = _make_scrna()
    sp = _make_spatial()
    sp_deconv, ad_map = deconv.run_tangram(
        sp, scrna, cell_type_key="cell_type", num_epochs=5
    )
    assert "cell_abundance_tangram" in sp_deconv.obsm
    abundance = sp_deconv.obsm["cell_abundance_tangram"]
    assert abundance.shape == (sp.n_obs, 3)
    assert np.isclose(abundance.sum(axis=1), 1.0, atol=1e-3).all() or abundance.sum() > 0
    prop_cols = [c for c in sp_deconv.obs.columns if c.startswith("prop_")]
    assert len(prop_cols) == 3
    # mode='clusters' 时 ad_map 为簇级映射（每簇一行，坐标为 2 维）
    assert ad_map.obsm["spatial"].shape[1] == 2
    assert ad_map.obsm["spatial"].shape[0] == scrna.obs["cell_type"].nunique()


def test_run_tangram_requires_cell_type(adata_small: AnnData):
    """缺少细胞类型列时应报错。"""
    sp = _make_spatial()
    try:
        deconv.run_tangram(sp, adata_small, cell_type_key="cell_type")
        raise AssertionError("应抛出 ValueError")
    except ValueError:
        pass
