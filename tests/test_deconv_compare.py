"""deconv 定量对比测试（Tangram vs cell2location 丰度一致性）。"""

from __future__ import annotations

import numpy as np
from anndata import AnnData

from stomics import deconv


def _make_adata_with_abundances(n_spots=50, n_types=3, seed=0, corr=0.95):
    """构造含两个丰度矩阵（正相关）的 AnnData。"""
    rng = np.random.RandomState(seed)
    a = rng.rand(n_spots, n_types).astype(np.float32)
    noise = rng.rand(n_spots, n_types).astype(np.float32) * (1 - corr)
    b = (a * corr + noise).astype(np.float32)
    b = np.clip(b, 0, None)
    adata = AnnData(np.random.rand(n_spots, 20).astype(np.float32))
    adata.obsm["cell_abundance"] = a
    adata.obsm["cell_abundance_tangram"] = b
    return adata


def test_compare_deconv_correlation():
    """正相关的两个丰度矩阵应得到高 Spearman r。"""
    adata = _make_adata_with_abundances(corr=0.95)
    res = deconv.compare_deconv(adata)
    assert res["n_types"] == 3
    assert res["n_spots"] == adata.n_obs
    assert res["mean_spearman_r"] > 0.5, f"期望高相关，实际 {res['mean_spearman_r']}"


def test_compare_deconv_requires_keys():
    """缺少丰度矩阵键时应报错。"""
    adata = AnnData(np.random.rand(10, 5).astype(np.float32))
    try:
        deconv.compare_deconv(adata)
        raise AssertionError("应抛出 ValueError")
    except ValueError:
        pass


def test_compare_deconv_shape_mismatch():
    """形状不一致时应报错。"""
    adata = _make_adata_with_abundances()
    adata.obsm["cell_abundance_tangram"] = adata.obsm["cell_abundance_tangram"][:, :2]
    try:
        deconv.compare_deconv(adata)
        raise AssertionError("应抛出 ValueError")
    except ValueError:
        pass
