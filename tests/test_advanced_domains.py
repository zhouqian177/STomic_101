"""advanced_domains 模块测试（GraphST 空间域，CPU 小规模）。"""

from __future__ import annotations

import numpy as np
from anndata import AnnData

from stomics import advanced_domains, cluster, domains, normalize


def _make_spatial(n_spots: int = 80, n_genes: int = 100, seed: int = 0) -> AnnData:
    """构造合成空间数据（原始计数 + 网格坐标）。"""
    rng = np.random.RandomState(seed)
    X = rng.poisson(3.0, size=(n_spots, n_genes)).astype(np.float32)
    adata = AnnData(X=X)
    side = int(np.ceil(np.sqrt(n_spots)))
    adata.obsm["spatial"] = np.array(
        [[i // side, i % side] for i in range(n_spots)], dtype=float
    )
    return adata


def test_run_graphst():
    """GraphST 应输出空间域标签（obs["graphst_domains"]）。"""
    adata = _make_spatial(n_spots=60, n_genes=80)
    advanced_domains.run_graphst(
        adata, n_clusters=4, method="leiden", refinement=False
    )
    assert "graphst_domains" in adata.obs
    assert adata.obs["graphst_domains"].nunique() >= 2


def test_compare_domains_requires_both():
    """缺少 baseline/method 列时应报错。"""
    adata = _make_spatial()
    try:
        advanced_domains.compare_domains(adata)
        raise AssertionError("应抛出 ValueError")
    except ValueError:
        pass


def test_compare_domains_ari():
    """一期空间域与 GraphST 空间域的 ARI 应可计算。"""
    adata = _make_spatial(n_spots=60, n_genes=80)
    normalize.normalize(adata, n_top_genes=60, seed=42)
    domains.find_domains(adata, resolution=1.0, seed=42, radius=None)
    advanced_domains.run_graphst(
        adata, n_clusters=4, method="leiden", refinement=False
    )
    summary = advanced_domains.compare_domains(adata)
    assert -1.0 <= summary["ari"] <= 1.0
    assert summary["n_baseline_domains"] >= 1


def test_compare_domains_matrix():
    """多方法对比矩阵应输出 ARI/NMI 两两结果。"""
    adata = _make_spatial(n_spots=60, n_genes=80)
    normalize.normalize(adata, n_top_genes=60, seed=42)
    cluster.run_clustering(adata, n_pcs=8, n_neighbors=6, seed=42)
    domains.find_domains(adata, resolution=1.0, seed=42, radius=None)
    matrix = advanced_domains.compare_domains_matrix(adata)
    assert "leiden" in matrix["keys"] and "spatial_domains" in matrix["keys"]
    pair = matrix["pairs"][0]
    assert -1.0 <= pair["ari"] <= 1.0
    assert 0.0 <= pair["nmi"] <= 1.0


def test_compare_domains_matrix_requires_two():
    """少于两个分区列时应报错。"""
    adata = _make_spatial()
    try:
        advanced_domains.compare_domains_matrix(adata, keys=["leiden"])
        raise AssertionError("应抛出 ValueError")
    except ValueError:
        pass
