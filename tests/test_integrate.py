"""integrate 模块测试（PASTE 多切片整合）。"""

from __future__ import annotations

import numpy as np
from anndata import AnnData

from stomics import integrate, normalize


def _make_slice(n_spots: int = 40, seed: int = 0, shift: float = 0.0) -> AnnData:
    """构造合成切片：共享基因 + 网格空间坐标。"""
    rng = np.random.RandomState(seed)
    X = rng.poisson(3.0, size=(n_spots, 60)).astype(np.float32)
    adata = AnnData(X=X)
    side = int(np.ceil(np.sqrt(n_spots)))
    coords = np.array(
        [[i // side + shift, i % side + shift] for i in range(n_spots)], dtype=float
    )
    adata.obsm["spatial"] = coords
    normalize.normalize(adata, n_top_genes=40, seed=42)
    adata.raw = adata
    return adata


def test_align_two_slices():
    """两切片 FGW 对齐应返回 pi 矩阵与 cost。"""
    a = _make_slice(n_spots=40, seed=0, shift=0.0)
    b = _make_slice(n_spots=40, seed=1, shift=5.0)
    pi, cost = integrate.align_two_slices(a, b, alpha=0.1)
    assert pi.shape == (a.n_obs, b.n_obs)
    # pi 为运输计划：非负且总质量守恒（FGW 松弛约束下边际不必完全均匀）
    assert pi.min() >= -1e-6
    assert np.isclose(pi.sum(), 1.0, atol=1e-2)
    assert cost >= 0


def test_run_paste_combines_slices():
    """整合两个切片应得到拼接 AnnData 并带 slice 标签。"""
    a = _make_slice(n_spots=30, seed=0, shift=0.0)
    b = _make_slice(n_spots=30, seed=1, shift=5.0)
    merged = integrate.run_paste([a, b], slice_labels=["ant", "post"], alpha=0.1)
    assert merged.n_obs == a.n_obs + b.n_obs
    assert "slice" in merged.obs
    assert set(merged.obs["slice"]) == {"ant", "post"}
    summary = integrate.integrate_summary(merged)
    assert summary["n_slices"] == 2
    assert summary["spots_per_slice"]["ant"] == 30


def test_run_paste_requires_two_slices():
    """非两个切片应报错。"""
    a = _make_slice()
    try:
        integrate.run_paste([a])
        raise AssertionError("应抛出 ValueError")
    except ValueError:
        pass
