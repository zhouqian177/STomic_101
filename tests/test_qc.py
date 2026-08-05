"""qc 模块测试。"""

from __future__ import annotations

from anndata import AnnData

from stomics import qc


def test_calculate_qc_adds_columns(adata_small: AnnData):
    qc.calculate_qc(adata_small)
    for col in ("total_counts", "n_genes_by_counts", "pct_counts_mt"):
        assert col in adata_small.obs


def test_filter_spots_reduces_obs(adata_small: AnnData):
    qc.calculate_qc(adata_small)
    n_before = adata_small.n_obs
    qc.filter_spots(adata_small, min_counts=1, min_genes=1, max_pct_mt=100.0)
    assert adata_small.n_obs <= n_before
    assert "qc_summary" in adata_small.uns
    assert adata_small.uns["qc_summary"]["spots_before"] == n_before


def test_filter_genes_reduces_vars(adata_small: AnnData):
    # 构造一个只在 5 个 spot 表达的稀有基因，保证能被 min_cells 过滤
    adata_small.X[:, -1] = 0
    adata_small.X[:5, -1] = 10
    qc.calculate_qc(adata_small)
    n_before = adata_small.n_vars
    qc.filter_genes(adata_small, min_cells=50)
    assert adata_small.n_vars == n_before - 1


def test_qc_summary_shape(adata_small: AnnData):
    qc.calculate_qc(adata_small)
    summary = qc.qc_summary(adata_small)
    assert summary["n_spots"] == adata_small.n_obs
    assert summary["n_genes"] == adata_small.n_vars
