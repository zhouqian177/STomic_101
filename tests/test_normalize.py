"""normalize 模块测试。"""

from __future__ import annotations

from anndata import AnnData

from stomics import normalize


def test_normalize_adds_hvg(adata_small: AnnData):
    normalize.normalize(adata_small, n_top_genes=100, seed=42)
    assert "highly_variable" in adata_small.var
    n_hvg = int(adata_small.var["highly_variable"].sum())
    assert n_hvg == 100


def test_normalize_summary(adata_small: AnnData):
    normalize.normalize(adata_small, n_top_genes=100)
    summary = normalize.normalize_summary(adata_small)
    assert summary["n_hvg"] == 100
