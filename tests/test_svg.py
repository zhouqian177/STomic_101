"""svg 模块测试（Moran's I 空间自相关）。"""

from __future__ import annotations

from anndata import AnnData

from stomics import domains, normalize, svg


def test_moran_i(adata_small: AnnData):
    normalize.normalize(adata_small, n_top_genes=100, seed=42)
    domains.build_spatial_neighbors(adata_small, radius=2.0)
    svg.moran_i(adata_small, alpha=0.05, n_top=5)
    assert "moranI" in adata_small.uns
    assert "moranI_top" in adata_small.uns
    res = adata_small.uns["moranI"]
    assert "I" in res.columns
    assert "pval_norm_fdr_bh" in res.columns
    assert len(adata_small.uns["moranI_top"]) <= 5


def test_svg_summary(adata_small: AnnData):
    normalize.normalize(adata_small, n_top_genes=100, seed=42)
    domains.build_spatial_neighbors(adata_small, radius=2.0)
    svg.moran_i(adata_small, n_top=5)
    summary = svg.svg_summary(adata_small)
    assert summary["n_genes_tested"] > 0
    assert "top_svg" in summary
