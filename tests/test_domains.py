"""domains 模块测试。"""

from __future__ import annotations

from anndata import AnnData

from stomics import domains, normalize


def test_build_spatial_neighbors(adata_small: AnnData):
    normalize.normalize(adata_small, n_top_genes=100, seed=42)
    domains.build_spatial_neighbors(adata_small, radius=2.0)
    assert "spatial_neighbors" in adata_small.uns
    assert "spatial" in adata_small.obsm


def test_find_domains(adata_small: AnnData):
    normalize.normalize(adata_small, n_top_genes=100, seed=42)
    domains.find_domains(adata_small, resolution=1.0, seed=42, radius=2.0)
    assert "spatial_domains" in adata_small.obs
    assert adata_small.obs["spatial_domains"].nunique() >= 1


def test_domains_summary(adata_small: AnnData):
    normalize.normalize(adata_small, n_top_genes=100, seed=42)
    domains.find_domains(adata_small, resolution=1.0, seed=42, radius=2.0)
    summary = domains.domains_summary(adata_small)
    assert summary["n_domains"] >= 1
