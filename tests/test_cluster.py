"""cluster 模块测试。"""

from __future__ import annotations

from anndata import AnnData

from stomics import cluster, normalize


def test_run_clustering(adata_small: AnnData):
    normalize.normalize(adata_small, n_top_genes=100, seed=42)
    cluster.run_clustering(
        adata_small,
        n_pcs=10,
        n_neighbors=8,
        leiden_resolution=0.5,
        seed=42,
    )
    assert "leiden" in adata_small.obs
    assert "X_pca" in adata_small.obsm
    assert "X_umap" in adata_small.obsm
    assert adata_small.obs["leiden"].nunique() >= 1


def test_cluster_reproducible(adata_small: AnnData):
    """固定种子下聚类结果应可复现。"""
    adata_1 = adata_small.copy()
    normalize.normalize(adata_1, n_top_genes=100, seed=42)
    cluster.run_clustering(adata_1, n_pcs=10, n_neighbors=8, seed=42)
    labels_1 = adata_1.obs["leiden"].tolist()

    adata_2 = adata_small.copy()
    normalize.normalize(adata_2, n_top_genes=100, seed=42)
    cluster.run_clustering(adata_2, n_pcs=10, n_neighbors=8, seed=42)
    labels_2 = adata_2.obs["leiden"].tolist()
    assert labels_1 == labels_2


def test_cluster_summary(adata_small: AnnData):
    normalize.normalize(adata_small, n_top_genes=100, seed=42)
    cluster.run_clustering(adata_small, n_pcs=10, n_neighbors=8, seed=42)
    summary = cluster.cluster_summary(adata_small)
    assert summary["n_clusters"] >= 1
