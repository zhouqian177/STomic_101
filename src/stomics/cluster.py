"""降维聚类模块：PCA → 邻居图 → UMAP → Leiden 聚类。

输出写入 adata：
- obsm["X_pca"] / obsm["X_umap"]
- uns["neighbors"] / uns["leiden"]
- obs["leiden"]：表达空间聚类标签
"""

from __future__ import annotations

from anndata import AnnData
from scanpy import pp, tl


def run_clustering(
    adata: AnnData,
    n_pcs: int = 30,
    n_neighbors: int = 15,
    leiden_resolution: float = 0.5,
    seed: int = 42,
    use_hvg: bool = True,
) -> AnnData:
    """执行标准降维聚类流程（随机种子固定以保证可复现）。"""
    if use_hvg and "highly_variable" in adata.var:
        adata_hvg = adata[:, adata.var["highly_variable"]].copy()
    else:
        adata_hvg = adata
    pp.pca(adata_hvg, n_comps=n_pcs, random_state=seed, svd_solver="arpack")
    pp.neighbors(adata_hvg, n_neighbors=n_neighbors, n_pcs=n_pcs, random_state=seed)
    tl.umap(adata_hvg, random_state=seed)
    tl.leiden(adata_hvg, resolution=leiden_resolution, random_state=seed, key_added="leiden")
    # 将 PCA/UMAP/邻居图/聚类结果写回原对象
    adata.obsm["X_pca"] = adata_hvg.obsm["X_pca"]
    adata.obsm["X_umap"] = adata_hvg.obsm["X_umap"]
    adata.uns["neighbors"] = adata_hvg.uns["neighbors"]
    adata.uns["leiden"] = adata_hvg.uns["leiden"]
    adata.obs["leiden"] = adata_hvg.obs["leiden"].astype(str)
    adata.uns["pca"] = adata_hvg.uns.get("pca", {})
    return adata


def cluster_summary(adata: AnnData) -> dict[str, object]:
    """返回聚类摘要（用于报告）。"""
    return {
        "n_clusters": int(adata.obs["leiden"].nunique()),
        "leiden_resolution": float(
            adata.uns.get("leiden", {}).get("params", {}).get("resolution", 0.5)
        ),
        "cluster_sizes": adata.obs["leiden"].value_counts().to_dict(),
    }
