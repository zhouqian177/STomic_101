"""空间域识别模块：基于空间邻接图识别组织结构域（domains）。

方法（Squidpy 社区标准）：
1. `squidpy.gr.spatial_neighbors`：按空间坐标构建邻接图
2. 在空间邻接图上运行 Leiden 聚类 → 得到空间上连续的域（而非表达空间的簇）

注：scanpy 1.11 的 `tl.leiden` 经 legacy 包装后对 squidpy 生成的邻接矩阵
存在类型兼容问题（`get_igraph_from_adjacency` 对 csr_matrix/coo_array 花式索引
返回无 `.ravel` 的对象），故此处直接用 igraph + leidenalg 实现 Leiden 聚类，
结果与 scanpy 语义一致且不依赖其内部实现。

输出写入 adata：
- uns["spatial_neighbors"]：空间邻接图
- obs["spatial_domains"]：空间域标签
"""

from __future__ import annotations

import igraph as ig
import leidenalg
import numpy as np
from anndata import AnnData
from scipy import sparse
from squidpy import gr


def build_spatial_neighbors(adata: AnnData, radius: float | None = None) -> AnnData:
    """构建空间邻接图（squidpy.gr.spatial_neighbors）。

    Parameters
    ----------
    adata : AnnData
        需包含 obsm["spatial"] 坐标。
    radius : float | None
        邻接半径（spot 距离单位）；None 时使用 n_neighs=6 最近邻模式
        （Visium 像素坐标下 radius 需按图像尺度设置，默认最近邻更稳健）。
    """
    gr.spatial_neighbors(
        adata,
        coord_type="generic",
        radius=radius,
        n_neighs=6,
    )
    return adata


def find_domains(
    adata: AnnData,
    resolution: float = 1.0,
    seed: int = 42,
    radius: float | None = None,
    rebuild_neighbors: bool = False,
) -> AnnData:
    """在空间邻接图上执行 Leiden 聚类，识别空间域。

    新增列：obs["spatial_domains"]。
    """
    if rebuild_neighbors or "spatial_neighbors" not in adata.uns:
        build_spatial_neighbors(adata, radius=radius)
    # squidpy 1.8 将邻接矩阵存于 obsp（uns 中的 connectivities_key 指向 obsp 键）
    sn = adata.uns["spatial_neighbors"]
    conn_key = sn.get("connectivities_key", "spatial_connectivities")
    conn = adata.obsp[conn_key]
    # 统一转为 csr 结构，显式取边与权重构建 igraph 加权图
    conn = sparse.csr_matrix(conn)
    sources, targets = conn.nonzero()
    weights = np.asarray(conn[sources, targets]).ravel()
    graph = ig.Graph(n=conn.shape[0], edges=list(zip(sources.tolist(), targets.tolist())))
    graph.es["weight"] = weights
    partition = leidenalg.find_partition(
        graph,
        leidenalg.RBConfigurationVertexPartition,
        resolution_parameter=resolution,
        seed=seed,
        weights="weight",
    )
    adata.obs["spatial_domains"] = [str(m) for m in partition.membership]
    adata.obs["spatial_domains"] = adata.obs["spatial_domains"].astype(str)
    return adata


def domains_summary(adata: AnnData) -> dict[str, object]:
    """返回空间域摘要（用于报告）。"""
    return {
        "n_domains": int(adata.obs["spatial_domains"].nunique()),
        "domain_sizes": adata.obs["spatial_domains"].value_counts().to_dict(),
    }
