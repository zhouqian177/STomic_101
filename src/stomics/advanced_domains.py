"""空间域进阶（三期）模块：GraphST 空间域识别与对比。

GraphST（Spatial transcriptomics analysis via graph self-supervised
contrastive learning）基于图自监督对比学习，将基因表达与空间邻接信息编码为
嵌入表示，再聚类识别组织结构域。

与一期 `domains` 模块（squidpy 空间邻接 + Leiden）形成**方法对比**：
- 一期：空间邻接图上的经典图聚类（快、可解释）
- 三期：图对比学习嵌入 + 聚类（深度学习、表达+空间联合表征）

见 docs/reports/11_phase2_summary.md 三期规划（BANKSY / GraphST 空间域）。
"""

from __future__ import annotations

from anndata import AnnData
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score


def run_graphst(
    adata: AnnData,
    n_clusters: int | None = None,
    n_neighbors: int = 3,
    radius: int = 50,
    method: str = "leiden",
    refinement: bool = True,
    seed: int = 42,
    key: str = "graphst_domains",
) -> AnnData:
    """GraphST 空间域识别，结果写入 `adata.obs[key]`。

    Parameters
    ----------
    adata : AnnData
        空间数据（原始计数或一期处理后数据均可，preprocess 内部归一化）。
    n_clusters : int | None
        聚类数；None 时沿用一期 leiden 簇数（若存在），否则默认 10。
    n_neighbors : int
        空间邻接图邻居数（construct_interaction）。
    radius : int
        邻接半径（像素单位，Visium 默认 50）。
    method : str
        聚类方法（"leiden"/"kmeans"/"mclust" 等；mclust 需 R 环境）。
    refinement : bool
        是否做聚类细化（GraphST 的 refinement 步骤）。
    seed : int
        随机种子（GraphST.fix_seed）。
    key : str
        结果写入 obs 的列名。
    """
    import GraphST

    if n_clusters is None:
        n_clusters = (
            int(adata.obs["leiden"].nunique()) if "leiden" in adata.obs else 10
        )
    GraphST.fix_seed(seed)
    GraphST.preprocess(adata)
    GraphST.construct_interaction(adata, n_neighbors=n_neighbors)
    GraphST.get_feature(adata)
    # GraphST 1.1.1 的 clustering 硬编码读取 obsm['emb']，而 get_feature
    # 生成的是 'feat'（图对比学习嵌入），需显式复制为 'emb'
    adata.obsm["emb"] = adata.obsm["feat"]
    GraphST.clustering(
        adata,
        n_clusters=n_clusters,
        radius=radius,
        key=key,
        method=method,
        refinement=refinement,
    )
    # GraphST 1.1.1 的 clustering 结果固定写入 obs['domain']（key 参数未生效），
    # 统一复制到用户指定的 key 列
    if key != "domain" and "domain" in adata.obs:
        adata.obs[key] = adata.obs["domain"]
    adata.obs[key] = adata.obs[key].astype(str)
    return adata


def compare_domains(
    adata: AnnData,
    baseline_key: str = "spatial_domains",
    method_key: str = "graphst_domains",
) -> dict[str, object]:
    """对比一期空间域（baseline）与 GraphST 空间域（method）的一致性。

    使用调整兰德指数（ARI，Adjusted Rand Index）衡量两种分区的相似度；
    ARI=1 完全一致，0 随机水平。

    Returns
    -------
    dict
        ari、两方法的域数等摘要。
    """
    if baseline_key not in adata.obs or method_key not in adata.obs:
        raise ValueError(f"obs 中缺少 {baseline_key!r} 或 {method_key!r} 列")
    ari = float(
        adjusted_rand_score(
            adata.obs[baseline_key].astype(str),
            adata.obs[method_key].astype(str),
        )
    )
    return {
        "ari": round(ari, 4),
        "n_baseline_domains": int(adata.obs[baseline_key].nunique()),
        "n_method_domains": int(adata.obs[method_key].nunique()),
        "n_spots": int(adata.n_obs),
    }


def compare_domains_matrix(
    adata: AnnData,
    keys: list[str] | None = None,
) -> dict[str, object]:
    """多方法空间域/聚类分区对比矩阵（ARI + NMI）。

    对 obs 中的多个分区列（如一期空间域 spatial_domains、GraphST 域
    graphst_domains、表达聚类 leiden 等）两两计算：
    - ARI（调整兰德指数，sklearn）
    - NMI（归一化互信息，sklearn）

    用于多方法对比（四期：因 STAGATE 无法通过 pip/GitHub 安装，
    以「一期空间邻接 Leiden / GraphST / 表达聚类 Leiden」三方法对比替代，
    STAGATE 对比列入待装清单）。

    Parameters
    ----------
    adata : AnnData
        含多个分区列的 AnnData。
    keys : list[str] | None
        参与对比的分区列；None 时自动选取 obs 中的常见分区列
        （leiden / spatial_domains / graphst_domains）。

    Returns
    -------
    dict
        keys、每对分区的 ARI/NMI 表。
    """
    candidates = [
        k for k in ("leiden", "spatial_domains", "graphst_domains") if k in adata.obs
    ]
    if keys is None:
        keys = candidates
    keys = [k for k in keys if k in adata.obs]
    if len(keys) < 2:
        raise ValueError(f"需要至少两个分区列参与对比，当前可用：{keys}")

    pairs: list[dict[str, object]] = []
    for i in range(len(keys)):
        for j in range(i + 1, len(keys)):
            a = adata.obs[keys[i]].astype(str)
            b = adata.obs[keys[j]].astype(str)
            pairs.append(
                {
                    "method_a": keys[i],
                    "method_b": keys[j],
                    "ari": round(float(adjusted_rand_score(a, b)), 4),
                    "nmi": round(float(normalized_mutual_info_score(a, b)), 4),
                }
            )
    return {"keys": keys, "pairs": pairs}


def domains_comparison_summary(adata: AnnData) -> dict[str, object]:
    """返回空间域对比摘要（用于报告）。"""
    if "graphst_domains" not in adata.obs:
        return {"error": "尚未运行 GraphST（run_graphst）"}
    summary = {"graphst_domains": int(adata.obs["graphst_domains"].nunique())}
    if "spatial_domains" in adata.obs:
        summary["comparison"] = compare_domains(adata)
    return summary
