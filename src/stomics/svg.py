"""空间可变基因（SVG）模块：基于 Moran's I 全局空间自相关识别空间模式基因。

方法：`squidpy.gr.spatial_autocorr(mode="moran")`，在空间邻接图上计算每个基因的
Moran's I 统计量与 FDR 校正 p 值。Moran's I 显著且为正 → 表达存在空间聚集模式。
"""

from __future__ import annotations

import numpy as np
from anndata import AnnData
from scipy import sparse
from squidpy import gr


def moran_i(
    adata: AnnData,
    alpha: float = 0.05,
    n_top: int = 20,
    use_raw: bool = True,
    n_perms: int = 100,
    max_genes: int = 2000,
) -> AnnData:
    """计算 Moran's I，结果写入 adata.uns["moranI"]。

    Parameters
    ----------
    adata : AnnData
        需已构建空间邻接图（uns["spatial_neighbors"]）。
    alpha : float
        FDR 显著性阈值。
    n_top : int
        报告用 top SVG 数量（结果表写入 uns["moranI_top"]）。
    use_raw : bool
        是否使用 .raw（对数归一化表达）计算。
    n_perms : int
        置换检验次数（全基因组时 1000 次过慢，学习场景默认 100）。
    max_genes : int
        参与计算的基因数上限：按表达丰度取 top 基因
        （Moran's I 对低表达基因统计功效低，且全基因组计算代价高）。
    """
    use_raw_ok = use_raw and adata.raw is not None
    x = adata.raw.X if use_raw_ok else adata.X
    # 过滤零方差基因（Moran's I 对常量表达基因无定义，scanpy 内部会除零）
    mean = np.asarray(x.mean(axis=0)).ravel()
    if sparse.issparse(x):
        sq_mean = np.asarray(x.multiply(x).mean(axis=0)).ravel()
    else:
        sq_mean = np.asarray((x**2).mean(axis=0)).ravel()
    var = sq_mean - mean**2
    keep_idx = np.where((var > 0) & (mean > 0))[0]
    # 在可计算基因中按表达丰度取 top max_genes
    rank = np.argsort(mean[keep_idx])[::-1][:max_genes]
    genes = adata.var_names[keep_idx[rank]]
    gr.spatial_autocorr(
        adata,
        mode="moran",
        genes=genes,
        n_perms=n_perms,
        use_raw=use_raw_ok,
        seed=42,
    )
    res = adata.uns["moranI"].sort_values("I", ascending=False)
    # squidpy >=1.8 的 FDR 校正 p 值列名为 pval_norm_fdr_bh
    res["significant"] = res["pval_norm_fdr_bh"] < alpha
    adata.uns["moranI"] = res
    adata.uns["moranI_top"] = res[res["significant"]].head(n_top).copy()
    return adata


def svg_summary(adata: AnnData) -> dict[str, object]:
    """返回 SVG 摘要（用于报告）。"""
    res = adata.uns.get("moranI")
    if res is None:
        return {"error": "尚未运行 moran_i"}
    n_sig = int(res["significant"].sum())
    return {
        "n_genes_tested": int(len(res)),
        "n_significant_svg": n_sig,
        "top_svg": res[res["significant"]].head(10).index.tolist(),
    }
