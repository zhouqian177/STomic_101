"""多切片整合（二期）模块：PASTE 最优传输对齐（FGW 自实现）。

PASTE（Pairwise Alignment of Spatial Transcriptomics Experiments）基于融合
Gromov-Wasserstein（FGW）最优传输，同时利用共享基因表达与空间坐标将两个切片
对齐（见 docs/04_development_plan.md 二期规划）。

本模块使用 POT（Python Optimal Transport）的 `fused_gromov_wasserstein` 官方
API 实现 PASTE 的数学核心（表达距离 M + 空间距离 C1/C2 + 权重 alpha），
不依赖 paste 包内部实现（paste 1.4.0 与新版 POT 的 line_search 签名不兼容）。

接口：
- `align_two_slices`：两切片 FGW 对齐，返回 spot 匹配矩阵 pi
- `run_paste`：两切片整合，返回拼接后的单一 AnnData（obs 含 slice 标签）
"""

from __future__ import annotations

import numpy as np
from anndata import AnnData
from scipy.spatial.distance import cdist


def _to_dense(x) -> np.ndarray:
    """稀疏矩阵转稠密 ndarray。"""
    import numpy as np

    return np.asarray(x.todense()) if hasattr(x, "todense") else np.asarray(x)


def _fgw_align(
    slice_a: AnnData,
    slice_b: AnnData,
    alpha: float = 0.1,
) -> tuple[np.ndarray, float]:
    """FGW 最优传输对齐核心（POT 官方 API 实现 PASTE 方法）。

    Returns
    -------
    pi : np.ndarray
        spot 匹配矩阵（行 = sliceA spots，列 = sliceB spots）。
    cost : float
        对齐成本。
    """
    import ot

    # 1) 共同基因表达（对数归一化层）
    common = list(slice_a.var_names.intersection(slice_b.var_names))
    xa = _to_dense(slice_a[:, common].X)
    xb = _to_dense(slice_b[:, common].X)

    # 2) 表达距离 M 与空间距离 C1/C2（欧氏距离，各自归一化到 [0,1]）
    m = cdist(xa, xb)
    m = m / m.max() if m.max() > 0 else m
    c1 = cdist(slice_a.obsm["spatial"], slice_a.obsm["spatial"])
    c1 = c1 / c1.max() if c1.max() > 0 else c1
    c2 = cdist(slice_b.obsm["spatial"], slice_b.obsm["spatial"])
    c2 = c2 / c2.max() if c2.max() > 0 else c2

    # 3) 均匀边际分布 + FGW 求解
    p = np.ones(slice_a.n_obs) / slice_a.n_obs
    q = np.ones(slice_b.n_obs) / slice_b.n_obs
    pi = ot.gromov.fused_gromov_wasserstein(
        m, c1, c2, p, q, alpha=alpha, loss_fun="square_loss"
    )
    cost = float(
        ot.gromov.fused_gromov_wasserstein2(
            m, c1, c2, p, q, alpha=alpha, loss_fun="square_loss"
        )
    )
    return pi, cost


def align_two_slices(
    slice_a: AnnData,
    slice_b: AnnData,
    alpha: float = 0.1,
    dissimilarity: str = "kl",  # noqa: ARG001 —— 保留参数名与 PASTE 一致
    use_rep: str | None = None,  # noqa: ARG001
) -> tuple[np.ndarray, float]:
    """PASTE 两切片对齐，返回 (pi, cost)。

    Parameters
    ----------
    slice_a / slice_b : AnnData
        两个切片，需有共同基因与 obsm["spatial"] 坐标。
    alpha : float
        表达（1-alpha）与空间（alpha）之间的权重平衡系数。
    dissimilarity / use_rep
        保留参数（与 paste.pairwise_align 接口一致），当前实现始终使用
        对数归一化表达 + 欧氏距离。

    Returns
    -------
    pi : np.ndarray
        spot 匹配矩阵（行 = sliceA spots，列 = sliceB spots）。
    cost : float
        对齐成本。
    """
    return _fgw_align(slice_a, slice_b, alpha=alpha)


def run_paste(
    adata_list: list[AnnData],
    slice_labels: list[str] | None = None,
    alpha: float = 0.1,
    n_components: int = 15,  # noqa: ARG001 —— 与 paste 接口保持一致，当前拼接不做 NMF
) -> AnnData:
    """整合两个切片为单一 AnnData（obs 含 slice 标签）。

    步骤：
    1. 取两切片共同基因
    2. FGW 对齐（`align_two_slices`），得到 spot 匹配矩阵 pi
    3. 拼接：表达矩阵合并、坐标合并（后一切片按 x 方向偏移避免重叠）、
       obs 增加 slice 标签；pi 矩阵存于 uns["paste_pi"] 供进阶分析

    Parameters
    ----------
    adata_list : list[AnnData]
        两个切片（目前支持两个）。
    slice_labels : list[str] | None
        切片标签（写入 obs["slice"]）；None 时使用 "slice0"/"slice1"。
    alpha : float
        FGW 空间/表达权重系数。
    n_components : int
        保留参数（与 paste.stack_slices_pairwise 对齐，当前实现不使用）。

    Returns
    -------
    AnnData
        拼接后的整合对象（obs 含 slice 标签；obsm["spatial"] 为合并坐标）。
    """
    if len(adata_list) != 2:
        raise ValueError("run_paste 目前仅支持两个切片的整合")
    if slice_labels is None:
        slice_labels = [f"slice{i}" for i in range(len(adata_list))]

    a, b = adata_list
    # 1) 共同基因
    common = list(a.var_names.intersection(b.var_names))
    if not common:
        raise ValueError("两个切片没有共同基因，无法整合")

    # 2) FGW 对齐
    pi, _ = _fgw_align(a[:, common], b[:, common], alpha=alpha)

    # 3) 拼接
    xa = _to_dense(a[:, common].X)
    xb = _to_dense(b[:, common].X)
    merged_x = np.vstack([xa, xb]).astype(np.float32)

    merged = AnnData(
        X=merged_x,
        var=dict(gene_ids=list(common)),
        obs=dict(slice=[slice_labels[0]] * a.n_obs + [slice_labels[1]] * b.n_obs),
    )
    merged.var_names = list(common)
    # 坐标合并：后一切片按 x 方向偏移，避免与前一切片重叠
    shift_x = float(a.obsm["spatial"][:, 0].max() - a.obsm["spatial"][:, 0].min()) + 10.0
    merged.obsm["spatial"] = np.vstack(
        [a.obsm["spatial"], b.obsm["spatial"] + np.array([shift_x, 0.0])]
    )
    merged.uns["paste_alpha"] = alpha
    merged.uns["paste_pi"] = pi
    return merged


def integrate_summary(adata: AnnData) -> dict[str, object]:
    """返回整合摘要（用于报告）。"""
    n_slices = int(adata.obs["slice"].nunique()) if "slice" in adata.obs else 1
    return {
        "n_slices": n_slices,
        "n_spots_total": int(adata.n_obs),
        "n_genes": int(adata.n_vars),
        "spots_per_slice": (
            adata.obs["slice"].value_counts().to_dict() if "slice" in adata.obs else None
        ),
        "alpha": adata.uns.get("paste_alpha"),
        "pi_shape": list(adata.uns.get("paste_pi", np.array([])).shape),
    }
