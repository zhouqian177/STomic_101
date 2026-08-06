"""空间通讯（四期）模块：LIANA 空间模式配受体分析。

LIANA 空间分析（`liana.mt.sp`）将配受体交互纳入**空间邻域上下文**，
评估交互的空间共定位/共表达模式——区别于二期/三期的非空间整体富集分析
（rank_aggregate 只考虑表达比例，不利用空间坐标）。

流程：
1. `liana.mt.rank_aggregate`：非空间配受体富集（作为空间分析输入）
2. `liana.mt.sp.bivariate`：空间双变量分析——在空间邻域内计算配受体
   共表达的局部/全局模式（基于 Misty 空间建模框架）

见 docs/reports/15_phase3_summary.md 四期规划（LIANA 空间模式通讯）。
"""

from __future__ import annotations

from anndata import AnnData


def run_spatial_liana(
    adata: AnnData,
    groupby: str = "cell_type",
    resource_name: str = "mouseconsensus",
    connectivity_key: str = "spatial_connectivities",
    n_perms: int = 100,
    seed: int = 42,
    key_added: str = "liana_spatial",
) -> AnnData:
    """LIANA 空间双变量通讯分析，结果写入 `adata.uns[key_added]`。

    Parameters
    ----------
    adata : AnnData
        空间数据（含 groupby 列与空间邻接图 obsp[connectivity_key]）。
    groupby : str
        细胞类型列名。
    resource_name : str
        OmniPath 配受体资源（小鼠数据用 "mouseconsensus"）。
    connectivity_key : str
        空间邻接图键（obsp 中的键；不存在时自动用 squidpy 构建 k=6 最近邻）。
    n_perms : int
        空间置换检验次数。
    seed : int
        随机种子。
    key_added : str
        空间分析结果写入 adata.uns 的键名。

    Returns
    -------
    AnnData
        写入空间分析结果（local/global 表）的 adata。
    """
    import liana.mt as mt

    if groupby not in adata.obs.columns:
        raise ValueError(f"obs 缺少列 {groupby!r}，请先完成细胞类型注释")
    # 空间邻接图（无则自动构建）
    if connectivity_key not in adata.obsp:
        from squidpy import gr

        gr.spatial_neighbors(adata, coord_type="generic", n_neighs=6)
    # 组装 Misty 空间数据（配受体视图，基于 OmniPath 资源）→ 空间双变量分析。
    # lrMistyData 构建的视图名为 intra（受体视图）/ extra（配体视图），
    # bivariate 需通过 x_mod/y_mod 指定参与空间双变量分析的视图（Misty 要求）。
    mdata = mt.sp.lrMistyData(adata, resource_name=resource_name)
    mdata = mt.sp.bivariate(
        mdata,
        connectivity_key=connectivity_key,
        n_perms=n_perms,
        seed=seed,
        x_mod="intra",
        y_mod="extra",
    )
    adata.uns[key_added] = {"mdata": mdata}
    return adata


def spatial_comm_summary(adata: AnnData, key: str = "liana_spatial") -> dict[str, object]:
    """返回空间通讯摘要（用于报告）。"""
    res = adata.uns.get(key)
    if res is None:
        return {"error": "尚未运行空间通讯分析（run_spatial_liana）"}
    mdata = res.get("mdata")
    return {
        "mdata_type": type(mdata).__name__,
        "n_spots": int(adata.n_obs),
        "n_views": int(len(mdata.views)) if hasattr(mdata, "views") else None,
    }
