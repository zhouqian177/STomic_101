"""细胞通讯（二期）模块：LIANA 配受体分析 + squidpy ligrec 对照。

二期进阶功能（见 docs/04_development_plan.md 二期规划）：
- 主工具：**LIANA**（scverse 生态主流配受体框架，整合 OmniPath 多数据库，
  支持 rank_aggregate 等元分析方法）
- 对照工具：**squidpy.gr.ligrec**（内置 CellPhoneDB 数据库，纯本地、快）

前置条件：需先完成细胞类型注释（obs 中存在 cell_type 等分组列）。
"""

from __future__ import annotations

import pandas as pd
from anndata import AnnData


def _check_groupby(adata: AnnData, groupby: str) -> None:
    if groupby not in adata.obs.columns:
        raise ValueError(
            f"obs 缺少列 {groupby!r}，请先运行 annotation.annotate 完成细胞类型注释"
        )


def run_liana(
    adata: AnnData,
    groupby: str = "cell_type",
    resource_name: str = "consensus",
    expr_prop: float = 0.1,
    min_cells: int = 10,
    key_added: str = "liana_res",
) -> AnnData:
    """LIANA rank_aggregate 配受体富集分析。

    结果 DataFrame 写入 `adata.uns[key_added]`，包含 source/target/ligand_complex/
    receptor_complex 及 magnitude_rank/specificity_rank 等排名列。

    Parameters
    ----------
    adata : AnnData
        需含 groupby 列（细胞类型注释）。
    groupby : str
        细胞类型所在的 obs 列名。
    resource_name : str
        OmniPath 配受体数据库名。**注意物种匹配**：默认 `consensus` 为人类基因
        符号资源，小鼠数据必须使用 `mouseconsensus`（OmniPath 小鼠资源），
        否则基因匹配率过低会直接报错（详见 docs/reports/08_communication_report.md）。
        首次运行需联网下载数据库。
    expr_prop : float
        配体/受体在源/靶细胞群中的最小表达比例阈值。
    min_cells : int
        细胞群最小细胞数阈值。
    key_added : str
        结果写入 adata.uns 的键名。
    """
    import liana.mt as mt

    _check_groupby(adata, groupby)
    mt.rank_aggregate(
        adata,
        groupby=groupby,
        resource_name=resource_name,
        expr_prop=expr_prop,
        min_cells=min_cells,
        key_added=key_added,
    )
    return adata


def run_squidpy_ligrec(
    adata: AnnData,
    groupby: str = "cell_type",
    interactions: pd.DataFrame | None = None,
    key_added: str = "squidpy_ligrec",
) -> AnnData:
    """squidpy.gr.ligrec 配受体共表达显著性分析（LIANA 的对照方法）。

    Parameters
    ----------
    adata : AnnData
        需含 groupby 列（细胞类型注释）。
    groupby : str
        细胞类型所在的 obs 列名。
    interactions : pd.DataFrame | None
        配受体对表（列：source / target，基因符号）；None 时使用 squidpy 内置
        数据库。若数据基因与内置数据库匹配过少，可传自定义 interactions。
    key_added : str
        结果写入 adata.uns 的键名。
    """
    from squidpy import gr

    _check_groupby(adata, groupby)
    # squidpy ligrec 要求分组列为 categorical 类型
    if not isinstance(adata.obs[groupby].dtype, pd.CategoricalDtype):
        adata.obs[groupby] = adata.obs[groupby].astype("category")
    gr.ligrec(
        adata,
        cluster_key=groupby,
        interactions=interactions,
        use_raw=adata.raw is not None,
        key_added=key_added,
    )
    return adata


def comm_summary(adata: AnnData, key: str | None = None) -> dict[str, object]:
    """返回通讯分析摘要（用于报告）。优先返回指定 key，其次 liana_res。

    兼容两种结果结构：
    - LIANA：DataFrame（行 = 配受体交互）
    - squidpy ligrec：dict {means, pvalues, metadata}（means 为 DataFrame）
    """
    res = None
    if key is not None:
        res = adata.uns.get(key)
    if res is None:
        res = adata.uns.get("liana_res")
    if res is None:
        return {"error": "尚未运行通讯分析（run_liana / run_squidpy_ligrec）"}
    if isinstance(res, dict):
        means = res.get("means")
        if means is None:
            return {"error": "通讯结果缺少 means 表"}
        return {
            "n_interactions": int(len(means)),
            "top_interactions": means.head(10).to_dict("records"),
        }
    return {
        "n_interactions": int(len(res)),
        "top_interactions": res.head(10).to_dict("records"),
    }
