"""质控（QC）模块：计算质控指标、过滤低质量 spot 与基因。

质控指标遵循 scanpy 社区惯例：
- total_counts：单 spot 的 UMI 总数（文库大小）
- n_genes_by_counts：单 spot 检测到的基因数
- pct_counts_mt：线粒体基因 UMI 占比（组织损伤/细胞死亡指标）
"""

from __future__ import annotations

from anndata import AnnData
from scanpy import pp


def calculate_qc(adata: AnnData) -> AnnData:
    """计算 QC 指标并写入 `adata.obs`。

    新增列：total_counts / n_genes_by_counts / pct_counts_mt。
    """
    adata.var["mt"] = adata.var_names.str.startswith("mt-")
    # percent_top 需不超过基因数（scanpy 1.11 默认含 500，小数据集会越界）
    n_vars = adata.n_vars
    percent_top = [p for p in (50, 100, 200, 500) if p <= n_vars]
    pp.calculate_qc_metrics(
        adata,
        qc_vars=["mt"],
        inplace=True,
        log1p=True,
        percent_top=percent_top,
    )
    return adata


def filter_spots(
    adata: AnnData,
    min_counts: int = 500,
    min_genes: int = 200,
    max_pct_mt: float = 20.0,
) -> AnnData:
    """按 spot 维度过滤：文库大小、基因数、线粒体占比。

    过滤记录（过滤前/后 spot 数）写入 `adata.uns["qc_summary"]`。
    """
    n_before = adata.n_obs
    # scanpy >=1.11 的 filter_cells 每次只允许一个过滤参数，需分别调用
    pp.filter_cells(adata, min_counts=min_counts, inplace=True)
    pp.filter_cells(adata, min_genes=min_genes, inplace=True)
    # 线粒体过滤：filter_cells 已不支持 pct_counts_mt，手动按布尔索引过滤
    if max_pct_mt is not None and "pct_counts_mt" in adata.obs:
        keep = adata.obs["pct_counts_mt"] <= max_pct_mt
        adata._inplace_subset_obs(keep)  # noqa: SLF001 —— scanpy 官方内部 API，原地子集
    _record_qc(adata, n_before, "spot")
    return adata


def filter_genes(adata: AnnData, min_cells: int = 3) -> AnnData:
    """按基因维度过滤：至少在 min_cells 个 spot 中表达。"""
    n_before = adata.n_vars
    pp.filter_genes(adata, min_cells=min_cells, inplace=True)
    _record_qc(adata, n_before, "gene")
    return adata


def _record_qc(adata: AnnData, n_before: int, kind: str) -> None:
    """记录过滤摘要到 adata.uns["qc_summary"]。"""
    summary = dict(adata.uns.get("qc_summary", {}))
    summary[f"{kind}s_before"] = n_before
    summary[f"{kind}s_after"] = adata.n_obs if kind == "spot" else adata.n_vars
    adata.uns["qc_summary"] = summary


def qc_summary(adata: AnnData) -> dict[str, object]:
    """返回 QC 摘要（用于报告）。"""
    return {
        "n_spots": adata.n_obs,
        "n_genes": adata.n_vars,
        "median_counts": float(adata.obs["total_counts"].median()),
        "median_genes": float(adata.obs["n_genes_by_counts"].median()),
        "median_pct_mt": float(adata.obs["pct_counts_mt"].median()),
        "filter_summary": adata.uns.get("qc_summary", {}),
    }
