"""marker 注释模块：基于已知细胞类型 marker 基因库对聚类簇进行生物学注释。

方法：对每个候选细胞类型，用 `sc.tl.score_genes` 计算该类型 marker 基因在
每个 spot/簇中的平均表达得分，簇得分取该簇内 spot 得分的均值，
每个簇取得分最高的细胞类型作为注释（要求得分 > 0，否则标记为 "Unknown"）。
"""

from __future__ import annotations

import pandas as pd
from anndata import AnnData
from scanpy import tl

# 小鼠脑常用细胞类型 marker 库（来自文献/社区共识，供学习演示）
MOUSE_BRAIN_MARKERS: dict[str, list[str]] = {
    "Excitatory neurons": ["Slc17a7", "Neurod6", "Tbr1", "Syt1"],
    "Inhibitory neurons": ["Gad1", "Gad2", "Sst", "Pvalb"],
    "Oligodendrocytes": ["Mbp", "Mog", "Plp1", "Olig2"],
    "Astrocytes": ["Gfap", "Aqp4", "Slc1a2", "S100b"],
    "Microglia": ["Cx3cr1", "P2ry12", "Tmem119", "Aif1"],
    "Endothelial": ["Cldn5", "Pecam1", "Flt1", "Vwf"],
    "Vascular leptomeningeal cells": ["Col1a1", "Dcn", "Lum", "Cldn11"],
    "Ependymal": ["Foxj1", "Ccdc153", "Ttr"],
}


def score_marker_sets(
    adata: AnnData,
    marker_dict: dict[str, list[str]] | None = None,
    groupby: str | None = None,
) -> AnnData:
    """对每个 marker 集打分（`sc.tl.score_genes`），写入 obs 的 `marker_score_<类型>` 列。

    Parameters
    ----------
    adata : AnnData
        表达矩阵（对数归一化后）。
    marker_dict : dict[str, list[str]] | None
        细胞类型 → marker 基因列表；None 时使用内置小鼠脑库。
    groupby : str | None
        若指定（如 "leiden"），则额外在 obs 写入按组聚合的得分。
    """
    markers = marker_dict or MOUSE_BRAIN_MARKERS
    for cell_type, genes in markers.items():
        # 只保留数据中存在的 marker，避免 score_genes 报错
        genes_present = [g for g in genes if g in adata.var_names]
        if not genes_present:
            continue
        key = f"marker_score_{cell_type}"
        tl.score_genes(adata, gene_list=genes_present, score_name=key, random_state=42)
    return adata


def annotate(
    adata: AnnData,
    groupby: str = "leiden",
    marker_dict: dict[str, list[str]] | None = None,
    min_score: float = 0.0,
) -> AnnData:
    """为每个组（簇/空间域）分配最可能的细胞类型注释。

    新增列：obs["cell_type"]（每个 spot 的注释，组内取众数）。
    """
    score_cols = [
        c for c in adata.obs.columns if c.startswith("marker_score_")
    ]
    if not score_cols:
        score_marker_sets(adata, marker_dict=marker_dict, groupby=groupby)
        score_cols = [c for c in adata.obs.columns if c.startswith("marker_score_")]
    if not score_cols:
        raise ValueError("没有可用的 marker 得分列，请先运行 score_marker_sets")

    group_scores = adata.obs.groupby(groupby)[score_cols].mean()
    best = group_scores.idxmax(axis=1)
    best_score = group_scores.max(axis=1)
    # 得分列名为 "marker_score_<细胞类型>"，去掉前缀得到细胞类型名
    cell_types = [c.replace("marker_score_", "") for c in best]
    annotation = pd.Series(cell_types, index=best.index).where(
        best_score > min_score, other="Unknown"
    )

    adata.obs["cell_type"] = adata.obs[groupby].map(annotation).astype(str)
    adata.uns["annotation_table"] = annotation.to_dict()
    return adata


def annotation_summary(adata: AnnData) -> dict[str, object]:
    """返回注释摘要（用于报告）。"""
    return {
        "annotation_table": adata.uns.get("annotation_table", {}),
        "cell_type_counts": adata.obs["cell_type"].value_counts().to_dict(),
    }
