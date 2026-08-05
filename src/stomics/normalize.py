"""标准化模块：文库大小归一化 + 对数变换 + 高变基因（HVG）选择。

流程（Scanpy 社区标准）：
1. normalize_total：按每个 spot 的文库大小归一化（默认中位数文库大小，10000）
2. log1p：对数变换
3. highly_variable_genes：选择高变基因，供下游 PCA 使用
"""

from __future__ import annotations

from anndata import AnnData
from scanpy import pp


def normalize(
    adata: AnnData,
    target_sum: float | None = None,
    n_top_genes: int = 2000,
    seed: int = 42,
) -> AnnData:
    """归一化 + 对数变换 + HVG 选择。

    结果写入 adata.X（归一化对数表达），HVG 标记写入 adata.var["highly_variable"]。
    """
    pp.normalize_total(adata, target_sum=target_sum, inplace=True)
    pp.log1p(adata, base=None, copy=False)
    pp.highly_variable_genes(adata, n_top_genes=n_top_genes, flavor="seurat", inplace=True)
    return adata


def normalize_summary(adata: AnnData) -> dict[str, object]:
    """返回标准化摘要（用于报告）。"""
    n_hvg = int(adata.var["highly_variable"].sum())
    return {
        "n_hvg": n_hvg,
        "target_sum": float(adata.uns.get("normalization_total", 1e4)),
        "log1p_base": adata.uns.get("log1p", {"base": None}).get("base"),
    }
