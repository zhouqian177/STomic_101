"""四期进阶实践运行脚本：空间通讯 / 反卷积定量对比 / 多方法空间域对比。

用法：
    python workflows/run_phase4.py

输出（results/phase4/）：
- spatial_comm_summary.json：LIANA 空间模式通讯结果
- deconv_compare_summary.json：cell2location vs Tangram 丰度 Spearman 对比
- domains_matrix_summary.json：Leiden / 空间域 / GraphST 三方法 ARI+NMI 对比
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import scanpy as sc

from stomics import advanced_domains, deconv, spatial_comm

RESULTS = Path("results/phase4")
RESULTS.mkdir(parents=True, exist_ok=True)


def run_spatial_comm_practice() -> dict[str, object]:
    """真实数据上运行 LIANA 空间通讯（bivariate，小置换数）。"""
    print("[phase4] LIANA 空间通讯…")
    adata = sc.read_h5ad("results/intermediate/adata_pipeline.h5ad")
    if "cell_type" not in adata.obs:
        from stomics import annotation

        annotation.score_marker_sets(adata)
        annotation.annotate(adata, groupby="leiden")
    t0 = time.time()
    try:
        spatial_comm.run_spatial_liana(
            adata, groupby="cell_type", n_perms=10, seed=42
        )
        summary = spatial_comm.spatial_comm_summary(adata)
        summary["elapsed_s"] = round(time.time() - t0, 1)
    except Exception as e:  # noqa: BLE001
        summary = {"error": str(e)[:300], "elapsed_s": round(time.time() - t0, 1)}
    with open(RESULTS / "spatial_comm_summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, ensure_ascii=False, indent=2, default=str)
    print(f"[phase4] 空间通讯：{summary}")
    return summary


def run_deconv_compare_practice() -> dict[str, object]:
    """对比二期 cell2location 与三期 Tangram 的丰度一致性（Spearman）。"""
    print("[phase4] 反卷积定量对比…")
    c2l = sc.read_h5ad("results/phase2/deconv_adata.h5ad")
    tg = sc.read_h5ad("results/phase3/tangram_deconv.h5ad")
    # 按 spot 对齐（两者均为 QC 后的同一 posterior 数据）
    common = c2l.obs_names.intersection(tg.obs_names)
    c2l = c2l[common]
    tg = tg[common]
    merged = c2l.copy()
    merged.obsm["cell_abundance_tangram"] = tg.obsm["cell_abundance_tangram"]
    summary = deconv.compare_deconv(merged)
    with open(RESULTS / "deconv_compare_summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, ensure_ascii=False, indent=2, default=str)
    print(f"[phase4] 反卷积对比：{summary}")
    return summary


def run_domains_matrix_practice() -> dict[str, object]:
    """三期 GraphST 结果上的多方法空间域对比矩阵（ARI + NMI）。"""
    print("[phase4] 多方法空间域对比…")
    adata = sc.read_h5ad("results/phase3/graphst_adata.h5ad")
    if "graphst_domains" not in adata.obs:
        return {"error": "graphst_adata.h5ad 缺少 graphst_domains，请先运行三期实践"}
    summary = advanced_domains.compare_domains_matrix(adata)
    with open(RESULTS / "domains_matrix_summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, ensure_ascii=False, indent=2, default=str)
    print(f"[phase4] 空间域对比：{summary}")
    return summary


def main() -> None:
    run_spatial_comm_practice()
    run_deconv_compare_practice()
    run_domains_matrix_practice()
    print("[phase4] 全部完成")


if __name__ == "__main__":
    main()
