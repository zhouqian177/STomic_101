"""三期进阶实践运行脚本：空间域（GraphST）/ 反卷积对照（Tangram）。

用法：
    python workflows/run_phase3.py

输出（results/phase3/）：
- graphst_domains_summary.json：GraphST 空间域 vs 一期空间域的对比（ARI）
- tangram_deconv.h5ad + tangram_summary.json：Tangram 反卷积对照结果
- comm_liana_mouse.csv：LIANA mouse 资源通讯结果（由任务 #4 生成）
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np

from stomics import advanced_domains, deconv, io, normalize, qc

RESULTS = Path("results/phase3")
RESULTS.mkdir(parents=True, exist_ok=True)


def run_graphst_practice() -> dict[str, object]:
    """在真实 Visium 数据上运行 GraphST，并与一期空间域对比（ARI）。"""
    print("[phase3] GraphST 空间域…")
    sample_dir = io.fetch_visium_10x("V1_Mouse_Brain_Sagittal_Posterior", cache_dir="data/raw")
    adata = io.load_visium(sample_dir)
    qc.calculate_qc(adata)
    adata = qc.filter_spots(adata, min_counts=500, min_genes=200, max_pct_mt=20.0)
    adata = qc.filter_genes(adata, min_cells=3)
    normalize.normalize(adata, n_top_genes=2000, seed=42)
    adata.raw = adata
    # 一期空间域（baseline）
    from stomics import domains

    domains.find_domains(adata, resolution=1.0, seed=42, radius=None)
    t0 = time.time()
    advanced_domains.run_graphst(
        adata, n_clusters=10, method="leiden", refinement=False
    )
    elapsed = round(time.time() - t0, 1)
    summary = advanced_domains.domains_comparison_summary(adata)
    summary["elapsed_s"] = elapsed
    with open(RESULTS / "graphst_domains_summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, ensure_ascii=False, indent=2, default=str)
    adata.write(RESULTS / "graphst_adata.h5ad")
    print(f"[phase3] GraphST 完成（{elapsed}s）：{summary}")
    return summary


def run_tangram_practice() -> dict[str, object]:
    """在真实 Visium 数据上运行 Tangram 反卷积对照（合成 scRNA 参考）。"""
    print("[phase3] Tangram 反卷积对照…")
    sample_dir = io.fetch_visium_10x("V1_Mouse_Brain_Sagittal_Posterior", cache_dir="data/raw")
    sp = io.load_visium(sample_dir)
    qc.calculate_qc(sp)
    sp = qc.filter_spots(sp, min_counts=500, min_genes=200, max_pct_mt=20.0)
    sp = qc.filter_genes(sp, min_cells=3)
    # 合成 scRNA 参考（与二期反卷积演示一致，基因名取真实数据子集）
    rng = np.random.RandomState(42)
    n_cells, n_genes, n_types = 300, 500, 5
    X = np.zeros((n_cells, n_genes), dtype=np.float32)
    cell_types = []
    for t in range(n_types):
        idx = slice(t * (n_cells // n_types), (t + 1) * (n_cells // n_types))
        base = rng.poisson(1.0, size=(n_cells // n_types, n_genes)).astype(np.float32)
        base[:, t * 6 : (t + 1) * 6] += rng.poisson(8.0, size=(n_cells // n_types, 6))
        X[idx] = base
        cell_types += [f"CellType{t}"] * (n_cells // n_types)
    from anndata import AnnData

    scrna = AnnData(X=X, obs={"cell_type": cell_types})
    scrna.var_names = sp.var_names[:n_genes].tolist()

    t0 = time.time()
    sp_deconv, ad_map = deconv.run_tangram(
        sp, scrna, cell_type_key="cell_type", num_epochs=100
    )
    elapsed = round(time.time() - t0, 1)
    sp_deconv.write(RESULTS / "tangram_deconv.h5ad")
    summary = {
        "elapsed_s": elapsed,
        "n_spots": int(sp_deconv.n_obs),
        "n_cell_types": int(sp_deconv.obsm["cell_abundance_tangram"].shape[1]),
        "mean_abundance_per_type": {
            ct: float(round(float(sp_deconv.obsm["cell_abundance_tangram"][:, i].mean()), 4))
            for i, ct in enumerate(sp_deconv.uns["deconv_cell_types_tangram"])
        },
    }
    with open(RESULTS / "tangram_summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, ensure_ascii=False, indent=2, default=str)
    print(f"[phase3] Tangram 完成（{elapsed}s）：{summary}")
    return summary


def main() -> None:
    run_graphst_practice()
    run_tangram_practice()
    print("[phase3] 全部完成")


if __name__ == "__main__":
    main()
