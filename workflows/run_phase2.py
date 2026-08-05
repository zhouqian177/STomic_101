"""二期进阶实践运行脚本：通讯 / 整合 / 反卷积 跑真实数据。

用法：
    python workflows/run_phase2.py

输出：
- results/phase2/comm_squidpy_ligrec.csv、comm_liana.csv（若可用）
- results/phase2/integrated_paste.h5ad（PASTE 整合后的双切片对象）
- results/phase2/deconv_adata.h5ad + deconv_summary.json（cell2location 反卷积）
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import scanpy as sc

from stomics import annotation, comm, deconv, integrate, io, normalize, qc

RESULTS = Path("results/phase2")
RESULTS.mkdir(parents=True, exist_ok=True)


def run_communication(adata) -> dict[str, object]:
    """细胞通讯：squidpy ligrec（内置数据库）+ LIANA（需 OmniPath 联网）。"""
    print("[phase2] 通讯分析…")
    summary: dict[str, object] = {}
    # 1) squidpy ligrec（内置 CellPhoneDB 子集，纯本地）
    try:
        comm.run_squidpy_ligrec(
            adata, groupby="cell_type", interactions=None, key_added="sq_ligrec"
        )
        sq = adata.uns["sq_ligrec"]
        means = sq["means"]
        means.to_csv(RESULTS / "comm_squidpy_ligrec.csv")
        summary["squidpy_ligrec"] = {"n_interactions": int(len(means))}
    except Exception as e:  # noqa: BLE001 —— 内置数据库匹配不足时降级
        summary["squidpy_ligrec"] = {"error": str(e)[:200]}
    # 2) LIANA（需要 OmniPath 数据库，联网）
    try:
        comm.run_liana(adata, groupby="cell_type", key_added="liana_res")
        liana_res = adata.uns["liana_res"]
        liana_res.to_csv(RESULTS / "comm_liana.csv", index=False)
        summary["liana"] = {"n_interactions": int(len(liana_res))}
    except Exception as e:  # noqa: BLE001
        summary["liana"] = {"error": str(e)[:200]}
    return summary


def run_integration() -> dict[str, object]:
    """多切片整合：posterior + anterior 两切片 PASTE 对齐。"""
    print("[phase2] 切片整合（PASTE FGW）…")
    samples = ["V1_Mouse_Brain_Sagittal_Posterior", "V1_Mouse_Brain_Sagittal_Anterior"]
    slices = []
    for sid in samples:
        sample_dir = io.fetch_visium_10x(sid, cache_dir="data/raw", retries=3)
        adata = io.load_visium(sample_dir)
        qc.calculate_qc(adata)
        adata = qc.filter_spots(adata, min_counts=500, min_genes=200, max_pct_mt=20.0)
        adata = qc.filter_genes(adata, min_cells=3)
        normalize.normalize(adata, n_top_genes=2000, seed=42)
        adata.raw = adata
        slices.append(adata)
    merged = integrate.run_paste(slices, slice_labels=["posterior", "anterior"], alpha=0.1)
    merged.write(RESULTS / "integrated_paste.h5ad")
    return integrate.integrate_summary(merged)


def run_deconvolution() -> dict[str, object]:
    """反卷积：cell2location（合成 scRNA 参考演示 + 真实空间数据）。

    说明：真实反卷积需配对 scRNA-seq 参考；本演示使用按细胞类型 marker 偏好
    合成的参考数据验证全流程（真实参考可在二期进阶中替换）。
    """
    print("[phase2] 反卷积（cell2location，合成参考演示）…")
    # 真实空间数据（QC 后，先取基因名供合成参考使用）
    sample_dir = io.fetch_visium_10x("V1_Mouse_Brain_Sagittal_Posterior", cache_dir="data/raw")
    sp = io.load_visium(sample_dir)
    qc.calculate_qc(sp)
    sp = qc.filter_spots(sp, min_counts=500, min_genes=200, max_pct_mt=20.0)
    sp = qc.filter_genes(sp, min_cells=3)

    # 合成 scRNA 参考：5 种细胞类型，各类型前 6 个基因高表达；
    # 基因名使用真实数据的基因名子集（保证与空间数据有共同基因）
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
    ref = deconv.prepare_reference(scrna, cell_type_key="cell_type", max_epochs=30)
    print(f"[phase2] 参考模型训练完成（{time.time()-t0:.0f}s）")

    # 真实空间数据（QC 后）
    sample_dir = io.fetch_visium_10x("V1_Mouse_Brain_Sagittal_Posterior", cache_dir="data/raw")
    sp = io.load_visium(sample_dir)
    qc.calculate_qc(sp)
    sp = qc.filter_spots(sp, min_counts=500, min_genes=200, max_pct_mt=20.0)
    sp = qc.filter_genes(sp, min_cells=3)
    t0 = time.time()
    sp = deconv.run_deconvolution(sp, ref, max_epochs=50)
    print(f"[phase2] 反卷积完成（{time.time()-t0:.0f}s）")
    sp.write(RESULTS / "deconv_adata.h5ad")
    summary = deconv.deconv_summary(sp)
    with open(RESULTS / "deconv_summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, ensure_ascii=False, indent=2, default=str)
    return summary


def main() -> None:
    # 1) 通讯：加载一期结果（含 cell_type 注释）
    adata = sc.read_h5ad("results/intermediate/adata_pipeline.h5ad")
    if "cell_type" not in adata.obs:
        annotation.score_marker_sets(adata)
        annotation.annotate(adata, groupby="leiden")
    comm_summary = run_communication(adata)
    with open(RESULTS / "comm_summary.json", "w", encoding="utf-8") as f:
        json.dump(comm_summary, f, ensure_ascii=False, indent=2, default=str)

    # 2) 整合
    int_summary = run_integration()
    with open(RESULTS / "integrate_summary.json", "w", encoding="utf-8") as f:
        json.dump(int_summary, f, ensure_ascii=False, indent=2, default=str)

    # 3) 反卷积
    deconv_summary = run_deconvolution()

    print("[phase2] 全部完成")
    print("comm:", comm_summary)
    print("integrate:", int_summary)
    print("deconv:", {k: v for k, v in deconv_summary.items() if k != "cell_types"})


if __name__ == "__main__":
    main()
