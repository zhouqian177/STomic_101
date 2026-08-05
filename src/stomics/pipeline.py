"""端到端分析流程：数据获取 → QC → 标准化 → 聚类 → 注释 → 空间域 → SVG → 报告。

可被 `stomics run-all` 调用，或作为 Python API 使用：
    from stomics.pipeline import run_pipeline
    run_pipeline("config/default.yaml")
"""

from __future__ import annotations

from pathlib import Path

import scanpy as sc

from . import annotation, cluster, domains, io, normalize, qc, report, svg
from .config import Config


def run_pipeline(config_path: str = "config/default.yaml") -> dict[str, object]:
    """运行完整分析流程，返回各步骤摘要（供报告使用）。"""
    cfg = Config.load(config_path)
    sc.settings.seed = cfg.seed
    sc.settings.figdir = str(Path(cfg.get("report", "results_dir", "results")) / "figures")
    Path(sc.settings.figdir).mkdir(parents=True, exist_ok=True)

    results_dir = Path(cfg.get("report", "results_dir", "results"))
    intermediate = results_dir / "intermediate"
    figures = Path(sc.settings.figdir)
    summaries: dict[str, object] = {}

    # 1) 数据获取（缓存命中则跳过下载）
    sample_id = cfg.get("data", "sample_id")
    sample_dir = io.fetch_visium_10x(
        sample_id=sample_id,
        cache_dir=cfg.get("data", "cache_dir", "data/raw"),
        base_url=cfg.get("data", "base_url"),
        retries=int(cfg.get("data", "download_retries", 3)),
    )
    adata = io.load_visium(sample_dir)
    summaries["data"] = io.report_data_info(adata)

    # 2) QC + 过滤 + 标准化
    qc.calculate_qc(adata)
    adata = qc.filter_spots(
        adata,
        min_counts=int(cfg.get("qc", "min_counts", 500)),
        min_genes=int(cfg.get("qc", "min_genes", 200)),
        max_pct_mt=float(cfg.get("qc", "max_pct_mt", 20.0)),
    )
    adata = qc.filter_genes(adata, min_cells=int(cfg.get("qc", "min_cells_per_gene", 3)))
    normalize.normalize(
        adata,
        target_sum=cfg.get("normalize", "target_sum"),
        n_top_genes=int(cfg.get("normalize", "n_top_genes", 2000)),
        seed=cfg.seed,
    )
    adata.raw = adata
    summaries["qc"] = qc.qc_summary(adata)
    summaries["normalize"] = normalize.normalize_summary(adata)

    # 3) 降维聚类 + marker 注释
    cluster.run_clustering(
        adata,
        n_pcs=int(cfg.get("cluster", "n_pcs", 30)),
        n_neighbors=int(cfg.get("cluster", "n_neighbors", 15)),
        leiden_resolution=float(cfg.get("cluster", "leiden_resolution", 0.5)),
        seed=cfg.seed,
    )
    annotation.score_marker_sets(adata)
    annotation.annotate(adata, groupby="leiden")
    summaries["cluster"] = cluster.cluster_summary(adata)
    summaries["annotation"] = annotation.annotation_summary(adata)

    # 4) 空间域识别
    domains.find_domains(
        adata,
        resolution=float(cfg.get("domains", "leiden_resolution", 1.0)),
        seed=cfg.seed,
        radius=cfg.get("domains", "radius"),
    )
    summaries["domains"] = domains.domains_summary(adata)

    # 5) 空间可变基因（Moran's I）
    svg.moran_i(
        adata,
        alpha=float(cfg.get("svg", "moran_alpha", 0.05)),
        n_top=int(cfg.get("svg", "n_top", 20)),
        n_perms=int(cfg.get("svg", "n_perms", 100)),
        max_genes=int(cfg.get("svg", "max_genes", 2000)),
    )
    summaries["svg"] = svg.svg_summary(adata)

    # 6) 结果落盘 + 关键图表
    intermediate.mkdir(parents=True, exist_ok=True)
    adata.write(intermediate / "adata_pipeline.h5ad")
    _save_key_figures(adata, figures, n_top=int(cfg.get("svg", "n_top", 20)))

    # 7) 报告
    render_all_reports(adata, summaries, cfg)
    print("[pipeline] 全流程完成，报告见 docs/reports/")
    return summaries


def _save_key_figures(adata, figures: Path, n_top: int = 20) -> None:
    """保存关键图表：QC 指标、UMAP/空间聚类、空间域、top SVG。"""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # UMAP + Leiden
    sc.pl.umap(adata, color=["leiden"], show=False, save="_leiden.pdf")
    # 空间聚类与空间域
    sc.pl.spatial(adata, color="leiden", show=False, save="_spatial_leiden.pdf")
    sc.pl.spatial(adata, color="spatial_domains", show=False, save="_spatial_domains.pdf")
    # top SVG 空间表达图
    res = adata.uns.get("moranI_top")
    if res is not None and len(res) > 0:
        genes = (
            res.head(6).index.tolist()
            if "Gene names" not in res.columns
            else res.head(6)["Gene names"].tolist()
        )
        sc.pl.spatial(adata, color=genes, ncols=3, show=False, save="_top_svg.pdf")
    plt.close("all")


def render_all_reports(adata, summaries: dict[str, object], cfg: Config) -> None:
    """为各模块生成 Markdown 报告（docs/reports/）。"""
    template = Path(cfg.get("report", "out_dir", "docs/reports")) / "TEMPLATE.md"
    out_dir = Path(cfg.get("report", "out_dir", "docs/reports"))
    out_dir.mkdir(parents=True, exist_ok=True)

    params = {
        "data": cfg.data,
        "qc": cfg.qc,
        "normalize": cfg.normalize,
        "cluster": cfg.cluster,
        "domains": cfg.domains,
        "svg": cfg.svg,
    }

    modules = [
        ("数据准备报告", "io", summaries.get("data", {}), "01_data_preparation.md"),
        (
            "QC 与标准化报告",
            "qc/normalize",
            {**summaries.get("qc", {}), **summaries.get("normalize", {})},
            "03_qc_report.md",
        ),
        (
            "降维聚类与注释报告",
            "cluster/annotation",
            {**summaries.get("cluster", {}), **summaries.get("annotation", {})},
            "04_clustering_report.md",
        ),
        ("空间域识别报告", "domains", summaries.get("domains", {}), "05_domains_report.md"),
        ("空间可变基因报告", "svg", summaries.get("svg", {}), "06_svg_report.md"),
    ]
    for title, module, summary, filename in modules:
        context = report.build_context(title, module, params, summary)
        report.render_report(template, context, out_dir / filename)
    print(f"[pipeline] 已生成 {len(modules)} 份模块报告")
