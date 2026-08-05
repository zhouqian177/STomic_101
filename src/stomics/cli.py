"""命令行接口（typer）：数据获取与全流程/单步分析。

用法：
    stomics fetch-data --config config/default.yaml   # 下载数据
    stomics run-all   --config config/default.yaml     # 一键全流程
    stomics qc        --config config/default.yaml     # 单步：质控
    stomics cluster   --config config/default.yaml     # 单步：降维聚类
    stomics domains   --config config/default.yaml     # 单步：空间域
    stomics svg       --config config/default.yaml     # 单步：空间可变基因
"""

from __future__ import annotations

from pathlib import Path

import scanpy as sc
import typer

from . import __version__, annotation, io, normalize
from . import cluster as cluster_mod
from . import domains as domains_mod
from . import qc as qc_mod
from . import svg as svg_mod

app = typer.Typer(help="STomic_101 时空组学分析工具")
DEFAULT_CONFIG = "config/default.yaml"


def _load_config(config: str) -> dict:
    from .config import Config

    return Config.load(config)


@app.command()
def fetch_data(config: str = DEFAULT_CONFIG) -> None:
    """下载 10x Visium 数据到缓存目录。"""
    cfg = _load_config(config)
    sample_dir = io.fetch_visium_10x(
        sample_id=cfg.get("data", "sample_id"),
        cache_dir=cfg.get("data", "cache_dir", "data/raw"),
        base_url=cfg.get("data", "base_url"),
        retries=int(cfg.get("data", "download_retries", 3)),
    )
    print(f"[cli] 数据就绪: {sample_dir}")


def _load_adata(config: str) -> tuple[object, dict, Path]:
    """加载数据 + 配置，返回 (adata, cfg, sample_dir)。"""
    cfg = _load_config(config)
    sample_id = cfg.get("data", "sample_id")
    cache_dir = Path(cfg.get("data", "cache_dir", "data/raw"))
    sample_dir = cache_dir / sample_id
    if not sample_dir.exists():
        raise typer.BadParameter(
            f"数据目录不存在: {sample_dir}，请先运行 `stomics fetch-data`"
        )
    adata = io.load_visium(sample_dir)
    sc.settings.seed = cfg.seed
    return adata, cfg, sample_dir


@app.command()
def qc(config: str = DEFAULT_CONFIG) -> None:
    """质控 + 过滤 + 标准化，中间结果落盘 results/intermediate/。"""
    adata, cfg, sample_dir = _load_adata(config)
    qc_mod.calculate_qc(adata)
    adata = qc_mod.filter_spots(
        adata,
        min_counts=int(cfg.get("qc", "min_counts", 500)),
        min_genes=int(cfg.get("qc", "min_genes", 200)),
        max_pct_mt=float(cfg.get("qc", "max_pct_mt", 20.0)),
    )
    adata = qc_mod.filter_genes(adata, min_cells=int(cfg.get("qc", "min_cells_per_gene", 3)))
    normalize.normalize(
        adata,
        target_sum=cfg.get("normalize", "target_sum"),
        n_top_genes=int(cfg.get("normalize", "n_top_genes", 2000)),
        seed=cfg.seed,
    )
    adata.raw = adata
    out = Path(cfg.get("report", "results_dir", "results")) / "intermediate" / "adata_qc_mod.h5ad"
    out.parent.mkdir(parents=True, exist_ok=True)
    adata.write(out)
    print(f"[cli] QC 完成: {adata.n_obs} spots x {adata.n_vars} genes -> {out}")
    print(f"[cli] 摘要: {qc_mod.qc_summary(adata)}")


@app.command()
def cluster(config: str = DEFAULT_CONFIG) -> None:
    """降维聚类 + marker 注释，结果落盘。"""
    adata, cfg, _ = _load_adata(config)
    results_dir = Path(cfg.get("report", "results_dir", "results"))
    qc_out = results_dir / "intermediate" / "adata_qc_mod.h5ad"
    if qc_out.exists():
        adata = sc.read_h5ad(qc_out)
    cluster_mod.run_clustering(
        adata,
        n_pcs=int(cfg.get("cluster", "n_pcs", 30)),
        n_neighbors=int(cfg.get("cluster", "n_neighbors", 15)),
        leiden_resolution=float(cfg.get("cluster", "leiden_resolution", 0.5)),
        seed=cfg.seed,
    )
    annotation.score_marker_sets(adata)
    annotation.annotate(adata, groupby="leiden")
    out = results_dir / "intermediate" / "adata_clustered.h5ad"
    adata.write(out)
    print(f"[cli] 聚类完成: {cluster_mod.cluster_summary(adata)}")
    print(f"[cli] 注释: {annotation.annotation_summary(adata)}")


@app.command()
def domains(config: str = DEFAULT_CONFIG) -> None:
    """空间域识别。"""
    adata, cfg, _ = _load_adata(config)
    results_dir = Path(cfg.get("report", "results_dir", "results"))
    cluster_out = results_dir / "intermediate" / "adata_clustered.h5ad"
    if cluster_out.exists():
        adata = sc.read_h5ad(cluster_out)
    domains_mod.find_domains(
        adata,
        resolution=float(cfg.get("domains", "leiden_resolution", 1.0)),
        seed=cfg.seed,
        radius=cfg.get("domains", "radius"),
    )
    out = results_dir / "intermediate" / "adata_domains_mod.h5ad"
    adata.write(out)
    print(f"[cli] 空间域完成: {domains_mod.domains_summary(adata)}")


@app.command()
def svg(config: str = DEFAULT_CONFIG) -> None:
    """空间可变基因（Moran's I）。"""
    adata, cfg, _ = _load_adata(config)
    results_dir = Path(cfg.get("report", "results_dir", "results"))
    dom_out = results_dir / "intermediate" / "adata_domains_mod.h5ad"
    if dom_out.exists():
        adata = sc.read_h5ad(dom_out)
    if "spatial_neighbors" not in adata.uns:
        domains_mod.build_spatial_neighbors(
            adata, radius=cfg.get("domains", "radius")
        )
    svg_mod.moran_i(
        adata,
        alpha=float(cfg.get("svg", "moran_alpha", 0.05)),
        n_top=int(cfg.get("svg", "n_top", 20)),
    )
    out = results_dir / "intermediate" / "adata_svg_mod.h5ad"
    adata.write(out)
    print(f"[cli] SVG 完成: {svg_mod.svg_summary(adata)}")


@app.command()
def run_all(config: str = DEFAULT_CONFIG) -> None:
    """一键运行全流程（fetch 数据 → QC → 聚类 → 空间域 → SVG）。"""
    from . import pipeline

    pipeline.run_pipeline(config)


@app.command()
def version() -> None:
    """显示版本信息。"""
    typer.echo(f"stomics v{__version__}")
