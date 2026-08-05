"""数据准备（io）模块：10x Visium 数据下载、缓存与读取。

数据来源：10x Genomics 官方公开直链（cf.10xgenomics.com，无需注册），
格式与 Space Ranger `outs/` 输出一致，可直接被 scanpy.read_visium 读取。
"""

from __future__ import annotations

import tarfile
import time
import urllib.request
from pathlib import Path

import numpy as np
import scanpy as sc
from anndata import AnnData

# 10x 官方 demo 数据（Visium 1.1.0）的直链文件名模板
MATRIX_TEMPLATE = "{sample_id}_filtered_feature_bc_matrix.h5"
SPATIAL_TEMPLATE = "{sample_id}_spatial.tar.gz"


class DownloadError(RuntimeError):
    """数据下载失败。"""


def download_file(url: str, dest: Path, retries: int = 3, timeout: int = 120) -> Path:
    """下载文件到 dest（带重试与缓存，断点续传不做，失败重试即可）。

    Parameters
    ----------
    url : str
        下载地址。
    dest : Path
        目标文件路径。
    retries : int
        失败重试次数。
    timeout : int
        单次连接超时（秒）。

    Returns
    -------
    Path
        下载后的文件路径。
    """
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err: Exception | None = None
    for attempt in range(1, retries + 1):
        try:
            print(f"[io] 下载 {url} -> {dest}（第 {attempt}/{retries} 次尝试）")
            # 10x 直链要求浏览器 UA（urllib 默认 UA 会返回 403）
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=timeout) as resp:  # noqa: S310
                data = resp.read()
            dest.write_bytes(data)
            if dest.stat().st_size == 0:
                raise DownloadError(f"下载文件为空: {url}")
            return dest
        except Exception as e:  # noqa: BLE001 —— 网络错误类型繁多，统一重试
            last_err = e
            if attempt < retries:
                print(f"[io] 下载失败（{e}），{2 ** attempt} 秒后重试…")
                time.sleep(2**attempt)
    raise DownloadError(f"下载失败（已重试 {retries} 次）: {url} — {last_err}")


def fetch_visium_10x(
    sample_id: str,
    cache_dir: str | Path = "data/raw",
    base_url: str = "https://cf.10xgenomics.com/samples/spatial-exp/1.1.0",
    retries: int = 3,
) -> Path:
    """下载 10x Visium demo 数据并解压为 Space Ranger 兼容目录结构。

    目标目录：<cache_dir>/<sample_id>/
      ├── filtered_feature_bc_matrix.h5
      └── spatial/
          ├── tissue_positions_list.csv
          ├── scalefactors_json.json
          ├── tissue_hires_image.png
          └── tissue_lowres_image.png

    Parameters
    ----------
    sample_id : str
        10x 数据集的 sample id，如 "V1_Mouse_Brain_Sagittal_Posterior"。
    cache_dir : str | Path
        缓存根目录。
    base_url : str
        10x 数据基地址。
    retries : int
        下载重试次数。

    Returns
    -------
    Path
        解压后的数据目录（可直接用于 scanpy.read_visium）。
    """
    sample_dir = Path(cache_dir) / sample_id
    # 目标文件名与 Space Ranger 输出一致（scanpy.read_visium 默认查找此名）
    matrix_file = sample_dir / "filtered_feature_bc_matrix.h5"
    spatial_dir = sample_dir / "spatial"

    # 缓存命中：矩阵与 spatial 目录均存在
    if matrix_file.exists() and (spatial_dir / "tissue_positions_list.csv").exists():
        print(f"[io] 命中缓存: {sample_dir}")
        return sample_dir

    # 1) 表达矩阵（10x 官网直链文件带 sample_id 前缀，下载后重命名为标准名）
    if not matrix_file.exists():
        remote_name = MATRIX_TEMPLATE.format(sample_id=sample_id)
        url = f"{base_url}/{sample_id}/{remote_name}"
        tmp = sample_dir / remote_name
        download_file(url, tmp, retries=retries)
        tmp.rename(matrix_file)

    # 2) 空间坐标 + 图像（spatial.tar.gz）
    if not spatial_dir.exists():
        url = f"{base_url}/{sample_id}/{SPATIAL_TEMPLATE.format(sample_id=sample_id)}"
        tarball = sample_dir / SPATIAL_TEMPLATE.format(sample_id=sample_id)
        download_file(url, tarball, retries=retries)
        print(f"[io] 解压 {tarball.name} …")
        with tarfile.open(tarball) as tf:
            tf.extractall(sample_dir)  # noqa: S202 —— tar 来自 10x 官方白名单域名
        # spatial.tar.gz 解压后直接得到 spatial/ 目录
        assert spatial_dir.exists(), "解压后缺少 spatial/ 目录"
        tarball.unlink(missing_ok=True)

    return sample_dir


def load_visium(sample_dir: str | Path) -> AnnData:
    """读取 Visium 数据目录为 AnnData（封装 scanpy.read_visium）。

    Parameters
    ----------
    sample_dir : str | Path
        数据目录（含 filtered_feature_bc_matrix.h5 与 spatial/）。

    Returns
    -------
    AnnData
        包含 `obsm["spatial"]` 空间坐标的 AnnData 对象。
    """
    adata = sc.read_visium(str(sample_dir), load_images=True)
    # Visium 数据中部分基因名重复（如线粒体 tRNA），需去重后才能 score_genes
    adata.var_names_make_unique()
    return adata


def report_data_info(adata: AnnData) -> dict[str, object]:
    """汇总数据基本信息，用于报告（直接由表达矩阵计算，不依赖 QC 列）。"""
    counts_per_spot = np.asarray(adata.X.sum(axis=1)).ravel()
    return {
        "n_spots": adata.n_obs,
        "n_genes": adata.n_vars,
        "total_counts": float(counts_per_spot.sum()),
        "library_sizes_min": float(counts_per_spot.min()),
        "library_sizes_max": float(counts_per_spot.max()),
    }
