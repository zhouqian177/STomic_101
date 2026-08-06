"""反卷积（二期）模块：cell2location 空间反卷积。

cell2location 基于深度生成模型（scvi-tools / PyTorch 生态）：
1. **参考估计**：用 scRNA-seq 参考数据训练 `RegressionModel`，估计每种细胞类型的
   平均表达谱（存入参考数据 `uns["regression_weights"]`）。
2. **空间反卷积**：用 `Cell2location` 模型把参考谱映射到空间数据，估计每个 spot
   的细胞类型丰度（Visium spot 通常包含多个细胞，反卷积用于拆解混合信号）。

见 docs/04_development_plan.md 二期规划（cell2location 为主，Tangram 可作对照）。
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from anndata import AnnData


def prepare_reference(
    scrna: AnnData,
    cell_type_key: str,
    max_epochs: int = 250,
    batch_key: str | None = None,
    seed: int = 42,
    sample_kwargs: dict | None = None,
) -> AnnData:
    """训练 RegressionModel，估计参考表达谱并写回 `scrna.uns["regression_weights"]`。

    Parameters
    ----------
    scrna : AnnData
        scRNA-seq 参考数据（计数矩阵），需含 cell_type_key 列。
    cell_type_key : str
        细胞类型标注所在的 obs 列名。
    max_epochs : int
        训练轮数（学习/测试场景可调小以加速）。
    batch_key : str | None
        批次信息列（多批次参考时使用）。
    seed : int
        随机种子（可复现）。
    sample_kwargs : dict | None
        export_posterior 的采样参数（num_samples 等）。

    Returns
    -------
    AnnData
        写回参考表达谱的 scrna（`uns["regression_weights"]`）。
    """
    import scvi
    from cell2location.models import RegressionModel

    scvi.settings.seed = seed
    if cell_type_key not in scrna.obs.columns:
        raise ValueError(f"scRNA 参考数据缺少 {cell_type_key!r} 列")
    # scvi-tools 生态要求先 setup_anndata 注册 AnnData（labels_key 指定细胞类型列）
    RegressionModel.setup_anndata(scrna, batch_key=batch_key, labels_key=cell_type_key)
    reg_model = RegressionModel(scrna)
    # 新版 lightning Trainer 已移除 use_gpu，改用 accelerator 指定设备
    reg_model.train(max_epochs=max_epochs, accelerator="cpu")
    scrna = reg_model.export_posterior(
        scrna,
        sample_kwargs=sample_kwargs or {"num_samples": 1000, "batch_size": 256},
    )
    # cell2location 0.1.5 将参考表达谱存于 varm['means_per_cluster_mu_fg']
    # （基因 × 细胞类型），组装为 cell_state_df 并写入 uns['regression_weights']
    cell_state = pd.DataFrame(
        np.asarray(scrna.varm["means_per_cluster_mu_fg"]),
        index=scrna.var_names,
        columns=list(reg_model.factor_names_),
    )
    scrna.uns["regression_weights"] = cell_state
    return scrna


def run_deconvolution(
    adata: AnnData,
    reference: AnnData,
    max_epochs: int = 300,
    seed: int = 42,
    detection_mean: float = 1 / 6,
    sample_kwargs: dict | None = None,
) -> AnnData:
    """用 Cell2location 反卷积空间数据，估计每个 spot 的细胞类型丰度。

    Parameters
    ----------
    adata : AnnData
        空间数据（Visium 等，spot 级计数），需含空间坐标。
    reference : AnnData
        已运行 prepare_reference 的 scRNA 参考（含 regression_weights）。
    max_epochs : int
        反卷积模型训练轮数。
    seed : int
        随机种子。
    detection_mean : float
        每个 spot 中细胞的平均检测比例（Visium 默认 1/6）。
    sample_kwargs : dict | None
        export_posterior 的采样参数。

    Returns
    -------
    AnnData
        反卷积后的空间数据：
        - obsm["cell_abundance"]：spot × 细胞类型 的期望丰度矩阵
        - obs["prop_<细胞类型>"]：归一化细胞类型比例列
        - uns["deconv_cell_types"]：细胞类型列表
    """
    import scvi
    from cell2location.models import Cell2location

    scvi.settings.seed = seed
    if "regression_weights" not in reference.uns:
        raise ValueError("参考数据缺少 regression_weights，请先运行 prepare_reference")

    # 1) 与参考取共同基因（cell2location 教程标准做法）
    shared = list(adata.var_names.intersection(reference.var_names))
    if len(shared) < 50:
        raise ValueError(f"共同基因过少（{len(shared)}），无法进行反卷积")
    adata = adata[:, shared].copy()

    # 2) Cell2location 反卷积（先 setup_anndata 注册，再实例化模型）
    cell_state_df = reference.uns["regression_weights"]
    Cell2location.setup_anndata(adata, batch_key=None)
    mod = Cell2location(
        adata,
        cell_state_df=cell_state_df,
        detection_mean_per_sample=detection_mean,
    )
    mod.train(max_epochs=max_epochs, accelerator="cpu")
    adata = mod.export_posterior(
        adata,
        sample_kwargs=sample_kwargs or {"num_samples": 1000, "batch_size": 256},
    )

    # 3) 结果提取：q05_cell_abundance_w_sf（5% 分位数丰度，稳健估计）
    abundance = np.asarray(adata.obsm["q05_cell_abundance_w_sf"])
    adata.obsm["cell_abundance"] = abundance
    prop = abundance / abundance.sum(axis=1, keepdims=True)
    cell_types = list(mod.factor_names_)
    for i, ct in enumerate(cell_types):
        adata.obs[f"prop_{ct}"] = prop[:, i]
    adata.uns["deconv_cell_types"] = cell_types
    return adata


def run_tangram(
    adata_sp: AnnData,
    adata_sc: AnnData,
    cell_type_key: str = "cell_type",
    num_epochs: int = 100,
    device: str = "cpu",
) -> tuple[AnnData, AnnData]:
    """Tangram 细胞→空间映射 + spot 细胞类型比例估计（cell2location 的对照方法）。

    Tangram 将 scRNA-seq 细胞映射到空间坐标（`map_cells_to_space`），
    本实现再把每个映射细胞分配到最近的 spot，统计每个 spot 的细胞类型比例
    （输出形式与 cell2location 一致：spot × 细胞类型 丰度矩阵）。

    注：tangram 1.0.4 内置的 `deconvolve_cell_annotations` 依赖组织图像特征
    （squidpy `calculate_image_features` + 细胞分割），无图像场景不可用；
    本实现用「最近 spot 分配」替代，保留 Tangram 映射核心。

    Parameters
    ----------
    adata_sp : AnnData
        空间数据（原始计数 + obsm["spatial"]）。
    adata_sc : AnnData
        scRNA-seq 参考（原始计数 + cell_type_key 列）。
    cell_type_key : str
        细胞类型列名。
    num_epochs : int
        Tangram 映射训练轮数。
    device : str
        训练设备（"cpu"/"cuda"）。

    Returns
    -------
    (adata_sp_deconv, ad_map) : tuple[AnnData, AnnData]
        - 反卷积后的空间数据（obsm["cell_abundance_tangram"]、obs["prop_<类型>"]）
        - 映射后的 scRNA（obsm["spatial"] 为每个细胞的映射坐标）
    """
    import tangram as tg

    if cell_type_key not in adata_sc.obs.columns:
        raise ValueError(f"scRNA 参考数据缺少 {cell_type_key!r} 列")
    common = list(adata_sc.var_names.intersection(adata_sp.var_names))
    if len(common) < 50:
        raise ValueError(f"共同基因过少（{len(common)}），无法进行映射")

    sc_use = adata_sc[:, common].copy()
    sp_use = adata_sp[:, common].copy()
    sp_use.obsm["spatial"] = adata_sp.obsm["spatial"]

    # 1) 共同基因预处理 + 2) Tangram 映射训练
    tg.pp_adatas(sc_use, sp_use, genes=list(sc_use.var_names))
    ad_map = tg.map_cells_to_space(
        sc_use,
        sp_use,
        mode="clusters",
        cluster_label=cell_type_key,
        device=device,
        num_epochs=num_epochs,
    )

    # 3) 最近 spot 分配：tangram 1.0.4 的 adata_map.X 为 cell × spot 映射矩阵，
    #    每个细胞分配到映射概率最高的 spot，统计 spot 细胞类型计数 → 比例
    cell_types = sorted(adata_sc.obs[cell_type_key].unique().tolist())
    ct_index = {ct: i for i, ct in enumerate(cell_types)}
    mapping_matrix = np.asarray(ad_map.X)  # (n_cells, n_spots)
    spot_coords = np.asarray(sp_use.obsm["spatial"])
    # 加权坐标（供返回）：每个细胞的映射坐标 = 映射权重 × spot 坐标
    ad_map.obsm["spatial"] = mapping_matrix @ spot_coords
    nearest = mapping_matrix.argmax(axis=1)
    counts = np.zeros((sp_use.n_obs, len(cell_types)), dtype=np.float32)
    labels = ad_map.obs[cell_type_key].astype(str).to_numpy()
    for cell_idx, spot_idx in enumerate(nearest):
        counts[spot_idx, ct_index[labels[cell_idx]]] += 1
    # 归一化比例（处理无细胞分配的 spot：行和为 0 时保持 0，避免 NaN）
    row_sum = counts.sum(axis=1, keepdims=True)
    abundance = np.divide(
        counts, row_sum, out=np.zeros_like(counts, dtype=np.float32), where=row_sum > 0
    )
    sp_use.obsm["cell_abundance_tangram"] = abundance
    for i, ct in enumerate(cell_types):
        sp_use.obs[f"prop_{ct}"] = abundance[:, i]
    sp_use.uns["deconv_cell_types_tangram"] = cell_types
    return sp_use, ad_map


def compare_deconv(
    adata: AnnData,
    key_a: str = "cell_abundance",
    key_b: str = "cell_abundance_tangram",
) -> dict[str, object]:
    """对比两种反卷积方法（如 cell2location vs Tangram）的丰度一致性。

    对两个丰度矩阵（spot × 细胞类型）的**对应列**计算 Spearman 秩相关
    （`scipy.stats.spearmanr`），衡量两种方法在每个细胞类型上的
    空间丰度模式是否一致（正相关越高越一致）。

    Parameters
    ----------
    adata : AnnData
        同时含两种反卷积结果（obsm[key_a] 与 obsm[key_b]）的空间数据。
    key_a / key_b : str
        两种方法的丰度矩阵键（如 cell2location 的 "cell_abundance"、
        Tangram 的 "cell_abundance_tangram"）。

    Returns
    -------
    dict
        per_type：每种类型的 Spearman r 与 p 值；mean_spearman_r：整体平均。
    """
    from scipy.stats import spearmanr

    if key_a not in adata.obsm or key_b not in adata.obsm:
        raise ValueError(f"obsm 中缺少 {key_a!r} 或 {key_b!r}（请先运行对应反卷积）")
    a = np.asarray(adata.obsm[key_a])
    b = np.asarray(adata.obsm[key_b])
    if a.shape != b.shape:
        raise ValueError(f"两个丰度矩阵形状不一致：{a.shape} vs {b.shape}")
    per_type: dict[str, object] = {}
    for i in range(a.shape[1]):
        r, p = spearmanr(a[:, i], b[:, i])
        per_type[f"type{i}"] = {
            "spearman_r": round(float(r), 4),
            "p_value": round(float(p), 4),
        }
    mean_r = float(np.mean([v["spearman_r"] for v in per_type.values()]))
    return {
        "n_types": int(a.shape[1]),
        "n_spots": int(a.shape[0]),
        "per_type": per_type,
        "mean_spearman_r": round(mean_r, 4),
    }


def deconv_summary(adata: AnnData) -> dict[str, object]:
    """返回反卷积摘要（用于报告）。"""
    if "cell_abundance" not in adata.obsm:
        return {"error": "尚未运行反卷积（run_deconvolution）"}
    abundance = adata.obsm["cell_abundance"]
    cell_types = adata.uns.get("deconv_cell_types", [f"CT{i}" for i in range(abundance.shape[1])])
    mean_abundance = abundance.mean(axis=0)
    return {
        "n_spots": int(adata.n_obs),
        "n_cell_types": int(abundance.shape[1]),
        "cell_types": cell_types,
        "mean_abundance_per_type": {
            ct: float(round(float(m), 4)) for ct, m in zip(cell_types, mean_abundance, strict=True)
        },
    }
