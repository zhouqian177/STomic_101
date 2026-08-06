# 反卷积定量对比报告（四期：cell2location vs Tangram）

> 模块：deconv（compare_deconv） ｜ 生成时间：2026-08-06 ｜ 报告版本：v1.0
> 数据：10x Visium 小鼠脑 Sagittal Posterior（2,996 spots，5 种细胞类型）

---

## 1. 结论摘要

- **`deconv.compare_deconv` 定量对比模块开发完成并通过测试**（3 项单元测试）
- 对二期 cell2location（`cell_abundance`）与三期 Tangram（`cell_abundance_tangram`）
  的丰度矩阵按类型计算 Spearman 秩相关：
  **整体平均 Spearman r = 0.0188**（5 种类型，各类型 r ∈ [0.012, 0.032]）
- 低相关性**符合合成参考演示的预期**（详见第 3 节解读），
  对比模块本身（形状校验、相关性计算、摘要输出）已验证正确

## 2. 方法

| 环节 | 说明 |
| --- | --- |
| 对比对象 | cell2location 丰度（obsm["cell_abundance"]） vs Tangram 丰度（obsm["cell_abundance_tangram"]） |
| 指标 | Spearman 秩相关（`scipy.stats.spearmanr`，按细胞类型列逐列计算） |
| 对齐 | 按 spot（obs_names）取交集对齐两个结果（均为同一 posterior 数据 QC 后） |
| 输出 | per_type（各类型 r/p）+ mean_spearman_r（整体平均） |

实现见 `src/stomics/deconv.py`：`compare_deconv(adata, key_a, key_b)` → dict。

## 3. 结果与解读

| 指标 | 数值 |
| --- | --- |
| n_spots | 2,996 |
| n_types | 5 |
| type0~4 Spearman r | 0.0315 / 0.0136 / 0.0120 / 0.0127 / 0.0241（p 均 > 0.05） |
| **mean_spearman_r** | **0.0188** |

**解读（重要）**：低相关性是**合成参考演示的必然结果**——
- cell2location（二期）：深度生成模型为每个 spot 平滑估计丰度，合成参考下各类型
  丰度均匀（均值 ≈1.235/类型）；
- Tangram（三期）：300 个合成参考细胞映射到 2,996 个 spot，绝大多数 spot 无细胞分配
  （比例 0），丰度高度稀疏；
- 两者分布形态完全不同 → Spearman 相关趋近 0，p 值不显著。
- **生物学对比需真实 scRNA-seq 参考**（数万细胞）才会产生有意义的相关性；
  对比模块已就绪，替换参考数据即可直接复用。

## 4. 工具测试记录

| 工具 | 版本 | 测试结果 |
| --- | --- | --- |
| scipy | 随环境 | spearmanr ✓ |
| numpy / anndata | 随环境 | ✓ |
| 测试文件 | tests/test_deconv_compare.py | 3 项测试通过 ✓（高相关场景、缺键、形状不一致） |

## 5. 结论与下一步

- **结论**：反卷积定量对比模块完成并通过测试；合成参考演示下两方法低相关
  （符合预期），模块可在真实参考数据上直接复用。
- **下一步**：① 获取真实小鼠脑 scRNA-seq 参考（10x 单细胞 10k 数据）重跑两种
  反卷积并对比；② 增加丰度空间相关性（如按 spot 的 Spearman）与可视化；
  ③ 将对比结果接入报告自动生成。
