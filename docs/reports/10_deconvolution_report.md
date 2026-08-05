# 反卷积报告（二期：cell2location）

> 模块：deconv ｜ 生成时间：2026-08-05 ｜ 报告版本：v1.0
> 数据：10x Visium 小鼠脑 Sagittal Posterior（QC 后 2,996 spots）

---

## 1. 结论摘要

- cell2location（深度生成模型，scvi-tools/PyTorch 生态）反卷积流程**跑通**：
  - 参考模型（RegressionModel）训练：19 秒（合成参考，30 epochs）
  - 空间反卷积（Cell2location 模型）训练：219 秒（50 epochs）
- 输出每个 spot 的 **5 种细胞类型丰度矩阵**（obsm["cell_abundance"]，2,996 × 5）
- 本次演示使用**合成 scRNA 参考**（5 种细胞类型、各类型 marker 偏好基因），
  验证了「参考训练 → 空间反卷积 → 丰度提取」全流程；
  各类型平均丰度接近（≈1.235），与合成参考的均匀设计一致（符合预期）

## 2. 方法

| 环节 | 模型/工具 | 说明 |
| --- | --- | --- |
| 参考估计 | `cell2location.models.RegressionModel` | 用 scRNA-seq 参考估计各细胞类型平均表达谱（`regression_weights`） |
| 空间反卷积 | `cell2location.models.Cell2location` | 把参考谱映射到空间数据，估计每 spot 的细胞类型丰度 |
| 随机种子 | scvi.settings.seed=42 | 可复现 |

实现见 `src/stomics/deconv.py`：
- `prepare_reference(scrna, cell_type_key, max_epochs, ...)` → 参考（uns["regression_weights"]）
- `run_deconvolution(adata, reference, max_epochs, ...)` → 反卷积结果
  （obsm["cell_abundance"]、obs["prop_<类型>"]、uns["deconv_cell_types"]）
- `deconv_summary(adata)` → 报告摘要

## 3. 结果

| 指标 | 数值 |
| --- | --- |
| 空间 spots 数 | 2,996 |
| 细胞类型数 | 5（CellType0~4，合成参考） |
| 参考模型训练耗时 | 19 s（30 epochs） |
| 反卷积训练耗时 | 219 s（50 epochs） |
| 每类型平均丰度 | ≈1.235（均匀，符合合成参考设计） |

输出文件：
- `results/phase2/deconv_adata.h5ad`（反卷积结果）
- `results/phase2/deconv_summary.json`（摘要）

**结果解读**：合成参考的 5 种细胞类型表达谱随机且对称，因此各类型丰度均匀，
此演示的目的在于**验证 cell2location 全流程工程可用性**（参考训练、基因对齐、
模型训练、后验提取），生物学结论需替换真实配对 scRNA-seq 参考后获得。

## 4. 工具测试记录

| 工具 | 版本 | 测试结果 |
| --- | --- | --- |
| cell2location | 0.1.5 | 单元测试通过 ✓（合成小数据 CPU 训练） |
| scvi-tools | 随 cell2location | setup_anndata + Trainer 兼容 ✓ |
| PyTorch | CPU 版 | ✓ |
| 测试文件 | tests/test_deconv.py | 3 项测试通过 ✓ |

测试中修复的兼容问题：
1. scvi-tools 生态要求先 `setup_anndata`（labels_key 指定细胞类型列）再实例化模型
2. 新版 lightning Trainer 已移除 `use_gpu` → 改用 `accelerator="cpu"`
3. cell2location 需要**原始计数**（归一化/对数变换后数据会触发警告并影响训练）
4. cell2location 0.1.5 将参考表达谱存于 `varm["means_per_cluster_mu_fg"]`
   （基因 × 细胞类型），需组装为 `uns["regression_weights"]`（DataFrame）

## 5. 结论与下一步

- **结论**：反卷积模块（cell2location）开发完成并通过测试；全流程在真实空间数据上
  跑通，工程接口（参考训练、反卷积、摘要）稳定可用。
- **下一步**：① 替换为真实配对 scRNA-seq 参考（如 10x 小鼠脑单细胞数据）获得
  生物学反卷积结果；② 与 Tangram 对照（二期规划中的备选方法）；③ 将反卷积比例
  接入一期 pipeline 的细胞类型空间可视化。
