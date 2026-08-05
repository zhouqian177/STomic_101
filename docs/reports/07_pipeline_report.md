# 端到端分析流程报告（Pipeline Report）

> 模块：pipeline ｜ 生成时间：2026-08-05 ｜ 报告版本：v1.0
> 数据：10x Visium 小鼠脑 Sagittal Posterior（FF，Visium 1.1.0）
> 流程：数据获取 → QC → 标准化 → 降维聚类 → 注释 → 空间域 → 空间可变基因 → 报告

---

## 1. 结论摘要

- 全流程一键运行成功，总耗时 **129.2 秒**（单机 CPU，3355 spots 级数据）
- 端到端产出：`adata_pipeline.h5ad`（中间结果）、4 张关键图表、7 份模块报告
- 分析结论：小鼠脑切片完成 12 个表达簇与 21 个空间域的识别，注释以少突胶质细胞
  （58.4%）为主、神经元次之；Moran's I 识别出 1,993 个显著空间可变基因，
  top SVG（Mbp/Pcp2/Ttr 等）与已知脑区结构高度吻合

## 2. 流程与耗时

| 步骤 | 模块 | 耗时（约） | 产出 |
| --- | --- | --- | --- |
| 1. 数据获取 | io | <1s（缓存命中） | data/raw/V1_Mouse_Brain_Sagittal_Posterior/ |
| 2. QC + 过滤 | qc | ~15s | 2996 spots × 19012 genes |
| 3. 标准化 + HVG | normalize | ~5s | 2000 HVG，adata.raw 备份 |
| 4. 降维聚类（PCA/UMAP/Leiden） | cluster | ~10s | 12 个簇 |
| 5. marker 注释 | annotation | ~5s | 4 类细胞类型注释 |
| 6. 空间邻接 + 空间域（Leiden） | domains | ~10s | 21 个空间域 |
| 7. 空间可变基因（Moran's I） | svg | ~80s | 2000 基因，1993 显著 |
| 8. 落盘 + 图表 + 报告 | report | ~5s | h5ad / PDF / Markdown |

## 3. 关键结果汇总

| 环节 | 指标 | 数值 |
| --- | --- | --- |
| 数据 | 原始 spots × genes | 3,355 × 32,285 |
| QC | 过滤后 spots × genes | 2,996 × 19,012（保留 89.3% spots） |
| 标准化 | HVG 数 | 2,000 |
| 聚类 | Leiden 簇数 | 12 |
| 注释 | 主要细胞类型 | 少突胶质细胞 58.4%、兴奋性神经元 21.0% |
| 空间域 | 空间域数 | 21 |
| SVG | 显著空间可变基因 | 1,993 / 2,000（FDR < 0.05） |

## 4. 关键图表

| 图表 | 路径 | 内容 |
| --- | --- | --- |
| UMAP 聚类 | `results/figures/umap_leiden.pdf` | 12 个表达簇的 UMAP 分布 |
| 空间聚类 | `results/figures/show_spatial_leiden.pdf` | Leiden 簇在组织切片上的空间分布 |
| 空间域 | `results/figures/show_spatial_domains.pdf` | 21 个空间域的组织切片分布 |
| Top SVG | `results/figures/show_top_svg.pdf` | top 6 空间可变基因的空间表达图 |

## 5. 可复现性

- 随机种子固定（seed=42，YAML 可配），Leiden/PCA/UMAP 均可复现（已有测试验证）
- 全部参数集中在 `config/default.yaml`，单文件管理
- 中间结果落盘 `results/intermediate/`，图表输出 `results/figures/`
- 命令：`stomics run-all --config config/default.yaml`（或 `python -m stomics.pipeline`）

## 6. 工具测试记录

| 工具 | 版本 | 测试结果 |
| --- | --- | --- |
| scanpy | 1.11.5 | pytest 通过 ✓ |
| squidpy | 1.8.2 | pytest 通过 ✓ |
| igraph | 1.0.0 | pytest 通过 ✓ |
| leidenalg | 0.12.0 | pytest 通过 ✓ |
| anndata | 0.12.19 | pytest 通过 ✓ |

详细测试见 `docs/reports/02_tool_testing.md`。

## 7. 结论与下一步

- **结论**：端到端流程在真实 Visium 数据上完整跑通，各环节结果生物学合理，
  报告体系（每模块一份）符合开发计划 M4 验收标准。
- **下一步**（二期）：细胞通讯（LIANA）、反卷积（cell2location）、深度学习空间域
  （BANKSY/GraphST）、多切片整合（PASTE）、Stereo-seq 专题。
