# 空间域进阶报告（三期：GraphST 对比）

> 模块：advanced_domains ｜ 生成时间：2026-08-05 ｜ 报告版本：v1.0
> 数据：10x Visium 小鼠脑 Sagittal Posterior（QC 后 2,996 spots）

---

## 1. 结论摘要

- **GraphST 空间域识别完成**：在真实 Visium 数据上运行成功（耗时 424.9 秒），识别出 **10 个空间域**
- 与一期方法（空间邻接 + Leiden，21 个空间域）对比，**ARI = 0.2483**
- ARI 中等偏低：两类方法分区粒度与原理不同（一期为经典图聚类、域较多；GraphST 为图对比学习嵌入 + 聚类、域较少），两者各有侧重，可互为补充

## 2. 方法

| 环节 | 一期（baseline） | 三期（GraphST） |
| --- | --- | --- |
| 原理 | squidpy 空间邻接图 + igraph/leidenalg（Leiden 聚类） | 图自监督对比学习嵌入（GNN）→ PCA → Leiden |
| 参数 | 分辨率 1.0，k=6 最近邻 | n_clusters=10、n_neighbors=3、radius=50、method=leiden |
| 耗时 | ~10 s | 424.9 s |
| 实现 | `src/stomics/domains.py` | `src/stomics/advanced_domains.py` |

实现要点（`run_graphst`）：
1. `GraphST.preprocess`（HVG 3,000 + 归一化 + log1p + scale）
2. `GraphST.construct_interaction`（空间邻接图，n_neighbors=3）
3. `GraphST.get_feature`（图对比学习，生成嵌入 `feat`；因 1.1.1 的 clustering 硬编码读取 `emb`，需复制为 `emb`）
4. `GraphST.clustering`（结果固定写入 `obs["domain"]`，复制到 `obs["graphst_domains"]`）

## 3. 结果

| 指标 | 一期（spatial_domains） | GraphST（graphst_domains） |
| --- | --- | --- |
| 空间域数 | 21 | 10 |
| 域规模（spots/域） | 34~218 | 更粗粒度 |
| 耗时 | ~10 s | 424.9 s |
| **ARI（一致性）** | — | **0.2483** |

**ARI 解读**：ARI=0.25 表示两种分区存在一定对应关系但差异明显——
- 一期 Leiden 在空间邻接图上以分辨率 1.0 得到 21 个细粒度域；
- GraphST 在嵌入空间聚类为 10 个粗粒度域（n_clusters 显式指定）；
- 两者可互为验证：一期适合精细结构，GraphST 适合全局结构表征。

## 4. 工具测试记录

| 工具 | 版本 | 测试结果 |
| --- | --- | --- |
| GraphST | 1.1.1 | 单元测试通过 ✓（合成数据 3 项） |
| PyTorch | 2.13.0+cpu | ✓ |
| scikit-learn | 随环境 | ARI 计算 ✓ |
| 测试文件 | tests/test_advanced_domains.py | 3 项测试通过 ✓ |

适配说明（GraphST 1.1.1 的 API 细节）：
1. `get_feature` 生成 `obsm["feat"]`，而 `clustering` 硬编码读取 `obsm["emb"]` → 显式复制
2. `clustering` 结果固定写入 `obs["domain"]`（key 参数未生效）→ 复制到指定列
3. `preprocess` 的 `seurat_v3` 要求原始计数（对数化数据会告警）

## 5. 结论与下一步

- **结论**：GraphST 空间域模块开发完成并通过测试；真实数据上成功识别 10 个域，
  与一期方法 ARI=0.25，体现了两类方法（经典图聚类 vs 图深度学习）的差异与互补。
- **下一步**：① 调参对比（n_clusters/radius/refinement）对 ARI 的影响；
  ② 增加 BANKSY（R）/ STAGATE 方法对比；③ 将 GraphST 嵌入用于跨切片整合辅助。
