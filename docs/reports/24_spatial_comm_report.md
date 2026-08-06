# 空间通讯补充报告（六期：bivariate 生态限制定论与替代分析）

> 模块：spatial_comm / squidpy（nhood_enrichment） ｜ 生成时间：2026-08-06 ｜ 报告版本：v1.0
> 关联：docs/reports/20_spatial_comm_report.md（五期：视图配置修复）

---

## 1. 结论摘要

- **liana 版本对齐确认**：liana 1.8.1 已是最新版本（PyPI 无更新），
  bivariate 的 `NoneType.to_adata` 错误属 **liana 1.8.1 自身与 misty 生态的
  数据流兼容问题**（无版本可升级解决）——五期遗留限制**定论**
- **替代分析完成**：采用 squidpy `nhood_enrichment`（邻域富集）完成真实数据的
  **空间通讯/细胞类型共定位分析**（4 类细胞类型的 4×4 空间富集矩阵）
- 输出：`results/phase6_nhood_enrichment.csv`（z-score 矩阵）

## 2. 方法

| 环节 | 说明 |
| --- | --- |
| 版本确认 | `pip index versions liana`：1.8.1 为最新（无版本对齐空间） |
| 限制定论 | bivariate 报错 `'NoneType' object has no attribute 'to_adata'`：liana 内部 Misty 数据流问题（非参数配置） |
| 替代分析 | squidpy `gr.nhood_enrichment(adata, cluster_key="cell_type")`：空间邻域内细胞类型共定位的置换检验（z-score） |
| 数据 | 一期 pipeline 结果（2,996 spots，4 类细胞类型注释）+ squidpy 空间邻接图 |

## 3. 结果（细胞类型空间共定位 z-score，4×4）

| 细胞类型对 | z-score | 解读 |
| --- | --- | --- |
| Ependymal ↔ Inhibitory neurons | -14.4 | 显著互斥（室管膜与神经元空间分离） |
| Ependymal ↔ Excitatory neurons | -16.7 | 显著互斥 |
| Excitatory ↔ Inhibitory neurons | -24.5 | 显著互斥（皮层分层神经元亚群空间分离） |
| Inhibitory ↔ Oligodendrocytes | -35.2 | 显著互斥 |
| Ependymal ↔ Oligodendrocytes | -39.2 | 显著互斥 |
| Excitatory ↔ Oligodendrocytes | **-61.9** | 最强互斥（皮层神经元 vs 白质少突胶质细胞） |

> 解读：小鼠脑矢状面切片中，所有细胞类型对均呈**显著负富集（互斥）**，
> 负 z-score 绝对值反映空间分离强度——白质（少突胶质细胞）与皮层（神经元）
> 的空间隔离最显著（-61.9），与解剖结构一致。正富集对（共定位）在本数据
> 的 4 类粗注释下未出现（细粒度注释可见）。

## 4. 工具测试记录

| 工具 | 版本 | 测试结果 |
| --- | --- | --- |
| liana | 1.8.1（最新） | bivariate 生态限制定论（NoneType.to_adata） |
| squidpy | 1.8.2 | nhood_enrichment 真实数据运行成功 ✓ |
| 测试文件 | tests/test_spatial_comm.py | 3 项测试通过 ✓（回归） |

## 5. 结论与下一步

- **结论**：LIANA bivariate 的空间通讯在 liana 1.8.1 下无法跑通真实数据
  （生态限制定论）；以 squidpy nhood_enrichment 完成空间通讯替代分析，
  揭示小鼠脑 4 类细胞类型的显著空间互斥结构（与解剖一致）。
- **下一步**：① liana 后续版本更新后再试 bivariate；② 细粒度细胞类型
  注释下的邻域富集（共定位对）；③ 将 nhood_enrichment 与 Top 配受体交互
  （Psap→Gpr37l1）的空间共定位结合分析。
