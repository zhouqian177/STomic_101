# 多方法空间域对比报告（四期：Leiden / 空间邻接 / GraphST）

> 模块：advanced_domains（compare_domains_matrix） ｜ 生成时间：2026-08-06 ｜ 报告版本：v1.0
> 数据：10x Visium 小鼠脑 Sagittal Posterior（2,996 spots）

---

## 1. 结论摘要

- **`compare_domains_matrix` 多方法对比模块开发完成并通过测试**（新增 2 项单元测试，
  模块共 5 项全过）：对多个分区列两两计算 **ARI（调整兰德指数）+ NMI（归一化互信息）**
- 真实数据三方法对比（三期 graphst_adata 结果）：
  - **leiden（GraphST 内部聚类）↔ spatial_domains（一期空间邻接 Leiden）：ARI=0.2483，NMI=0.5059**
  - graphst_domains 与 leiden 为同一来源（GraphST 内部 Leiden 结果的复制），ARI=NMI=1.0
- 说明：原规划的 STAGATE 因无法安装（PyPI 无包 + GitHub 构建失败）未能加入，
  以「表达聚类 / 空间邻接域 / GraphST 域」三方法对比替代

## 2. 方法

| 分区 | 来源 | 原理 |
| --- | --- | --- |
| leiden | 三期 graphst_adata 中的列 | **GraphST 内部**搜索分辨率后的 Leiden（嵌入空间聚类） |
| spatial_domains | 一期 domains 模块 | squidpy 空间邻接图 + igraph/leidenalg（纯空间） |
| graphst_domains | 三期 advanced_domains | GraphST 图对比学习嵌入 + Leiden（结果复制自内部 leiden） |

对比指标（`sklearn.metrics`）：
- **ARI**：调整兰德指数（-1~1，1 完全一致，0 随机）
- **NMI**：归一化互信息（0~1，1 完全一致）

实现见 `src/stomics/advanced_domains.py`：`compare_domains_matrix(adata, keys)` → {keys, pairs}。

## 3. 结果

| 方法 A | 方法 B | ARI | NMI |
| --- | --- | --- | --- |
| leiden | spatial_domains | **0.2483** | **0.5059** |
| leiden | graphst_domains | 1.0000 | 1.0000 |
| spatial_domains | graphst_domains | **0.2483** | **0.5059** |

**解读**：
- `leiden` 与 `graphst_domains` 完全相同（ARI=NMI=1.0）——两者实为同一分区：
  GraphST 的 `clustering` 内部用 `sc.tl.leiden` 并写 `obs["leiden"]`，
  三期模块再把结果复制为 `graphst_domains`。对比矩阵如实反映这一实现细节。
- 表达空间聚类（Leiden）与空间邻接域（spatial_domains）ARI=0.25、NMI=0.51：
  两种分区存在中等对应（NMI 0.51 表明信息重叠可观），但空间域的连续性
  使两者不完全一致——符合「表达相似 vs 空间连续」两类划分的预期差异。
- 对比矩阵框架可直接扩展：加入 STAGATE/BANKSY 等新方法（安装可用后）只需
  提供分区列即可自动纳入两两对比。

## 4. 工具测试记录

| 工具 | 版本 | 测试结果 |
| --- | --- | --- |
| scikit-learn | 随环境 | ARI/NMI ✓ |
| advanced_domains | — | 5 项测试通过 ✓（含新增矩阵对比 2 项） |
| STAGATE | 无法安装 | PyPI 无发行版；GitHub 源码构建失败（已记录） |

## 5. 结论与下一步

- **结论**：多方法空间域对比框架完成（ARI+NMI 矩阵），真实数据三方法对比清晰呈现
  「表达聚类 vs 空间域」的中等相关性；STAGATE 安装受限已记录。
- **下一步**：① STAGATE/BANKSY 安装可用后加入对比矩阵；② 结合组织图像
  （H&E）的空间域评估；③ 将 ARI/NMI 对比自动化为报告表格。
