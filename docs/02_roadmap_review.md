# STOmics_101 技术路线多 Agent 审核报告

> 版本：v1.0 ｜ 日期：2026-08-05 ｜ 审核对象：docs/01_technology_roadmap_research.md
> 审核方式：3 个独立审核 Agent 并行审核（角色分工：平台专家 / 工具链专家 / 流程工程师），
> 各自独立阅读调研文档后给出书面结论，本文为结论汇总与最终决议。

---

## 1. 审核过程

| Agent | 角色 | 审核重点 |
| --- | --- | --- |
| Agent A | 时空组学技术平台专家 | 平台选型（Visium vs Stereo-seq vs 成像平台）、平台参数准确性、实践数据选择 |
| Agent B | 空间转录组生信工具专家 | 工具链选型（Scanpy/Squidpy 生态）、各分析环节工具、MVP 范围 |
| Agent C | 生物信息学流程工程师 | 流程完整性、数据下载可行性、报告产出形式、Python 包工程结构 |

三个 Agent 均阅读了 `docs/01_technology_roadmap_research.md`，从各自专业角度独立给出结论，
**三个 Agent 一致认可路线 A（10x Visium + Python 全流程）作为主路线**，同时各自提出修订建议。

---

## 2. 审核意见汇总

### 2.1 Agent A —— 技术平台审核

**结论：同意路线 A。** Visium 是当前使用最广的 ST 平台（引用量与装机量最高），
教程与公开数据最丰富，全转录组、~5,000 spots，最适合跑通学习全流程；
Stereo-seq（路线 C）英文资料/生态仍少、SAW 需授权与芯片 mask，宜作扩展章节；
成像平台（路线 D）仅测预设 panel 且依赖商业软件，不宜作主线。

需要修正的参数表述（已修订进 v1.1）：

| 位置 | 原表述 | 修订后 |
| --- | --- | --- |
| 2.1 平台表 Visium HD 行 | 2 µm bin / 8 µm 单元 | 8 µm bin（2 µm 探针间距） |
| 2.1 平台表 MERFISH 行 | 100–10,000 基因 | 100–600 基因（预设 panel） |
| 2.2 Visium HD 简述 | 2 µm 方形 bin | 8 µm 方形 bin（2 µm 探针间距） |

数据选择建议（已采纳）：
- `scanpy.datasets.visium_sge()` 内置的是 **Sagittal（Anterior/Posterior）系列**，
  并非冠状切片；建议使用 `V1_Mouse_Brain_Sagittal_Posterior`（Scanpy 官方空间教程同款，
  可自动下载），或以人乳腺癌 `V1_Breast_Cancer_Block_A_Section_1` 作补充案例。

风险提示：项目名「STOmics」与华大 BGI 注册商标同名，存在品牌冲突风险 → 已在 README 中
注明本项目为学习项目、与华大 STOmics 平台无关联。

### 2.2 Agent B —— 分析工具链审核

**结论：主线属实。** Scanpy + Squidpy（scverse 生态）是 Python 侧空间转录组事实标准，
教程/数据/可复现性均优于 R 侧，路线 A 合理。

修订建议（已采纳）：

| 环节 | 修订内容 |
| --- | --- |
| 空间聚类（3.2） | BayesSpace 标注为 R 包；补充 **BANKSY**（评测表现佳、大规模友好）；进阶以 GraphST/STAGATE 为主 |
| SVG（3.3） | Moran's I 入门即可，进阶评测推荐 SPARK-X / nnSVG |
| 细胞通讯（3.4） | 补充 **LIANA**（2024–2025 社区主流，scverse 生态）作为主工具，squidpy.lr 作对照 |
| 反卷积（3.5） | cell2location 仍是 Python 首选，补充 **Tangram** 作对照 |
| 范围控制 | **明确两阶段**：MVP（Scanpy+Squidpy+Matplotlib：QC→归一化→Leiden→Moran's I→空间可视化）+ 二期进阶（通讯/反卷积/整合），避免学习项目摊子过大 |

### 2.3 Agent C —— 流程工程与数据审核

**结论：路线 A 可行，需补 3 处关键设计**（全部采纳，纳入开发计划）：

1. **流程完整性**：补显式基因/spot 过滤（`min_genes/min_cells`、HVG）、
   **marker 注释**（`score_genes` + 已知 marker 库做生物学解读，学习项目核心产出）、
   随机种子固定、中间结果 h5ad 落盘。
2. **数据下载**：`visium_sge` 从 figshare 下载（约 100–300MB，需联网，国内访问不稳定）→
   **必须封装下载器**（重试 + 缓存到 `data/`，`include_hires_tiff=False`）；
   备选 10x 官网 `cf.10xgenomics.com` 直链。
3. **报告形式**：**Markdown 静态报告 + jinja2 自动生成**——每模块一份 md
   （结论/参数/图表/工具版本与耗时/测试结果），README 汇总索引；不引入复杂 HTML 自动化。
4. **包结构**：`src/` 布局，模块划分 io/qc/normalize/cluster/domains/svg/comm/deconv/report；
   typer CLI（`run-all` + 单步子命令）；YAML 配置；pytest 单元+集成测试（小合成 AnnData）；
   ruff 规范。

---

## 3. 对调研文档的修订清单（v1.0 → v1.1）

1. Visium HD 分辨率参数修正（3 处）。
2. MERFISH 基因数修正（1 处）。
3. 3.2 表：BayesSpace 标注 R 包；补充 BANKSY。
4. 3.4 表：补充 LIANA。
5. 3.5 表：补充 Tangram。
6. 第 5 节数据表：明确 visium_sge 为 Sagittal 系列、figshare 源、体积与下载建议。
7. 第 6 节改为「推荐结论（经多 Agent 审核确认，v1.1）」，并新增 6.1 两阶段开发规划。

---

## 4. 最终决议

**选定主技术路线：路线 A —— 10x Visium + Python（Scanpy + Squidpy）全流程。**

### 4.1 决策矩阵（5 项指标，★ 越多越好）

| 路线 | 使用广泛度 | 学习资料 | 数据可得性 | 工具成熟度 | 全开源可复现 | 综合 |
| --- | --- | --- | --- | --- | --- | --- |
| **A. Visium + Python** | ★★★★★ | ★★★★★ | ★★★★★ | ★★★★★ | ★★★★★ | **选中** |
| B. Visium + R（Seurat） | ★★★★ | ★★★★ | ★★★★★ | ★★★★ | ★★★★ | 备选 |
| C. Stereo-seq + SAW | ★★★ | ★★★ | ★★ | ★★★ | ★★★ | 进阶专题 |
| D. 成像平台（MERFISH/Xenium） | ★★★★ | ★★★ | ★★★ | ★★★ | ★★★ | 进阶专题 |

### 4.2 开发范围决议

- **MVP 主线（本期完成）**：数据获取→QC→基因过滤/HVG→归一化→PCA→Leiden→marker 注释→
  空间可视化→空间域识别→Moran's I SVG→模块化报告；配套工具包、测试与报告。
- **二期进阶（后续）**：LIANA 通讯、cell2location/Tangram 反卷积、BANKSY/GraphST 空间域、
  PASTE 多切片整合、Stereo-seq（路线 C）专题。

### 4.3 实践数据决议

- 主案例：**10x Visium 小鼠脑 Sagittal Posterior（FF）**，`scanpy.datasets.visium_sge()`
  自动下载，结构清晰、体积适中、教程成熟。
- 备选/进阶：人乳腺癌 `V1_Breast_Cancer_Block_A_Section_1`（含细胞注释，便于反卷积）。

---

## 5. 风险与缓解

| 风险 | 缓解措施 |
| --- | --- |
| figshare 下载不稳定/慢 | 封装下载器（重试、缓存、`include_hires_tiff=False`）；备选 10x 官网直链 |
| STOmics 与华大商标冲突 | README 声明本项目为学习项目，与华大 STOmics 无关联 |
| 学习范围过大 | 严格执行 MVP/二期两阶段边界，MVP 内不做通讯与反卷积 |
| 分析结果生物学解读偏差 | marker 注释采用公开 marker 库（如小鼠脑皮层分层 marker）+ 文献交叉验证 |

---

## 6. 审核结论

> **通过。** 三个独立审核 Agent 一致认可路线 A 为当前最主流、最适合学习项目的技术路线；
> 审核提出的参数修正、工具补充、流程补强、工程化建议已全部纳入 v1.1 调研文档与开发计划。
> 下一步：编写学习计划与开发计划（docs/03_learning_plan.md、docs/04_development_plan.md）。
