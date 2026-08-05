# STOmics_101 时空组学学习计划

> 版本：v1.0 ｜ 日期：2026-08-05 ｜ 关联：docs/01_technology_roadmap_research.md（技术路线调研）、
> docs/02_roadmap_review.md（多 Agent 审核）
> 主线技术路线：**10x Visium + Python（Scanpy + Squidpy）全流程**（路线 A，经多 Agent 审核选定）

---

## 1. 学习目标

1. **理解原理**：掌握空间转录组（Spatial Transcriptomics）技术原理、数据格式
   （Visium 的 spot 坐标、h5ad 结构、空间邻接图），以及与传统单细胞转录组的区别与联系。
2. **掌握流程**：独立完成「数据获取 → QC → 过滤 → 标准化 → 降维 → 聚类 → marker 注释 →
   空间可视化 → 空间域识别 → 空间可变基因」的完整分析流程。
3. **会读会写**：能解读分析图表（空间散点图、UMAP、热图、Moran's I 结果），
   并为每个分析模块撰写规范的中文报告。
4. **工程习惯**：以 git 规范管理项目，模块化、可测试、可复现（固定随机种子、版本记录、
   参数 YAML、中间结果落盘）。
5. **进阶视野**（二期）：细胞通讯（LIANA）、反卷积（cell2location）、深度学习空间域
   （BANKSY/GraphST）、多切片整合（PASTE）、Stereo-seq 国产平台专题。

---

## 2. 学习路线总览（五阶段）

| 阶段 | 主题 | 对应开发任务 | 产出 |
| --- | --- | --- | --- |
| 0 | 前置准备：Linux/Python/git/conda | 环境搭建 | 可运行环境、项目骨架 |
| 1 | 时空组学基础与技术路线 | 调研文档 | docs/01、02 |
| 2 | 数据分析模块逐个击破 | 工具包 + 测试 | src/stomics + tests |
| 3 | 端到端实践分析 | 流程 + 真实数据 | 结果图表 + 报告 |
| 4 | 进阶主题（二期） | LIANA/反卷积/整合 | 进阶报告 |

---

## 3. 分阶段学习内容

### 阶段 0：环境与工程基础（0.5 周）

- Linux 基础命令、conda 环境管理、git 工作流（branch/PR/commit 规范）。
- Python 数据科学栈：numpy/pandas/matplotlib；h5ad/AnnData 数据容器。
- 产出：conda 环境 `stomics`（scanpy/squidpy），项目 git 仓库。

### 阶段 1：时空组学基础（1 周）

- 空间转录组技术发展史：从激光显微切割（LCM）→ 原位杂交（FISH）→ 原位测序 →
  高通量捕获测序（Visium/Slide-seq/Stereo-seq）→ 成像平台（MERFISH/Xenium）。
- 平台对比：分辨率、通量、基因覆盖、优缺点（见调研文档第 2 节）。
- Visium 数据格式：Space Ranger 输出（filtered_feature_bc_matrix、spatial/ 目录、
  tissue_positions、scalefactors_json）；AnnData 的 `obsm["spatial"]`。
- 学习材料：10x Genomics 官方文档、Scanpy 官方空间转录组教程、Squidpy 文档。

### 阶段 2：分析模块逐个击破（2 周，对应任务 4–5）

| 模块 | 关键概念 | 工具/函数 | 报告要求 |
| --- | --- | --- | --- |
| 数据获取（io） | Visium 数据结构、下载稳定性 | `scanpy.read_visium`、自研下载器 | 数据来源/体积/校验 |
| 质控（qc） | 总 counts、基因数、线粒体占比、spot 过滤 | `sc.pp.calculate_qc_metrics`、violin/空间图 | 过滤前后统计对比 |
| 过滤与标准化 | 基因/spot 最小阈值、HVG、normalize_total+log1p | `sc.pp.filter_*`、`sc.pp.highly_variable_genes` | 参数与理由 |
| 降维聚类 | PCA、邻居图、UMAP、Leiden | `sc.tl.pca`、`sc.pp.neighbors`、`sc.tl.umap`、`sc.tl.leiden` | 聚类数与图谱 |
| marker 注释 | 簇 marker 基因、已知细胞类型 marker 库 | `sc.tl.rank_genes_groups`、`sc.tl.score_genes` | 注释表与依据 |
| 空间可视化 | 空间散点图、表达叠加 | `sc.pl.spatial` | 组织结构与聚类对应 |
| 空间域识别 | 空间邻接图上的聚类/域 | `squidpy.gr.spatial_neighbors` + Leiden；进阶 BANKSY | 空间域图谱 |
| 空间可变基因 | Moran's I 空间自相关 | `squidpy.gr.spatial_autocorr`（moran） | SVG 列表与空间图 |

### 阶段 3：端到端实践分析（1 周，对应任务 6–7）

- 主案例：**10x Visium 小鼠脑 Sagittal Posterior（FF）**（`scanpy.datasets.visium_sge`）。
- 目标：走通全流程并输出模块化报告（每模块：方法/参数/图表/结论/工具版本/耗时/测试）。
- 进阶案例（可选）：人乳腺癌 `V1_Breast_Cancer_Block_A_Section_1`。

### 阶段 4：进阶主题（二期）

- 细胞通讯：LIANA（主）+ squidpy ligand_receptor（对照）。
- 反卷积：cell2location + Tangram（需 scRNA-seq 参考数据）。
- 深度学习空间域：BANKSY / GraphST / STAGATE 对比。
- 多切片整合：PASTE。
- 国产平台专题：Stereo-seq + SAW（路线 C），呼应 STOmics 主题。

---

## 4. 学习方法与规范

1. **动手为主**：每个模块先读文档/代码，再自己写实现，最后跑真实数据验证。
2. **写报告**：每个模块一份 Markdown 报告（模板见 `docs/reports/TEMPLATE.md`），
   包含工具测试记录（版本、参数、耗时、结果验证）。
3. **git 规范**：遵循 Conventional Commits（feat/fix/docs/test 等）；每个模块一个分支，
   merge 前跑通测试；README 记录使用方式。
4. **可复现**：所有随机过程固定 seed（如 42）；参数集中在 `config/*.yaml`；
   中间结果保存为 h5ad/CSV/PNG，不重复计算。
5. **提问与检索**：优先阅读官方文档（scanpy.readthedocs、squidpy.readthedocs、
   anndata.readthedocs），遇到报错先看 traceback 再查 issue。

---

## 5. 参考资源清单

| 资源 | 链接/说明 |
| --- | --- |
| Scanpy 官方教程（含空间转录组） | https://scanpy.readthedocs.io/en/stable/tutorials.html |
| Squidpy 文档 | https://squidpy.readthedocs.io/ |
| AnnData 文档 | https://anndata.readthedocs.io/ |
| 10x Visium 数据集 | https://www.10xgenomics.com/datasets |
| Space Ranger 文档 | https://www.10xgenomics.com/support/software/space-ranger/latest |
| 华大 STOmics / SAW | https://www.stomics.tech |
| 中文教程 | CSDN/知乎「空间转录组 Scanpy 教程」系列；生信技能树等 |
| 论文 | Squidpy (Nat Methods 2022)、SCANPY (Genome Biol 2018)、Meta-Review (Cells 2025) |
