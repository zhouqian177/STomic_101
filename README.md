# STomic_101 —— 时空组学（Spatial Omics）学习与实践项目

> 一个面向初学者的、可复现的时空组学（空间转录组）分析学习仓库。
> 主线技术路线：**10x Visium + Python（Scanpy + Squidpy）全流程**（经多 Agent 审核选定）。

> ⚠️ 声明：本项目为个人学习项目，与华大智造 **STOmics** 品牌及平台**无任何关联**；
> 仓库名 "STomic_101" 表示"时空组学入门（101）"之意。

## 快速开始

```bash
# 1. 创建环境
conda env create -f environment.yml   # 或 conda create -n stomics python=3.11 && conda run -n stomics pip install -r requirements.txt

# 2. 安装工具包
conda run -n stomics pip install -e .

# 3. 下载数据（10x Visium 小鼠脑 Sagittal Posterior）
conda run -n stomics stomics fetch-data

# 4. 一键运行全流程
conda run -n stomics stomics run-all --config config/default.yaml

# 5. 查看报告
#    docs/reports/ 下按模块阅读；results/ 下查看图表
```

## 目录导航

| 路径 | 内容 |
| --- | --- |
| `docs/01_technology_roadmap_research.md` | 技术路线调研（多平台/多工具链对比） |
| `docs/02_roadmap_review.md` | 多 Agent 审核报告与最终决议 |
| `docs/03_learning_plan.md` | 学习计划 |
| `docs/04_development_plan.md` | 开发计划 |
| `docs/reports/` | 各功能模块分析报告（含工具测试） |
| `src/stomics/` | 分析工具包（io/qc/normalize/cluster/annotation/domains/svg/report/cli） |
| `config/default.yaml` | 全流程参数配置 |
| `workflows/run_pipeline.py` | 端到端分析流程 |
| `tests/` | pytest 单元测试 |

## 分析流程总览

```
数据获取(io) → 质控(qc) → 过滤/标准化(normalize) → 降维聚类(cluster)
→ marker 注释(annotation) → 空间可视化 → 空间域识别(domains) → 空间可变基因(svg) → 报告(report)
```

**二期进阶功能**：

| 模块 | 功能 | 工具 | 报告 |
| --- | --- | --- | --- |
| `comm.py` | 细胞通讯 | LIANA + squidpy ligrec | `docs/reports/08_communication_report.md` |
| `integrate.py` | 多切片整合 | PASTE（POT FGW） | `docs/reports/09_integration_report.md` |
| `deconv.py` | 空间反卷积 | cell2location + Tangram | `docs/reports/10_deconvolution_report.md` |

**三期进阶功能**：

| 模块 | 功能 | 工具 | 报告 |
| --- | --- | --- | --- |
| `advanced_domains.py` | 空间域进阶（对比一期） | GraphST（图对比学习） | `docs/reports/12_spatial_domains_report.md` |
| `deconv.run_tangram` | 反卷积对照 | Tangram（映射法） | `docs/reports/13_deconv_comparison_report.md` |
| `comm.run_liana` | 通讯补充（mouse 资源） | LIANA mouseconsensus | `docs/reports/14_liana_mouse_report.md` |

**四期进阶功能**：

| 模块 | 功能 | 工具 | 报告 |
| --- | --- | --- | --- |
| `spatial_comm.py` | 空间模式通讯 | LIANA `liana.mt.sp`（Misty 空间建模） | `docs/reports/16_spatial_comm_report.md` |
| `deconv.compare_deconv` | 反卷积定量对比 | Spearman 相关 | `docs/reports/17_deconv_compare_report.md` |
| `advanced_domains.compare_domains_matrix` | 多方法空间域对比 | ARI + NMI 矩阵 | `docs/reports/18_domains_matrix_report.md` |

**五期进阶功能**：

| 模块 | 功能 | 工具 | 报告 |
| --- | --- | --- | --- |
| `spatial_comm`（视图配置） | 空间通讯视图修复 + Top 交互可视化 | liana.mt.sp（intra/extra） | `docs/reports/20_spatial_comm_report.md` |
| `deconv`（升级对比） | 扩大参考重跑 Tangram + Spearman | tangram + compare_deconv | `docs/reports/21_deconv_compare_report.md` |
| `integrate`（3D） | 多切片 3D 重建可视化 | PASTE + Matplotlib 3D | `docs/reports/22_3d_reconstruction_report.md` |

**六期进阶功能**：

| 模块 | 功能 | 工具 | 报告 |
| --- | --- | --- | --- |
| 空间通讯（替代分析） | bivariate 生态限制定论 + 邻域富集 | squidpy nhood_enrichment | `docs/reports/24_spatial_comm_report.md` |
| 反卷积对比定稿 | 各期对比汇总 + 真实参考评估 | compare_deconv | `docs/reports/25_deconv_compare_report.md` |
| 3D 表面重建 | marching cubes 表面提取 | scikit-image | `docs/reports/26_3d_surface_report.md` |

```
# 二期实践（通讯/整合/反卷积）
conda run -n stomics python workflows/run_phase2.py
# 三期实践（GraphST 空间域 / Tangram 对照）
conda run -n stomics python workflows/run_phase3.py
# 四期实践（空间通讯 / 反卷积对比 / 空间域对比）
conda run -n stomics python workflows/run_phase4.py
```

每个模块都有对应报告（见 `docs/reports/`），包含方法、参数、结果图表、工具版本与测试记录。

## 环境要求

- Python 3.11、conda
- 核心依赖：scanpy、squidpy、anndata、matplotlib、typer、pytest、ruff

## 许可证

MIT License（见 LICENSE）
