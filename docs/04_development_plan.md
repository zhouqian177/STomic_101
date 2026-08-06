# STOmics_101 开发计划

> 版本：v1.0 ｜ 日期：2026-08-05 ｜ 关联：docs/01（调研）、docs/02（审核）、docs/03（学习计划）
> 主线：**10x Visium + Python（Scanpy + Squidpy）全流程**，按「MVP 主线 + 二期进阶」两阶段开发
> 工程规范：Git Flow（Conventional Commits）、src 布局、模块化、pytest + ruff、YAML 配置、Markdown 报告

---

## 1. 项目结构

```
04.STOmics/  (仓库名：STomic_101)
├── README.md                 # 项目简介、快速开始、目录导航
├── LICENSE                   # MIT 许可
├── .gitignore                # 忽略 data/ results/ 等
├── environment.yml           # conda 环境定义（scanpy/squidpy）
├── pyproject.toml            # Python 包元数据 + ruff/pytest 配置
├── config/
│   └── default.yaml          # 全流程参数（seed、过滤阈值、聚类分辨率等）
├── docs/
│   ├── 01_technology_roadmap_research.md   # 技术路线调研
│   ├── 02_roadmap_review.md                # 多 Agent 审核报告
│   ├── 03_learning_plan.md                 # 学习计划
│   ├── 04_development_plan.md              # 本文件
│   └── reports/                            # 各模块报告
│       ├── TEMPLATE.md
│       ├── 01_data_preparation.md          # 数据准备报告
│       ├── 02_tool_testing.md              # 工具测试报告
│       ├── 03_qc_report.md                 # QC 报告
│       ├── 04_clustering_report.md         # 降维聚类报告
│       ├── 05_domains_report.md            # 空间域识别报告
│       ├── 06_svg_report.md                # 空间可变基因报告
│       └── 07_pipeline_report.md           # 端到端流程报告
├── src/stomics/             # Python 工具包
│   ├── __init__.py          # 版本号
│   ├── config.py            # YAML 配置加载
│   ├── io.py                # 数据获取/读取（下载器、read_visium 封装）
│   ├── qc.py                # 质控与过滤
│   ├── normalize.py         # 标准化与 HVG
│   ├── cluster.py           # PCA/neighbors/UMAP/Leiden
│   ├── annotation.py        # marker 注释（score_genes + marker 库）
│   ├── domains.py           # 空间邻接 + 空间域识别
│   ├── svg.py               # Moran's I 空间可变基因
│   ├── report.py            # jinja2 报告生成
│   └── cli.py               # typer 命令行（run-all + 单步）
├── workflows/
│   ├── run_pipeline.py      # 端到端流程脚本
│   └── steps/               # 单步脚本（可选）
├── tests/
│   ├── conftest.py          # 合成小 AnnData fixture
│   ├── test_io.py
│   ├── test_qc.py
│   ├── test_normalize.py
│   ├── test_cluster.py
│   ├── test_annotation.py
│   ├── test_domains.py
│   └── test_svg.py
├── data/                    # 数据目录（gitignore，下载缓存）
└── results/                 # 结果输出（gitignore）
```

---

## 2. 里程碑与任务分解

| 里程碑 | 任务 | 交付物 | 验收标准 |
| --- | --- | --- | --- |
| M0 环境与骨架 | 建 conda 环境；git init；README/pyproject/.gitignore | 可运行环境 + 骨架 | `python -c "import scanpy, squidpy"` 成功 |
| M1 数据准备 | 封装下载器；下载小鼠脑 Sagittal Posterior 数据 | data/ 缓存 + 报告 01 | 数据可加载、校验通过 |
| M2 核心工具 | io/qc/normalize/cluster/annotation/domains/svg 模块 | src/stomics + 单测 | pytest 全绿；ruff 通过 |
| M3 端到端流程 | run_pipeline.py（typer CLI，run-all + 单步） | 全流程可一键跑通 | 输出 h5ad/PNG/CSV |
| M4 报告 | 各模块报告 + TEMPLATE | docs/reports/*.md | 每模块含工具测试记录 |
| M5 发布 | GitHub 仓库 STomic_101 + 推送 | 远端仓库 | PR/commit 规范、README 完整 |

---

## 3. 开发规范（Git 规范）

1. **提交信息**：Conventional Commits —— `feat: 新增 QC 模块`、`fix: 修复下载器重试`、
   `docs: 添加技术路线调研`、`test: 补充 io 单测`；scope 可选（如 `feat(io): ...`）。
2. **分支**：`main` 为主干；功能开发用 `feat/<module>` 分支，合并前跑通测试。
3. **代码质量**：ruff（默认规则集）格式化与 lint；类型提示（typing）。
4. **测试**：pytest 单元测试（合成 AnnData 小数据，不依赖网络）；下载器测试用 mock。
5. **可复现**：固定随机种子（默认 42，YAML 可配）；中间结果落盘 `results/intermediate/`；
   报告记录工具版本（scanpy/squidpy/anndata）与耗时。
6. **文档**：模块级 docstring（中文注释说明业务，代码标识符用英文）；
   每个功能模块必须有对应报告（含工具测试内容）。

---

## 4. 环境与依赖

```yaml
# environment.yml
name: stomics
channels: [conda-forge, bioconda, defaults]
dependencies:
  - python=3.11
  - pip
  - pip:
      - scanpy>=1.10
      - squidpy>=1.5
      - anndata>=0.10
      - matplotlib
      - scikit-learn
      - igraph
      - leidenalg
      - typer
      - pyyaml
      - jinja2
      - pytest
      - ruff
```

> 安装方式：`conda env create -f environment.yml`
> 当前机器已通过 `conda create -n stomics python=3.11 + pip install` 后台安装中，
> 安装完成后以 `conda run -n stomics python -c "import scanpy, squidpy"` 验证。

---

## 5. 关键设计决策（来自多 Agent 审核）

| 决策点 | 决定 | 依据 |
| --- | --- | --- |
| 主路线 | 路线 A：Visium + Scanpy/Squidpy | 审核 Agent A/B/C 一致认可，使用最广泛 |
| 实践数据 | 小鼠脑 Sagittal Posterior（visium_sge 自动下载） | 可自动下载、结构清晰；Agent A 修正 |
| 下载器 | 重试 + 缓存 + `include_hires_tiff=False` | figshare 源不稳定（Agent C） |
| 报告 | Markdown + jinja2 自动生成，每模块一份 | 易 diff、轻依赖（Agent C） |
| 通讯/反卷积 | 二期再做，MVP 不做 | 控制学习范围（Agent B） |
| 空间域 | MVP 用 spatial_neighbors+Leiden；二期 BANKSY/GraphST | 循序渐进（Agent B） |
| 商标风险 | README 声明与华大 STOmics 无关联 | Agent A 风险提示 |

---

## 6. 二期进阶路线（已实施，2026-08-05）

| 二期规划项 | 状态 | 交付物 |
| --- | --- | --- |
| LIANA 细胞通讯（+ squidpy.lr 对照） | ✅ 完成 | `src/stomics/comm.py` + tests + 报告 08 |
| cell2location 反卷积（+ Tangram 对照） | ✅ 完成（Tangram 待做） | `src/stomics/deconv.py` + tests + 报告 10 |
| BANKSY / GraphST 深度学习空间域 | ⏳ 待做 | 列入三期 |
| PASTE 多切片整合 | ✅ 完成 | `src/stomics/integrate.py` + tests + 报告 09 |
| Stereo-seq + SAW 国产平台专题（路线 C） | ⏳ 待做 | 需华大数据/授权，列入三期 |

二期实践：`workflows/run_phase2.py`（通讯 6,671 交互 / 双切片整合 5,481 spots / 反卷积 2,996 spots×5 类型），
二期总结见 `docs/reports/11_phase2_summary.md`。

## 7. 三期进阶路线（已实施，2026-08-05）

| 三期规划项 | 状态 | 交付物 |
| --- | --- | --- |
| GraphST 空间域（对比一期 Leiden） | ✅ 完成 | `src/stomics/advanced_domains.py` + tests + 报告 12 |
| Tangram 反卷积对照 | ✅ 完成 | `deconv.run_tangram` + tests + 报告 13 |
| LIANA mouse 资源重跑 | ✅ 完成 | `resource_name="mouseconsensus"`（13,065 交互）+ 报告 14 |
| Stereo-seq + SAW 国产平台专题（路线 C） | 📋 调研完成 | 调研文档见报告 15 第 5 节（实践列入四期） |

三期实践：`workflows/run_phase3.py`（GraphST 10 域 ARI=0.25 / Tangram 2.9s / LIANA 13,065 交互），
三期总结见 `docs/reports/15_phase3_summary.md`。

## 8. 四期进阶路线（已实施，2026-08-06）

| 四期规划项 | 状态 | 交付物 |
| --- | --- | --- |
| LIANA 空间模式通讯 | ✅ 模块完成（真实 bivariate 需视图配置，已记录） | `src/stomics/spatial_comm.py` + tests + 报告 16 |
| 反卷积定量对比（Spearman） | ✅ 完成 | `deconv.compare_deconv` + tests + 报告 17 |
| 多方法空间域对比（ARI+NMI） | ✅ 完成（STAGATE 无法安装，三方法替代） | `advanced_domains.compare_domains_matrix` + tests + 报告 18 |
| 依赖评估（STAGATE/stereopy） | 📋 已记录（均无法安装，构建失败） | 报告 19 第 2 节 |

四期实践：`workflows/run_phase4.py`（空间通讯局限记录 / 反卷积对比 r=0.019 / 空间域对比 ARI=0.25），
四期总结见 `docs/reports/19_phase4_summary.md`。

## 9. 五期进阶路线（已实施，2026-08-06）

| 五期规划项 | 状态 | 交付物 |
| --- | --- | --- |
| LIANA 空间通讯视图配置修复 | ✅ 完成（x_mod/y_mod=intra/extra，Top 交互可视化） | `spatial_comm.py` 更新 + 报告 20 |
| 反卷积对比升级 | ✅ 完成（1,200 细胞参考，非稀疏，Spearman r=0.0066） | `results/phase5/deconv_compare_upgraded.json` + 报告 21 |
| 3D 重建可视化 | ✅ 完成（双切片 3D 层叠图） | `results/phase5/3d_reconstruction.png` + 报告 22 |
| 依赖/数据评估 | 📋 已记录（STAGATE/stereopy 安装失败、第三切片 403） | 报告 23 第 2 节 |

五期总结见 `docs/reports/23_phase5_summary.md`。

## 10. 六期进阶路线（已实施，2026-08-06）

| 六期规划项 | 状态 | 交付物 |
| --- | --- | --- |
| LIANA bivariate 定论 + 空间通讯替代 | ✅ 完成（liana 1.8.1 最新版确认；squidpy nhood_enrichment 替代分析） | `results/phase6_nhood_enrichment.csv` + 报告 24 |
| 反卷积对比定稿 | ✅ 完成（真实参考 403 确认，各期对比汇总） | `results/phase6/deconv_compare_final.json` + 报告 25 |
| 3D 表面重建 | ✅ 完成（marching cubes：3,414 顶点/6,217 面；PASTE2 参数要求确认） | `results/phase6/3d_surface_reconstruction.png` + 报告 26 |
| 依赖/数据评估 | 📋 已记录（STAGATE 确认不可装、10x 直链 403、磁盘 16T 充足） | 报告 27 第 2 节 |

六期总结见 `docs/reports/27_phase6_summary.md`。
