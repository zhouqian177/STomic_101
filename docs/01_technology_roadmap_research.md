# STOmics_101 时空组学技术路线调研报告

> 版本：v1.0 ｜ 日期：2026-08-05 ｜ 状态：待多 Agent 审核
> 目标：为「时空组学（Spatial Omics）学习与实践」项目确定技术路线，调研多个候选方案，
> 经多 Agent 审核后选择当前业界使用最广泛、教程与数据最丰富的路线进行开发。

---

## 1. 背景与目标

时空组学（Spatial Omics / Spatial Transcriptomics, ST）技术将基因表达数据与组织切片的空间坐标
相结合，在保留组织原位结构信息的同时获得转录组表达谱，可用于：组织结构解析、发育研究、
肿瘤微环境刻画、疾病图谱构建等。本项目（STOmics_101）是一个**学习型开源项目**，目标：

1. 系统学习时空组学数据分析的完整流程（数据 → 质控 → 标准化 → 降维聚类 → 空间域识别 →
   空间可变基因 → 细胞通讯 → 反卷积 → 报告）。
2. 沉淀一套可复现、可测试的分析工具与流程（Python 包 + 命令行 + 报告）。
3. 用真实公开数据完成一次完整的实践分析并产出图文报告。

---

## 2. 时空组学技术平台概览

### 2.1 主流平台对比

| 平台 | 分辨率 | 捕获方式 | 基因覆盖 | 通量/切片 | 组织兼容 | 生态成熟度 |
| --- | --- | --- | --- | --- | --- | --- |
| 10x Visium | 55 µm spot（约 1–10 细胞） | 探针/捕获珠（测序） | 全转录组 | ~5,000 spots | FF/FFPE | ★★★★★（资料/教程/社区最多） |
| 10x Visium HD | 8 µm bin（2 µm 探针间距） | 捕获珠（测序） | 全转录组 | ~250K bins | FF/FFPE | ★★★★（较新，增长快） |
| Stereo-seq（华大 STOmics） | ~500 nm / 亚细胞 | DNA 纳米球原位捕获 | 全转录组 | 超大面积（cm 级） | FF/FFPE | ★★★（中文资料多，生态快速成长） |
| Slide-seq / Slide-seqV2 | ~10 µm 珠 | 测序珠 | 全转录组 | ~50K beads | FF | ★★★ |
| MERFISH / MERSCOPE | 亚细胞（单分子） | 成像（原位杂交） | 100–600 基因（预设 panel） | 百万级细胞 | FF | ★★★★ |
| Xenium | 亚细胞（单分子） | 成像（原位杂交） | 100–5,000 基因（预设 panel） | 数十万细胞 | FF/FFPE | ★★★★（商业化增长最快） |
| CosMx SMI | 亚细胞 | 成像（原位杂交） | 100–6,000 基因 | 数十万细胞 | FF/FFPE | ★★★ |

> 注：测序类平台（Visium/Stereo-seq/Slide-seq）为全转录组、spot 级别（混合细胞信号）；
> 成像类平台（MERFISH/Xenium/CosMx）为单细胞甚至亚细胞分辨率，但只能检测预设基因 panel。
> 对于「学习全转录组分析流程」，测序类平台是更合适的起点。

### 2.2 平台简述

- **10x Visium**：目前市场占有率最高、被引用最多、教程与公开数据最丰富的空间转录组平台。
  官方提供 `Space Ranger` 流程（FASTQ → 表达矩阵 + 空间坐标 + H&E 图像对齐），下游分析
  无缝对接 Scanpy/Squidpy（Python）与 Seurat（R）两大生态。
- **Visium HD**：Visium 的高分辨率升级版（8 µm 方形 bin，2 µm 探针间距），2024 年推出，格式与下游分析
  与 Visium 高度兼容。
- **Stereo-seq**：华大智造时空组学（STOmics）平台，500 nm 分辨率、超大视野（cm 级），
  以小鼠胚胎/脑等大组织图谱见长；官方流程为 `SAW`（Stereo-seq Analysis Workflow），
  下游可用 `stereopy`/`spateo` 等 Python 工具。
- **Slide-seq**：10 µm 珠阵列，接近单细胞分辨率，成本较低，但无组织图像配准。
- **MERFISH / Xenium / CosMx**：成像平台，单分子分辨率，适合验证与临床样本，
  分析工具多为平台专属（如 Xenium 官方分析、`Squidpy` 对 MERFISH 有支持）。

---

## 3. 分析工具链调研

### 3.1 基础分析生态（质控 / 标准化 / 聚类 / 可视化）

| 生态 | 工具 | 说明 | 备注 |
| --- | --- | --- | --- |
| Python | **Scanpy** | 单细胞/空间数据全流程（`sc.read_visium` 直接读 Visium 输出） | 社区标准，文档极佳 |
| Python | **Squidpy** | 空间邻域图、空间统计（Moran's I）、空间可变基因（`squidpy.gr.spatial_neighbors`）、细胞邻域富集、配受体（`squidpy.gr.ligand_receptor`） | 与 Scanpy 无缝集成 |
| Python | anndata | 数据容器标准（h5ad） | 事实标准 |
| R | **Seurat** | 经典单细胞/空间分析（`SCTransform`、`FindSpatialVariableFeatures`） | 老牌生态，社区大 |
| R | **Giotto** | 专为空间组学设计的 R 工具包 | 功能全但学习曲线陡 |

### 3.2 空间聚类 / 空间域（Domain）识别

| 方法 | 类型 | 特点 | 评测表现（Meta-Review, Cells 2025） |
| --- | --- | --- | --- |
| BayesSpace（R 包） | 贝叶斯 | 平滑聚类、依赖邻域 | 准确度高，但大数据量扩展性差 |
| SpaGCN | 图卷积 | 融合表达+坐标+图像，快 | 快速稳健，无图像时略弱 |
| STAGATE | 图注意力 | 深度学习、性能均衡 | 准确但非最优，适合备选 |
| GraphST | 图自监督 | 深度学习，整合多切片 | 对细胞数敏感（大切片慢） |
| BASS | 贝叶斯 | 多切片整合+聚类 | 准确但扩展性差 |
| Leiden（Scanpy 内置） | 图聚类 | 表达空间聚类的基础方案 | 基线方法，任何流程都先跑 |
| BANKSY | 图聚类+自嵌入 | 空间域识别稳健、速度快 | 大规模数据友好（评测表现佳） |

> Meta-Review 结论：没有单一算法全面胜出；**BayesSpace / BASS 准确度最高但扩展性差，
> SpaGCN 快而稳，Seurat/Leiden 图方法为稳健基线**。学习项目建议：以 Leiden 为基线，
> 进阶对比 BayesSpace / SpaGCN / GraphST。

### 3.3 空间可变基因（SVG）识别

| 方法 | 原理 | 特点 |
| --- | --- | --- |
| **Moran's I（Squidpy/scanpy）** | 全局空间自相关 | 最快、内置于 Squidpy，学习首选 |
| SpatialDE | 高斯过程 | 经典方法，支持空间模式分解 |
| SPARK / SPARK-X | 广义线性混合模型 | 更稳健，SPARK-X 更快 |
| nnSVG | 最近邻模型 | 评测中推荐度高 |

### 3.4 细胞通讯（配受体 / 邻域分析）

- **Squidpy `gr.ligand_receptor`**：基于空间邻接的配体-受体共表达统计，纯 Python，适合学习。
- **LIANA（Python）**：2024–2025 年社区主流配受体分析框架（scverse 生态），整合多种配受体数据库与统计方法并支持空间模式，建议作为通讯分析主工具。
- **CellChat（R）**：单细胞/空间配受体通讯，社区最常用，但主要针对单细胞。
- **COMMOT（Python）**：空间通讯，基于最优传输。
- **Squidpy `gr.nhood_enrichment`**：邻域富集分析（细胞类型共定位）。

### 3.5 反卷积（Spot → 细胞类型比例）

| 方法 | 原理 | 特点 |
| --- | --- | --- |
| **cell2location（Python/scvi）** | 深度生成模型 | 精度高、生态活跃，推荐 |
| RCTD（R/spacexr） | 稳健回归 | 快速稳健，R 生态 |
| SPOTlight | 非负回归 | 经典，简单 |
| Tangram | 深度对齐（scRNA→空间映射） | 可与 cell2location 互为对照 |
| stereoscope（Python） | 深度模型 | 老牌 Python 方案 |

### 3.6 多切片整合 / 对齐

- **PASTE**：非整合式切片对齐，稳健推荐。
- **STAligner / SPIRAL**：整合式对齐（深度学习）。
- 学习项目可作为进阶主题。

---

## 4. 端到端技术路线候选

| 路线 | 平台 → 上游处理 | 下游分析 | 语言 | 优点 | 缺点 | 生态热度 |
| --- | --- | --- | --- | --- | --- | --- |
| **路线 A：Visium + Python 全流程** | 10x Visium → Space Ranger 输出（或官方 demo 数据） | Scanpy + Squidpy（QC→归一化→Leiden→空间域→Moran's I→配受体→cell2location 反卷积） | Python | 生态最成熟、教程最多、公开数据最丰富、全开源可复现；Scanpy/Squidpy 可直接读取 Visium 输出 | 上游 Space Ranger 需注册下载 | ★★★★★（**最主流**） |
| 路线 B：Visium + R（Seurat） | 同上 | Seurat + Giotto | R | R 用户友好，SCTransform 强大 | 与 Python 学习生态割裂，空间专项分析弱于 Squidpy | ★★★★ |
| 路线 C：Stereo-seq + SAW | Stereo-seq → SAW（华大官方） | stereopy/spateo + Scanpy | Python | 国产平台、超大视野、中文资料多；与项目名 STOmics 契合 | SAW 需华大授权/芯片 mask；公开数据相对少；生态仍在成长 | ★★★ |
| 路线 D：成像平台（MERFISH/Xenium） | 官方预处理 | Squidpy + 平台工具 | Python | 单细胞分辨率、可视化惊艳 | 只测预设 panel（非全转录组）；依赖商业软件许可 | ★★★ |

---

## 5. 公开数据资源

| 数据 | 来源 | 用途 |
| --- | --- | --- |
| 10x Visium 官方 Demo（小鼠脑 Sagittal Anterior/Posterior FF、人乳腺癌、人淋巴结、人心脏等） | https://www.10xgenomics.com/datasets | 学习首选：`scanpy.datasets.visium_sge()` 自动下载（figshare 源，约 100–300MB，建议 `include_hires_tiff=False`） |
| Visium HD 示例（小鼠脑、人结肠癌） | 10x 官网（curl 直链） | 高分辨率进阶 |
| 10x 公开测试数据（`spaceranger testdata`） | 10x 官网 | 流程测试 |
| Stereo-seq demo（小鼠肾/脑 FF） | https://www.stomics.tech 数据集页 | 路线 C 备选 |
| STOmics 数据库 / GEO / Zenodo | GEO（GSE 系列）、Zenodo | 真实科研数据进阶 |
| 单细胞参考数据（反卷积用） | 10x 单细胞数据集、GEO | cell2location/RCTD 的 scRNA-seq 参考 |

> 本项目实践分析将采用 **10x Visium 小鼠脑（Adult Mouse Brain Coronal, FF）** 官方数据集：
> 结构清晰（皮层/海马/脑室等解剖学先验明确）、数据体积适中（~5,000 spots）、教程成熟，
> 非常适合作为学习型实践案例；通过 `scanpy.datasets.visium_sge` 可直接下载无需注册。

---

## 6. 推荐结论（经多 Agent 审核确认，v1.1）

综合「使用广泛度、学习资料丰富度、公开数据可得性、工具成熟度、全开源可复现性」五项指标，
初步推荐 **路线 A：10x Visium + Python（Scanpy + Squidpy）全流程**，理由：

1. **使用最广泛**：Visium 是 ST 领域引用与装机量最高的平台，Scanpy/Squidpy 是空间转录组
   Python 分析的事实标准（对应单细胞领域的 Seurat 地位），2025 年多篇 meta-review/benchmark
   均以 Visium 数据为主要评测基准。
2. **学习曲线平滑**：Scanpy 教程（含官方空间转录组 tutorial）与公开 demo 数据零门槛，
   单机即可跑通全部流程。
3. **可扩展性**：该路线可无缝扩展到 Visium HD、Stereo-seq（下游同为 Scanpy 生态）、
   以及反卷积/多切片整合等进阶主题，学习投资不浪费。
4. **工程可落地**：全部为开源 Python 包，便于封装为可测试的工具包 + 流程 + 报告。

同时保留 **路线 C（Stereo-seq）** 作为中文生态/国产平台进阶专题（与项目名 STOmics 呼应），
在后续学习计划中作为扩展章节。

### 6.1 两阶段开发规划（审核后修订）

| 阶段 | 范围 | 内容 |
| --- | --- | --- |
| **MVP 主线（本期开发）** | Scanpy + Squidpy + Matplotlib | 数据获取→QC→基因过滤/HVG→归一化→PCA→Leiden→marker 注释→空间可视化→空间域识别→Moran's I SVG→模块化报告 |
| **二期进阶** | LIANA、cell2location、BANKSY/GraphST、PASTE | 细胞通讯（LIANA 主、squidpy.lr 对照）、反卷积（cell2location + Tangram 对照）、空间域进阶、多切片整合 |

---

## 7. 参考资料

- Palla et al. "Squidpy: a scalable framework for spatial omics analysis." Nature Methods 2022.
- Wolf et al. "SCANPY: large-scale single-cell gene expression data analysis." Genome Biology 2018.
- "A Meta-Review of Spatial Transcriptomics Analysis Software." Cells 2025, 14(14):1060.
- "A Gentle Introduction to Spatial Transcriptomic Analysis with 10X Visium Data." bioRxiv 2025.
- 10x Genomics: Space Ranger 文档 / Visium 数据集页面（2025–2026）。
- 华大 STOmics: SAW User Manual（Stereo-seq 分析流程文档）。
