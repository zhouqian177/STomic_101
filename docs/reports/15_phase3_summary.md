# 三期进阶功能总结报告（Phase 3 Summary + Stereo-seq 专题调研）

> 模块：advanced_domains / deconv / comm ｜ 生成时间：2026-08-05 ｜ 报告版本：v1.0
> 关联：docs/reports/11_phase2_summary.md（二期总结，含三期规划）

---

## 1. 结论摘要

三期按规划完成四大进阶项（除 Stereo-seq 专题外均已落地）：

| 模块/功能 | 工具 | 测试 | 实践结果 |
| --- | --- | --- | --- |
| 空间域进阶 | GraphST 1.1.1（图对比学习） | 3/3 通过 | 10 个空间域；与一期 Leiden ARI=0.2483（424.9s） |
| 反卷积对照 | Tangram 1.0.4（映射法） | 2/2 通过 | 2.9s 跑通；稀疏性局限已定位（参考细胞数量） |
| 通讯补充 | LIANA mouseconsensus | 3/3 通过（回归） | **13,065 条交互**（Psap→Gpr37l1 最强） |
| Stereo-seq 专题 | SAW / stereopy（调研） | — | 调研文档见本文第 5 节 |

新增/更新文件：
- `src/stomics/advanced_domains.py`（新）、`src/stomics/deconv.py`（新增 run_tangram）
- `tests/test_advanced_domains.py`、`tests/test_tangram.py`（新，共 5 项测试）
- `workflows/run_phase3.py`（三期实践脚本）
- `results/phase3/`（GraphST/Tangram/LIANA 结果）
- `docs/reports/12/13/14`（本报告）

## 2. 三期工具生态与依赖

| 工具 | 版本 | 用途 | 安装 |
| --- | --- | --- | --- |
| GraphST | 1.1.1 | 空间域（图自监督对比学习） | pip |
| tangram-sc | 1.0.4 | 反卷积对照（细胞→空间映射） | pip |
| PyTorch | 2.13.0+cpu | 深度学习后端 | pip（cpu index） |
| omnipath / liana | 1.0.12 / 1.8.1 | 配受体通讯（mouse 资源） | pip |

## 3. 兼容性修复汇总（三期）

| # | 模块 | 问题 | 修复 |
| --- | --- | --- | --- |
| 1 | advanced_domains | GraphST 1.1.1 的 clustering 硬编码读 `obsm["emb"]`，get_feature 产出 `feat` | 复制 `feat` → `emb` |
| 2 | advanced_domains | clustering 结果固定写 `obs["domain"]`（key 参数未生效） | 复制到指定 key 列 |
| 3 | deconv | tangram 1.0.4 需先 `pp_adatas` 预处理 | 模块内补充 |
| 4 | deconv | tangram 1.0.4 返回的 adata_map 无坐标（X 为 cell×spot 映射矩阵） | 映射矩阵 × spot 坐标 + argmax 分配 |
| 5 | deconv | 内置 deconvolve 依赖图像特征（无图像不可用） | 「映射概率最高 spot 分配」替代 |
| 6 | deconv | 无细胞分配的 spot 归一化产生 NaN | np.divide + where 处理除零 |
| 7 | comm | LIANA human 资源与小鼠数据不匹配 | `resource_name="mouseconsensus"` + 文档说明 |

## 4. 测试与质量

- 三期新增测试：**5 项全部通过**（advanced_domains 3 + tangram 2）
- 一期+二期回归：**29 项测试仍全部通过**
- 三期实践：GraphST / Tangram / LIANA 均在真实 Visium 数据上跑通并落盘

## 5. Stereo-seq 专题调研（路线 C，国产平台）

> 本专题为调研文档化（需华大官方数据/授权方可实际运行，列入四期规划）。

### 5.1 平台与流程

- **Stereo-seq**：华大智造时空组学平台，~500 nm 分辨率、厘米级超大视野，
  全转录组捕获，适合大组织/发育图谱（如小鼠胚胎、脑图谱）。
- **上游流程 SAW**（Stereo-seq Analysis Workflow，华大官方）：
  `saw count --sn=<芯片SN> --kit-version=... --chip-mask=... --fastqs=... --reference=... --image-tar=...`
  - 输入：芯片 mask（CID 信息）、FASTQ、参考基因组索引（`saw makeRef` 构建）、显微镜图像
  - 输出：BAM、表达矩阵（多分辨率）、聚类/差异分析结果、`visualization.tar.gz`（供 StereoMap 可视化）
- **下游分析**（Python 生态）：`stereopy`（华大官方 Python 包）、`spateo`（BICCN 生态）、
  以及本项目已掌握的 Scanpy/Squidpy 通用流程（空间邻接、Moran's I 等均可复用）。

### 5.2 与 10x Visium 的对比（本项目主路线）

| 维度 | 10x Visium（主线） | Stereo-seq（专题） |
| --- | --- | --- |
| 分辨率 | 55 µm spot（~5 细胞） | ~500 nm / 亚细胞 |
| 视野 | 6.5×6.5 mm | 厘米级（大组织） |
| 上游处理 | Space Ranger | SAW |
| 下游分析 | Scanpy/Squidpy（本项目已实现） | stereopy/spateo + Scanpy 生态 |
| 数据可得性 | 公开 demo 丰富 | 需华大授权/芯片 mask |

### 5.3 四期建议路线

1. 申请/获取 Stereo-seq demo 数据（STOmics 官网数据集页：小鼠肾/脑 FF）
2. 搭建 SAW 流程环境（saw 容器化部署 + `saw makeRef` 构建参考索引）
3. 用 stereopy/spateo 复现本项目的 QC→聚类→空间域→SVG 流程
4. 与 Visium 结果做跨平台一致性对比（同一脑区）

## 6. 下一步（四期规划）

1. Stereo-seq + SAW 专题实践（数据申请 → SAW → stereopy 分析）
2. GraphST 调参与 BANKSY/STAGATE 三方法对比
3. 真实 scRNA-seq 参考的 Tangram/cell2location 定量对比（Spearman 相关）
4. LIANA 空间模式通讯（spatial_lda）与 Top 交互空间可视化
5. 三切片 PASTE2 整合与 3D 重建
