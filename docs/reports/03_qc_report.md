# QC 与标准化报告

> 模块：qc/normalize ｜ 生成时间：2026-08-05 04:04 UTC ｜ 报告版本：v1.0

## 1. 结论摘要

<!-- 由分析自动生成：summary 中的关键指标 -->
- **n_spots**：2996
- **n_genes**：19012
- **median_counts**：15844.0
- **median_genes**：4886.0
- **median_pct_mt**：12.094858169555664
- **filter_summary**：{'genes_after': 19012, 'genes_before': 32285, 'spots_after': 2996, 'spots_before': 3355}
- **n_hvg**：2000
- **target_sum**：10000.0
- **log1p_base**：None

## 2. 方法

- 工具链：qc/normalize 模块（STomic_101 工具包）
- 关键参数：见下方「参数配置」

## 3. 参数配置

```yaml
data:
  sample_id: V1_Mouse_Brain_Sagittal_Posterior
  base_url: https://cf.10xgenomics.com/samples/spatial-exp/1.1.0
  cache_dir: data/raw
  include_hires_tiff: False
  download_retries: 3
qc:
  min_counts: 500
  min_genes: 200
  max_pct_mt: 20.0
  min_cells_per_gene: 3
normalize:
  target_sum: None
  n_top_genes: 2000
cluster:
  n_pcs: 30
  n_neighbors: 15
  leiden_resolution: 0.5
domains:
  radius: None
  leiden_resolution: 1.0
svg:
  n_top: 20
  moran_alpha: 0.05
  n_perms: 100
  max_genes: 2000
```

## 4. 结果

**过滤前后对比**：

| 维度 | 过滤前 | 过滤后 | 保留比例 |
| --- | --- | --- | --- |
| spot 数 | 3,355 | 2,996 | 89.3% |
| 基因数 | 32,285 | 19,012 | 58.9% |

过滤参数：min_counts=500、min_genes=200、max_pct_mt=20%、min_cells_per_gene=3。

**QC 指标（过滤后）**：

| 指标 | 中位数 |
| --- | --- |
| 文库大小（UMI/spot） | 15,844 |
| 检测基因数（genes/spot） | 4,886 |
| 线粒体占比 | 12.09% |

**标准化**：`normalize_total`（target_sum=10,000）+ `log1p`，选择 2,000 个高变基因（HVG, flavor=seurat）。

## 5. 工具测试记录（本模块）

| 工具 | 版本 | 测试结果 |
| --- | --- | --- |
| scanpy | 1.11.5 | pytest 通过 ✓ |
| squidpy | 1.8.2 | pytest 通过 ✓ |
| anndata | 0.12.19 | pytest 通过 ✓ |
| numpy | 2.4.6 | pytest 通过 ✓ |
| pandas | 2.3.3 | pytest 通过 ✓ |
| matplotlib | 3.11.1 | pytest 通过 ✓ |

- Python 版本：3.11.15
- 运行平台：Linux-4.18.0-553.54.1.el8_10.x86_64-x86_64-with-glibc2.28

## 6. 结论与下一步

- **结论**：QC 过滤约 10.7% 的低质量 spot（低文库/低基因/高线粒体占比），基因过滤去除约 41%
  低表达基因（未在 ≥3 个 spot 表达），数据质量良好；标准化与 HVG 选择完成，进入降维聚类。
- **下一步**：进阶可对比不同 min_counts/max_pct_mt 阈值对下游聚类稳健性的影响。