# 数据准备报告

> 模块：io ｜ 生成时间：2026-08-05 04:04 UTC ｜ 报告版本：v1.0

## 1. 结论摘要

<!-- 由分析自动生成：summary 中的关键指标 -->
- **n_spots**：2996
- **n_genes**：19012
- **total_counts**：15029277.0
- **library_sizes_min**：919.07861328125
- **library_sizes_max**：6648.85888671875

## 2. 方法

- 工具链：io 模块（STomic_101 工具包）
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

**数据来源**：10x Genomics 官方公开数据集 *Adult Mouse Brain Sagittal Posterior（Visium 1.1.0，Fresh Frozen）*，
通过自研下载器（`stomics.io.fetch_visium_10x`）从 `cf.10xgenomics.com` 直链下载（~30MB），
带重试与缓存机制；目录结构与 Space Ranger `outs/` 兼容，可被 `scanpy.read_visium` 直接读取。

**数据概览（加载后）**：

| 指标 | 数值 |
| --- | --- |
| 原始 spot 数 | 3,355 |
| 原始基因数 | 32,285 |
| 总 UMI 数 | 15,029,277 |
| 单 spot 文库大小范围 | 919 ~ 6,649 |

**校验**：h5 矩阵结构完整（barcodes/data/indices/indptr/features）；基因名存在重复
（线粒体 tRNA 等），`load_visium` 中执行 `var_names_make_unique()` 去重；
图像与坐标文件（tissue_positions_list.csv、scalefactors_json.json）校验通过。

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

- **结论**：数据准备模块（下载器 + 加载器）工作正常，缓存命中、重试下载、基因名去重
  均已通过测试；本数据集为小鼠脑矢状面切片，包含皮层、海马、小脑等结构，适合学习全流程。
- **下一步**：数据已就绪，进入 QC 与标准化（见 03 报告）。进阶可下载人乳腺癌
  `V1_Breast_Cancer_Block_A_Section_1` 作多组织对比。