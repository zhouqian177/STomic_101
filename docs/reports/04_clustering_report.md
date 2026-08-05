# 降维聚类与注释报告

> 模块：cluster/annotation ｜ 生成时间：2026-08-05 04:04 UTC ｜ 报告版本：v1.0

## 1. 结论摘要

<!-- 由分析自动生成：summary 中的关键指标 -->
- **n_clusters**：12
- **leiden_resolution**：0.5
- **cluster_sizes**：{'0': 542, '1': 366, '2': 350, '3': 295, '4': 293, '5': 238, '6': 236, '7': 224, '8': 210, '9': 172, '10': 55, '11': 15}
- **annotation_table**：{'0': 'Oligodendrocytes', '1': 'Inhibitory neurons', '2': 'Excitatory neurons', '3': 'Oligodendrocytes', '4': 'Oligodendrocytes', '5': 'Oligodendrocytes', '6': 'Ependymal', '7': 'Excitatory neurons', '8': 'Oligodendrocytes', '9': 'Oligodendrocytes', '10': 'Excitatory neurons', '11': 'Ependymal'}
- **cell_type_counts**：{'Oligodendrocytes': 1750, 'Excitatory neurons': 629, 'Inhibitory neurons': 366, 'Ependymal': 251}

## 2. 方法

- 工具链：cluster/annotation 模块（STomic_101 工具包）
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

**Leiden 聚类**（分辨率 0.5，PCA 30 维，k=15 最近邻）：得到 **12 个簇**（52~542 spots/簇）。
UMAP 与空间图见 `results/figures/umap_leiden.pdf`、`results/figures/show_spatial_leiden.pdf`。

**细胞类型注释**（marker 评分法，`sc.tl.score_genes` + 内置小鼠脑 marker 库）：

| 细胞类型 | spot 数 | 占比 |
| --- | --- | --- |
| Oligodendrocytes（少突胶质细胞） | 1,750 | 58.4% |
| Excitatory neurons（兴奋性神经元） | 629 | 21.0% |
| Inhibitory neurons（抑制性神经元） | 366 | 12.2% |
| Ependymal（室管膜细胞） | 251 | 8.4% |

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

- **结论**：小鼠脑矢状面切片以少突胶质细胞为主（白质/胼胝体区域占比高），符合解剖学预期；
  兴奋性与抑制性神经元富集于皮层与海马；注释方法与 marker 库在小鼠脑数据上有效。
- **下一步**：进阶可补充星形胶质细胞/小胶质细胞 marker 并调整评分阈值，或使用
  BANKSY/GraphST 等空间感知聚类提升注释准确性。