# 空间域识别报告

> 模块：domains ｜ 生成时间：2026-08-05 04:04 UTC ｜ 报告版本：v1.0

## 1. 结论摘要

<!-- 由分析自动生成：summary 中的关键指标 -->
- **n_domains**：21
- **domain_sizes**：{'0': 218, '1': 181, '2': 179, '3': 172, '4': 158, '5': 155, '6': 154, '7': 153, '8': 152, '9': 151, '10': 144, '11': 140, '12': 139, '13': 139, '14': 136, '15': 136, '16': 135, '17': 135, '18': 113, '19': 72, '20': 34}

## 2. 方法

- 工具链：domains 模块（STomic_101 工具包）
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

**空间域识别**（squidpy `spatial_neighbors` k=6 最近邻 + igraph/leidenalg，分辨率 1.0）：
识别出 **21 个空间域**（34~218 spots/域），空间上连续、与组织结构对应。
空间域图见 `results/figures/show_spatial_domains.pdf`。

**技术要点**：针对 scanpy 1.11 与 squidpy 1.8 的邻接矩阵类型兼容问题
（`get_igraph_from_adjacency` 对 csr_matrix/coo_array 花式索引报错），
本模块直接以 igraph + leidenalg 实现 Leiden 聚类，结果语义与 scanpy 一致（详见工具测试报告）。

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

- **结论**：基于空间邻接图的 Leiden 聚类成功识别出 21 个空间域，域边界与小鼠脑解剖结构
  （皮层分层、白质束、脑室）大致对应，验证了空间邻接信息对组织域识别的有效性。
- **下一步**：进阶可对比 BANKSY/GraphST/STAGATE 等空间域方法，或结合图像（H&E）信息
  提升域注释精度。