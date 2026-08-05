# 空间可变基因报告

> 模块：svg ｜ 生成时间：2026-08-05 04:04 UTC ｜ 报告版本：v1.0

## 1. 结论摘要

<!-- 由分析自动生成：summary 中的关键指标 -->
- **n_genes_tested**：2000
- **n_significant_svg**：1993
- **top_svg**：['Mbp', 'Pcp2', 'Nrgn', 'Fth1', 'Mobp', 'Plp1', 'Ctxn1', 'Car8', 'Bc1', 'Ttr']

## 2. 方法

- 工具链：svg 模块（STomic_101 工具包）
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

**Moran's I 空间自相关**（按表达丰度取 top 2,000 基因，100 次置换检验，FDR < 0.05）：
2,000 个基因中 **1,993 个（99.7%）显著空间可变**，说明小鼠脑组织存在强烈的空间表达模式。

**Top 10 空间可变基因**：

| 基因 | 已知功能/细胞类型 | 空间模式解读 |
| --- | --- | --- |
| Mbp | 髓鞘碱性蛋白（少突胶质细胞） | 白质区域高表达 |
| Pcp2 | 浦肯野细胞 marker（小脑） | 小脑区域特异性表达 |
| Nrgn | 神经元标志（神经颗粒蛋白） | 皮层/海马神经元层 |
| Fth1 | 铁蛋白重链 | 广泛但空间不均匀 |
| Mobp | 髓鞘少突胶质细胞蛋白 | 白质区域高表达 |
| Plp1 | 蛋白脂蛋白（髓鞘） | 白质区域高表达 |
| Ttr | 转甲状腺素蛋白 | 脉络丛/脑室区域 |

空间表达图见 `results/figures/show_top_svg.pdf`。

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

- **结论**：Moran's I 识别的 top SVG（Mbp/Mobp/Plp1 白质髓鞘基因、Pcp2 小脑 marker、
  Ttr 脉络丛 marker）与小鼠脑已知空间结构高度吻合，验证了 SVG 分析流程的生物学有效性。
- **下一步**：进阶可对比 SPARK-X / nnSVG 等方法的 SVG 列表一致性，或将 SVG 用于
  空间域 marker 基因筛选。