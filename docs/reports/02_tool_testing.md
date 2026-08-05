# 工具测试报告（STomic_101 工具包）

> 模块：tests / ruff / CLI ｜ 生成时间：2026-08-05 ｜ 报告版本：v1.0
> 范围：分析工具包 `src/stomics/` 的单元测试、代码规范检查与命令行接口测试

---

## 1. 结论摘要

- pytest 单元测试：**20/20 通过（20 passed）**
- ruff 代码规范检查：**All checks passed**（E/F/W/I/UP 规则集）
- 工具包安装：`pip install -e .` 成功，`import stomics` 验证通过（v0.1.0）
- CLI 命令：`stomics fetch-data / run-all / qc / cluster / domains / svg / version` 均可用

## 2. 测试环境

| 项目 | 版本 |
| --- | --- |
| Python | 3.11.15 |
| scanpy | 1.11.5 |
| squidpy | 1.8.2 |
| anndata | 0.12.19 |
| igraph | 1.0.0 |
| leidenalg | 0.12.0 |
| numpy | 2.4.6 |
| pandas | 2.3.3 |
| matplotlib | 3.11.1 |
| pytest | 9.1.1 |
| ruff | 0.16.1 |
| 平台 | Linux x86_64（CentOS 8） |

## 3. 单元测试（pytest，20 项全部通过）

| 测试文件 | 覆盖模块 | 测试项 | 结果 |
| --- | --- | --- | --- |
| tests/test_io.py | io（数据准备） | 下载器缓存命中、缺失部分自动补下载、tar 解压与清理、下载重试 | 3 passed ✓ |
| tests/test_qc.py | qc | QC 指标列生成、spot/基因过滤、过滤摘要 | 4 passed ✓ |
| tests/test_normalize.py | normalize | HVG 选择、标准化摘要 | 2 passed ✓ |
| tests/test_cluster.py | cluster | 聚类标签生成、固定种子可复现、摘要 | 3 passed ✓ |
| tests/test_annotation.py | annotation | marker 评分列、细胞类型注释、摘要 | 3 passed ✓ |
| tests/test_domains.py | domains | 空间邻接图构建、空间域识别、摘要 | 3 passed ✓ |
| tests/test_svg.py | svg | Moran's I 结果结构、SVG 摘要 | 2 passed ✓ |

测试数据：合成小规模 AnnData（200 spots × 300 genes，网格空间坐标），不依赖网络，可在任何机器复现。

## 4. 测试中修复的兼容性问题（scanpy 1.11 / squidpy 1.8 升级适配）

| # | 问题 | 根因 | 修复 |
| --- | --- | --- | --- |
| 1 | `highly_variable_genes()` TypeError | scanpy 1.11 移除 `random_state` 参数 | 移除该参数（HVG 本身确定性） |
| 2 | `calculate_qc_metrics` 越界 | 默认 percent_top=(50,100,200,500) 超过小数据集基因数 | 按 n_vars 动态裁剪 percent_top |
| 3 | `filter_cells` 一次只允许一个参数 | scanpy 1.11 收紧 API | 分别调用 min_counts/min_genes 过滤 |
| 4 | `filter_cells(max_pct_counts_mt)` 不存在 | scanpy 1.11 移除线粒体过滤参数 | 手动布尔索引过滤（`_inplace_subset_obs`） |
| 5 | `spatial_neighbors(inplace=)` 报错 | squidpy 1.8 移除 `inplace` 参数 | 移除（默认写回） |
| 6 | `spatial_autocorr(attr="raw")` 未实现 | squidpy 1.8 改用 `use_raw` 参数 | 改用 `use_raw=True` |
| 7 | Moran's I 除零（`ZeroDivisionError`） | 全 0 邻接矩阵（Visium 像素坐标下 radius=2 无邻居）+ 零方差基因 | 空间邻接改用 k=6 最近邻（radius=None）；Moran's I 前过滤零方差/零表达基因 |
| 8 | `get_igraph_from_adjacency` 花式索引报错 | scanpy 1.11 与 squidpy 1.8 的 csr_matrix/coo_array 类型不兼容 | 空间域 Leiden 直接用 igraph + leidenalg 实现（不依赖 scanpy 内部转换） |
| 9 | `score_genes` 重复基因名报错 | Visium 数据基因名重复（线粒体 tRNA） | `load_visium` 中 `var_names_make_unique()` |
| 10 | 注释结果带 `marker_score_` 前缀 | 列名未去前缀 | `annotate` 中去除前缀再写 cell_type |

## 5. 代码规范（ruff）

```
ruff check src/ tests/ → All checks passed!
```

- 规则集：E（pycodestyle）、F（pyflakes）、W、I（import 排序）、UP（pyupgrade）
- 行宽：100；目标版本：py311
- 修复项示例：未使用导入（Iterable/pytest/report）、导入重定义（cli 中 qc/cluster/domains/svg 与命令同名 → 别名导入）、
  `datetime.UTC` 别名、长行拆行

## 6. CLI 测试

| 命令 | 功能 | 状态 |
| --- | --- | --- |
| `stomics version` | 版本信息（v0.1.0） | ✓ |
| `stomics fetch-data` | 下载/缓存 10x Visium 数据 | ✓（缓存命中测试通过） |
| `stomics run-all` | 一键全流程（QC→聚类→空间域→SVG→报告） | ✓（129.2s 跑通真实数据） |
| `stomics qc / cluster / domains / svg` | 单步分析命令 | ✓（代码路径与 run-all 相同） |

## 7. 结论与下一步

- **结论**：工具包 20 项单元测试全部通过、ruff 全绿、CLI 可用；测试过程发现并修复了
  scanpy 1.11 / squidpy 1.8 升级带来的 10 类兼容性问题，保障了工具包在当前环境的可靠性。
- **下一步**：① 补充集成测试（下载真实小数据集的端到端测试，接入 CI）；② 增加
  LIANA/cell2location 等二期工具的接口测试；③ 接入 GitHub Actions（pytest + ruff 自动检查）。
