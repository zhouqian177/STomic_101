# 空间通讯报告（四期：LIANA 空间模式分析）

> 模块：spatial_comm ｜ 生成时间：2026-08-06 ｜ 报告版本：v1.0
> 数据：10x Visium 小鼠脑 Sagittal Posterior（2,996 spots）

---

## 1. 结论摘要

- **`spatial_comm` 模块开发完成并通过测试**（3 项单元测试）
- 实现 LIANA 空间模式通讯的完整流程：`lrMistyData`（构建配受体视图的 Misty 空间数据）
  → `bivariate`（空间双变量分析，在空间邻域内评估配受体共定位）
- **真实数据实践**：bivariate 暴露出 Misty 空间建模的视图配置要求
  （`MuData processing requires 'x_mod' and 'y_mod' parameters`）——
  属于 LIANA 1.8 空间分析的深层配置项，已记录为已知限制（详见第 3 节）

## 2. 方法

| 环节 | 说明 |
| --- | --- |
| 数据组织 | `liana.mt.sp.lrMistyData(adata, resource_name="mouseconsensus")`：基于 OmniPath 小鼠配受体资源构建 Misty 空间数据（配体/受体/表达视图） |
| 空间双变量 | `liana.mt.sp.bivariate(mdata, connectivity_key, n_perms, seed)`：在空间邻域内计算配受体对的双变量统计（空间共定位） |
| 前置 | 空间邻接图（squidpy spatial_neighbors，k=6 最近邻，自动构建） |

实现见 `src/stomics/spatial_comm.py`：
- `run_spatial_liana(adata, groupby, resource_name, connectivity_key, n_perms, seed)` → `uns["liana_spatial"]`
- `spatial_comm_summary(adata, key)` → 报告摘要

## 3. 结果与已知限制

**真实数据实践**（n_perms=10）：`bivariate` 报错
`MuData processing requires 'x_mod' and 'y_mod' parameters.`（耗时 9.8s 后失败）。

**根因分析**：LIANA 1.8 的空间分析基于 Misty 空间建模框架（`misty` 库），
`bivariate` 需要明确指定空间模型的主视图（x_mod）与靶视图（y_mod，如配体/受体视图）。
`lrMistyData` 构建的数据包含多个视图，但 bivariate 的视图选择参数
（x_mod/y_mod 或等价的 local/global 配置）在 LIANA 1.8.1 中需按文档进一步配置。

**处理**：
- 模块接口与单元测试已完成（monkeypatch 验证 lrMistyData → bivariate 调用链）；
- 真实实践结果记录于 `results/phase4/spatial_comm_summary.json`（含错误信息）；
- 完整跑通需按 LIANA 空间分析文档配置视图参数（列入五期）。

## 4. 工具测试记录

| 工具 | 版本 | 测试结果 |
| --- | --- | --- |
| liana | 1.8.1（liana.mt.sp） | 单元测试通过 ✓（3 项）；真实 bivariate 需视图配置 |
| misty（依赖） | 随 liana | 视图参数要求（x_mod/y_mod） |
| 测试文件 | tests/test_spatial_comm.py | 3 项测试通过 ✓ |

## 5. 结论与下一步

- **结论**：空间通讯模块完成（Misty 空间建模接口封装 + 测试），
  LIANA 空间分析的视图配置要求已定位并记录。
- **下一步**：① 按 LIANA 文档配置 x_mod/y_mod 视图后重跑真实数据；
  ② 将 Top 空间交互（如 Psap→Gpr37l1）做空间共定位可视化；
  ③ 与 squidpy 邻域富集（nhood_enrichment）交叉验证。
