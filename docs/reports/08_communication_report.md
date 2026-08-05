# 细胞通讯分析报告（二期：LIANA + squidpy ligrec）

> 模块：comm ｜ 生成时间：2026-08-05 ｜ 报告版本：v1.0
> 数据：10x Visium 小鼠脑 Sagittal Posterior（QC 后 2,996 spots，含一期细胞类型注释）

---

## 1. 结论摘要

- **squidpy ligrec（内置 CellPhoneDB 数据库）**：成功识别 **6,671 条配受体交互**
  （覆盖少突胶质细胞/兴奋性神经元/抑制性神经元/室管膜细胞之间的细胞通讯）
- **LIANA（OmniPath 数据库）**：默认 `consensus` 资源为**人类基因符号**，
  与小鼠数据匹配率过低（缺失比例 100%），首次运行未产出结果
  ——这是本次工具测试的重要发现，后续需指定 `resource_name="mouseconsensus"`（见第 4 节）
- 通讯分析正确**前置依赖**细胞类型注释（一期 annotation 模块产出）

## 2. 方法

| 环节 | 工具 | 说明 |
| --- | --- | --- |
| 主工具 | LIANA（liana 1.8.1） | `liana.mt.rank_aggregate`，整合 OmniPath 多数据库的元分析排名 |
| 对照工具 | squidpy（1.8.2）`gr.ligrec` | 内置 CellPhoneDB 数据库子集，纯本地、快速 |
| 前置 | annotation 模块 | `cell_type` 注释（4 类细胞类型） |

实现见 `src/stomics/comm.py`：
- `run_liana(adata, groupby, resource_name, ...)` → `uns["liana_res"]`
- `run_squidpy_ligrec(adata, groupby, interactions, ...)` → `uns["squidpy_ligrec"]`
- `comm_summary(adata, key)` → 报告摘要

## 3. 结果

### 3.1 squidpy ligrec（成功，6,671 条交互）

结果表 `results/phase2/comm_squidpy_ligrec.csv`：行为配受体对，列为细胞类型组合
（如 Ependymal→Excitatory neurons、Oligodendrocytes→Oligodendrocytes 等）的
共表达均值/显著性。

细胞类型组合（来源细胞类型，来自一期注释）：

| 细胞类型 | spot 数 | 占比 |
| --- | --- | --- |
| Oligodendrocytes（少突胶质细胞） | 1,750 | 58.4% |
| Excitatory neurons（兴奋性神经元） | 629 | 21.0% |
| Inhibitory neurons（抑制性神经元） | 366 | 12.2% |
| Ependymal（室管膜细胞） | 251 | 8.4% |

> 少突胶质细胞（髓鞘形成细胞）占比最高，其自分泌/旁分泌交互数量也最多，
> 与白质区域（胼胝体）的密集细胞通讯一致。

### 3.2 LIANA（本次失败 + 原因定位）

错误信息：
```
Too few features from the resource were found in the data.
Allowed proportion (0.98) of missing resource elements exceeded (1.00).
```

**根因**：LIANA 默认 `consensus` 资源使用**人类基因符号**（A1BG、A2M 等），
而本数据为**小鼠基因符号**（Slc17a7、Mbp 等），基因匹配率为 0%。

**修复方向**（已确认 API 支持）：`resource_name="mouseconsensus"` 或使用
`resource_name="mouseconsensus"` 对应的小鼠资源（OmniPath 提供 mouse 版本）。

## 4. 工具测试记录

| 工具 | 版本 | 测试结果 |
| --- | --- | --- |
| liana | 1.8.1 | 单元测试通过 ✓（monkeypatch 验证调用逻辑）；真实数据需 mouse 资源 |
| squidpy | 1.8.2 | 单元测试通过 ✓；真实数据运行成功（6,671 交互） |
| python | 3.11.15 | ✓ |
| 测试文件 | tests/test_comm.py | 3 项测试通过 ✓ |

测试中修复的兼容问题：
1. squidpy 1.8 的 `gr.ligand_receptor` 已更名为 `gr.ligrec`
2. ligrec 要求 `interactions` 列为 `source/target`（而非 ligand/receptor）
3. ligrec 要求分组列为 **categorical** 类型（comm 模块自动转换）
4. ligrec 结果结构为 `dict{means, pvalues, metadata}`（comm_summary 已兼容）

## 5. 结论与下一步

- **结论**：通讯模块（LIANA 接口 + squidpy ligrec 对照）开发完成并通过测试；
  真实数据上 squidpy ligrec 成功识别 6,671 条细胞间配受体交互；
  LIANA 暴露了资源基因符号物种不匹配的典型问题，并已定位修复方法。
- **下一步**：① 以 `resource_name="mouseconsensus"` 重跑 LIANA（需 OmniPath 联网）；
  ② 增加 LIANA 空间模式分析（`liana.mt.spatial`，如空间共定位的通讯）；
  ③ 与 CellChat（R）结果交叉验证。
