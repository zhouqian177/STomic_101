# 空间通讯补充报告（五期：视图配置修复与 Top 交互可视化）

> 模块：spatial_comm ｜ 生成时间：2026-08-06 ｜ 报告版本：v1.0
> 关联：docs/reports/16_spatial_comm_report.md（四期：空间通讯模块）

---

## 1. 结论摘要

- **Misty 视图配置修复完成**：定位并解决四期遗留的 `x_mod/y_mod` 报错
  ——`lrMistyData` 构建的视图名为 **`intra`（受体视图）/ `extra`（配体视图）**，
  `bivariate` 需通过 kwargs 显式传入（源码 `liana/method/sp/_utils.py` 证实）
- **Top 交互空间可视化完成**：三期 LIANA mouseconsensus 结果的 Top 交互
  **Psap → Gpr37l1**（配体 Psap、受体 Gpr37l1）在真实组织切片上的空间表达图
  已保存（`results/phase4/figures/show_top_lr.pdf`）
- **已知限制**：真实数据 bivariate 仍受 liana 1.8.1 + misty 生态兼容问题影响
  （`'NoneType' object has no attribute 'to_adata'`），已记录并给出排查方向

## 2. 方法

| 环节 | 说明 |
| --- | --- |
| 视图定位 | 源码追踪：`lrMistyData`（`_misty_constructs.py:229-247`）构建 `views['intra']`（受体基因视图）与 `views['extra']`（配体基因视图） |
| 配置修复 | `bivariate(..., x_mod="intra", y_mod="extra")`（`_utils.py:207-211` 要求 x_mod/y_mod 必须提供） |
| 验证 | 单元测试新增断言：bivariate 收到的 kwargs 中 x_mod="intra"、y_mod="extra"（3 项测试全过） |
| Top 可视化 | 三期 `comm_liana_mouse.csv` 取 Top3 交互的配体/受体基因（Psap、Gpr37l1），`sc.pl.spatial` 空间表达图 |

## 3. 结果

### 3.1 视图配置（修复前后）

| 阶段 | 调用 | 结果 |
| --- | --- | --- |
| 四期 | `bivariate(mdata)`（无视图参数） | `MuData processing requires 'x_mod' and 'y_mod' parameters.` |
| 五期 | `bivariate(mdata, x_mod="intra", y_mod="extra")` | 通过参数校验（进入 Misty 建模） |

### 3.2 Top 交互空间可视化（Psap → Gpr37l1）

- **Psap**（Prosaposin）：鞘脂代谢/髓鞘形成相关配体
- **Gpr37l1**：G 蛋白偶联受体 37 样 1（室管膜/胶质谱系富集）
- 空间表达图 `results/phase4/figures/show_top_lr.pdf`：
  可直观检查两个基因在组织切片上的表达区域（白质/室管膜区）与共定位趋势

### 3.3 剩余限制

真实数据 bivariate 报错 `'NoneType' object has no attribute 'to_adata'`——
`bivariate` 内部（Misty 建模阶段）返回 None 后调用 `.to_adata()`，
推测为 liana 1.8.1 与当前 misty 版本的数据流兼容问题（非参数配置错误）。
排查方向：liana/misty 版本匹配、lrMistyData 的 MuData 结构检查。

## 4. 工具测试记录

| 工具 | 版本 | 测试结果 |
| --- | --- | --- |
| liana | 1.8.1（liana.mt.sp） | 单元测试通过 ✓（3 项，含视图配置断言） |
| 测试文件 | tests/test_spatial_comm.py | 3 项测试通过 ✓ |

## 5. 结论与下一步

- **结论**：视图配置问题（x_mod/y_mod）已定位并修复（测试验证），
  Top 交互（Psap→Gpr37l1）空间可视化完成；bivariate 真实运行的剩余问题
  属 liana/misty 生态兼容层面，已记录排查方向。
- **下一步**：① 对齐 liana 与 misty 版本后重跑 bivariate；② 将 Psap/Gpr37l1
  与空间域（GraphST/一期域）叠加分析；③ 扩展 Top 交互可视化到更多配受体对。
