# 细胞通讯补充报告（三期：LIANA mouse 资源重跑）

> 模块：comm（run_liana） ｜ 生成时间：2026-08-05 ｜ 报告版本：v1.0
> 数据：10x Visium 小鼠脑 Sagittal Posterior（2,996 spots，4 类细胞类型注释）
> 关联：docs/reports/08_communication_report.md（二期：LIANA 首次运行失败分析）

---

## 1. 结论摘要

- **LIANA mouse 资源重跑成功**：使用 `resource_name="mouseconsensus"`（OmniPath 小鼠
  配受体数据库）替代二期失败的默认 human `consensus` 资源
- 识别 **13,065 条配受体交互**（source/target 细胞类型 × 配受体组合）
- 二期报告中定位的「人类资源 vs 小鼠数据」物种不匹配问题得到**验证并解决**：
  - `consensus`（human 基因符号）：基因匹配率 0% → 直接报错
  - `mouseconsensus`（mouse 基因符号）：正常运行 → 13,065 条交互

## 2. 方法

| 环节 | 二期（失败） | 三期（成功） |
| --- | --- | --- |
| 资源 | `resource_name="consensus"`（人类） | `resource_name="mouseconsensus"`（小鼠） |
| 基因匹配 | 0%（A1BG/A2M 等人类符号不存在于小鼠数据） | 正常（Slc17a7/Mbp 等小鼠符号匹配） |
| 结果 | 报错退出 | **13,065 条交互** |

实现更新（`src/stomics/comm.py`）：`run_liana` 的 docstring 已明确物种匹配要求
（小鼠数据必须用 `mouseconsensus`），防止后续用户重蹈覆辙。

## 3. 结果（Top 交互示例）

| source | target | 配体 | 受体 | lr_means | cellphone_pvals | lrscore |
| --- | --- | --- | --- | --- | --- | --- |
| Inhibitory neurons | Inhibitory neurons | Psap | Gpr37l1 | 2.88 | 0.0 | 0.916 |
| Ependymal | Inhibitory neurons | Psap | Gpr37l1 | 2.82 | 0.0 | 0.914 |
| Excitatory neurons | Inhibitory neurons | Psap | Gpr37l1 | 2.80 | 0.0 | 0.914 |

**生物学解读**：
- **Psap → Gpr37l1**（Prosaposin → G 蛋白偶联受体 37 样 1）是最强交互：
  Gpr37l1 富集于少突胶质前体/室管膜细胞，Psap 参与鞘脂代谢与髓鞘形成，
  与小鼠脑白质（少突胶质细胞主导）的生理背景一致
- 抑制性神经元（GABAergic）作为主要信号源/靶，提示局部抑制性微环境通讯活跃

完整结果：`results/phase3/comm_liana_mouse.csv`（13,065 行，含 magnitude_rank/
specificity_rank/lrscore 等 LIANA 排名指标）。

## 4. 工具测试记录

| 工具 | 版本 | 测试结果 |
| --- | --- | --- |
| liana | 1.8.1 | 单元测试通过 ✓（monkeypatch）；真实数据 mouseconsensus 运行成功 |
| omnipath | 1.0.12 | 数据库加载 ✓（mouseconsensus 3,989 行配受体） |
| 测试文件 | tests/test_comm.py | 3 项测试通过 ✓（回归） |

## 5. 结论与下一步

- **结论**：LIANA 通讯分析在 mouse 资源下完整跑通（13,065 条交互），
  物种匹配问题是 LIANA 使用中的关键坑位，已通过文档与参数说明解决。
- **下一步**：① LIANA 空间模式分析（`liana.mt.spatial_lda` 等，需空间邻接图）；
  ② 与 squidpy ligrec（6,671 条）做交集/差异对比，评估两类数据库覆盖度；
  ③ 关注 Top 交互（如 Psap→Gpr37l1）的空间共定位可视化。
