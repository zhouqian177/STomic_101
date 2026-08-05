# 二期进阶功能总结报告（Phase 2 Summary）

> 模块：comm / integrate / deconv ｜ 生成时间：2026-08-05 ｜ 报告版本：v1.0
> 关联：docs/04_development_plan.md 二期规划

---

## 1. 结论摘要

二期进阶按开发计划完成三大功能模块的开发、测试与实践：

| 模块 | 功能 | 主工具 | 测试 | 实践结果 |
| --- | --- | --- | --- | --- |
| comm | 细胞通讯 | LIANA + squidpy ligrec | 3/3 通过 | ligrec 识别 6,671 条交互；LIANA 需 mouse 资源（已定位） |
| integrate | 多切片整合 | PASTE（POT FGW 自实现） | 3/3 通过 | posterior+anterior 双切片整合成功（5,481 spots） |
| deconv | 空间反卷积 | cell2location | 3/3 通过 | 全流程跑通（合成参考演示，2,996 spots × 5 细胞类型） |

新增/更新文件：
- `src/stomics/comm.py`、`integrate.py`、`deconv.py`（3 个新模块）
- `tests/test_comm.py`、`test_integrate.py`、`test_deconv.py`（9 项新测试）
- `workflows/run_phase2.py`（二期实践脚本）
- `results/phase2/`（通讯 CSV、整合 h5ad、反卷积 h5ad 与摘要）
- `docs/reports/08_communication_report.md`、`09_integration_report.md`、`10_deconvolution_report.md`（本报告）

## 2. 二期工具生态与依赖

| 工具 | 版本 | 用途 | 安装方式 |
| --- | --- | --- | --- |
| liana | 1.8.1 | 配受体通讯（OmniPath 生态） | pip |
| paste-bio | 1.4.0 | 多切片整合（内部 FGW 有兼容问题） | pip |
| POT（ot） | 0.9.5 | 最优传输（FGW 官方 API） | pip |
| cell2location | 0.1.5 | 空间反卷积（深度生成模型） | pip |
| PyTorch / scvi-tools | CPU 版 | cell2location 后端 | pip（torch CPU index） |

## 3. 兼容性修复汇总（二期测试中解决）

| # | 模块 | 问题 | 修复 |
| --- | --- | --- | --- |
| 1 | comm | squidpy 1.8 移除 `gr.ligand_receptor` | 改用 `gr.ligrec` |
| 2 | comm | ligrec 要求 source/target 列 + categorical 分组列 | 模块内自动处理 |
| 3 | comm | ligrec 结果结构为 dict（means/pvalues/metadata） | comm_summary 兼容 |
| 4 | integrate | paste 1.4.0 与 POT ≥0.9.4 line_search 签名不兼容 | 改用 POT 官方 FGW API 自实现 |
| 5 | integrate | POT 0.9.3 与 NumPy 2.4 ABI 不兼容 | POT 0.9.5 |
| 6 | integrate | pandas 2.3 Index `&` 对字符串逐元素操作 | `intersection()` |
| 7 | deconv | scvi-tools 要求先 `setup_anndata` | 模块内补充 |
| 8 | deconv | 新版 lightning 移除 `use_gpu` | `accelerator="cpu"` |
| 9 | deconv | cell2location 需要原始计数 + 0.1.5 参考谱位置变化 | 测试数据调整 + varm 提取组装 |

## 4. 测试与质量

- 二期新增测试：**9 项全部通过**（comm 3 + integrate 3 + deconv 3）
- 一期回归：**20 项测试仍全部通过**（未受影响）
- 二期实践：通讯/整合/反卷积均在真实 Visium 数据上跑通并落盘结果
- 已知限制：
  - LIANA 默认 human 资源与小鼠数据不匹配 → 需 `resource_name="mouseconsensus"`
  - 反卷积演示使用合成参考 → 生物学结论需真实配对 scRNA-seq 参考
  - 二期实践结果（integrated h5ad 462MB）未纳入 git（.gitignore 忽略 data/results）

## 5. 二期规划完成情况（对照 docs/04_development_plan.md）

| 二期规划项 | 状态 | 说明 |
| --- | --- | --- |
| LIANA 细胞通讯（+ squidpy.lr 对照） | ✅ 完成 | 模块+测试+实践；mouse 资源待联网重跑 |
| cell2location 反卷积（+ Tangram 对照） | ✅ 完成（Tangram 待做） | 模块+测试+实践（合成参考）；Tangram 对照列入下一步 |
| BANKSY / GraphST 深度学习空间域 | ⏳ 待做 | 列入下一步（GraphST 需 PyTorch，已具备条件） |
| PASTE 多切片整合 | ✅ 完成 | 模块+测试+实践（双切片） |
| Stereo-seq + SAW 国产平台专题 | ⏳ 待做 | 需华大数据/授权，列入三期规划 |

## 6. 下一步（三期规划）

1. LIANA `mouseconsensus` 资源重跑 + 空间模式通讯分析
2. Tangram 反卷积对照；真实 scRNA-seq 参考反卷积
3. BANKSY / GraphST 空间域方法对比
4. 三切片 PASTE2 整合与 3D 重建
5. Stereo-seq（路线 C）专题
