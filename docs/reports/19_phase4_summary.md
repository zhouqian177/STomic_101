# 四期进阶功能总结报告（Phase 4 Summary）

> 模块：spatial_comm / deconv / advanced_domains ｜ 生成时间：2026-08-06 ｜ 报告版本：v1.0
> 关联：docs/reports/15_phase3_summary.md（三期总结，含四期规划）

---

## 1. 结论摘要

四期按规划完成进阶项（依赖受限项已记录）：

| 模块/功能 | 工具 | 测试 | 实践结果 |
| --- | --- | --- | --- |
| 空间通讯 | LIANA `liana.mt.sp`（Misty 空间建模） | 3/3 通过 | 模块完成；真实 bivariate 需 x_mod/y_mod 视图配置（已记录局限） |
| 反卷积定量对比 | `compare_deconv`（Spearman） | 3/3 通过 | cell2location vs Tangram mean r=0.0188（合成参考下符合预期） |
| 多方法空间域对比 | `compare_domains_matrix`（ARI+NMI） | 5/5 通过（模块） | Leiden vs 空间域 ARI=0.2483 / NMI=0.5059 |
| 依赖评估 | STAGATE / stereopy | — | 均无法安装（构建失败），已记录 |

新增/更新文件：
- `src/stomics/spatial_comm.py`（新）、`deconv.py`（新增 compare_deconv）、
  `advanced_domains.py`（新增 compare_domains_matrix）
- `tests/test_spatial_comm.py`、`tests/test_deconv_compare.py`、`tests/test_advanced_domains.py`（扩展）
- `workflows/run_phase4.py`（四期实践脚本）
- `results/phase4/`（空间通讯/反卷积对比/空间域对比 3 份摘要）
- `docs/reports/16/17/18`（本报告）

## 2. 依赖评估记录

| 依赖 | 目标 | 结果 |
| --- | --- | --- |
| liana（liana.mt.sp） | 空间通讯 | ✅ 可用（1.8.1，Misty 框架） |
| scipy / scikit-learn | 统计/对比指标 | ✅ 可用 |
| STAGATE | 空间域（深度学习） | ❌ PyPI 无发行版；`pip install git+...` 构建失败 |
| stereopy | Stereo-seq 下游 | ❌ `pip install` 构建后端依赖失败 |

> 说明：STAGATE 与 stereopy 的安装失败均已在实践/报告中记录；四期核心功能
> （空间通讯接口、定量对比、多方法对比框架）不依赖这两个包，全部落地。

## 3. 四期实践结果（真实数据）

| 环节 | 结果 | 文件 |
| --- | --- | --- |
| LIANA 空间通讯 | 报错（bivariate 需 x_mod/y_mod 视图配置，9.8s） | `results/phase4/spatial_comm_summary.json` |
| 反卷积定量对比 | mean Spearman r = 0.0188（5 类型，合成参考下符合预期） | `results/phase4/deconv_compare_summary.json` |
| 多方法空间域对比 | leiden↔spatial_domains：ARI=0.2483 / NMI=0.5059 | `results/phase4/domains_matrix_summary.json` |

## 4. 测试与质量

- 四期新增/扩展测试：**8 项全部通过**（spatial_comm 3 + deconv_compare 3 + domains_matrix 2）
- 一期~三期回归：**39 项测试仍全部通过**（累计 47 项）
- ruff 代码规范：推送前全量检查通过

## 5. 已知限制与原因

| 限制 | 原因 | 对策 |
| --- | --- | --- |
| LIANA 空间 bivariate 未跑通真实数据 | Misty 空间建模需指定 x_mod/y_mod 视图参数 | 按 LIANA 文档配置视图后重跑（五期） |
| 反卷积对比 r≈0 | 合成参考演示：cell2location 均匀 vs Tangram 稀疏 | 真实 scRNA-seq 参考重跑（五期） |
| STAGATE / stereopy 未安装 | 构建失败（PyPI/GitHub） | 记录依赖；换装或源码编译（待网络/环境支持） |

## 6. 下一步（五期规划）

1. LIANA 空间分析视图配置（x_mod/y_mod）后重跑真实数据 + Top 交互空间可视化
2. 真实小鼠脑 scRNA-seq 参考：cell2location vs Tangram 定量对比（Spearman）
3. STAGATE/BANKSY 安装（conda 源/源码编译）后纳入多方法对比矩阵
4. Stereo-seq + SAW 专题（环境就绪后实践，stereopy 安装为前置）
5. 三切片 PASTE2 整合与 3D 重建
