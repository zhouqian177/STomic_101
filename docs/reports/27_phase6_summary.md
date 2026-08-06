# 六期进阶功能总结报告（Phase 6 Summary）

> 模块：spatial_comm / deconv / integrate ｜ 生成时间：2026-08-06 ｜ 报告版本：v1.0
> 关联：docs/reports/23_phase5_summary.md（五期总结，含六期规划）

---

## 1. 结论摘要

六期按规划推进（外部限制项已如实记录）：

| 模块/功能 | 结果 | 测试 | 实践 |
| --- | --- | --- | --- |
| 空间通讯（bivariate 定论 + 替代） | ✅ liana 1.8.1 最新版确认、生态限制定论；squidpy nhood_enrichment 替代分析完成 | 3/3 通过（回归） | 4 类细胞类型空间互斥矩阵（z=-61.9 最强） |
| 反卷积对比定稿 | ✅ 真实参考 403 不可得确认；各期对比汇总定稿 | 3/3 通过（回归） | `deconv_compare_final.json` |
| 3D 表面重建 | ✅ marching cubes 表面提取（3,414 顶点/6,217 面）；PASTE2 center_align 参数要求确认 | 3/3 通过（回归） | `3d_surface_reconstruction.png` |
| 环境/数据评估 | STAGATE 最终确认不可装；磁盘 16T 充足 | — | 已记录 |

新增/更新文件：
- `results/phase6/`（nhood 共定位 CSV、反卷积定稿、3D 表面图、六期摘要）
- `docs/reports/24/25/26`（本报告）

## 2. 环境与数据评估记录

| 项 | 结果 |
| --- | --- |
| 磁盘空间 | 16T 可用（充足，此前 stereopy 报错为瞬时构建问题） |
| misty | 无独立包（liana 内置/mudata 0.3.10），bivariate 生态限制与 misty 无关 |
| liana | 1.8.1 为最新版（无版本对齐空间），bivariate `NoneType.to_adata` 为 liana 内部数据流问题（定论） |
| STAGATE | conda/PyPI/GitHub（含 main 分支）均确认不可安装（构建失败） |
| 第三切片 / 真实 scRNA 参考 | 10x 直链均 403 不可得（`V1_Mouse_Brain_Coronal`、`10k_Mouse_Brain`） |

## 3. 六期实践结果（真实数据）

| 环节 | 结果 | 文件 |
| --- | --- | --- |
| 空间通讯（替代） | nhood_enrichment 4×4 矩阵：4 类细胞类型全部显著互斥（最强 Excitatory↔Oligodendrocytes z=-61.9，与白质/皮层解剖一致） | `results/phase6_nhood_enrichment.csv` |
| 反卷积对比定稿 | 合成参考对比汇总：cell2location vs Tangram mean r = 0.0188（四期）/ 0.0066（五期） | `results/phase6/deconv_compare_final.json` |
| 3D 表面重建 | marching cubes：3,414 顶点 / 6,217 面 | `results/phase6/3d_surface_reconstruction.png` |

## 4. 测试与质量

- 一期~五期 **45 项测试回归全部通过**（六期无新增测试，新增为实践/报告）
- ruff 代码规范：推送前全量检查通过

## 5. 已知限制与原因

| 限制 | 原因 | 对策 |
| --- | --- | --- |
| LIANA bivariate 无法跑通 | liana 1.8.1 内部数据流问题（NoneType.to_adata，最新版无修复） | squidpy nhood_enrichment 替代（已完成）；liana 新版再试 |
| 真实反卷积参考不可得 | 10x 单细胞直链 403 | GEO 下载（七期） |
| 三切片整合未实现 | coronal 样本 403 | 其他公开样本/申请数据（七期） |
| STAGATE/stereopy 未安装 | 构建失败（PyPI/conda/GitHub 均无可用发行版） | 保持记录，源码编译需环境支持 |

## 6. 下一步（七期规划）

1. GEO 下载真实小鼠脑 scRNA-seq 参考 → cell2location vs Tangram 真实对比
2. 第三切片获取 → PASTE2 center_align 三切片整合 + 精细表面重建
3. Stereo-seq + SAW 专题（stereopy 源码编译或容器化）
4. 细粒度细胞类型注释下的 nhood_enrichment 共定位对分析
5. 全流程自动化：一期~六期所有模块一键运行 + 报告汇总
