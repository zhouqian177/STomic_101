# 五期进阶功能总结报告（Phase 5 Summary）

> 模块：spatial_comm / deconv / integrate ｜ 生成时间：2026-08-06 ｜ 报告版本：v1.0
> 关联：docs/reports/19_phase4_summary.md（四期总结，含五期规划）

---

## 1. 结论摘要

五期按规划推进（受限项已如实记录）：

| 模块/功能 | 结果 | 测试 | 实践 |
| --- | --- | --- | --- |
| LIANA 空间通讯视图配置 | ✅ 修复 x_mod/y_mod（intra/extra），Top 交互可视化完成 | 3/3 通过 | bivariate 仍有 liana/misty 生态限制（已记录） |
| 反卷积对比升级 | ✅ 1,200 细胞参考 Tangram 重跑（非稀疏）+ Spearman | 3/3 通过（回归） | mean r=0.0066（合成参考下符合预期） |
| 3D 重建 | ✅ 双切片 3D 层叠重建可视化 | 3/3 通过（回归） | `3d_reconstruction.png`（5,481 spots） |
| 依赖/数据评估 | STAGATE/stereopy 安装失败、第三切片不可得 | — | 已记录替代方案 |

新增/更新文件：
- `src/stomics/spatial_comm.py`（视图配置修复）
- `tests/test_spatial_comm.py`（视图配置断言）
- `results/phase5/`（3D 图、反卷积升级对比、五期摘要）
- `docs/reports/20/21/22`（本报告）

## 2. 依赖与数据评估记录

| 项 | 目标 | 结果 |
| --- | --- | --- |
| STAGATE | 空间域方法 | ❌ conda-forge 无包、PyPI 无发行版、GitHub 构建失败（五期再次确认） |
| stereopy | Stereo-seq 下游 | ❌ 构建失败 + **磁盘空间不足**（OSError: No space left on device） |
| 第三切片（coronal） | PASTE2 三切片整合 | ❌ 10x 直链 403（无公开样本），改用双切片 3D 演示 |
| liana.mt.sp | 空间通讯 | ✅ 视图配置已定位（intra/extra），bivariate 生态限制已记录 |

## 3. 五期实践结果（真实数据）

| 环节 | 结果 | 文件 |
| --- | --- | --- |
| 空间通讯 | 视图配置修复（测试验证）；bivariate 生态限制（NoneType.to_adata） | `results/phase4/spatial_comm_summary.json` |
| Top 交互可视化 | Psap/Gpr37l1 空间表达图 | `results/phase4/figures/show_top_lr.pdf` |
| 反卷积升级对比 | mean Spearman r=0.0066（5 类型，1,200 细胞参考） | `results/phase5/deconv_compare_upgraded.json` |
| 3D 重建 | 双切片 3D 层叠图（5,481 spots） | `results/phase5/3d_reconstruction.png` |

## 4. 测试与质量

- 五期新增/更新测试：**3 项（视图配置断言）全部通过**；
  一期~四期 **42 项回归全部通过**（累计 45 项）
- ruff 代码规范：推送前全量检查通过
- 磁盘注意：环境磁盘空间紧张（stereopy 安装失败），后续避免大文件下载

## 5. 已知限制与原因

| 限制 | 原因 | 对策 |
| --- | --- | --- |
| bivariate 未跑通真实数据 | liana 1.8.1 与 misty 生态数据流兼容（NoneType.to_adata） | 对齐版本后重跑（六期） |
| 反卷积对比 r≈0 | 合成参考（cell2location 均匀 vs Tangram 映射分布）无真实信号 | 真实 scRNA-seq 参考（六期，注意磁盘空间） |
| 三切片整合未实现 | coronal 样本 403 不可得 | 换其他公开样本或申请数据（六期） |
| STAGATE/stereopy 未安装 | 构建失败 + 磁盘空间不足 | 换源/清理空间后重试（六期） |

## 6. 下一步（六期规划）

1. liana/misty 版本对齐后重跑 bivariate 空间通讯
2. 真实小鼠脑 scRNA-seq 参考（10x 10k Mouse Brain，注意磁盘空间）反卷积定量对比
3. STAGATE/stereopy 换安装源重试（conda 第三方源/源码编译）
4. 第三切片获取后的 PASTE2 center_align 三切片整合与 3D 表面重建
5. Stereo-seq + SAW 专题实践
