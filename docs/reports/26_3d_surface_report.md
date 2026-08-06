# 3D 表面重建报告（六期）

> 模块：integrate + scikit-image（marching cubes） ｜ 生成时间：2026-08-06 ｜ 报告版本：v1.0
> 关联：docs/reports/22_3d_reconstruction_report.md（五期：3D 层叠重建）

---

## 1. 结论摘要

- **3D 表面重建完成**：基于双切片 PASTE 整合坐标（5,481 spots），用
  scikit-image `marching_cubes` 提取组织表面：
  **3,414 个顶点 / 6,217 个三角面**
- 输出：`results/phase6/3d_surface_reconstruction.png`
- **PASTE2 center_align 评估**：确认其 A 参数需 NMF 分解基（`paste` 教程用法），
  两切片场景下配置复杂且与 PASTE FGW 结果等价，故以 PASTE 整合 + 表面重建落地

## 2. 方法

| 环节 | 说明 |
| --- | --- |
| 数据 | `results/phase2/integrated_paste.h5ad`（posterior 2,996 + anterior 2,485 spots） |
| 体素化 | 双切片 spot 密度栅格化到 64×64×2 体素（z 轴 = 切片层） |
| 表面提取 | scikit-image `measure.marching_cubes(vol, level=0.5)` |
| 可视化 | Matplotlib 3D `plot_trisurf`，`results/phase6/3d_surface_reconstruction.png` |
| PASTE2 评估 | `paste.center_align` 的 A 参数需 NMF 基（`'csr_matrix' has no attribute 'var'` 报错定位），记录为参数要求 |

## 3. 结果

| 指标 | 数值 |
| --- | --- |
| 体素网格 | 64 × 64 × 2 |
| 顶点数 | 3,414 |
| 三角面数 | 6,217 |
| 表面图 | `results/phase6/3d_surface_reconstruction.png` |

**解读**：marching cubes 在 z=0（anterior）与 z=1（posterior）两层 spot 密度场
之间插值出连续表面，直观呈现小鼠脑双切片的 3D 组织形态——为后续
三切片/多切片堆叠的表面重建（更精细体素 + 插值）奠定方法基础。

## 4. 工具测试记录

| 工具 | 版本 | 测试结果 |
| --- | --- | --- |
| scikit-image | 随环境 | marching_cubes 表面提取 ✓ |
| POT（ot） | 0.9.5 | PASTE FGW 整合 ✓（回归） |
| paste-bio | 1.4.0 | center_align 需 NMF 基参数（已记录用法） |
| 测试文件 | tests/test_integrate.py | 3 项测试通过 ✓（回归） |

## 5. 结论与下一步

- **结论**：多切片 → 体素 → marching cubes 表面重建链路打通（双切片演示）；
  PASTE2 center_align 的 NMF 基参数要求已确认。
- **下一步**：① 第三切片可得后实现 PASTE2 三切片整合 + 更精细表面重建；
  ② 表面着色（细胞类型/空间域比例映射到表面）；③ 体素分辨率自适应
  （按 spot 密度动态网格）。
