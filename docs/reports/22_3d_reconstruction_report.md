# 多切片整合与 3D 重建报告（五期）

> 模块：integrate（run_paste） ｜ 生成时间：2026-08-06 ｜ 报告版本：v1.0
> 数据：10x Visium 小鼠脑 Sagittal Posterior + Anterior 双切片

---

## 1. 结论摘要

- **3D 重建可视化完成**：将二期 PASTE 整合的双切片对象（5,481 spots）按切片层
  （posterior z=1 / anterior z=0）在 3D 空间展示，
  输出 `results/phase5/3d_reconstruction.png`（Matplotlib 3D 散点图）
- 整合对象：posterior 2,996 spots + anterior 2,485 spots，
  共同基因 18,316，FGW 对齐（alpha=0.1）后合并坐标
- 说明：原规划的三切片 PASTE2 因**第三切片数据不可得**调整——
  10x `V1_Mouse_Brain_Coronal` 直链返回 403（无此公开样本），
  以双切片 3D 层叠重建演示多切片三维化流程（PASTE2 center_align 列入六期）

## 2. 方法

| 环节 | 说明 |
| --- | --- |
| 切片数据 | posterior / anterior 两个相邻矢状面切片（各经 QC + 标准化） |
| 整合 | `integrate.run_paste`（POT FGW 最优传输，alpha=0.1，二期模块） |
| 3D 重建 | 以切片序号为 z 轴（posterior=1、anterior=0），(x, y) 为 FGW 合并坐标，Matplotlib 3D 散点图 |
| 输出 | `results/phase5/3d_reconstruction.png`（272 KB，dpi=150） |

实现：`workflows/run_phase5.py`（3D 可视化部分）+ 二期 `integrated_paste.h5ad`。

## 3. 结果

| 指标 | 数值 |
| --- | --- |
| posterior 切片 spots | 2,996 |
| anterior 切片 spots | 2,485 |
| 整合后 spots 总数 | 5,481 |
| 共同基因数 | 18,316 |
| 3D 图 | `results/phase5/3d_reconstruction.png` |

**解读**：3D 图中两个切片分别在 z=0/1 平面铺开，蓝色（posterior）/橙色（anterior）
可直观看到同一脑区两个相邻切片在 x-y 平面上的空间对齐关系——
为后续 3D 组织重建（更多切片堆叠 + 插值）提供基础可视化。

## 4. 工具测试记录

| 工具 | 版本 | 测试结果 |
| --- | --- | --- |
| POT（ot） | 0.9.5 | FGW 整合 ✓（二期测试回归通过） |
| matplotlib | 3.11.1 | 3D 散点图 ✓ |
| 测试文件 | tests/test_integrate.py | 3 项测试通过 ✓（回归） |

## 5. 结论与下一步

- **结论**：多切片整合 → 3D 层叠重建的可视化链路打通（双切片演示）；
  三切片扩展受数据可得性限制（coronal 样本 403），已记录。
- **下一步**：① 获取第三切片数据（10x 其他公开样本或申请数据）后实现
  PASTE2 `center_align` 三切片整合；② 增加切片间插值与表面重建
  （如 scikit-image marching cubes）；③ 3D 图中叠加细胞类型/空间域着色。
