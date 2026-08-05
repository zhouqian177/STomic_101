"""报告生成模块：基于 jinja2 模板将分析结果渲染为 Markdown 报告。

规范（来自开发计划 M4）：
- 每个功能模块一份报告：结论 / 参数 / 图表 / 工具版本与耗时 / 测试结果
- 报告存放于 docs/reports/，模板在 docs/reports/TEMPLATE.md
"""

from __future__ import annotations

import platform
import sys
import time
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import jinja2
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402


def _tool_versions() -> dict[str, str]:
    """收集关键工具版本，写入报告（工具测试报告要求）。"""
    versions: dict[str, str] = {}
    for mod_name in ("scanpy", "squidpy", "anndata", "numpy", "pandas", "matplotlib"):
        try:
            mod = __import__(mod_name)
            versions[mod_name] = getattr(mod, "__version__", "unknown")
        except Exception:  # noqa: BLE001
            versions[mod_name] = "未安装"
    return versions


def plot_spatial_gene(
    adata,
    gene: str,
    out_path: str | Path,
    cmap: str = "viridis",
    dpi: int = 150,
) -> Path:
    """绘制单个基因的空间表达图（scanpy.pl.spatial）。"""
    import scanpy as sc

    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    sc.pl.spatial(
        adata,
        color=gene,
        cmap=cmap,
        show=False,
        save=False,
    )
    fig = plt.gcf()
    fig.savefig(out_path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    return out_path


def render_report(
    template_path: str | Path,
    context: dict[str, Any],
    out_path: str | Path,
) -> Path:
    """用 jinja2 渲染报告模板到 Markdown 文件。"""
    template_path = Path(template_path)
    env = jinja2.Environment(
        loader=jinja2.FileSystemLoader(str(template_path.parent)),
        trim_blocks=True,
        lstrip_blocks=True,
    )
    template = env.get_template(template_path.name)
    body = template.render(**context)
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(body, encoding="utf-8")
    return out_path


def build_context(title: str, module: str, params: dict, summary: dict) -> dict[str, Any]:
    """组装统一报告上下文（标题/模块/参数/摘要/环境/时间戳）。"""
    return {
        "title": title,
        "module": module,
        "params": params,
        "summary": summary,
        "tool_versions": _tool_versions(),
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "generated_at": datetime.now(UTC).strftime("%Y-%m-%d %H:%M UTC"),
    }


class Timer:
    """简单的耗时记录器（报告需要记录各步骤耗时）。"""

    def __init__(self) -> None:
        self._t0 = time.perf_counter()

    def elapsed(self) -> float:
        return round(time.perf_counter() - self._t0, 2)


def format_table(headers: list[str], rows: list[list[Any]]) -> str:
    """将二维数据格式化为 Markdown 表格。"""
    lines = [
        "| " + " | ".join(map(str, headers)) + " |",
        "| " + " | ".join(["---"] * len(headers)) + " |",
    ]
    for row in rows:
        lines.append("| " + " | ".join(map(str, row)) + " |")
    return "\n".join(lines)


def format_number(x: Any) -> str:
    """数值格式化（大数用科学计数/千分位）。"""
    if isinstance(x, (int, np.integer)):
        return f"{int(x):,}"
    if isinstance(x, (float, np.floating)):
        return f"{float(x):.4g}"
    return str(x)
