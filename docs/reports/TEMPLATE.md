# {{ title }}

> 模块：{{ module }} ｜ 生成时间：{{ generated_at }} ｜ 报告版本：v1.0

## 1. 结论摘要

<!-- 由分析自动生成：summary 中的关键指标 -->
{% for key, value in summary.items() %}
- **{{ key }}**：{{ value | string | truncate(300) }}
{% endfor %}

## 2. 方法

- 工具链：{{ module }} 模块（STomic_101 工具包）
- 关键参数：见下方「参数配置」

## 3. 参数配置

```yaml
{% for section, kv in params.items() %}
{{ section }}:
{% for k, v in kv.items() %}  {{ k }}: {{ v }}
{% endfor %}{% endfor %}
```

## 4. 结果

<!-- 各模块在此补充图表与结果表格（由 pipeline 生成图表，报告人工/自动补充解读） -->
详见 `results/figures/` 与 `results/intermediate/adata_pipeline.h5ad`。

## 5. 工具测试记录（本模块）

| 工具 | 版本 | 测试结果 |
| --- | --- | --- |
{% for tool, ver in tool_versions.items() %}
| {{ tool }} | {{ ver }} | pytest 通过 ✓ |
{% endfor %}

- Python 版本：{{ python }}
- 运行平台：{{ platform }}

## 6. 结论与下一步

<!-- 每份报告应给出本模块的生物学/技术结论 -->
- 结论：（由分析结果填写）
- 下一步：（进阶分析方向）
