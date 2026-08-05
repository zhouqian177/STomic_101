"""配置加载：读取 YAML 配置并合并默认值。"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import yaml


@dataclass
class Config:
    """全流程配置对象（从 YAML 加载）。"""

    seed: int
    data: dict[str, Any]
    qc: dict[str, Any]
    normalize: dict[str, Any]
    cluster: dict[str, Any]
    domains: dict[str, Any]
    svg: dict[str, Any]
    report: dict[str, Any]

    @classmethod
    def load(cls, path: str | Path) -> Config:
        """从 YAML 文件加载配置。"""
        with open(path, encoding="utf-8") as f:
            raw = yaml.safe_load(f)
        return cls(
            seed=int(raw.get("seed", 42)),
            data=raw.get("data", {}),
            qc=raw.get("qc", {}),
            normalize=raw.get("normalize", {}),
            cluster=raw.get("cluster", {}),
            domains=raw.get("domains", {}),
            svg=raw.get("svg", {}),
            report=raw.get("report", {}),
        )

    def get(self, section: str, key: str, default: Any = None) -> Any:
        """按 section.key 读取单项配置。"""
        return getattr(self, section, {}).get(key, default)
