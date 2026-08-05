"""comm 模块测试（细胞通讯：LIANA + squidpy ligrec 对照）。"""

from __future__ import annotations

import pandas as pd
from anndata import AnnData

from stomics import annotation, cluster, comm, normalize


def _prep_annotated(adata_small: AnnData) -> AnnData:
    """准备带 cell_type 注释的合成数据（供通讯分析使用）。"""
    normalize.normalize(adata_small, n_top_genes=100, seed=42)
    cluster.run_clustering(adata_small, n_pcs=10, n_neighbors=8, seed=42)
    annotation.score_marker_sets(adata_small)
    annotation.annotate(adata_small, groupby="leiden")
    return adata_small


def test_run_squidpy_ligrec(adata_small: AnnData):
    """squidpy ligrec 对照分析：自定义配受体对应能跑通并写入 uns。"""
    adata = _prep_annotated(adata_small)
    interactions = pd.DataFrame(
        {
            "source": ["Slc17a7", "Gad1", "Mbp"],
            "target": ["Gad2", "Mog", "Gfap"],
        }
    )
    comm.run_squidpy_ligrec(
        adata, groupby="cell_type", interactions=interactions, key_added="squidpy_ligrec"
    )
    assert "squidpy_ligrec" in adata.uns
    summary = comm.comm_summary(adata, key="squidpy_ligrec")
    assert "n_interactions" in summary
    assert summary["n_interactions"] > 0


def test_run_liana(adata_small: AnnData, monkeypatch):
    """LIANA 调用逻辑：monkeypatch rank_aggregate 验证参数与结果写入。"""
    adata = _prep_annotated(adata_small)
    calls: dict[str, object] = {}

    def fake_rank_aggregate(adata_, **kwargs):
        calls.update(kwargs)
        adata_.uns["liana_res"] = pd.DataFrame(
            {
                "source": ["A", "B"],
                "target": ["B", "A"],
                "magnitude_rank": [1.0, 2.0],
            }
        )

    import liana.mt as mt

    monkeypatch.setattr(mt, "rank_aggregate", fake_rank_aggregate)
    comm.run_liana(adata, groupby="cell_type", key_added="liana_res")
    assert "liana_res" in adata.uns
    assert calls["groupby"] == "cell_type"
    assert calls["key_added"] == "liana_res"
    summary = comm.comm_summary(adata)
    assert summary["n_interactions"] == 2


def test_comm_requires_cell_type(adata_small: AnnData):
    """缺少 groupby 列时应报错。"""
    try:
        comm.run_squidpy_ligrec(adata_small, groupby="cell_type")
        raise AssertionError("应抛出 ValueError")
    except ValueError:
        pass
