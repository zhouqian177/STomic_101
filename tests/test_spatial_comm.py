"""spatial_comm 模块测试（LIANA 空间通讯，monkeypatch 验证调用逻辑）。"""

from __future__ import annotations

from anndata import AnnData

from stomics import annotation, cluster, normalize, spatial_comm


def _prep_annotated(adata_small: AnnData) -> AnnData:
    normalize.normalize(adata_small, n_top_genes=100, seed=42)
    cluster.run_clustering(adata_small, n_pcs=10, n_neighbors=8, seed=42)
    annotation.score_marker_sets(adata_small)
    annotation.annotate(adata_small, groupby="leiden")
    return adata_small


def test_run_spatial_liana(adata_small: AnnData, monkeypatch):
    """验证调用逻辑：lrMistyData + bivariate 被依次调用并写入结果。"""
    adata = _prep_annotated(adata_small)
    calls: list[str] = []
    fake_mdata = object()

    def fake_lr_misty(adata_, **kwargs):
        calls.append("lrMistyData")
        return fake_mdata

    def fake_bivariate(mdata, **kwargs):
        calls.append("bivariate")
        # 验证 x_mod/y_mod 视图配置被正确传入
        assert kwargs.get("x_mod") == "intra"
        assert kwargs.get("y_mod") == "extra"
        return fake_mdata

    import liana.mt as mt

    monkeypatch.setattr(mt.sp, "lrMistyData", fake_lr_misty)
    monkeypatch.setattr(mt.sp, "bivariate", fake_bivariate)
    spatial_comm.run_spatial_liana(adata, groupby="cell_type", n_perms=50)
    assert calls == ["lrMistyData", "bivariate"]
    assert "liana_spatial" in adata.uns
    summary = spatial_comm.spatial_comm_summary(adata)
    assert summary["n_spots"] == adata.n_obs


def test_spatial_comm_requires_cell_type(adata_small: AnnData):
    """缺少 groupby 列时应报错。"""
    try:
        spatial_comm.run_spatial_liana(adata_small, groupby="cell_type")
        raise AssertionError("应抛出 ValueError")
    except ValueError:
        pass


def test_spatial_comm_summary_empty(adata_small: AnnData):
    """未运行时摘要应返回 error。"""
    summary = spatial_comm.spatial_comm_summary(adata_small)
    assert "error" in summary
