"""annotation 模块测试。"""

from __future__ import annotations

from anndata import AnnData

from stomics import annotation, cluster, normalize


def test_annotate_adds_cell_type(adata_small: AnnData):
    normalize.normalize(adata_small, n_top_genes=100, seed=42)
    cluster.run_clustering(adata_small, n_pcs=10, n_neighbors=8, seed=42)
    annotation.annotate(adata_small, groupby="leiden")
    assert "cell_type" in adata_small.obs
    assert "annotation_table" in adata_small.uns
    assert adata_small.obs["cell_type"].isna().sum() == 0


def test_score_marker_sets_creates_columns(adata_small: AnnData):
    annotation.score_marker_sets(adata_small)
    score_cols = [c for c in adata_small.obs.columns if c.startswith("marker_score_")]
    assert len(score_cols) >= 1


def test_annotation_summary(adata_small: AnnData):
    normalize.normalize(adata_small, n_top_genes=100, seed=42)
    cluster.run_clustering(adata_small, n_pcs=10, n_neighbors=8, seed=42)
    annotation.annotate(adata_small, groupby="leiden")
    summary = annotation.annotation_summary(adata_small)
    assert "cell_type_counts" in summary
