"""io 模块测试：下载器的缓存命中与目录结构校验（不触发真实网络）。"""

from __future__ import annotations

import tarfile
from io import BytesIO
from pathlib import Path

from stomics import io


def _fake_sample_dir(tmp_path: Path, sample_id: str) -> Path:
    """构造一个假的数据目录（矩阵 + spatial 子目录），模拟已下载状态。"""
    sample_dir = tmp_path / sample_id
    spatial = sample_dir / "spatial"
    spatial.mkdir(parents=True)
    (sample_dir / "filtered_feature_bc_matrix.h5").write_bytes(b"fake-h5")
    (spatial / "tissue_positions_list.csv").write_text("barcode,x,y\n")
    (spatial / "scalefactors_json.json").write_text("{}")
    (spatial / "tissue_lowres_image.png").write_bytes(b"fake-png")
    return sample_dir


def test_fetch_visium_cache_hit(tmp_path: Path):
    """数据已存在时应命中缓存，不触发下载。"""
    sample_id = "V1_Mouse_Brain_Sagittal_Posterior"
    _fake_sample_dir(tmp_path, sample_id)
    result = io.fetch_visium_10x(sample_id, cache_dir=str(tmp_path), retries=1)
    assert result == tmp_path / sample_id
    assert (result / "spatial" / "tissue_positions_list.csv").exists()


def test_fetch_visium_downloads_missing_parts(tmp_path: Path, monkeypatch):
    """缺失 spatial 目录时走下载路径（mock 下载与解压）。"""
    sample_id = "SAMPLE_X"
    sample_dir = tmp_path / sample_id
    sample_dir.mkdir()
    (sample_dir / "filtered_feature_bc_matrix.h5").write_bytes(b"fake-h5")
    tarball = sample_dir / f"{sample_id}_spatial.tar.gz"
    with tarfile.open(tarball, "w:gz") as tf:
        info = tarfile.TarInfo("spatial/tissue_positions_list.csv")
        info.size = len(b"x,y,z\nabc")
        tf.addfile(info, BytesIO(b"x,y,z\nabc"))
        info2 = tarfile.TarInfo("spatial/scalefactors_json.json")
        info2.size = len(b"{}")
        tf.addfile(info2, BytesIO(b"{}"))

    monkeypatch.setattr(io, "download_file", lambda url, dest, retries=3: dest)
    result = io.fetch_visium_10x(sample_id, cache_dir=str(tmp_path), retries=1)
    assert (result / "spatial" / "tissue_positions_list.csv").exists()
    assert not tarball.exists(), "解压后应删除 tar 包"


def test_download_file_cache(tmp_path: Path):
    """download_file 对已存在非空文件应直接返回（缓存）。"""
    dest = tmp_path / "a.bin"
    dest.write_bytes(b"data")
    calls: list[str] = []

    def fake_retrieve(url: str, path: str) -> None:
        calls.append(url)

    import urllib.request

    monkeypatch_retrieve = None
    try:
        import pytest

        monkeypatch_retrieve = pytest.MonkeyPatch()
        monkeypatch_retrieve.setattr(urllib.request, "urlretrieve", fake_retrieve)
        out = io.download_file("http://example.com/a.bin", dest, retries=1)
        assert out == dest
        assert calls == [], "命中缓存时不应发起下载"
    finally:
        if monkeypatch_retrieve:
            monkeypatch_retrieve.undo()
