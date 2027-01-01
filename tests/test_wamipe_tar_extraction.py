"""Regression tests for safe tar extraction in the WAM-IPE reader (#164)."""
import inspect
import io
import os
import tarfile

import pytest

from kamodo_ccmc.readers import wamipe_4D
from kamodo_ccmc.readers.wamipe_4D import _extract_tar_safely


def _make_tar(path, members):
    """members: iterable of (name, kind) with kind in {'file', 'dir', 'symlink'}."""
    with tarfile.open(path, 'w') as tf:
        for name, kind in members:
            info = tarfile.TarInfo(name)
            if kind == 'dir':
                info.type = tarfile.DIRTYPE
                info.mode = 0o755
                tf.addfile(info)
            elif kind == 'symlink':
                info.type = tarfile.SYMTYPE
                info.linkname = '../../outside_link_target'
                tf.addfile(info)
            else:
                payload = b'CDF\x01test'
                info.size = len(payload)
                tf.addfile(info, io.BytesIO(payload))


def _files_under(root):
    found = set()
    for dirpath, _dirnames, filenames in os.walk(root):
        for f in filenames:
            found.add(os.path.relpath(os.path.join(dirpath, f), root))
    return found


@pytest.fixture(params=['data_filter', 'fallback'])
def extraction_mode(request, monkeypatch):
    """Run each test with the PEP 706 data filter and with the legacy fallback."""
    if request.param == 'fallback':
        monkeypatch.delattr(tarfile, 'data_filter', raising=False)
    elif not hasattr(tarfile, 'data_filter'):
        pytest.skip('tarfile.data_filter not available on this Python')
    return request.param


def _dirs(tmp_path):
    base = tmp_path / 'base'
    data = base / 'Kamodo_Data' / 'WAMIPE'
    data.mkdir(parents=True)
    return base, data


def test_regular_members_are_extracted(tmp_path, extraction_mode):
    base, data = _dirs(tmp_path)
    archive = data / 'wam_ipe.tar'
    _make_tar(archive, [('sub/', 'dir'), ('sub/a.nc', 'file'), ('b.nc', 'file')])

    _extract_tar_safely(str(archive), str(data) + '/')

    assert (data / 'sub' / 'a.nc').is_file()
    assert (data / 'b.nc').is_file()


@pytest.mark.parametrize('bad_name', [
    '../../escaped.txt',
    'sub/../../../escaped.txt',
])
def test_parent_directory_members_stay_inside_data_folder(
        tmp_path, extraction_mode, bad_name):
    base, data = _dirs(tmp_path)
    archive = data / 'wam_ipe.tar'
    _make_tar(archive, [('good.nc', 'file'), (bad_name, 'file')])

    with pytest.raises((ValueError, tarfile.TarError)):
        _extract_tar_safely(str(archive), str(data) + '/')

    assert 'escaped.txt' not in _files_under(tmp_path)


def test_absolute_path_members_stay_inside_data_folder(tmp_path, extraction_mode):
    base, data = _dirs(tmp_path)
    outside = tmp_path / 'absolute_escaped.txt'
    archive = data / 'wam_ipe.tar'
    _make_tar(archive, [(str(outside), 'file')])

    try:
        _extract_tar_safely(str(archive), str(data) + '/')
    except (ValueError, tarfile.TarError):
        pass

    # The data filter relocates absolute names inside dest_dir; the fallback
    # rejects them. Either way nothing may be written outside the data folder.
    assert not outside.exists()
    assert all(os.path.commonpath([str(data), str(data / f)]) == str(data)
               for f in _files_under(data))


def test_symlink_members_escaping_data_folder_are_rejected(tmp_path, extraction_mode):
    base, data = _dirs(tmp_path)
    archive = data / 'wam_ipe.tar'
    _make_tar(archive, [('link', 'symlink')])

    with pytest.raises((ValueError, tarfile.TarError)):
        _extract_tar_safely(str(archive), str(data) + '/')

    assert not (data / 'link').is_symlink()


def test_fallback_rejects_before_extracting_anything(tmp_path, monkeypatch):
    monkeypatch.delattr(tarfile, 'data_filter', raising=False)
    base, data = _dirs(tmp_path)
    archive = data / 'wam_ipe.tar'
    _make_tar(archive, [('good.nc', 'file'), ('../../escaped.txt', 'file')])

    with pytest.raises(ValueError):
        _extract_tar_safely(str(archive), str(data) + '/')

    assert not (data / 'good.nc').exists()
    assert 'escaped.txt' not in _files_under(tmp_path)


def test_reader_uses_safe_extraction():
    source = inspect.getsource(wamipe_4D)
    assert '_extract_tar_safely(file, file_dir)' in source
    assert 'tar.extractall(file_dir)' not in source
