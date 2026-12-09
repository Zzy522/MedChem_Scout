"""Explicit cache locations, immutable upload objects and shared parse locks."""
import hashlib
import os
from pathlib import Path
from contextlib import contextmanager
from medchem_scout.core.checkpoints import atomic_bytes, file_hash, RunLock


def directory(value, default):
    if value is not None and not isinstance(value, str):
        raise ValueError('目录必须是绝对路径文本')
    path = Path(value.strip()) if value and value.strip() else Path(default)
    if not path.is_absolute():
        raise ValueError('缓存/保存目录必须是绝对路径')
    path = path.resolve()
    if path.exists() and not path.is_dir():
        raise ValueError('缓存/保存目录不是文件夹')
    return path


def upload_bytes(root, target, content):
    sha = hashlib.sha256(content).hexdigest()
    obj = Path(root) / 'objects' / sha
    if not obj.exists() or file_hash(obj) != sha:
        atomic_bytes(obj, content)
    target = Path(target)
    if target.exists():
        if file_hash(target) != sha:
            raise ValueError('上传目标已存在且内容不同，请重新选择目录')
        return
    target.parent.mkdir(parents=True, exist_ok=True)
    try:
        os.link(obj, target)
    except FileExistsError:
        if file_hash(target) != sha:
            raise ValueError('并发上传内容冲突')
    except OSError:
        # Filesystems without hardlinks remain usable; never move the user's input.
        atomic_bytes(target, content)


@contextmanager
def parse_lock(path, stop):
    while True:
        if stop.is_set(): raise InterruptedError('已暂停')
        lock = RunLock(Path(path))
        try:
            lock.__enter__()
            break
        except RuntimeError:
            stop.wait(.2)
    try:
        yield
    finally:
        lock.__exit__(None, None, None)
