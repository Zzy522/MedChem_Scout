"""Atomic, checksum-verified checkpoints and crash-released process locks."""
from __future__ import annotations

import hashlib
import json
import os
import tempfile
import time
from pathlib import Path


def digest(value) -> str:
    return hashlib.sha256(json.dumps(value, ensure_ascii=False, sort_keys=True, default=str).encode()).hexdigest()


def file_hash(path: Path) -> str:
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def atomic_bytes(path: Path, content: bytes):
    path.parent.mkdir(parents=True, exist_ok=True)
    # Do not repeat the content-hash filename: nested Windows run paths are long.
    fd, name = tempfile.mkstemp(prefix='.atomic-', suffix='.tmp', dir=path.parent)
    try:
        with os.fdopen(fd, 'wb') as stream:
            stream.write(content)
            stream.flush()
            os.fsync(stream.fileno())
        # Windows readers/antivirus can briefly hold a destination without
        # FILE_SHARE_DELETE. Keep the old checkpoint until replacement succeeds.
        for attempt in range(6):
            try:
                os.replace(name, path)
                break
            except PermissionError:
                if attempt == 5:
                    raise
                time.sleep(0.05 * (2 ** attempt))
    finally:
        if os.path.exists(name):
            os.unlink(name)


def atomic_json(path: Path, value):
    atomic_bytes(path, json.dumps(value, ensure_ascii=False, indent=2).encode('utf-8'))


def read_json(path: Path, default=None):
    try:
        return json.loads(path.read_text(encoding='utf-8'))
    except (OSError, ValueError):
        return default


class Checkpoints:
    def __init__(self, root: Path):
        self.root = root

    def path(self, key):
        return self.root / (digest(key) + '.json')

    def get(self, key, signature):
        record = read_json(self.path(key), {})
        if record.get('signature') == signature and record.get('payload_hash') == digest(record.get('payload')):
            return record['payload']
        return None

    def put(self, key, signature, payload):
        atomic_json(self.path(key), {'key': key, 'signature': signature, 'payload_hash': digest(payload), 'payload': payload})


class RunLock:
    """OS lock is released on process death; the lock file may safely persist."""
    def __init__(self, path: Path):
        self.path = path
        self.stream = None

    def __enter__(self):
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.stream = self.path.open('a+b')
        try:
            # Windows denies reads of a byte already locked by another handle.
            # Inspect length without reading that byte, and close on every failure.
            self.stream.seek(0, os.SEEK_END)
            if self.stream.tell() == 0:
                self.stream.write(b'0')
                self.stream.flush()
            self.stream.seek(0)
            if os.name == 'nt':
                import msvcrt
                msvcrt.locking(self.stream.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl
                fcntl.flock(self.stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError:
            self.stream.close()
            raise RuntimeError('此任务已由另一个进程执行，请勿重复启动。')
        return self

    def __exit__(self, *args):
        if self.stream:
            self.stream.close()
