"""Cross-process request slots; OS locks are released when a worker exits."""
from contextlib import contextmanager
from functools import wraps
from pathlib import Path
import os,time

def stopped():
    path=os.environ.get('SCOUT_STOP_FILE')
    return bool(path and Path(path).exists())

@contextmanager
def request_slot():
    directory=os.environ.get('SCOUT_SLOT_DIR')
    if not directory:
        yield;return
    root=Path(directory);root.mkdir(parents=True,exist_ok=True)
    limit=max(1,min(64,int(os.environ.get('SCOUT_LLM_WORKERS','3'))))
    held=None
    while held is None:
        if stopped():raise InterruptedError('Scout task paused')
        for i in range(limit):
            f=(root/f'{i}.lock').open('a+b')
            if not f.tell():f.write(b'0');f.flush()
            f.seek(0)
            try:
                if os.name=='nt':
                    import msvcrt
                    msvcrt.locking(f.fileno(),msvcrt.LK_NBLCK,1)
                else:
                    import fcntl
                    fcntl.flock(f.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
                held=f;break
            except OSError:f.close()
        if held is None:time.sleep(.1)
    try:
        if stopped():raise InterruptedError('Scout task paused')
        yield
    finally:
        held.seek(0)
        if os.name=='nt':
            import msvcrt
            msvcrt.locking(held.fileno(),msvcrt.LK_UNLCK,1)
        else:
            import fcntl
            fcntl.flock(held.fileno(),fcntl.LOCK_UN)
        held.close()

def budgeted(fn):
    @wraps(fn)
    def wrapped(*args,**kwargs):
        with request_slot():return fn(*args,**kwargs)
    return wrapped
