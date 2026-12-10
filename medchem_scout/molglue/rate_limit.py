"""Shared, pause-aware admission control for actual LLM attempts."""
import random
import threading
import time
from contextlib import contextmanager
from datetime import datetime, timezone
from email.utils import parsedate_to_datetime


class AdaptiveLimit:
    def __init__(self, maximum, stop):
        self.maximum = self.limit = maximum
        self.stop = stop
        self.condition = threading.Condition()
        self.active = self.hits = 0
        self.until = 0.0

    @contextmanager
    def slot(self):
        with self.condition:
            while True:
                if self.stop.is_set():
                    raise InterruptedError('Paused')
                if self.active < self.limit and time.monotonic() >= self.until:
                    self.active += 1
                    break
                self.condition.wait(timeout=0.2)
        try:
            yield
        finally:
            with self.condition:
                self.active -= 1
                self.condition.notify_all()

    def throttled(self, exc):
        headers = getattr(getattr(exc, 'response', None), 'headers', {}) or {}
        retry = headers.get('Retry-After', headers.get('retry-after', ''))
        try:
            seconds = max(0, float(retry))
        except (TypeError, ValueError):
            try:
                seconds = max(0, (parsedate_to_datetime(retry) - datetime.now(timezone.utc)).total_seconds())
            except (TypeError, ValueError, OverflowError):
                seconds = 0
        with self.condition:
            self.hits += 1
            self.limit = max(1, self.limit // 2)
            delay = max(seconds, min(60, 2 ** min(self.hits, 6)) + random.uniform(0, 1))
            self.until = max(self.until, time.monotonic() + delay)
            self.condition.notify_all()
            return {'configured': self.maximum, 'effective': self.limit, 'hits': self.hits,
                    'cooldown_until': time.time() + max(0, self.until - time.monotonic())}
