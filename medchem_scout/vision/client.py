"""DeepSeek-compatible image requests with replayable, credential-free audit files."""
from __future__ import annotations

import base64
import io
import json
import time
import uuid
import threading
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import urlsplit, urlunsplit

from PIL import Image, ImageOps
from medchem_scout.clients.llm_client import QwenLLMClient
from medchem_scout.core.checkpoints import atomic_bytes, atomic_json, digest, file_hash, read_json

PROMPT_VERSION = 'visual-evidence-v2'
_EVENT_LOCK = threading.Lock()


def parse_json(text):
    text = text.strip()
    if text.startswith('```'):
        text = text.split('\n', 1)[1].rsplit('```', 1)[0].strip()
    result = json.loads(text)
    if not isinstance(result, dict):
        raise ValueError('VLM must return a JSON object')
    return result


class VisionClient:
    def __init__(self, settings, model=None, max_side=2400, stop=None):
        self.settings = settings
        self.model = model or settings.vlm_model
        self.max_side = max_side
        self.stop = stop
        # Reuse the project's authentication, proxy and HTTP configuration.
        self.client = QwenLLMClient(settings.model_copy(update={'llm_log_enabled': False})).client

    def ask(self, root, stage, prompt, images, force=False):
        self.check_stop()
        root = Path(root)
        logs = root / 'logs'
        sent = []
        for path in images:
            with Image.open(path) as source:
                original_size = list(source.size)
                picture = ImageOps.exif_transpose(source).convert('RGB')
                picture.thumbnail((self.max_side, self.max_side))
                key = digest([file_hash(Path(path)), self.max_side, 'rgb-exif-v1'])
                target = logs / 'inputs' / (key + '.png')
                target.parent.mkdir(parents=True, exist_ok=True)
                if not target.exists():
                    buffer = io.BytesIO()
                    picture.save(buffer, format='PNG')
                    atomic_bytes(target, buffer.getvalue())
                sent.append({'path': target.relative_to(root).as_posix(), 'sha256': file_hash(target),
                             'size': list(picture.size), 'original_size': original_size,
                             'source': Path(path).relative_to(root).as_posix(), 'source_sha256': file_hash(Path(path))})
        signature = digest([PROMPT_VERSION, self.model, self.settings.dashscope_base_url,
                            prompt, sent, 'chat_completions'])
        checkpoint = logs / 'checkpoints' / (signature + '.json')
        cached = read_json(checkpoint)
        if cached and not force:
            self.event(logs, {'event': 'cache_hit', 'stage': stage, 'signature': signature,
                              'request_id': cached['request_id']})
            return cached['result']
        content = [{'type': 'text', 'text': prompt}]
        for item in sent:
            encoded = base64.b64encode((root / item['path']).read_bytes()).decode('ascii')
            content.append({'type': 'image_url', 'image_url': {'url': 'data:image/png;base64,' + encoded}})
        for attempt in range(max(0, self.settings.llm_max_retries) + 1):
            self.check_stop()
            request_id = uuid.uuid4().hex
            endpoint = urlsplit(self.settings.dashscope_base_url)
            public_endpoint = urlunsplit((endpoint.scheme, endpoint.hostname or '', endpoint.path, '', ''))
            request = {'request_id': request_id, 'stage': stage, 'attempt': attempt,
                       'model': self.model, 'prompt_version': PROMPT_VERSION, 'prompt': prompt,
                       'images': sent, 'signature': signature, 'api_mode': 'chat_completions',
                       'temperature': 0, 'timeout': self.settings.llm_timeout_seconds,
                       'endpoint': public_endpoint,
                       'timestamp': datetime.now(timezone.utc).isoformat()}
            atomic_json(logs / 'requests' / (request_id + '.json'), request)
            start = time.monotonic()
            try:
                response = self.client.chat.completions.create(
                    model=self.model, messages=[{'role': 'user', 'content': content}],
                    temperature=0, timeout=self.settings.llm_timeout_seconds, stream=False)
                raw = response.model_dump(mode='json')
                atomic_json(logs / 'responses' / (request_id + '.json'), raw)
                result = parse_json(response.choices[0].message.content or '')
                atomic_json(checkpoint, {'request_id': request_id, 'result': result})
                self.event(logs, {'event': 'success', 'stage': stage, 'request_id': request_id,
                                  'elapsed_seconds': time.monotonic()-start, 'usage': raw.get('usage')})
                return result
            except Exception as exc:
                # SDK exception strings may contain request bodies; never log image Base64 or credentials.
                error = {'event': 'error', 'stage': stage, 'request_id': request_id,
                         'error_type': type(exc).__name__, 'status_code': getattr(exc, 'status_code', None),
                         'elapsed_seconds': time.monotonic()-start}
                self.event(logs, error)
                atomic_json(logs / 'responses' / (request_id + '.error.json'), error)
                retryable = error['status_code'] in {429, 500, 502, 503, 504} or any(
                    name in type(exc).__name__.lower() for name in ('timeout', 'connection'))
                if not retryable or attempt >= self.settings.llm_max_retries:
                    raise RuntimeError(f"{stage}: {error['error_type']}; see logs, request {request_id}") from None
                delay = min(30, 2 ** attempt)
                if getattr(self, 'stop', None) is not None:
                    self.stop.wait(delay)
                    self.check_stop()
                else:
                    time.sleep(delay)

    def check_stop(self):
        if getattr(self, 'stop', None) is not None and self.stop.is_set():
            raise InterruptedError('Image extraction paused')

    @staticmethod
    def event(logs, payload):
        logs.mkdir(parents=True, exist_ok=True)
        with _EVENT_LOCK, (logs / 'llm.jsonl').open('a', encoding='utf-8') as stream:
            stream.write(json.dumps({'timestamp': datetime.now(timezone.utc).isoformat(), **payload}, ensure_ascii=False) + '\n')
