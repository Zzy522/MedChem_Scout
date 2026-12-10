"""Loopback-only web UI. No credentials are returned to the browser."""
from __future__ import annotations
import argparse
import json
import secrets
import uuid
import re
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import urlparse, parse_qs, unquote
from medchem_scout.molglue.jobs import JobManager, migrate_concurrency
from medchem_scout.molglue.profile import COLUMNS, load_profile, validate_profile
from medchem_scout.core.checkpoints import atomic_bytes, atomic_json, read_json
from medchem_scout.molglue.definitions import default_bundle, validate_bundle, export_definitions, import_definitions
from medchem_scout.config.settings import Settings
from medchem_scout.molglue.discovery import inspect_names, inspect_path
from medchem_scout.molglue.storage import directory, upload_bytes
import hashlib


def folder_target(root, batch, relative):
    if not re.fullmatch(r'[0-9a-f]{32}', batch):
        raise ValueError('Invalid upload batch')
    parts = relative.split('/')
    if len(parts) < 2 or any(not p or p in {'.', '..'} or p.endswith((' ', '.')) or
        re.search(r'[\\:\x00-\x1f<>"|?*]', p) or
        re.fullmatch(r'(CON|PRN|AUX|NUL|COM[1-9]|LPT[1-9])(?:\..*)?', p, re.I) for p in parts):
        raise ValueError('Invalid relative directory path')
    base = (Path(root) / 'uploads' / batch).resolve()
    target = base.joinpath(*parts).resolve()
    if not target.is_relative_to(base) or target.suffix.lower() not in {'.pdf', '.docx', '.txt', '.md', '.csv', '.zip', '.xlsx', '.xls', '.doc', '.tif', '.tiff'}:
        raise ValueError('Unsupported directory file')
    return target, base / parts[0]


def make_server(root, port=8765):
    manager = JobManager(root)
    from medchem_scout.general.service import GeneralManager
    general = GeneralManager(root)
    token = secrets.token_urlsafe(32)
    page = Path(__file__).with_name('index.html').read_text(encoding='utf-8')
    general_page = Path(__file__).with_name('workbench.html').read_text(encoding='utf-8')
    defaults_path = manager.root / 'field_definitions.json'

    class Handler(BaseHTTPRequestHandler):
        def log_message(self, *args):
            pass

        def send(self, value, code=200, content_type='application/json; charset=utf-8', filename=None):
            data = value if isinstance(value, bytes) else json.dumps(value, ensure_ascii=False).encode('utf-8')
            self.send_response(code)
            self.send_header('Content-Type', content_type)
            self.send_header('Content-Length', str(len(data)))
            self.send_header('Cache-Control', 'no-store')
            self.send_header('X-Content-Type-Options', 'nosniff')
            self.send_header('Content-Security-Policy', "default-src 'self'; script-src 'self' 'unsafe-inline'; style-src 'self' 'unsafe-inline'; connect-src 'self'; frame-ancestors 'none'")
            if filename:
                self.send_header('Content-Disposition', f'attachment; filename="{filename}"')
            self.end_headers()
            self.wfile.write(data)

        def safe_host(self):
            allowed = {f'127.0.0.1:{self.server.server_port}', f'localhost:{self.server.server_port}'}
            if self.headers.get('Host') not in allowed:
                self.send({'error': 'Host rejected'}, 403)
                return False
            origin = self.headers.get('Origin')
            if origin and origin not in {'http://' + h for h in allowed}:
                self.send({'error': 'Origin rejected'}, 403)
                return False
            return True

        def do_GET(self):
            if not self.safe_host():
                return
            url = urlparse(self.path)
            q = parse_qs(url.query)
            try:
                if url.path == '/':
                    return self.send(general_page.encode(), content_type='text/html; charset=utf-8')
                if url.path == '/legacy':
                    return self.send(page.encode(), content_type='text/html; charset=utf-8')
                if url.path == '/workbench.js':
                    return self.send(Path(__file__).with_name('workbench.js').read_bytes(), content_type='text/javascript; charset=utf-8')
                if url.path.startswith('/api/v2/'):
                    action=url.path.rsplit('/',1)[1]
                    if action=='config':return self.send({**general.config(),'token':token})
                    if action=='download':
                        run=general.path(q.get('id',[''])[0]);manifest=read_json(run/'export_manifest.json',{})
                        name=q.get('name',[''])[0]
                        if name not in manifest.get('files',{}):raise ValueError('Export file does not exist')
                        target=(run/manifest['files'][name]).resolve()
                        if not target.is_relative_to(run):raise ValueError('Invalid path')
                        return self.send(target.read_bytes(),content_type='application/octet-stream',filename=name)
                    return self.send(general.get(action,q))
                if url.path == '/vision.js':
                    return self.send(Path(__file__).with_name('vision.js').read_bytes(), content_type='text/javascript; charset=utf-8')
                if url.path == '/api/vision/sources':
                    from medchem_scout.vision.api import sources
                    return self.send(sources(q.get('source', [''])[0]))
                if url.path == '/api/vision/data':
                    from medchem_scout.vision.api import data
                    return self.send(data(manager.run_path(q.get('id', [''])[0])))
                if url.path.startswith('/vision-artifact/'):
                    import mimetypes
                    parts = unquote(url.path).split('/', 3)
                    if len(parts) != 4:
                        raise ValueError('Invalid image artifact path')
                    root_path = manager.run_path(parts[2]) / 'vision'
                    target = (root_path / parts[3]).resolve()
                    if not target.is_relative_to(root_path.resolve()) or not target.is_file() or target.suffix.lower() not in {'.png','.jpg','.jpeg','.html','.json','.jsonl','.csv'}:
                        raise ValueError('Invalid image artifact path')
                    mime = mimetypes.guess_type(target.name)[0] or 'text/plain'
                    return self.send(target.read_bytes(), content_type=mime + ('; charset=utf-8' if mime.startswith('text/') or target.suffix in {'.json','.jsonl'} else ''))
                if url.path == '/api/config':
                    from medchem_scout.molglue.models import NODES, DEFAULTS, glm_model
                    s = Settings()
                    bundle = validate_bundle(read_json(defaults_path)) if defaults_path.exists() else default_bundle()
                    return self.send({'token': token, 'profile': bundle['profile'], 'routing': bundle['routing'], 'columns': COLUMNS,
                                      'definitions_path': str(defaults_path),
                                      'agent_nodes': NODES, 'agent_models': DEFAULTS,
                                      'model_options': {'default': {'model': s.llm_model_strong, 'ready': bool(s.dashscope_api_key)},
                                                        'glm': {'model': glm_model(s), 'ready': bool(s.glm_api_key and s.glm_base_url)}},
                                      'storage_directory': str(manager.root),
                                      'bypass_system_proxy': s.bypass_system_proxy,
                                      'reference_csv': '',
                                      'readiness': {'llm': bool(s.dashscope_api_key), 'mineru': bool(s.mineru_api_key), 'paddleocr': bool(s.paddle_token)}})
                if url.path == '/api/runs':
                    return self.send(manager.list_runs())
                run_id = q.get('id', [''])[0]
                if url.path == '/api/status':
                    return self.send(manager.status(run_id))
                if url.path == '/api/run-config':
                    config = read_json(manager.run_path(run_id) / 'config.json', {})
                    migrate_concurrency(config)
                    if config.get('profile'):
                        config['profile'] = validate_profile(config['profile'])
                    return self.send(config)
                if url.path in {'/api/download', '/api/review'}:
                    state = manager.status(run_id)
                    manifest = state.get('exports')
                    if not manifest:
                        raise ValueError('No export yet; download after pause or completion')
                    root_path = manager.run_path(run_id)
                    if url.path == '/api/review':
                        if 'extraction_evidence.json' not in manifest['files']:
                            return self.send({'total': 0, 'records': []})
                        data = read_json(root_path / manifest['files']['extraction_evidence.json'], {})
                        flagged = [r for r in data.get('records', []) if r.get('review_flags')]
                        return self.send({'total': len(flagged), 'records': flagged[:100]})
                    name = q.get('name', [''])[0]
                    if name not in manifest['files']:
                        raise ValueError('Invalid export file')
                    target = (root_path / manifest['files'][name]).resolve()
                    if not target.is_relative_to(root_path):
                        raise ValueError('Invalid path')
                    return self.send(target.read_bytes(), content_type='application/octet-stream', filename=name)
                self.send({'error': 'Not found'}, 404)
            except (ValueError, OSError, KeyError) as exc:
                self.send({'error': str(exc)[:500]}, 400)

        def do_POST(self):
            if not self.safe_host():
                return
            if not secrets.compare_digest(self.headers.get('X-Session-Token', ''), token):
                return self.send({'error': 'Session expired; refresh the page'}, 403)
            url = urlparse(self.path)
            try:
                length = int(self.headers.get('Content-Length', '0'))
                maximum = 150 * 1024 * 1024 if url.path in {'/api/upload', '/api/upload-folder'} else 2 * 1024 * 1024
                if not 0 < length <= maximum:
                    raise ValueError('Request is empty or too large (150 MB limit per file)')
                data = self.rfile.read(length)
                if len(data) != length:
                    raise ValueError('Incomplete upload')
                if url.path == '/api/upload-folder':
                    q = parse_qs(url.query)
                    output = directory(q.get('storage_directory', [''])[0], manager.root)
                    cache = directory(q.get('cache_directory', [''])[0], output / '.cache')
                    target, input_root = folder_target(cache, q.get('batch', [''])[0], q.get('relative', [''])[0])
                    upload_bytes(cache, target, data)
                    return self.send({'path': str(target), 'input_root': str(input_root)})
                if url.path == '/api/upload':
                    q = parse_qs(url.query)
                    name = q.get('name', [''])[0]
                    if not name or Path(name).name != name or '\\' in name or Path(name).suffix.lower() not in {'.pdf', '.docx', '.txt', '.md', '.csv', '.zip', '.xlsx', '.xls'}:
                        raise ValueError('Unsupported filename or file type')
                    output = directory(q.get('storage_directory', [''])[0], manager.root)
                    cache = directory(q.get('cache_directory', [''])[0], output / '.cache')
                    target = cache / 'uploads' / hashlib.sha256(data).hexdigest() / name
                    upload_bytes(cache, target, data)
                    return self.send({'path': str(target)})
                body = json.loads(data)
                if url.path.startswith('/api/v2/'):
                    return self.send(general.post(url.path.rsplit('/',1)[1],body))
                if url.path == '/api/vision/csv-preview':
                    from medchem_scout.vision.api import csv_preview
                    return self.send(csv_preview(body))
                if url.path == '/api/vision/override':
                    from medchem_scout.vision.api import save_override
                    return self.send(save_override(manager, body))
                if url.path == '/api/save-definitions':
                    bundle = validate_bundle(body)
                    atomic_json(defaults_path, bundle)
                    return self.send({'ok': True, 'path': str(defaults_path)})
                if url.path == '/api/export-definitions':
                    return self.send({'text': export_definitions(body['bundle'], body['format'])})
                if url.path == '/api/import-definitions':
                    return self.send(import_definitions(body['text'], body['format'], body['current'], body.get('branch', 'degrader')))
                if url.path == '/api/register-run':
                    return self.send({'run_id': manager.register_run(body['directory'])})
                if url.path == '/api/check-filenames':
                    if 'names' in body:
                        names = body['names']
                        if not isinstance(names, list) or len(names) > 10000 or any(not isinstance(n, str) for n in names):
                            raise ValueError('Invalid file list or more than 10,000 files')
                        valid, errors = [], []
                        for name in names:
                            try:
                                folder_target(manager.root, '0' * 32, name)
                                valid.append(name)
                            except ValueError as exc:
                                errors.append(f'{name}: {exc}')
                        roots = {n.split('/')[0] for n in valid}
                        if len(roots) > 1:
                            errors.append('Select one top-level folder')
                        report = inspect_names([n.split('/', 1)[1] for n in valid])
                        report['errors'] = errors + report['errors']
                        report['ok'] = not report['errors']
                        return self.send(report)
                    return self.send(inspect_path(body.get('input_path', '')) if body.get('input_path') else
                                     {'ok': False, 'errors': ['Select a folder or enter an input path'], 'groups': [], 'warnings': []})
                if url.path == '/api/start':
                    return self.send({'run_id': manager.create(body)})
                if url.path == '/api/pause':
                    manager.pause(body['run_id'])
                    return self.send({'ok': True})
                if url.path == '/api/resume':
                    manager.resume(body['run_id'], body)
                    return self.send({'ok': True})
                if url.path == '/api/validate-profile':
                    return self.send({'profile': validate_profile(body['profile'])})
                self.send({'error': 'Not found'}, 404)
            except (ValueError, OSError, KeyError, TypeError) as exc:
                self.send({'error': str(exc)[:500]}, 400)
            except Exception as exc:
                self.send({'error': 'Service call failed: '+type(exc).__name__+'. Check local configuration and request logs.'}, 502)

    server = ThreadingHTTPServer(('127.0.0.1', port), Handler)
    server.manager = manager
    server.general_manager = general
    return server


def main():
    parser = argparse.ArgumentParser(description='MolGlueDB local extraction workbench')
    parser.add_argument('--port', type=int, default=8765)
    parser.add_argument('--workspace', default=str(Path(__file__).resolve().parents[2] / 'runs' / 'molglue'))
    args = parser.parse_args()
    server = make_server(args.workspace, args.port)
    print(f'MolGlueDB: http://127.0.0.1:{server.server_port}', flush=True)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        for run_id in list(server.manager.active):
            server.manager.pause(run_id)
    finally:
        server.server_close()


if __name__ == '__main__':
    main()
