"""Durable run configuration shared by web and command-line entry points."""
from __future__ import annotations
import json
import threading
import time
import uuid
from pathlib import Path
from medchem_scout.molglue.engine import Workflow, SUPPORTED, discover
from medchem_scout.molglue.profile import load_profile, validate_profile
from medchem_scout.core.checkpoints import atomic_json, atomic_bytes, read_json, file_hash, digest
from medchem_scout.molglue.review import read_csv
from medchem_scout.molglue.compound_csv import read_compounds, SchemaMappingRequired
from medchem_scout.molglue.definitions import validate_routing
from medchem_scout.molglue.models import validate_models
from medchem_scout.molglue.compound_csv import csv_encoding
from medchem_scout.molglue.storage import directory

WORKERS = [('document_workers', 2, 8), ('parse_workers', 2, 8), ('agent_workers', 4, 16),
           ('iupac_workers', 2, 16), ('field_workers', 2, 16), ('global_llm_workers', 8, 64)]

STRUCTURE_OPTIONS = {'resolve_iupac': True, 'opsin_remote_fallback': False, 'pubchem_fallback': False,
                     'auto_llm_concurrency': True, 'merge_aliases': True}


def structure_options(data):
    result = {}
    for key, default in STRUCTURE_OPTIONS.items():
        value = data.get(key, default)
        if not isinstance(value, bool):
            raise ValueError(f'{key} must be a boolean')
        result[key] = value
    return result


def migrate_concurrency(config):
    if config.get('concurrency_version') != 2:
        config.setdefault('global_llm_workers', config.get('agent_workers', 3))
        config.setdefault('iupac_workers', 2)
        config.setdefault('field_workers', 2)
        config['concurrency_version'] = 2
    return config


def prepare_config(data, run_dir):
    run_dir = Path(run_dir)
    from medchem_scout.vision.workbench import input_data, finish_config
    data = input_data(data)
    encoding = csv_encoding(data.get('csv_encoding', 'auto'))
    if not isinstance(data, dict) or not (data.get('groups') or data.get('input_path')):
        raise ValueError('Provide a main text or batch input directory')
    groups = data.get('groups') or discover(data.get('input_path', ''))
    if not isinstance(groups, list) or not groups:
        raise ValueError('Provide a main text or batch input directory')
    clean = []
    for g in groups:
        main = Path(g['main']).expanduser().resolve()
        si = [Path(p).expanduser().resolve() for p in g.get('si', [])]
        reference = Path(data['reference_csv']).expanduser().resolve() if data.get('reference_csv') else None
        csvs = [Path(p).expanduser().resolve() for p in g.get('compound_csvs', [])]
        csvs = list(dict.fromkeys(p for p in csvs if p != reference))
        for p in csvs:
            if p.suffix.lower() != '.csv' or not p.is_file():
                raise ValueError('Supporting structure CSV does not exist or has an invalid format')
            try:
                read_compounds(p, encoding=encoding)  # Unknown column semantics deferred to the LLM node.
            except SchemaMappingRequired:
                pass
        for p in [main] + si:
            if not p.is_file() or p.suffix.lower() not in SUPPORTED:
                raise ValueError(f'Unsupported or missing input file: {p.name}')
        gid = digest([str(main), [str(p) for p in si]])[:16]
        clean.append({'id': gid, 'name': str(g.get('name') or main.stem), 'main': str(main), 'si': [str(p) for p in si], 'compound_csvs': [str(p) for p in csvs]})
    if len({g['id'] for g in clean}) != len(clean):
        raise ValueError('Duplicate article group')
    config = {'groups': clean, 'profile': validate_profile(data['profile']) if data.get('profile') else load_profile(),
              'backend': data.get('backend', 'mineru'), 'resolve_iupac': bool(data.get('resolve_iupac', True)),
              'article_accession_fallback': bool(data.get('article_accession_fallback', True)), 'concurrency_version': 2}
    config.update(structure_options(data))
    config['routing'] = validate_routing(data.get('routing'), require_fixed='routing' in data)
    config['agent_models'] = validate_models(data.get('agent_models'))
    config['csv_encoding'] = encoding
    config['cache_directory'] = str(directory(data.get('cache_directory'), run_dir.resolve().parent / '.cache'))
    if config['backend'] not in {'mineru', 'paddleocr_vl', 'local_text'}:
        raise ValueError('Unknown parser backend')
    for key, default, maximum in WORKERS:
        value = data.get(key, default)
        if isinstance(value, bool) or not isinstance(value, int) or not 1 <= value <= maximum:
            raise ValueError(f'{key} must be between 1 and {maximum} (inclusive)')
        config[key] = value
    reference = data.get('reference_csv', '').strip()
    if reference:
        source = Path(reference).expanduser().resolve()
        read_csv(source)
        target = run_dir / 'reference_snapshot.csv'
        atomic_bytes(target, source.read_bytes())
        config['reference_csv'] = str(target.resolve())
        config['reference_original'] = str(source)
    config['input_hashes'] = {p: file_hash(Path(p)) for g in clean for p in [g['main']] + g['si'] + g['compound_csvs']}
    finish_config(config, data, run_dir)
    atomic_json(run_dir / 'config.json', config)
    return config


class JobManager:
    def register_run(self, directory):
        """Register an intact local run; do not launch or rewrite its checkpoints."""
        from medchem_scout.core.checkpoints import RunLock
        with self.lock:
            path = Path(directory).expanduser()
            if not path.is_absolute():
                raise ValueError('Enter the absolute path to the full run directory, not an individual checkpoint file')
            path = path.resolve()
            run_id = path.name
            if len(run_id) != 32 or any(c not in '0123456789abcdef' for c in run_id):
                raise ValueError('The run directory name must retain its original 32-character run ID')
            if any(t.is_alive() for t, _ in self.active.values()):
                raise ValueError('Wait for the active run to finish or pause before loading')
            config = read_json(path / 'config.json')
            if not config or (not (path / 'tasks').is_dir() and config.get('execution_mode', 'text') not in {'images', 'supplement'}):
                raise ValueError('A complete run directory is required: config.json and tasks subfolder')
            validate_profile(config['profile'])
            validate_routing(config.get('routing'))
            if not isinstance(config.get('groups'), list) or not config['groups']:
                raise ValueError('Run has no article groups')
            missing = []
            for group in config['groups']:
                for source in [group['main']] + group.get('si', []) + group.get('compound_csvs', []):
                    if not Path(source).is_file(): missing.append(source)
            if config.get('reference_csv') and not Path(config['reference_csv']).is_file():
                missing.append(config['reference_csv'])
            if missing:
                raise ValueError('Original input path does not exist; restore the file location and retry: ' + '；'.join(missing))
            existing = Path(self.locations.get(run_id, self.root / run_id)).resolve()
            if existing != path and existing.exists():
                raise ValueError('This run ID is registered to another directory; it cannot be overwritten')
            with RunLock(path / 'run.lock'):
                self.locations[run_id] = str(path)
                atomic_json(self.locations_file, self.locations)
            return run_id

    def __init__(self, root):
        self.root = Path(root).resolve()
        self.root.mkdir(parents=True, exist_ok=True)
        self.lock = threading.RLock()
        self.active = {}
        self.locations_file = self.root / 'run_locations.json'
        self.locations = read_json(self.locations_file, {})

    def run_path(self, run_id):
        if not isinstance(run_id, str) or len(run_id) != 32 or any(c not in '0123456789abcdef' for c in run_id):
            raise ValueError('Invalid run ID')
        path = Path(self.locations.get(run_id, str(self.root / run_id))).resolve()
        if path.name != run_id:
            raise ValueError('Invalid run directory registration')
        if not path.is_dir():
            raise ValueError('Run does not exist')
        return path

    def launch(self, run_id, config):
        with self.lock:
            if any(t.is_alive() for t, _ in self.active.values()):
                raise ValueError('A run is active; pause it or wait for completion')
            stop = threading.Event()
            root = self.run_path(run_id)
            # Clear current-generation presentation immediately; previous complete exports remain on disk.
            atomic_json(root / 'state.json', {'run_id': run_id, 'status': 'queued', 'tasks': {}, 'events': []})
            def work():
                try:
                    mode = config.get('execution_mode', 'text')
                    if mode in {'text', 'text_images'} and not (mode == 'text_images' and config.get('vision_only_resume') and (root/'text_export_manifest.json').exists()):
                        state = Workflow(root, config, stop=stop).run()
                        if mode == 'text_images':
                            atomic_json(root / 'text_export_manifest.json', state.get('exports', {}))
                        if stop.is_set() or state.get('status') in {'needs_attention', 'failed'}:
                            return
                    if mode != 'text':
                        from medchem_scout.vision.workbench import run
                        run(root, config, stop)
                except Exception as exc:
                    state = read_json(root / 'state.json', {})
                    state.update(status='failed', error=type(exc).__name__ + ': Run interrupted; check configuration and resume')
                    atomic_json(root / 'state.json', state)
            thread = threading.Thread(target=work, daemon=True)
            self.active[run_id] = (thread, stop)
            thread.start()

    def create(self, data):
        with self.lock:
            if any(t.is_alive() for t, _ in self.active.values()):
                raise ValueError('A run is already active')
            run_id = uuid.uuid4().hex
            destination = data.get('storage_directory', '')
            if not isinstance(destination, str):
                raise ValueError('Run storage directory must be a path string')
            base = Path(destination.strip()).expanduser() if destination.strip() else self.root
            if not base.is_absolute():
                raise ValueError('Use an absolute path for run storage')
            base = base.resolve()
            if base.exists() and not base.is_dir():
                raise ValueError('Run storage location is not a directory')
            root = base / run_id
            config = prepare_config(data, root)
            config['storage_directory'] = str(base)
            atomic_json(root / 'config.json', config)
            self.locations[run_id] = str(root)
            atomic_json(self.locations_file, self.locations)
            self.launch(run_id, config)
            return run_id

    def resume(self, run_id, changes=None):
        with self.lock:
            if any(t.is_alive() for t, _ in self.active.values()):
                raise ValueError('Run is still active or pausing; please wait')
            root = self.run_path(run_id)
            config = read_json(root / 'config.json')
            if not config:
                raise ValueError('Run configuration is missing')
            migrate_concurrency(config)
            changes = changes or {}
            config['vision_only_resume'] = changes.get('vision_only_resume') is True
            from medchem_scout.vision.workbench import options
            # A task retains its mode/source; create a new task to change those identities.
            config.update(options({k:v for k,v in changes.items() if k.startswith('vision_') and k not in {'vision_source','vision_csv'}}, config))
            config.update(structure_options({**config, **{k: changes[k] for k in STRUCTURE_OPTIONS if k in changes}}))
            if changes.get('profile'):
                config['profile'] = validate_profile(changes['profile'])
            config['profile'] = validate_profile(config['profile'])
            config['routing'] = validate_routing(changes.get('routing', config.get('routing')), require_fixed='routing' in changes)
            config['agent_models'] = validate_models(changes.get('agent_models', config.get('agent_models')))
            config['csv_encoding'] = csv_encoding(changes.get('csv_encoding', config.get('csv_encoding', 'auto')))
            config['cache_directory'] = str(directory(changes.get('cache_directory') or config.get('cache_directory'), root.parent / '.cache'))
            route_decisions = changes.get('routing_decisions', {})
            if not isinstance(route_decisions, dict) or any(k not in {g['id'] for g in config['groups']} or v not in {'degrader', 'non_degrader'} for k, v in route_decisions.items()):
                raise ValueError('Invalid manual molecular glue routing decision')
            config.setdefault('routing_decisions', {}).update(route_decisions)
            for g in config['groups']:
                if g['id'] in route_decisions:
                    config.setdefault('input_hashes', {})[g['main']] = file_hash(Path(g['main']))
            decisions = changes.get('screening_decisions', {})
            if decisions:
                if not isinstance(decisions, dict) or any(k not in {g['id'] for g in config['groups']} or v not in {'original_research', 'review', 'non_research'} for k, v in decisions.items()):
                    raise ValueError('Invalid manual screening decision')
                config.setdefault('screening_decisions', {}).update(decisions)
                for g in config['groups']:
                    if g['id'] in decisions:
                        config.setdefault('input_hashes', {})[g['main']] = file_hash(Path(g['main']))
            for key, default, maximum in WORKERS:
                if key in changes:
                    n = changes[key]
                    if isinstance(n, bool) or not isinstance(n, int) or not 1 <= n <= maximum:
                        raise ValueError('Invalid concurrency')
                    config[key] = n
            if 'article_accession_fallback' in changes:
                config['article_accession_fallback'] = bool(changes['article_accession_fallback'])
            atomic_json(root / 'config.json', config)
            self.launch(run_id, config)

    def pause(self, run_id):
        with self.lock:
            entry = self.active.get(run_id)
            if entry and entry[0].is_alive():
                entry[1].set()

    def status(self, run_id):
        root = self.run_path(run_id)
        state = read_json(root / 'state.json', {'status': 'interrupted'})
        with self.lock:
            entry = self.active.get(run_id)
            alive = bool(entry and entry[0].is_alive())
            if state.get('status') in {'running', 'queued'} and not alive:
                state['status'] = 'interrupted'
            if alive and entry[1].is_set():
                state['status'] = 'pausing'
        state['run_id'] = run_id
        state['storage_path'] = str(root)
        config = read_json(root / 'config.json', {})
        names = {g['id']: g['name'] for g in config.get('groups', [])}
        for key, task in state.get('tasks', {}).items():
            task['name'] = names.get(key, key)
        return state

    def list_runs(self):
        result = []
        paths = set(self.root.iterdir()) | {Path(p) for p in self.locations.values()}
        for path in sorted((p for p in paths if p.is_dir()), key=lambda p: p.stat().st_mtime, reverse=True):
            if path.is_dir() and len(path.name) == 32 and (path / 'config.json').is_file():
                state = self.status(path.name)
                result.append({k: state.get(k) for k in ['run_id', 'status', 'record_count', 'review_count']})
        return result[:100]
