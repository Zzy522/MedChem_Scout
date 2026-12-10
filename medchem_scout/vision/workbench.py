"""Visual jobs share the existing workbench lifecycle and immutable source CSV."""
import json
import shutil
import time
import uuid
import zipfile
import threading
from pathlib import Path

from medchem_scout.core.checkpoints import atomic_bytes, atomic_json, read_json, RunLock
from medchem_scout.vision.assets import prepare
from medchem_scout.vision.pipeline import extract, export_all, IMAGE_COLUMNS
from medchem_scout.vision.supplement import supplement, seed_compounds

MODES = {'text', 'images', 'text_images', 'supplement'}


def source_config(value):
    path = Path(value).expanduser().resolve()
    if path.is_dir():
        path = path / ('manifest.json' if (path/'manifest.json').exists() else 'config.json')
    data = read_json(path, {})
    if 'articles' in data and 'run_config' in data:
        return Path(data['run_config']).resolve(), path.parent
    if 'groups' not in data:
        raise ValueError('Image source must be an existing run directory / config.json or image test directory / manifest.json')
    return path, None


def options(data, previous=None):
    merged = {**(previous or {}), **data}
    mode = merged.get('execution_mode', 'text')
    if mode not in MODES:
        raise ValueError('Invalid extraction mode')
    result = {'execution_mode': mode}
    for key, default in [('vision_source', ''), ('vision_model', ''), ('vision_single_article', ''), ('vision_instruction', '')]:
        value = merged.get(key, default)
        if not isinstance(value, str):
            raise ValueError(key + ' must be text')
        result[key] = value.strip()
    workers = merged.get('vision_workers', 1)
    if isinstance(workers, bool) or not isinstance(workers, int) or not 1 <= workers <= 8:
        raise ValueError('Image concurrency must be between 1 and 8')
    result['vision_workers'] = workers
    for key in ('vision_articles', 'vision_figures'):
        value = merged.get(key, [])
        if not isinstance(value, list) or any(not isinstance(v, str) for v in value):
            raise ValueError(key + ' must be a list')
        result[key] = value
    for key in ('vision_force', 'vision_retry_failed'):
        value = merged.get(key, False)
        if not isinstance(value, bool):
            raise ValueError(key + ' must be a boolean')
        result[key] = value
    mapping = merged.get('vision_csv_mapping', {})
    if not isinstance(mapping, dict) or any(k not in {'article', 'document', 'compound', 'record'} or not isinstance(v, str) for k,v in mapping.items()):
        raise ValueError('Invalid CSV mapping')
    result['vision_csv_mapping'] = mapping
    return result


def input_data(data):
    validated = options(data)
    if validated['execution_mode'] in {'images', 'supplement'}:
        if not validated['vision_source']:
            raise ValueError('Select an existing parse run or enter an image test directory')
        path, prepared = source_config(validated['vision_source'])
        source = read_json(path)
        selected = set(validated['vision_articles'])
        available = {a['id'] for a in read_json(prepared/'manifest.json', {}).get('articles', [])} if prepared else None
        groups = [g for g in source['groups'] if (available is None or g['id'] in available) and
                  (not selected or g['name'] in selected or g['id'] in selected)]
        if selected - {v for g in groups for v in (g['name'],g['id'])}:
            raise ValueError('Selected article is absent from the image source')
        return {**data, **validated, 'groups': groups, 'backend': source.get('backend', 'mineru'),
                'cache_directory': data.get('cache_directory') or source.get('cache_directory', '')}
    if validated['execution_mode'] == 'text_images' and data.get('backend', 'mineru') != 'mineru':
        raise ValueError('Text-and-image mode currently requires the MinerU parser')
    return {**data, **validated}


def finish_config(config, data, root):
    config.update(options(data))
    if config['execution_mode'] in {'text', 'text_images'}:
        config['vision_source'] = ''
    if config['execution_mode'] == 'supplement':
        from medchem_scout.vision.supplement import read_table, mapping
        source = Path(data.get('vision_csv', '')).expanduser()
        if not source.is_file():
            raise ValueError('Select the CSV to supplement')
        columns, _ = read_table(source)
        mapping(columns, config['vision_csv_mapping'])
        target = root/'source_csv.csv'
        atomic_bytes(target, source.read_bytes())
        config.update(vision_csv=str(target), vision_csv_original=str(source.resolve()))


def publish(root, config):
    """Publish CSV and images together; source text exports remain intact."""
    root = Path(root)
    output = root/'vision'
    manifest = read_json(output/'manifest.json')
    export_all(output, manifest)
    if config.get('execution_mode') == 'supplement':
        supplement(config['vision_csv'], output, manifest, config.get('vision_csv_mapping'), config.get('vision_single_article', ''))
    state = read_json(root/'state.json', {})
    exports = state.get('exports') or {'generation': '', 'files': {}}
    if config.get('execution_mode') == 'text_images':
        # Start from the text-only generation on every republish, avoiding duplicate additions.
        source_manifest = read_json(root/'text_export_manifest.json', {})
        exports['files'] = {**source_manifest.get('files', {}), **exports['files']}
        name = 'molgluedb_annotated.csv'
        if name in source_manifest.get('files', {}):
            supplement(root/source_manifest['files'][name], output, manifest)
    generation = uuid.uuid4().hex[:12]
    exports['generation'] = generation
    exports['files']['image_results.csv'] = 'vision/results.csv'
    if (output/'supplemented.csv').exists():
        exports['files']['supplemented.csv'] = 'vision/supplemented.csv'
        exports['files']['supplement_report.json'] = 'vision/supplement_report.json'
    # Bundle includes all active pictures and metadata but not credentials or huge request image snapshots.
    bundle = root/'exports'/generation/'image_results.zip'
    bundle.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(bundle, 'w', zipfile.ZIP_DEFLATED) as archive:
        for file in output.rglob('*'):
            rel = file.relative_to(output)
            if file.is_file() and 'logs' not in rel.parts and file.suffix in {'.csv','.json','.html','.png','.jpg','.jpeg'}:
                archive.write(file, rel.as_posix())
    exports['files']['image_results.zip'] = bundle.relative_to(root).as_posix()
    if config.get('execution_mode') in {'images', 'supplement'}:
        from medchem_scout.vision.supplement import read_table
        _, rows = read_table(output/('supplemented.csv' if config['execution_mode'] == 'supplement' else 'results.csv'))
        state.update(record_count=len(rows), review_count=sum(bool(r.get('ImageReviewNotes')) for r in rows))
    state.update(exports=exports, vision_available=True)
    atomic_json(root/'export_manifest.json', exports)
    atomic_json(root/'state.json', state)
    return state


def run(root, config, stop, client=None):
    root = Path(root)
    output = root/'vision'
    with RunLock(root/'run.lock'):
        state = read_json(root/'state.json', {})
        state.update(status='running', tasks=state.get('tasks', {}), execution_mode=config['execution_mode'])
        atomic_json(root/'state.json', state)
        source_path, previous = source_config(config['vision_source']) if config.get('vision_source') and config['execution_mode'] != 'text_images' else (root/'config.json', None)
        if previous and not (output/'manifest.json').exists():
            if output.is_relative_to(previous):
                raise ValueError('Output directory must not be inside the image source directory')
            previous_manifest = read_json(previous/'manifest.json')
            allowed_ids = {g['id'] for g in config['groups']}
            previous_manifest['articles'] = [a for a in previous_manifest['articles'] if a['id'] in allowed_ids]
            for article in previous_manifest['articles']:
                from medchem_scout.vision.assets import safe_name
                if safe_name(article['folder']) != article['folder']:
                    raise ValueError('Invalid article directory name in the image source')
                source_folder = previous/article['folder']
                if source_folder.is_dir():
                    shutil.copytree(source_folder, output/article['folder'], ignore=shutil.ignore_patterns('*.lock'))
            atomic_json(output/'manifest.json', previous_manifest)
        selected = config.get('vision_articles') or None
        if config['execution_mode'] == 'text_images':
            text_manifest = read_json(root/'text_export_manifest.json', {})
            evidence_path = text_manifest.get('files', {}).get('extraction_evidence.json')
            text_records = read_json(root/evidence_path, {}).get('records', []) if evidence_path else []
            eligible = {r['document_id'] for r in text_records}
            requested = set(selected or []) if config.get('vision_only_resume') else set()
            selected = [g['id'] for g in config['groups'] if g['id'] in eligible and
                        (not requested or g['id'] in requested or g['name'] in requested)]
            if not selected:
                state['status'] = 'needs_attention'
                atomic_json(root/'state.json', state)
                return state
        manifest = prepare(source_path, output, selected, config.get('cache_directory'))
        allowed = {g['id'] for g in config['groups']}
        manifest['articles'] = [a for a in manifest['articles'] if a['id'] in allowed and
                                (config['execution_mode'] != 'text_images' or a['id'] in eligible)]
        atomic_json(output/'manifest.json', manifest)
        if config['execution_mode'] == 'supplement':
            seed_compounds(config['vision_csv'], output, manifest, config.get('vision_csv_mapping'), config.get('vision_single_article', ''))
        if client is None:
            from medchem_scout.config.settings import Settings
            from medchem_scout.vision.client import VisionClient
            settings = Settings()
            client = VisionClient(settings, config.get('vision_model') or None, stop=stop)
        progress_lock = threading.RLock()
        def update_progress(article, figure, status):
            task = state['tasks'].setdefault(article['id'], {'name': article['name'], 'steps': {}})
            task.update(status='running', stage='vision')
            task.setdefault('steps', {})['vision'] = {'message': figure['figure_id'] + ' · ' + status}
            state.setdefault('events', []).append({'time': time.time(), 'stage': 'vision', 'message': article['name']+' / '+figure['figure_id']+' / '+status})
            state['events'] = state['events'][-200:]
            atomic_json(root/'state.json', state)
        def progress(article, figure, status):
            with progress_lock:
                update_progress(article, figure, status)
        errors = extract(output, client, articles=selected, figures=config.get('vision_figures') or None, stop=stop, progress=progress,
                         force=config.get('vision_force', False), retry_failed=config.get('vision_retry_failed', False),
                         workers=config.get('vision_workers', 1), instruction=config.get('vision_instruction', ''))
        for article in manifest['articles']:
            info = read_json(output/article['folder']/'extraction_status.json', {})
            failed = any(s['status'] in {'error','stale_source'} for s in info.get('states', [])) or article['status'] != 'prepared'
            task = state['tasks'].setdefault(article['id'], {'name': article['name'], 'steps': {}})
            task['status'] = 'paused' if stop.is_set() else ('failed' if failed else 'completed')
            task.setdefault('steps', {})['vision'] = {'message': info.get('progress', 'Matching cache is missing')}
        has_failures = errors or any(t.get('status') == 'failed' for t in state['tasks'].values())
        state.update(status='paused' if stop.is_set() else ('completed_with_errors' if has_failures else 'completed'),
                     vision_errors=errors, vision_available=True)
        atomic_json(root/'state.json', state)
        return publish(root, config)
