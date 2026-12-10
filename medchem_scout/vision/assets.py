"""Read archived MinerU assets without reparsing PDFs or changing old caches."""
from __future__ import annotations

import hashlib
import re
import zipfile
import json
from pathlib import Path, PurePosixPath

from medchem_scout.core.checkpoints import atomic_bytes, atomic_json, digest, file_hash, read_json


def safe_name(value):
    name = re.sub(r'[<>:"/\\|?*\x00-\x1f]', '_', str(value)).strip(' .')[:100]
    if not name or name.upper().split('.')[0] in {'CON', 'PRN', 'AUX', 'NUL', *('COM'+str(i) for i in range(1,10)), *('LPT'+str(i) for i in range(1,10))}:
        name = 'article_' + digest(value)[:8]
    return name


def flatten(value):
    if isinstance(value, str):
        return re.sub('<[^>]+>', '', value)
    if isinstance(value, list):
        return ' '.join(filter(None, (flatten(v) for v in value)))
    if isinstance(value, dict):
        return ' '.join(flatten(v) for k, v in value.items() if k not in {'bbox', 'type', 'path', 'img_path', 'image_source', 'level', 'page_idx'})
    return ''


FIG_RE = re.compile(r'\b(?:fig(?:ure)?s?\.?)[\s\u00a0]*([sS]?\d+)', re.I)


def figure_numbers(text):
    return {m.group(1).lower() for m in FIG_RE.finditer(text)}


def read_layout(archive):
    """Prefer v1's explicit image paths; support nested v2 page blocks too."""
    names = archive.namelist()
    name = next((n for n in names if n.endswith('content_list.json')), None)
    if name is None:
        name = next((n for n in names if n.endswith('content_list_v2.json')), None)
    if name is None:
        raise ValueError('MinerU ZIP is missing content_list JSON')
    data = json.loads(archive.read(name))
    if isinstance(data, dict):
        data = data.get('content_list', data.get('pages', []))
    blocks = []
    for index, item in enumerate(data):
        if isinstance(item, list):
            entries = [(index, entry) for entry in item]
        elif isinstance(item, dict):
            entries = [(int(item.get('page_idx', 0)), item)]
        else:
            continue
        for page, entry in entries:
            if not isinstance(entry, dict):
                continue
            content = entry.get('content', {})
            content = content if isinstance(content, dict) else {}
            source = content.get('image_source', {})
            path = entry.get('img_path') or (source.get('path') if isinstance(source, dict) else '')
            captions = {k: v for k, v in {**entry, **content}.items() if any(t in k for t in ('caption', 'footnote', 'title'))}
            blocks.append({'block_id': f'p{page+1}-b{len(blocks)+1}', 'page': page + 1,
                           'type': entry.get('type', ''), 'text': flatten(entry),
                           'captions': flatten(captions), 'bbox': entry.get('bbox'), 'image_path': path or ''})
    return name, blocks


def inventory(zip_path, root):
    root = Path(root)
    figures = []
    with zipfile.ZipFile(zip_path) as archive:
        layout_name, blocks = read_layout(archive)
        for block in blocks:
            if not block['image_path']:
                continue
            relative = PurePosixPath(block['image_path'].replace('\\', '/'))
            if relative.is_absolute() or '..' in relative.parts:
                raise ValueError('Unsafe MinerU image path')
            candidates = [str(relative), str(PurePosixPath(layout_name).parent / relative)]
            member = next((n for n in candidates if n in archive.namelist()), None)
            if member is None:
                raise ValueError('Image missing from ZIP: ' + str(relative))
            raw = archive.read(member)
            sha = hashlib.sha256(raw).hexdigest()
            local = root / 'sources' / (sha + relative.suffix.lower())
            atomic_bytes(local, raw)
            same_page = [b for b in blocks if b['page'] == block['page'] and
                         (b['captions'] or FIG_RE.match(b['text'].strip()) or
                          any(t in b['type'] for t in ('caption', 'title', 'table', 'image')))]
            adjacent = [b for b in blocks if abs(b['page']-block['page']) == 1 and
                        (b['captions'] or 'caption' in b['type'] or FIG_RE.match(b['text'].strip()))]
            own_numbers = figure_numbers(block['captions'])
            # Same-page candidates may belong to other figures; preserve their IDs, never assign them silently.
            search_numbers = own_numbers or set().union(*(figure_numbers(b['text']) for b in same_page))
            references = [b for b in blocks if b['type'] in {'text', 'paragraph'} and
                          figure_numbers(b['text']) & search_numbers]
            figures.append({'figure_id': block['block_id'], 'page': block['page'], 'source_bbox': block['bbox'],
                            'source': local.relative_to(root).as_posix(), 'sha256': sha,
                            'original_member': member, 'caption': block['captions'],
                            'same_page_candidates': same_page, 'adjacent_page_candidates': adjacent,
                            'references': references})
    atomic_json(root / 'figures.json', figures)
    atomic_json(root / 'text_blocks.json', blocks)
    return figures


def archive_pdf_hash(path):
    with zipfile.ZipFile(path) as archive:
        name = next((n for n in archive.namelist() if n.endswith('_origin.pdf')), None)
        if name is None:
            return None
        with archive.open(name) as stream:
            checksum = hashlib.sha256()
            for block in iter(lambda: stream.read(1024 * 1024), b''):
                checksum.update(block)
            return checksum.hexdigest()


def compounds_from_records(path):
    result = []
    for record in read_json(Path(path), []) or []:
        fields = record.get('fields', {})
        label = str(record.get('label') or fields.get('Name') or '').strip()
        if label:
            result.append({'id': record.get('record_id') or digest(label)[:16],
                           'name': fields.get('Name') or label,
                           'aliases': list(dict.fromkeys([label, fields.get('Name') or label]))})
    return result


def prepare(run_config, output, articles=None, cache_dir=None):
    """Match by cache signature, verified text checkpoint, or embedded PDF hash."""
    config_path = Path(run_config).resolve()
    config = read_json(config_path)
    if not isinstance(config, dict):
        raise ValueError('Could not read historical config.json')
    output = Path(output).resolve()
    manifest_path = output / 'manifest.json'
    old = read_json(manifest_path, {'articles': []})
    wanted = set(articles or [])
    groups = [g for g in config['groups'] if not wanted or g['name'] in wanted or g['id'] in wanted]
    missing = wanted - {v for g in groups for v in (g['name'], g['id'])}
    if missing:
        raise ValueError('Article not found: ' + ', '.join(sorted(missing)))
    cache = Path(cache_dir or config['cache_directory'])
    hashes = {g['id']: file_hash(Path(g['main'])) for g in groups}
    from medchem_scout.config.settings import Settings
    settings = Settings()
    matches, errors, evidence = {}, [], {}
    fingerprints = {}
    for group in groups:
        signature = digest(['shared-parse-v1', hashes[group['id']], Path(group['main']).suffix.lower(),
                            config.get('backend', 'mineru'), None, settings.mineru_model_version,
                            settings.paddle_model, settings.mineru_upload_url, settings.paddle_job_url])
        direct = cache / 'parser' / signature / 'mineru_full.zip'
        if direct.exists():
            matches.setdefault(hashes[group['id']], []).append(direct)
            evidence[str(direct)] = 'content_and_parser_configuration_signature'
        for path in (config_path.parent / 'tasks' / group['id'] / 'checkpoints').glob('*.json'):
            checkpoint = read_json(path, {})
            if checkpoint.get('key') != 'parse:' + group['main'] + ':None':
                continue
            payload = checkpoint.get('payload')
            if isinstance(payload, list) and payload and checkpoint.get('payload_hash') == digest(payload):
                fingerprint = digest([(b.get('page_index'), b.get('text')) for b in payload])
                fingerprints.setdefault(fingerprint, []).append(hashes[group['id']])
    for archive in sorted((cache / 'parser').glob('*/mineru_full.zip')):
        try:
            matched = False
            for path in (archive.parent / 'text').glob('*.json'):
                checkpoint = read_json(path, {})
                payload = checkpoint.get('payload')
                if checkpoint.get('key') != 'blocks' or not isinstance(payload, list) or not payload or checkpoint.get('payload_hash') != digest(payload):
                    continue
                fingerprint = digest([(b.get('page_index'), b.get('text')) for b in payload])
                for sha in fingerprints.get(fingerprint, []):
                    matches.setdefault(sha, []).append(archive)
                    evidence.setdefault(str(archive), 'verified_full_document_text_checkpoint')
                    matched = True
            if matched:
                continue
            sha = archive_pdf_hash(archive)
            if sha in hashes.values():
                matches.setdefault(sha, []).append(archive)
                evidence.setdefault(str(archive), 'embedded_pdf_content_hash')
        except (OSError, ValueError, zipfile.BadZipFile) as exc:
            errors.append({'archive': str(archive), 'error': str(exc)})
    entries = {a['id']: a for a in old['articles']}
    names = {a['folder'].casefold(): a['id'] for a in entries.values()}
    for group in groups:
        folder = entries.get(group['id'], {}).get('folder', safe_name(group['name']))
        if names.get(folder.casefold(), group['id']) != group['id']:
            folder += '__' + group['id'][:8]
        names[folder.casefold()] = group['id']
        candidates = list(dict.fromkeys(matches.get(hashes[group['id']], [])))
        entry = {'id': group['id'], 'name': group['name'], 'folder': folder,
                 'pdf': group['main'], 'pdf_sha256': hashes[group['id']], 'status': 'missing_cache'}
        if candidates:
            # Identical source PDFs with multiple parser configurations remain explicit in the manifest.
            archive = max(candidates, key=lambda p: p.stat().st_mtime_ns)
            root = output / folder
            figures = inventory(archive, root)
            entry.update(status='prepared', archive=str(archive.resolve()), figure_count=len(figures),
                         mapping_basis=evidence[str(archive)],
                         archive_candidates=[str(p.resolve()) for p in candidates])
            compounds_path = root / 'compounds.json'
            if not compounds_path.exists():
                atomic_json(compounds_path, compounds_from_records(config_path.parent / 'tasks' / group['id'] / 'records.json'))
            atomic_json(root / 'article.json', entry)
        entries[group['id']] = entry
    manifest = {'version': 1, 'run_config': str(config_path), 'articles': list(entries.values()), 'scan_errors': errors}
    atomic_json(manifest_path, manifest)
    return manifest
