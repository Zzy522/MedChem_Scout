"""Stable shared image exports, compound links and human-readable visual audit."""
from __future__ import annotations

import csv
import html
import io
import json
import re
import unicodedata
from pathlib import Path
from urllib.parse import quote
from concurrent.futures import ThreadPoolExecutor, as_completed

from medchem_scout.core.checkpoints import atomic_bytes, atomic_json, digest, file_hash, read_json
from medchem_scout.agents.figure_extractor_agent import FigureExtractorAgent

COLUMNS = ['ArticleID', 'DocumentID', 'CompoundID', 'CompoundName', 'ProteomicsFolderName',
           'ProteomicsActivityDescription'] + [
    value for i in range(1, 5) for value in (f'WB_{i}', f'WB_id_{i}', f'WB_Activity_{i}')
] + ['ImageExtractionStatus', 'ImageReviewNotes', 'ReviewNotes']
IMAGE_COLUMNS = COLUMNS[4:-1]


def description(match):
    conditions = match.get('conditions') or {}
    prefix = '，'.join(str(conditions[k]) for k in ('cell_line', 'concentration', 'time') if conditions.get(k))
    return '；'.join(filter(None, [prefix, str(match.get('observation') or '')]))


def identity(value):
    value = unicodedata.normalize('NFKC', str(value)).strip().casefold()
    return re.sub(r'\s+', ' ', value)


def match_compound(label, compounds):
    found = [c for c in compounds if identity(label) in
             {identity(s) for s in [c['name'], *c.get('aliases', [])]}]
    found = {c['id']: c for c in found}
    if len(found) == 1:
        compound = next(iter(found.values()))
        return compound['id'], compound['name'], ''
    return 'unresolved-' + digest(identity(label))[:16], label, ('ambiguous_compound' if found else 'unmatched_compound_label')


def save_crop(root, observation, registry):
    source = root / observation['temporary_crop']
    sha = file_hash(source)
    key = observation['kind'] + ':' + sha
    if key not in registry:
        kind = observation['kind']
        used = [int(Path(p).stem) for p in registry.values() if Path(p).parent.name == kind]
        used += [int(p.stem) for p in (root / kind).glob('*.png') if p.stem.isdigit()]
        registry[key] = f'{kind}/{max(used, default=0)+1}.png'
    target = root / registry[key]
    if not target.exists() or file_hash(target) != sha:
        atomic_bytes(target, source.read_bytes())
    return registry[key]


def export_article(root, article, figures):
    root = Path(root)
    compounds = read_json(root / 'compounds.json', [])
    rows = {c['id']: {'ArticleID': article['name'], 'DocumentID': article.get('id', ''), 'CompoundID': c['id'], 'CompoundName': c['name'],
                      '_proteomic': [], '_proteomic_desc': [], '_wb': {}, '_notes': []} for c in compounds}
    registry = read_json(root / 'image_registry.json', {})
    selection_record = read_json(root / 'selection.json')
    selection = (selection_record or {}).get('figures', [])
    overrides = read_json(root / 'manual_overrides.json', {})
    links, observations, states = [], [], []
    for figure in figures:
        state = read_json(root / 'results' / (figure['figure_id'] + '.json'),
                          {'status': 'pending' if figure['figure_id'] in selection else 'not_selected'})
        if state.get('status') == 'complete' and state.get('source_sha256') != figure['sha256']:
            state = {'status': 'stale_source'}
        states.append({'figure_id': figure['figure_id'], **state})
        for observation in state.get('observations', []) if state['status'] == 'complete' else []:
            observation = {**observation, 'review_flags': list(observation.get('review_flags', []))}
            oid = digest([figure['figure_id'], observation['panel_index'], observation['kind']])[:20]
            baseline = digest(observation)
            override = overrides.get(oid)
            if override:
                if override.get('baseline') == baseline:
                    observation.update(override['changes'])
                    observation['review_flags'] = ['manual_reviewed']
                else:
                    observation['review_flags'].append('manual_override_stale')
            path = save_crop(root, observation, registry)
            observation = {**observation, 'path': path, 'observation_id': oid, 'baseline': baseline}
            observations.append(observation)
            for match in observation['compounds']:
                bound = next((c for c in compounds if c['id'] == match.get('compound_id')), None)
                compound_id, name, warning = (bound['id'], bound['name'], '') if bound else match_compound(match['label'], compounds)
                row = rows.setdefault(compound_id, {'ArticleID': article['name'], 'DocumentID': article.get('id', ''), 'CompoundID': compound_id,
                                                   'CompoundName': name, '_proteomic': [], '_proteomic_desc': [], '_wb': {}, '_notes': []})
                relative = article['folder'] + '/' + path
                if observation['kind'] == 'Proteomic':
                    if relative not in row['_proteomic']:
                        row['_proteomic'].append(relative)
                    text = relative + '：' + description(match)
                    if text not in row['_proteomic_desc']:
                        row['_proteomic_desc'].append(text)
                else:
                    entry = row['_wb'].setdefault(relative, {'labels': [], 'descriptions': []})
                    if match['label'] not in entry['labels']:
                        entry['labels'].append(match['label'])
                    text = description(match)
                    if text and text not in entry['descriptions']:
                        entry['descriptions'].append(text)
                row['_notes'] += [warning] if warning else []
                row['_notes'] += observation['review_flags']
                links.append({'compound_id': compound_id, 'compound_name': name,
                              'observation_id': observation['observation_id'], 'path': relative,
                              'match_status': warning or 'exact_alias_match', **match})
    incomplete = [s['figure_id'] + ':' + s['status'] for s in states if s['status'] not in {'complete', 'not_selected'}]
    selected_states = [s for s in states if s['figure_id'] in selection]
    completed = sum(s['status'] == 'complete' for s in selected_states)
    coverage = sum(s['status'] == 'complete' for s in states)
    progress = (f'Selected this run: {len(selection)} images; completed: {completed}; processed across the article: {coverage}/{len(figures)} images'
                if selection_record is not None else f'Processed across the article: {coverage}/{len(figures)} images; none selected for this run')
    exported = []
    for row in rows.values():
        result = {key: row.get(key, '') for key in COLUMNS}
        result['ProteomicsFolderName'] = ';'.join(row['_proteomic'])
        result['ProteomicsActivityDescription'] = '\n'.join(row['_proteomic_desc'])
        wb = list(row['_wb'].items())
        for i, (path, entry) in enumerate(wb[:4], 1):
            result[f'WB_{i}'] = path
            result[f'WB_id_{i}'] = ';'.join(entry['labels'])
            result[f'WB_Activity_{i}'] = '\n'.join(entry['descriptions'])
        notes = row['_notes'][:]
        if len(wb) > 4:
            notes.append(f'Linked {len(wb)} WB images; CSV shows the first four. See the review page or source for the rest.')
        result['ImageExtractionStatus'] = progress
        result['ImageReviewNotes'] = ';'.join(dict.fromkeys(notes))
        result['ReviewNotes'] = ';'.join(dict.fromkeys(notes))
        exported.append(result)
    atomic_json(root / 'image_registry.json', registry)
    atomic_json(root / 'observations.json', observations)
    atomic_json(root / 'compound_figure_links.json', links)
    atomic_json(root / 'export_rows.json', exported)
    atomic_json(root / 'extraction_status.json', {'incomplete': incomplete, 'progress': progress, 'selected': selection, 'states': [
        {k: v for k, v in s.items() if k != 'observations'} for s in states]})
    review(root, article, figures, observations, states)
    return exported


def review(root, article, figures, observations, states):
    esc = html.escape
    parts = ['<!doctype html><html lang="en"><meta charset="utf-8"><title>Image extraction review</title>',
             '<style>body{font:16px system-ui;max-width:1400px;margin:32px auto;padding:0 20px} '
             'img{max-width:100%;max-height:850px;object-fit:contain}pre{white-space:pre-wrap;overflow-wrap:anywhere;background:#f5f6f8;padding:16px}'
             'section{border-top:1px solid #bbb;margin-top:32px}.pair{display:grid;grid-template-columns:1fr 1fr;gap:24px}</style>',
             '<h1>' + esc(article['name']) + ': Image extraction review</h1>',
             '<p><a href="compound_figure_links.json">化合物关联</a> · <a href="observations.json">全部实验观察</a> · '
             '<a href="compounds.json">化合物别名表</a> · <a href="logs/llm.jsonl">调用日志</a></p>']
    for figure, state in zip(figures, states):
        parts.append('<section><h2>' + esc(figure['figure_id']) + ' · Page ' + str(figure['page']) + ' · ' + esc(state['status']) + '</h2>')
        parts.append('<div class="pair"><div><a href="' + quote(figure['source']) + '"><img src="' + quote(figure['source']) + '"></a></div><div>')
        parts.append('<details><summary>Context candidates sent</summary><pre>' + esc(json.dumps(figure, ensure_ascii=False, indent=2)) + '</pre></details>')
        if state.get('error'):
            parts.append('<pre>' + esc(state['error']) + '</pre>')
        for observation in observations:
            if observation['figure_id'] == figure['figure_id']:
                parts.append('<h3>' + esc(observation['kind'] + ' / ' + str(observation.get('panel_label', ''))) + '</h3>')
                parts.append('<a href="' + quote(observation['path']) + '"><img src="' + quote(observation['path']) + '"></a>')
                for match in observation['compounds']:
                    parts.append('<p><strong>' + esc(match['label']) + '</strong>：' + esc(description(match)) + '</p>')
                parts.append('<pre>' + esc(json.dumps(observation, ensure_ascii=False, indent=2)) + '</pre>')
        parts.append('</div></div></section>')
    parts.append('<section><h2>Raw requests and responses (including history)</h2>')
    for request_path in sorted((root / 'logs' / 'requests').glob('*.json')):
        request = read_json(request_path, {})
        response = root / 'logs' / 'responses' / request_path.name
        if not response.exists():
            response = response.with_name(response.stem + '.error.json')
        parts.append('<details><summary>' + esc(str(request.get('stage', '')) + ' · ' + request_path.stem) + '</summary>')
        parts.append('<pre>' + esc(json.dumps(request, ensure_ascii=False, indent=2)) + '</pre>')
        for image in request.get('images', []):
            parts.append('<a href="' + quote(image['path']) + '">Image actually sent</a> ')
        parts.append('<pre>' + esc(json.dumps(read_json(response, {}), ensure_ascii=False, indent=2)) + '</pre></details>')
    parts.append('</section>')
    atomic_bytes(root / 'review.html', '\n'.join(parts).encode('utf-8'))


def export_all(output, manifest):
    rows = []
    for article in manifest['articles']:
        root = output / article['folder']
        if article['status'] == 'prepared':
            rows += export_article(root, article, read_json(root / 'figures.json', []))
    stream = io.StringIO(newline='')
    writer = csv.DictWriter(stream, fieldnames=COLUMNS)
    writer.writeheader()
    writer.writerows(rows)
    atomic_bytes(output / 'results.csv', stream.getvalue().encode('utf-8-sig'))
    links = ['<!doctype html><html lang="en"><meta charset="utf-8"><h1>Image extraction test</h1><a href="results.csv">Download CSV</a><ul>']
    for article in manifest['articles']:
        label = html.escape(article['name'])
        if article['status'] == 'prepared':
            label = '<a href="' + quote(article['folder'] + '/review.html') + '">' + label + '</a>'
        links.append('<li>' + label + ' · ' + html.escape(article['status']) + '</li>')
    atomic_bytes(output / 'index.html', '\n'.join(links + ['</ul>']).encode('utf-8'))


def extract(output, client, articles=None, figures=None, limit=None, force=False, stop=None, progress=None, retry_failed=False, workers=1, instruction=''):
    output = Path(output).resolve()
    manifest = read_json(output / 'manifest.json')
    if not manifest:
        raise ValueError('Run prepare first to generate manifest.json')
    selected = set(articles or [])
    known = {s for a in manifest['articles'] for s in (a['name'], a['id'])}
    if selected - known:
        raise ValueError('Article does not exist: ' + ', '.join(selected-known))
    agent = FigureExtractorAgent(client, instruction)
    count, errors = 0, []
    for article in manifest['articles']:
        if selected and article['name'] not in selected and article['id'] not in selected:
            continue
        if article['status'] != 'prepared':
            errors.append(article['name'] + ': Existing parse cache is missing')
            continue
        root = output / article['folder']
        inventory = read_json(root / 'figures.json', [])
        compounds = read_json(root / 'compounds.json', [])
        selected_figures = set(figures or [])
        missing = selected_figures - {f['figure_id'] for f in inventory}
        if missing:
            errors.append(article['name'] + ': Unknown image ID: ' + ', '.join(sorted(missing)))
        chosen = [f for f in inventory if not selected_figures or f['figure_id'] in selected_figures]
        if retry_failed:
            chosen = [f for f in chosen if read_json(root / 'results' / (f['figure_id'] + '.json'), {}).get('status') == 'error']
        if limit is not None:
            chosen = chosen[:max(0, limit-count)]
        atomic_json(root / 'selection.json', {'figures': [f['figure_id'] for f in chosen]})
        def process(figure):
            if stop is not None and stop.is_set():
                return None
            if progress:
                progress(article, figure, 'running')
            print(f"[{article['name']}] {figure['figure_id']}: Extraction and crop review", flush=True)
            try:
                state = agent.run(article, root, figure, compounds, force)
            except InterruptedError:
                return None
            except Exception as exc:
                state = {'figure_id': figure['figure_id'], 'status': 'error', 'error': str(exc)}
            return state
        with ThreadPoolExecutor(max_workers=workers) as pool:
            pending = {pool.submit(process, figure): figure for figure in chosen}
            for future in as_completed(pending):
                figure = pending[future]
                state = future.result()
                if state is None:
                    continue
                count += 1
                if state['status'] == 'error':
                    errors.append(article['name'] + '/' + figure['figure_id'] + ': ' + state['error'])
                atomic_json(root / 'results' / (figure['figure_id'] + '.json'), state)
                if progress:
                    progress(article, figure, state['status'])
        # Export in document order, independent of completion order.
        export_article(root, article, inventory)
    export_all(output, manifest)
    atomic_json(output / 'last_run.json', {'processed_figures': count, 'errors': errors})
    return errors
