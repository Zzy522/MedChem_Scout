"""Preserve source CSV rows while adding article-scoped visual evidence."""
import csv
import io
from pathlib import Path

from medchem_scout.core.checkpoints import atomic_bytes, atomic_json, digest, read_json
from medchem_scout.vision.pipeline import IMAGE_COLUMNS, identity


def read_table(path):
    raw = Path(path).read_bytes()
    encodings = ['utf-16'] if raw.startswith((b'\xff\xfe', b'\xfe\xff')) else ['utf-8-sig', 'gb18030']
    for encoding in encodings:
        try:
            text = raw.decode(encoding)
            break
        except UnicodeDecodeError:
            continue
    else:
        raise ValueError('CSV encoding could not be identified; use UTF-8 or UTF-16')
    reader = csv.DictReader(io.StringIO(text, newline=''))
    columns = reader.fieldnames or []
    if not columns or len(set(columns)) != len(columns) or any(not c for c in columns):
        raise ValueError('CSV column names are empty or duplicated')
    rows = list(reader)
    if any(None in r or any(v is None for v in r.values()) for r in rows):
        raise ValueError('CSV column count differs from the header')
    return columns, rows


def mapping(columns, proposed=None, require_identity=True):
    defaults = {'article': ['ArticleID'], 'document': ['DocumentID'],
                'compound': ['CompoundName', 'Name', 'compound_name'],
                'record': ['CompoundID', 'RecordID']}
    result = {k: next((c for c in candidates if c in columns), '') for k, candidates in defaults.items()}
    result.update(proposed or {})
    if set(result) - set(defaults) or any(v and v not in columns for v in result.values()):
        raise ValueError('Invalid CSV column mapping')
    if require_identity and not result['compound'] and not result['record']:
        raise ValueError('Specify a compound name or record ID column')
    return result


def article_for(row, mappings, articles, single_article=''):
    doc = row.get(mappings.get('document'), '').strip()
    article = row.get(mappings.get('article'), '').strip()
    candidates = articles
    if doc:
        candidates = [a for a in candidates if a['id'] == doc]
    if article:
        candidates = [a for a in candidates if a['name'] == article or a['id'] == article]
    if not doc and not article:
        candidates = [a for a in articles if single_article in {a['id'], a['name']}] if single_article else []
    return candidates[0] if len(candidates) == 1 else None


def preview(path, manifest, proposed=None, single_article=''):
    columns, rows = read_table(path)
    mappings = mapping(columns, proposed, require_identity=False)
    matched = sum(article_for(r, mappings, manifest['articles'], single_article) is not None for r in rows)
    return {'columns': columns, 'mapping': mappings, 'row_count': len(rows), 'article_matched': matched,
            'article_unmatched': len(rows)-matched, 'sample': rows[:5]}


def seed_compounds(path, output, manifest, proposed=None, single_article=''):
    columns, rows = read_table(path)
    mappings = mapping(columns, proposed)
    seeded = {}
    for row in rows:
        article = article_for(row, mappings, manifest['articles'], single_article)
        name = row.get(mappings['compound'], '').strip()
        if not article or not name:
            continue
        cid = row.get(mappings['record'], '').strip() or 'csv-' + digest([article['id'], identity(name)])[:16]
        seeded.setdefault(article['folder'], []).append({'id': cid, 'name': name, 'aliases': [name]})
    for folder, additions in seeded.items():
        target = Path(output) / folder / 'compounds.json'
        compounds = read_json(target, [])
        for addition in additions:
            # Reuse an unambiguous historical name rather than create a duplicate matching candidate.
            existing = [c for c in compounds if c['id'] == addition['id'] or identity(c['name']) == identity(addition['name'])]
            if not existing:
                compounds.append(addition)
        atomic_json(target, compounds)


def lines(*values):
    return '\n'.join(dict.fromkeys(s for v in values for s in str(v or '').splitlines() if s))


def merge_images(row, addition):
    result = dict(row)
    result['ProteomicsFolderName'] = ';'.join(dict.fromkeys(
        p for v in (row.get('ProteomicsFolderName', ''), addition.get('ProteomicsFolderName', '')) for p in v.split(';') if p))
    result['ProteomicsActivityDescription'] = lines(row.get('ProteomicsActivityDescription'), addition.get('ProteomicsActivityDescription'))
    panels = {}
    for source in (row, addition):
        for i in range(1, 5):
            path = source.get(f'WB_{i}', '')
            if path:
                old = panels.setdefault(path, {'labels': [], 'description': ''})
                old['labels'] += source.get(f'WB_id_{i}', '').split(';')
                old['description'] = lines(old['description'], source.get(f'WB_Activity_{i}'))
    for i in range(1, 5):
        result.update({f'WB_{i}': '', f'WB_id_{i}': '', f'WB_Activity_{i}': ''})
    for i, (path, info) in enumerate(list(panels.items())[:4], 1):
        result[f'WB_{i}'] = path
        result[f'WB_id_{i}'] = ';'.join(dict.fromkeys(s for s in info['labels'] if s))
        result[f'WB_Activity_{i}'] = info['description']
    result['ImageExtractionStatus'] = addition.get('ImageExtractionStatus', '')
    result['ImageReviewNotes'] = lines(row.get('ImageReviewNotes'), addition.get('ImageReviewNotes'),
        f'Linked {len(panels)} WB images; showing the first four. See the source for the rest.' if len(panels) > 4 else '')
    return result


def supplement(source, output, manifest, proposed=None, single_article=''):
    columns, rows = read_table(source)
    mappings = mapping(columns, proposed)
    visual = [r for a in manifest['articles'] for r in read_json(Path(output)/a['folder']/'export_rows.json', [])]
    result, issues = [], []
    for index, row in enumerate(rows, 2):
        article = article_for(row, mappings, manifest['articles'], single_article)
        current = dict(row)
        candidates = []
        if article:
            current.update(ArticleID=article['name'], DocumentID=article['id'])
            same_article = [r for r in visual if r['DocumentID'] == article['id']]
            rid = row.get(mappings['record'], '').strip()
            name = identity(row.get(mappings['compound'], ''))
            candidates = [r for r in same_article if rid and r['CompoundID'] == rid]
            if not candidates and name:
                aliases = read_json(Path(output)/article['folder']/'compounds.json', [])
                ids = {c['id'] for c in aliases if name in {identity(s) for s in [c['name'], *c.get('aliases', [])]}}
                candidates = [r for r in same_article if identity(r['CompoundName']) == name or r['CompoundID'] in ids]
        if len(candidates) == 1:
            current = merge_images(current, candidates[0])
        else:
            reason = 'Article match is not unique' if not article else ('Ambiguous compound match' if candidates else 'No matching image compound record')
            current['ImageReviewNotes'] = lines(current.get('ImageReviewNotes'), reason)
            issues.append({'csv_row': index, 'reason': reason})
        result.append(current)
    fields = list(dict.fromkeys(columns + ['ArticleID', 'DocumentID'] + IMAGE_COLUMNS))
    result = [{key: row.get(key, '') for key in fields} for row in result]
    stream = io.StringIO(newline='')
    writer = csv.DictWriter(stream, fieldnames=fields)
    writer.writeheader()
    writer.writerows(result)
    atomic_bytes(Path(output)/'supplemented.csv', stream.getvalue().encode('utf-8-sig'))
    atomic_json(Path(output)/'supplement_report.json', {'source': str(source), 'rows': len(rows), 'matched': len(rows)-len(issues), 'issues': issues, 'mapping': mappings})
    return result
