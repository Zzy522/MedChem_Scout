"""Versioned field/routing definitions, round-trip JSON and UTF-8 CSV."""
import csv
import io
import json
from copy import deepcopy
from medchem_scout.molglue.profile import load_profile, validate_profile

ROUTE_PROMPT = ('判断本文主要研究的分子胶机制：degrader=促进靶蛋白降解的分子胶；'
    'non_degrader=稳定或诱导蛋白相互作用但不以靶蛋白降解为作用结果的非降解分子胶；'
    'uncertain=证据不足、不是分子胶研究或同篇同时研究两类机制无法选择单一路由。'
    '不能仅因没有出现degradation就判为non_degrader；共价与否不等于是否降解。'
    '主要依据本文研究目的、机制和结果，不把背景提及的机制当成本文主要机制。')


def default_non_profile():
    return {'profile_id': 'molgluedb_non_degrader', 'scope': '提取本文研究的非降解分子胶及其对照；不把蛋白互作稳定作用表述成降解活性。',
            'identity_instruction': load_profile()['identity_instruction'], 'chunk_chars': 14000, 'fields': {}}


def validate_routing(value=None, require_fixed=False):
    r = deepcopy(value or {'enabled': False})
    if not isinstance(r, dict) or not isinstance(r.get('enabled', False), bool):
        raise ValueError('routing.enabled must be a boolean')
    r.setdefault('enabled', False)
    r.setdefault('branches', {'degrader': True, 'non_degrader': True})
    if not isinstance(r['branches'], dict) or set(r['branches']) != {'degrader', 'non_degrader'} or any(not isinstance(v, bool) for v in r['branches'].values()):
        raise ValueError('Branch settings must include boolean degrader and non_degrader values')
    if r['enabled'] and not any(r['branches'].values()):
        raise ValueError('Enable at least one branch when routing is enabled')
    if not r['enabled'] and require_fixed and r.get('fixed_route') not in {'degrader', 'non_degrader'}:
        raise ValueError('With automatic routing disabled, choose a fixed category: degrading or non-degrading')
    r.setdefault('fixed_route', 'degrader' if not r['enabled'] else '')
    if r['fixed_route'] not in {'', 'degrader', 'non_degrader'}:
        raise ValueError('Invalid fixed category')
    if not r['enabled'] and not r['fixed_route']:
        raise ValueError('Select a fixed category when automatic routing is disabled')
    r.setdefault('instruction', ROUTE_PROMPT)
    if not isinstance(r['instruction'], str) or not r['instruction'].strip() or len(r['instruction']) > 20000:
        raise ValueError('Provide a valid routing prompt (up to 20,000 characters)')
    r['non_degrader_profile'] = validate_profile(r.get('non_degrader_profile', default_non_profile()), allow_empty=True)
    return r


def validate_bundle(bundle):
    if not isinstance(bundle, dict):
        raise ValueError('Field definitions must be an object')
    return {'version': 1, 'profile': validate_profile(bundle['profile']), 'routing': validate_routing(bundle.get('routing'))}


def default_bundle():
    return validate_bundle({'profile': load_profile(), 'routing': {'enabled': True}})


CSV_COLUMNS = ['branch', 'field', 'enabled', 'instruction', 'scope', 'identity_instruction', 'chunk_chars', 'profile_id', 'degrader_enabled', 'non_degrader_enabled', 'fixed_route']


def export_definitions(bundle, fmt):
    b = validate_bundle(bundle)
    if fmt == 'json':
        return json.dumps(b, ensure_ascii=False, indent=2)
    if fmt != 'csv':
        raise ValueError('Only JSON / CSV is supported')
    out = io.StringIO(newline='')
    w = csv.DictWriter(out, fieldnames=CSV_COLUMNS, lineterminator='\n')
    w.writeheader()
    w.writerow({'branch': 'routing', 'enabled': str(b['routing']['enabled']).lower(), 'instruction': b['routing']['instruction'],
                'degrader_enabled': str(b['routing']['branches']['degrader']).lower(),
                'non_degrader_enabled': str(b['routing']['branches']['non_degrader']).lower(), 'fixed_route': b['routing']['fixed_route']})
    for branch, p in [('degrader', b['profile']), ('non_degrader', b['routing']['non_degrader_profile'])]:
        meta = {k: p[k] for k in ['scope', 'identity_instruction', 'chunk_chars', 'profile_id']}
        w.writerow({'branch': branch, **meta})
        for field, cfg in p['fields'].items():
            w.writerow({'branch': branch, 'field': field, 'enabled': str(cfg.get('enabled', True)).lower(), 'instruction': cfg['instruction']})
    return out.getvalue()


def parse_bool(value):
    if str(value).strip().lower() in {'true', '1', 'yes', ''}:
        return True
    if str(value).strip().lower() in {'false', '0', 'no'}:
        return False
    raise ValueError('enabled must be true / false or 1 / 0')


def import_definitions(text, fmt, current, branch='degrader'):
    b = deepcopy(current)
    if branch not in {'degrader', 'non_degrader'}:
        raise ValueError('Invalid field branch')
    if fmt == 'json':
        def no_duplicates(pairs):
            obj = {}
            for k, v in pairs:
                if k in obj: raise ValueError('Duplicate JSON field: ' + k)
                obj[k] = v
            return obj
        data = json.loads(text.lstrip('\ufeff'), object_pairs_hook=no_duplicates)
        if 'profile' in data:
            return validate_bundle(data)
        p = validate_profile(data, allow_empty=branch == 'non_degrader')
        if branch == 'degrader': b['profile'] = p
        else: b['routing']['non_degrader_profile'] = p
        return validate_bundle(b)
    if fmt != 'csv': raise ValueError('Only JSON / CSV is supported')
    reader = csv.DictReader(io.StringIO(text.lstrip('\ufeff')))
    headers = reader.fieldnames or []
    if len(set(headers)) != len(headers) or not {'field', 'instruction'} <= set(headers) or set(headers) - set(CSV_COLUMNS):
        raise ValueError('CSV requires field,instruction columns; optional columns: branch,enabled,scope,identity_instruction,chunk_chars,profile_id')
    seen, replaced = set(), set()
    for index, row in enumerate(reader, 2):
        if None in row or any(v is None for v in row.values()): raise ValueError(f'CSV row {index} has an inconsistent column count')
        route = row.get('branch', '').strip() or branch
        field = row['field'].strip()
        if (route, field) in seen: raise ValueError(f'CSV row {index} duplicates a field: {route}/{field}')
        seen.add((route, field))
        if route == 'routing':
            if field: raise ValueError('The field column must be empty in routing rows')
            b['routing']['enabled'] = parse_bool(row.get('enabled', ''))
            b['routing']['instruction'] = row['instruction']
            b['routing']['branches'] = {key: parse_bool(row.get(key + '_enabled', 'true')) for key in ('degrader', 'non_degrader')}
            b['routing']['fixed_route'] = row.get('fixed_route', '')
            continue
        if route not in {'degrader', 'non_degrader'}: raise ValueError(f'CSV row {index} has an invalid branch')
        p = b['profile'] if route == 'degrader' else b['routing']['non_degrader_profile']
        if route not in replaced:
            p['fields'] = {}; replaced.add(route)
        for key in ['scope', 'identity_instruction', 'profile_id', 'chunk_chars']:
            if row.get(key, '').strip(): p[key] = int(row[key]) if key == 'chunk_chars' else row[key]
        if field: p['fields'][field] = {'enabled': parse_bool(row.get('enabled', '')), 'instruction': row['instruction']}
    if not seen: raise ValueError('CSV contains no field definitions')
    return validate_bundle(b)
