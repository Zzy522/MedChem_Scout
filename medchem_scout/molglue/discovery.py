"""Shared filename-only preflight for browser manifests and local folders."""
import re
from pathlib import Path, PurePosixPath

SUPPORTED = {'.pdf', '.docx', '.txt', '.md'}


def is_si(name):
    stem = Path(name).stem
    return bool(re.search(
        r'(?<![A-Za-z0-9])(si|sup|supp|suppmat|supporting(?:[ _-]+information)?|supplementary|supplement|esm|moesm|mmc)(?=\d|[^A-Za-z0-9]|$)',
        stem, re.I) or re.search(r'补充材料|补充信息|支持信息|支持材料', stem))


def inspect_names(names):
    groups, errors, warnings = {}, [], []
    for name in sorted(names):
        path = PurePosixPath(name)
        if path.suffix.lower() not in SUPPORTED | {'.csv'}:
            continue
        if len(path.parts) > 2:
            errors.append(f'{name}: Article folders are nested too deeply; place article files directly in first-level subfolders')
            continue
        folder = str(path.parent)
        group = groups.setdefault(folder, {'name': folder, 'main': [], 'si': [], 'compound_csvs': []})
        kind = 'compound_csvs' if path.suffix.lower() == '.csv' else 'si' if is_si(path.name) else 'main'
        group[kind].append(name)
    root = groups.get('.')
    if root and (root['main'] or root['si']) and any(k != '.' and (v['main'] or v['si']) for k, v in groups.items()):
        errors.append('Both top-level documents and article subfolders exist; single-article versus batch input is ambiguous. Move top-level explanatory files or select the intended directory.')
    for folder, group in groups.items():
        if not group['main'] and not group['si']:
            warnings.append(f'{folder}: CSV only, with no main text; cannot form a standalone article group')
            continue
        if len(group['main']) != 1:
            errors.append(f"{folder}: Exactly one main text is required; found {len(group['main'])}; main-text candidates: "
                          + ('、'.join(group['main']) or 'None') + '；SI：' + ('、'.join(group['si']) or 'None')
                          + '. Confirm manually and name supporting files SI_…, or explicitly select main text and SI.')
    valid_groups = [g for g in groups.values() if g['main'] or g['si']]
    if not valid_groups:
        errors.append('No article groups found')
    return {'ok': not errors, 'errors': errors, 'warnings': warnings, 'groups': valid_groups}


def inspect_path(input_path):
    path = Path(input_path).expanduser().resolve()
    if path.is_file():
        if path.suffix.lower() not in SUPPORTED:
            return {'ok': False, 'errors': ['Supported: PDF, DOCX, TXT, MD. Convert legacy DOC files to DOCX first.'], 'warnings': [], 'groups': []}
        return {'ok': True, 'errors': [], 'warnings': [], 'groups': [
            {'name': path.stem, 'main': [str(path)], 'si': [], 'compound_csvs': []}]}
    if not path.is_dir():
        return {'ok': False, 'errors': ['Input path does not exist'], 'warnings': [], 'groups': []}
    report = inspect_names([p.relative_to(path).as_posix() for p in path.rglob('*') if p.is_file()])
    for group in report['groups']:
        if group['name'] == '.':
            group['name'] = path.name
        for key in ('main', 'si', 'compound_csvs'):
            group[key] = [str(path / n) for n in group[key]]
    return report
