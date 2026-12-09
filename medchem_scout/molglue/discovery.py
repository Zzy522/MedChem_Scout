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
            errors.append(f'{name}: 文献目录嵌套过深；每篇文件应直接位于一级子目录')
            continue
        folder = str(path.parent)
        group = groups.setdefault(folder, {'name': folder, 'main': [], 'si': [], 'compound_csvs': []})
        kind = 'compound_csvs' if path.suffix.lower() == '.csv' else 'si' if is_si(path.name) else 'main'
        group[kind].append(name)
    root = groups.get('.')
    if root and (root['main'] or root['si']) and any(k != '.' and (v['main'] or v['si']) for k, v in groups.items()):
        errors.append('顶层同时有文献文件和含文献的子目录，无法判断单篇还是批量；请移走顶层说明文档或选择正确目录')
    for folder, group in groups.items():
        if not group['main'] and not group['si']:
            warnings.append(f'{folder}: 仅有 CSV，没有正文，不能作为独立文献组')
            continue
        if len(group['main']) != 1:
            errors.append(f'{folder}: 需恰好一份正文，识别到 {len(group["main"])} 份；正文候选：'
                          + ('、'.join(group['main']) or '无') + '；SI：' + ('、'.join(group['si']) or '无')
                          + '。请人工确认并将补充文件命名为 SI_…，或明确选择正文与SI。')
    valid_groups = [g for g in groups.values() if g['main'] or g['si']]
    if not valid_groups:
        errors.append('未找到文献组')
    return {'ok': not errors, 'errors': errors, 'warnings': warnings, 'groups': valid_groups}


def inspect_path(input_path):
    path = Path(input_path).expanduser().resolve()
    if path.is_file():
        if path.suffix.lower() not in SUPPORTED:
            return {'ok': False, 'errors': ['支持 PDF、DOCX、TXT、MD；旧版DOC请先转换为DOCX'], 'warnings': [], 'groups': []}
        return {'ok': True, 'errors': [], 'warnings': [], 'groups': [
            {'name': path.stem, 'main': [str(path)], 'si': [], 'compound_csvs': []}]}
    if not path.is_dir():
        return {'ok': False, 'errors': ['输入路径不存在'], 'warnings': [], 'groups': []}
    report = inspect_names([p.relative_to(path).as_posix() for p in path.rglob('*') if p.is_file()])
    for group in report['groups']:
        if group['name'] == '.':
            group['name'] = path.name
        for key in ('main', 'si', 'compound_csvs'):
            group[key] = [str(path / n) for n in group[key]]
    return report
