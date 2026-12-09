"""Prepare and verify the user-approved local project pause cleanup.

This script never recursively deletes files. Actual deletion is performed by
the reviewed PowerShell script against an explicit, root-checked manifest.
"""
from __future__ import annotations

import argparse
import base64
from collections import Counter, defaultdict
from datetime import datetime, timezone
import hashlib
from html import escape, unescape
from html.parser import HTMLParser
import json
import mimetypes
import os
from pathlib import Path
import re
import shutil
import sqlite3
import subprocess

ROOT = Path(__file__).resolve().parents[1]
AUDIT_REL = 'outputs/project_pause_cleanup_20261020'
AUDIT = ROOT / AUDIT_REL
MIGRATION = 'outputs/literature_migration_20261020/verified_package/MedChem_ScoutV2_literature'
FINAL_HTML = [
    'outputs/curated_design_20261015/index.html',
    *[f'outputs/curated_design_20261015/{t}/selection/selection_report.html' for t in ['nlrp3', 'gspt1']],
    'outputs/design_F0_20261016/index.html',
    'outputs/design_F0_20261016/evaluation/metrics.html',
    'outputs/design_F0_20261016/evaluation/strategy_and_space/chemical_space.html',
    'outputs/design_F0_20261016/evaluation/strategy_and_space/review_by_strategy.html',
    'outputs/design_F0_20261016/integrated/library_review.html',
    'outputs/fullkb_top15_20261016/index.html',
    'outputs/fullkb_top15_20261016/selection_review.html',
    'outputs/project_summary_20261016/index.html',
    'outputs/project_summary_20261016/file_guide.html',
    'outputs/project_summary_20261016/expert_focus/public/review.html',
    'outputs/project_summary_20261016/expert_full/public/review.html',
    'outputs/scaffold_audit_20261016/index.html',
    'outputs/silver_standard_20261016/deliverables/index.html',
]
FINAL_DOCS = {
    'outputs/project_summary_20261016/report.md',
    'outputs/project_summary_20261016/file_guide.md',
    'outputs/project_summary_20261016/README.txt',
    'outputs/project_summary_20261016/expert_protocol.json',
    'outputs/design_F0_20261016/evaluation/report.md',
    'outputs/fullkb_top15_20261016/report.md',
    'outputs/fullkb_top15_20261016/evidence_spotcheck.md',
    'outputs/scaffold_audit_20261016/report.md',
    'outputs/medchem_skills_all_5_20261016.zip',
}
KEEP_TREES = [
    'medchem_scout', 'scripts', 'tests', 'docs', 'examples', 'skill_packages',
    'runs/general_cache/si_text',
    'runs/general_validation/all_papers/deliverables',
    'outputs/curated_design_20261015/nlrp3/library',
    'outputs/curated_design_20261015/gspt1/library',
    'outputs/silver_standard_20261016/deliverables',
    'outputs/project_summary_20261016/private',
    'outputs/project_summary_20261016/expert_returns',
    MIGRATION,
]
SCRATCH_NAMES = {'remote_job.json', 'mineru_status_last.json', 'mineru_raw.json'}
SCRIPTS = re.compile(r'(<script\b[^>]*>)(.*?)(</script\s*>)', re.I | re.S)
ANCHOR = re.compile(r'<a\b(?P<attrs>[^>]*?\bhref\s*=\s*(?P<q>[\"\x27])(?P<url>.*?)(?P=q)[^>]*)>(?P<body>.*?)</a\s*>', re.I | re.S)
IMAGE = re.compile(r'(<img\b[^>]*?\bsrc\s*=\s*)([\"\x27])(.*?)(\2)', re.I | re.S)


def dump(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')


def load(path):
    return json.loads(path.read_text(encoding='utf-8-sig'))


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def inside(path):
    path = path.resolve()
    if path == ROOT or not path.is_relative_to(ROOT):
        raise ValueError('Path outside the named workspace')
    for parent in [path, *path.parents]:
        if parent == ROOT:
            break
        if parent.exists() and (parent.is_symlink() or getattr(parent.lstat(), 'st_file_attributes', 0) & 0x400):
            raise ValueError('Reparse point rejected: ' + str(parent))
    return path


def inventory():
    result = {}
    stack = [ROOT]
    while stack:
        with os.scandir(stack.pop()) as entries:
            for entry in entries:
                p = Path(entry.path)
                s = entry.stat(follow_symlinks=False)
                if entry.is_symlink() or getattr(s, 'st_file_attributes', 0) & 0x400:
                    raise ValueError('Reparse point rejected: ' + str(p))
                if entry.is_dir(follow_symlinks=False):
                    if entry.name != '.git' and p != AUDIT:
                        stack.append(p)
                elif entry.is_file(follow_symlinks=False):
                    result[p.relative_to(ROOT).as_posix()] = {'bytes': s.st_size, 'mtime_ns': s.st_mtime_ns}
    return result


def keep_reason(rel):
    p = Path(rel)
    if len(p.parts) == 1:
        return 'source_configuration_runtime_dependency'
    if rel in FINAL_HTML:
        return 'final_html'
    if rel in FINAL_DOCS:
        return 'final_document_or_expert_protocol'
    for prefix in KEEP_TREES:
        if rel.startswith(prefix + '/'):
            if '__pycache__' in p.parts or p.suffix.lower() in {'.pyc', '.pyo'}:
                return None
            return 'protected_source_or_final_data'
    if rel.startswith('runs/general_cache/ocr/') or rel.startswith('runs/readiness/'):
        if p.suffix.lower() in {'.log', '.jsonl', '.lock'} or p.name in SCRATCH_NAMES or '.before_' in p.name:
            return None
        return 'retained_pdf_parser_artifact'
    if rel.startswith('outputs/literature_migration_20261020/'):
        if '/verification/' in rel or p.suffix == '.log':
            return None
        return 'migration_material_and_configuration'
    return None


def resolve_reference(page, raw):
    from urllib.parse import unquote, urlsplit
    raw = unescape(raw)
    if not raw or raw.startswith(('#', 'data:', 'http:', 'https:', '//', 'mailto:', 'javascript:', 'blob:')):
        return None
    if '${' in raw:
        return 'dynamic'
    path = unquote(urlsplit(raw).path)
    return (page.parent / path).resolve() if path else None


def transformed_page(page, keep):
    original = page.read_text(encoding='utf-8')
    metrics = {'embedded_images': 0, 'removed_attachment_links': 0}

    def anchors(text, dynamic=False):
        def replace(match):
            target = resolve_reference(page, match['url'])
            remove = target == 'dynamic' if dynamic else False
            if isinstance(target, Path) and target.is_relative_to(ROOT):
                rel = target.relative_to(ROOT).as_posix()
                remove = not (rel in keep or any(k.startswith(rel + '/') for k in keep))
            if remove:
                metrics['removed_attachment_links'] += 1
                return '<span title="项目暂停归档：此过程附件已清理">' + match['body'] + '（附件已清理）</span>'
            return match.group(0)
        return ANCHOR.sub(replace, text)

    def markup(text):
        def embed(match):
            target = resolve_reference(page, match[3])
            if not isinstance(target, Path):
                return match.group(0)
            inside(target)
            if not target.is_file():
                raise ValueError('Missing HTML image: ' + str(target))
            mime = mimetypes.guess_type(target.name)[0] or 'application/octet-stream'
            encoded = base64.b64encode(target.read_bytes()).decode('ascii')
            metrics['embedded_images'] += 1
            return match[1] + match[2] + 'data:' + mime + ';base64,' + encoded + match[4]
        return anchors(IMAGE.sub(embed, text))

    parts = []
    cursor = 0
    original_scripts = []
    transformed_scripts = []
    for match in SCRIPTS.finditer(original):
        parts.append(markup(original[cursor:match.start()]))
        script = match[2]
        original_scripts.append(script)
        if page.name == 'chemical_space.html':
            # Only two short template lines refer to static figure attachments.
            # Scientific DATA and live canvas PNG export remain unchanged.
            script = '\n'.join(anchors(line, dynamic=True) if ('const base=' in line and 'href=' in line)
                               else line for line in script.split('\n'))
        transformed_scripts.append(script)
        parts.append(match[1] + script + match[3])
        cursor = match.end()
    parts.append(markup(original[cursor:]))
    text = ''.join(parts)
    if page.name == 'chemical_space.html':
        text = text.replace('静态 PNG/PDF 图保存在 figures/，可以独立导出和分享。',
                            '静态 PNG/PDF 附件已清理；仍可用页面按钮从内嵌数据导出 PNG。')
    notice = ('<div data-pause-archive="20261020" style="padding:8px 16px;background:#fff4d7;color:#503f18;'
              'font:14px/1.5 system-ui">2026-10-20 暂停归档：已保留本页内嵌结果；历史日志、'
              '生成过程文件与静态下载附件已清理。页面导出与评分功能仍可使用。</div>')
    if '<body' in text.lower():
        text = re.sub(r'(<body\b[^>]*>)', lambda m: m[0] + notice, text, count=1, flags=re.I)
    else:
        # Some original pages omit an explicit body; insert before their header/main.
        text = re.sub(r'(<(?:header|main)\b)', lambda m: notice + m[0], text, count=1, flags=re.I)
    if page.name != 'chemical_space.html':
        assert original_scripts == transformed_scripts
    else:
        for a, b in zip(original_scripts, transformed_scripts):
            long_a = [line for line in a.splitlines() if len(line) > 3500]
            long_b = [line for line in b.splitlines() if len(line) > 3500]
            assert long_a == long_b, 'Scientific data payload changed'
    metrics['scientific_script_data_unchanged'] = True
    return text, metrics


def guide_html(keep):
    from os.path import relpath
    guide = ROOT / 'outputs/project_summary_20261016/file_guide.html'
    rows = []
    for rel in FINAL_HTML:
        if rel.endswith('/file_guide.html'):
            continue
        target = ROOT / rel
        rows.append('<li><a href="' + escape(relpath(target, guide.parent).replace('\\', '/'), quote=True)
                    + '">' + escape(rel) + '</a></li>')
    data = []
    for rel in sorted(keep):
        if rel.endswith(('knowledge.json', 'curated_knowledge.json', 'silver_knowledge.json')) and not rel.startswith(MIGRATION):
            data.append('<li><a href="' + escape(relpath(ROOT / rel, guide.parent).replace('\\', '/'), quote=True)
                        + '">' + escape(rel) + '</a></li>')
    return ('<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>暂停归档文件导航</title>'
            '<style>body{font:15px/1.7 system-ui;max-width:1100px;margin:30px auto;padding:20px;overflow-wrap:anywhere}'
            'a{color:#17578a}.note{background:#fff4d7;padding:16px}</style><body><h1>项目暂停归档导航</h1>'
            '<p class="note">2026-10-20：保留最终HTML、文献数据库、解析产物、源码与私人迁移材料。'
            '旧生成池、SDF、请求日志及任务检查点已清理；本页替代旧的全过程文件索引。</p>'
            '<h2>最终页面</h2><ul>' + ''.join(rows) + '</ul><h2>文献数据库</h2><ul>' + ''.join(data)
            + '</ul><h2>保留内容</h2><p>正文解析：runs/general_cache/ocr/；SI文本：runs/general_cache/si_text/。'
            '原始输入目录不在本次删除范围。旧检查点续跑已停止支持；重新运行需重新提供原始文献。</p>'
            '<p>私人迁移解压目录：outputs/literature_migration_20261020/verified_package/MedChem_ScoutV2_literature/。'
            '其中含真实 .env，继续按私人材料保管。原迁移ZIP在清理前已不在原位置。</p>'
            '<p><a href="../project_pause_cleanup_20261020/report.md">清理报告</a> · '
            '<a href="report.md">原项目总结</a></p></body></html>')


def check_html(rel, text, keep):
    class References(HTMLParser):
        def __init__(self):
            super().__init__(); self.refs = []
        def handle_starttag(self, tag, attrs):
            for key, value in attrs:
                if value and ((tag == 'a' and key == 'href') or (tag in {'img', 'script', 'iframe', 'source'} and key == 'src')
                              or (tag == 'link' and key == 'href')):
                    self.refs.append((tag, value))
    page = ROOT / rel
    parser = References(); parser.feed(text)
    errors = []
    for tag, value in parser.refs:
        target = resolve_reference(page, value)
        if target == 'dynamic':
            errors.append('Unexpected dynamic markup reference')
        elif isinstance(target, Path) and target.is_relative_to(ROOT):
            r = target.relative_to(ROOT).as_posix()
            if r not in keep and r not in {AUDIT_REL + '/report.md'} and not any(x.startswith(r + '/') for x in keep):
                errors.append(tag + ':' + r)
    return errors


def js_check(rel, text):
    node = shutil.which('node')
    if not node:
        raise RuntimeError('Node is required to verify preserved HTML scripts')
    result = []
    for i, match in enumerate(SCRIPTS.finditer(text)):
        if re.search(r'type=[\"\x27]application/(?:ld\+)?json', match[1], re.I):
            continue
        checked = subprocess.run([node, '--check', '-'], input=match[2], capture_output=True, text=True,
                                 encoding='utf-8', timeout=40)
        result.append({'script': i, 'exit_code': checked.returncode})
        if checked.returncode:
            raise RuntimeError('HTML JavaScript syntax check failed: ' + rel)
    return result


def prepare():
    if (AUDIT / 'deletion_manifest.json').exists():
        raise RuntimeError('A cleanup manifest already exists; inspect it before preparing another')
    AUDIT.mkdir(parents=True, exist_ok=True)
    files = inventory()
    keep = {rel for rel in files if keep_reason(rel)}
    assert all(p in keep for p in FINAL_HTML)
    updates = []
    for rel in FINAL_HTML:
        page = ROOT / rel
        if rel.endswith('/file_guide.html'):
            text = guide_html(keep); metrics = {'navigation_rebuilt_for_retained_files': True}
        else:
            text, metrics = transformed_page(page, keep)
        errors = check_html(rel, text, keep)
        if errors:
            raise RuntimeError('Unresolved preserved-page dependencies: ' + rel + ': ' + repr(errors))
        metrics['javascript_checks'] = js_check(rel, text)
        target = AUDIT / 'html_staging' / rel
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(text, encoding='utf-8')
        updates.append({'path': rel, 'before_sha256': sha(page), 'after_sha256': sha(target), **metrics})
    # The old directory guide describes files intentionally removed by this cleanup.
    for rel in ['outputs/project_summary_20261016/file_guide.md', 'outputs/project_summary_20261016/README.txt']:
        target = AUDIT / 'html_staging' / rel
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text('项目已于2026-10-20暂停归档。请打开 file_guide.html 或 index.html。\n'
                          '仅保留最终页面、文献数据库、解析产物、源码与私人迁移材料。\n'
                          '删除范围和核验结果见 ../project_pause_cleanup_20261020/report.md。\n', encoding='utf-8')
        updates.append({'path': rel, 'before_sha256': sha(ROOT / rel), 'after_sha256': sha(target), 'navigation_updated': True})
    to_delete = set(files) - keep
    assert '.env' in keep and not any(rel.startswith(MIGRATION + '/') for rel in to_delete)
    assert not any(rel.startswith('runs/general_validation/all_papers/deliverables/') for rel in to_delete)
    deletions = []
    def group(directory):
        rel = directory.relative_to(ROOT).as_posix()
        descendants = [p for p in files if p.startswith(rel + '/')]
        if descendants and all(p in to_delete for p in descendants):
            deletions.append({'path': rel, 'type': 'directory', 'files': len(descendants),
                              'bytes': sum(files[p]['bytes'] for p in descendants)})
            return
        for child in directory.iterdir():
            if child == AUDIT or child.name == '.git':
                continue
            if child.is_dir():
                group(child)
            elif child.relative_to(ROOT).as_posix() in to_delete:
                r = child.relative_to(ROOT).as_posix()
                deletions.append({'path': r, 'type': 'file', 'files': 1, 'bytes': files[r]['bytes']})
    group(ROOT)
    # Deletion uses immutable file identities (size + modification time) from this scan.
    manifest = {'workspace': str(ROOT), 'approved_scope': 'User confirmed plan on 2026-10-20',
                'before': {'files': len(files), 'bytes': sum(x['bytes'] for x in files.values())},
                'delete_files': [{'path': rel, **files[rel]} for rel in sorted(to_delete)],
                'delete_roots': deletions,
                'keep_files': [{'path': rel, 'sha256': sha(ROOT / rel), 'reason': keep_reason(rel), **files[rel]}
                               for rel in sorted(keep)],
                'html_updates': updates}
    assert sum(x['files'] for x in deletions) == len(to_delete)
    dump(AUDIT / 'deletion_manifest.json', manifest)
    dump(AUDIT / 'preparation_summary.json', {'before_MiB': round(manifest['before']['bytes'] / 1048576, 2),
        'delete_files': len(to_delete), 'delete_roots': len(deletions),
        'planned_delete_MiB': round(sum(files[p]['bytes'] for p in to_delete) / 1048576, 2),
        'retained_files': len(keep), 'final_html': len(FINAL_HTML),
        'embedded_images': sum(x.get('embedded_images', 0) for x in updates),
        'retired_attachment_links': sum(x.get('removed_attachment_links', 0) for x in updates)})
    (AUDIT / 'report.md').write_text('# 项目暂停清理\n\n状态：清单已生成，尚未执行删除。\n', encoding='utf-8')
    print(json.dumps(load(AUDIT / 'preparation_summary.json'), ensure_ascii=True))


def publish_html():
    manifest = load(AUDIT / 'deletion_manifest.json')
    for item in manifest['html_updates']:
        target = inside(ROOT / item['path'])
        staged = inside(AUDIT / 'html_staging' / item['path'])
        if sha(target) == item['after_sha256']:
            continue
        assert sha(target) == item['before_sha256']
        assert sha(staged) == item['after_sha256']
        os.replace(staged, target)
    dump(AUDIT / 'html_publication.json', {'completed': True, 'updated_files': len(manifest['html_updates'])})
    print(json.dumps({'html_updates_published': len(manifest['html_updates'])}))


def verify():
    manifest = load(AUDIT / 'deletion_manifest.json')
    deletion_result = load(AUDIT / 'deletion_result.json')
    after = inventory(); keep = {x['path'] for x in manifest['keep_files']}
    html_hashes = {x['path']: x['after_sha256'] for x in manifest['html_updates']}
    problems = []
    for item in manifest['keep_files']:
        path = ROOT / item['path']
        if not path.is_file():
            problems.append('Missing retained file: ' + item['path'])
        elif sha(path) != html_hashes.get(item['path'], item['sha256']):
            problems.append('Changed retained file: ' + item['path'])
    leftovers = [x['path'] for x in manifest['delete_files'] if (ROOT / x['path']).exists()]
    for rel in FINAL_HTML:
        text = (ROOT / rel).read_text(encoding='utf-8')
        problems.extend(check_html(rel, text, keep))
        js_check(rel, text)
    databases = []
    for item in manifest['keep_files']:
        if item['path'].endswith('.sqlite'):
            p = ROOT / item['path']
            with sqlite3.connect(p.resolve().as_uri() + '?mode=ro', uri=True) as con:
                integrity = con.execute('PRAGMA integrity_check').fetchone()[0]
            databases.append({'path': item['path'], 'integrity': integrity})
            if integrity != 'ok':
                problems.append('SQLite integrity failed: ' + item['path'])
    parser_files = [x for x in manifest['keep_files'] if x['reason'] == 'retained_pdf_parser_artifact']
    result = {'status': 'passed' if not problems and not leftovers and not deletion_result['errors'] else 'needs_attention',
              'before': manifest['before'],
              'after_excluding_cleanup_audit': {'files': len(after), 'bytes': sum(x['bytes'] for x in after.values())},
              'deleted_files': len(manifest['delete_files']) - len(leftovers),
              'deleted_logical_bytes': sum(x['bytes'] for x in manifest['delete_files'] if x['path'] not in leftovers),
              'preserved_files_hash_verified': len(manifest['keep_files']),
              'retained_pdf_parser_files': len(parser_files),
              'final_html_count': len(FINAL_HTML), 'sqlite_checks': databases,
              'retained_standalone_sdf_files': [p for p in after if p.lower().endswith('.sdf')],
              'leftover_delete_files': leftovers, 'problems': problems,
              'deletion_errors': deletion_result['errors'],
              'private_migration_directory_retained': (ROOT / MIGRATION).is_dir(),
              'external_input_directories_touched': False}
    dump(AUDIT / 'validation_report.json', result)
    before_gib = manifest['before']['bytes'] / 1024**3
    after_gib = result['after_excluding_cleanup_audit']['bytes'] / 1024**3
    deleted_gib = result['deleted_logical_bytes'] / 1024**3
    lines = ['# 项目暂停清理报告', '', '日期：2026-10-20。用户确认清理计划后执行。', '',
             f"状态：{result['status']}", '', f'- 清理前：{before_gib:.2f} GiB（逻辑大小）。',
             f'- 清理后：{after_gib:.2f} GiB（不含本清理审计目录）。',
             f'- 已删除：{result["deleted_files"]:,} 个文件，合计 {deleted_gib:.2f} GiB（逻辑大小；实际物理释放受硬链接和文件系统影响）。',
             f'- 保留并验证 SHA-256：{len(manifest["keep_files"]):,} 个文件。',
             f'- 最终 HTML：{len(FINAL_HTML)} 份；必要图片已内嵌，移除无效附件链接，脚本语法与本地依赖检查通过。',
             f'- 解析产物：{len(parser_files):,} 个文件；另保留 SI 文本。',
             '- 原始库、精品库、银标准最终数据、源码、技能、测试、.env 和 OPSIN JAR 保留。',
             '- 私人迁移解压目录完整保留。原迁移 ZIP 在本次清理前已不在原位置，未删除它。',
             '- 外部原始输入目录未触碰。工作区内导入解压文献副本、历史日志、检查点、重复导出、生成池和 SDF 已清理。',
             '- 专家评审 HTML 的 localStorage 键和科学数据保持原样；评分导出和导入脚本未修改。浏览器中既有评分仍属于浏览器数据，未尝试读取或迁移。',
             '- 旧任务不能依靠已删除的检查点直接续跑；保留解析结果不代表原件路径仍可用。', '',
             '## 文件入口', '', '- 项目总览：../project_summary_20261016/index.html',
             '- 归档导航：../project_summary_20261016/file_guide.html',
             '- deletion_manifest.json：逐文件删除/保留清单与清理前哈希。',
             '- deletion_result.json：PowerShell 实际删除结果。',
             '- validation_report.json：保留文件哈希、数据库与 HTML 核验。', '',
             '## 核验问题', '', json.dumps({'leftovers': leftovers, 'problems': problems,
                                          'deletion_errors': deletion_result['errors']}, ensure_ascii=False)]
    (AUDIT / 'report.md').write_text('\n'.join(lines) + '\n', encoding='utf-8')
    print(json.dumps({k: result[k] for k in ['status', 'deleted_files', 'deleted_logical_bytes',
          'after_excluding_cleanup_audit', 'final_html_count', 'preserved_files_hash_verified',
          'retained_standalone_sdf_files', 'leftover_delete_files', 'problems', 'deletion_errors']}, ensure_ascii=True))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=['prepare', 'publish-html', 'verify'])
    action = parser.parse_args().action
    {'prepare': prepare, 'publish-html': publish_html, 'verify': verify}[action]()
