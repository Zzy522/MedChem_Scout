"""Post-run consistency checks; these do not estimate expert extraction recall."""
from pathlib import Path
from collections import Counter
import csv,json,re,sqlite3
from medchem_scout.core.checkpoints import read_json,atomic_json,atomic_bytes


def audit_run(root):
    root=Path(root);state=read_json(root/'state.json',{});manifest=read_json(root/'export_manifest.json',{})
    if 'knowledge.json' not in manifest.get('files',{}):return {'status':'failed','issues':['No knowledge export'],'run':str(root)}
    data=read_json(root/manifest['files']['knowledge.json']);issues=[]
    articles={a['article_id']:a for a in data['articles']};compounds={c['compound_id']:c for c in data['compounds']}
    evidence={e['evidence_id']:e for e in data['evidence']};cjk=re.compile(r'[\u3400-\u9fff]')
    for table,idcol in [('articles','article_id'),('compounds','compound_id'),('observations','observation_id'),('sar_statements','statement_id'),('evidence','evidence_id')]:
        if len({r[idcol] for r in data[table]})!=len(data[table]):issues.append('Duplicate IDs: '+table)
    for c in data['compounds']:
        if c['article_id'] not in articles:issues.append('Orphan compound: '+c['compound_id'])
        if c['smiles'] and 'structure_conflict' in c['review_flags']:issues.append('Unresolved conflict exported as accepted structure: '+c['compound_id'])
    for r in data['observations']:
        if r['article_id'] not in articles:issues.append('Orphan observation: '+r['observation_id'])
        if not r['evidence_ids'] or any(e not in evidence for e in r['evidence_ids']):issues.append('Missing evidence: '+r['observation_id'])
        if r['scope']=='article' and r['compound_ids']:issues.append('Article statement copied to compounds: '+r['observation_id'])
        if r['scope']=='compound' and not r['compound_ids']:issues.append('Unbound compound observation: '+r['observation_id'])
        for cid in r['compound_ids']:
            if cid not in compounds or compounds[cid]['article_id']!=r['article_id']:issues.append('Invalid compound binding: '+r['observation_id'])
        for key in ['value','unit','target','system','time','method','series','statement','design_summary']:
            if cjk.search(str(r.get(key,''))):issues.append('Non-English generated content: '+r['observation_id']+':'+key)
    reviews=[a for a in articles.values() if a['status']=='skipped_review']
    if any(c['article_id'] in {a['article_id'] for a in reviews} for c in compounds.values()):issues.append('Review articles have extracted compounds')
    for a in articles.values():
        if any(s.get('ocr_used') for s in a.get('si_status',[])):issues.append('SI OCR used: '+a['article_id'])
    con=sqlite3.connect(root/manifest['files']['knowledge.sqlite'])
    try:
        if con.execute('PRAGMA integrity_check').fetchone()[0]!='ok' or con.execute('PRAGMA foreign_key_check').fetchall():issues.append('SQLite integrity failure')
        for name in ['articles','compounds','observations','sar_statements','evidence','review_queue']:
            try:
                if con.execute(f'SELECT COUNT(*) FROM {name}').fetchone()[0]!=len(data[name]):issues.append('SQLite row count mismatch: '+name)
            except sqlite3.OperationalError:issues.append('Missing SQLite table: '+name)
    finally:con.close()
    import openpyxl
    book=openpyxl.load_workbook(root/manifest['files']['knowledge.xlsx'],read_only=True,data_only=True)
    try:
        for name in ['articles','compounds','observations','sar_statements','evidence','review_queue']:
            if sum(1 for _ in book[name].iter_rows())!=len(data[name])+1:issues.append('Workbook row count mismatch: '+name)
            with (root/manifest['files'][name+'.csv']).open(encoding='utf-8-sig',newline='') as stream:
                if sum(1 for _ in csv.DictReader(stream))!=len(data[name]):issues.append('CSV row count mismatch: '+name)
    finally:book.close()
    completed=[a for a in articles.values() if a['status'] in {'completed','completed_with_review'}]
    target=read_json(root/'config.json',{}).get('target')
    if target and len(completed)!=target:issues.append(f'Research quota not reached: {len(completed)}/{target}')
    config=read_json(root/'config.json',{})
    if config.get('all_papers'):
        ready={g['article_id'] for g in config['groups'] if g['status']=='ready'}
        if ready-set(articles):issues.append('Unfinished valid articles: '+str(len(ready-set(articles))))
        for task in state.get('tasks',{}).values():
            if task.get('status') in {'running','failed','paused','needs_classification_review'}:issues.append('Unfinished article: '+task.get('name',''))
    metrics=Counter(r['field'] for r in data['observations'])
    measurements={f['name'] for f in data['profile']['fields'] if f['type']=='measurement'}
    if any(r['field'] in measurements for r in data['sar_statements']):issues.append('Measurement included in text-statement table')
    audit={'status':'passed' if not issues else 'needs_attention','run':str(root.resolve()),'issues':issues,
        'research_articles':len(completed),'target':target,'skipped_reviews':len(reviews),'counts':manifest['counts'],
        'accepted_structures':sum(bool(c['smiles']) for c in compounds.values()),'metrics':dict(metrics),
        'selected_article_names':[a['name'] for a in completed],'review_article_names':[a['name'] for a in reviews],
        'note':'Consistency checks passed is not a measured extraction accuracy or recall. Review flags require domain review.'}
    atomic_json(root/'quality_audit.json',audit)
    return audit


def publish_bundle(root,destination):
    root=Path(root);destination=Path(destination);manifest=read_json(root/'export_manifest.json')
    for name,path in manifest['files'].items():atomic_bytes(destination/name,(root/path).read_bytes())
    if (root/'quality_audit.json').exists():atomic_bytes(destination/'quality_audit.json',(root/'quality_audit.json').read_bytes())
    atomic_json(destination/'source_manifest.json',{'run':str(root.resolve()),'generation':manifest['generation'],'counts':manifest['counts']})
