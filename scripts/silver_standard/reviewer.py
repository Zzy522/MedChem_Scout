"""Local tools for current-model reviewers. No API/model/network calls."""
from pathlib import Path
import argparse
import json
import re
import sys
import unicodedata

sys.stdout.reconfigure(encoding='utf-8')

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'outputs/silver_standard_20261016'
PYTHON='D:/Users/miniconda3/envs/medchem-agent/python.exe'
FIELDS=['metric','value','unit','inequality','binding','target','system','time','method']
IFIELDS=['label','name','aliases','iupac','structure']

def read(p):return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def dump(p,x):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    tmp=p.with_suffix('.tmp');tmp.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf8');tmp.replace(p)
def item(target,paper):
    m=next(r for r in read(OUT/'input_manifest.json') if r['target']==target and str(r['paper'])==str(paper))
    return read(OUT/'sources'/target/(m['article_id']+'.json'))
def normalize(x):
    x=unicodedata.normalize('NFKC',str(x or '')).replace('\u00ad','')
    return re.sub(r'\s+','',re.sub(r'(?<=\w)-\s*\n\s*(?=\w)','',x))
def evidence(d,source,page,quote):
    s=next(s for s in d['sources'] if s['key']==source)
    ps=[p for p in s['pages'] if p['page']==page]
    valid=any(normalize(quote) in normalize(p['text']) for p in ps) and bool(quote.strip())
    return {'source':source,'page':page,'quote':quote,'quote_verified':valid,'file':s['path']}
def blank(d,reviewer):
    oo=[]
    for o in d['observations']:
        f={k:'H' for k in FIELDS}
        for k in ('unit','target','system','time','method'):
            if not o.get(k):f[k]='N'
        oo.append({'observation_id':o['observation_id'],'fields':f,'evidence':[],
                   'human_reasons':{},'missing_fields':{}})
    cc=[]
    for c in d['compounds']:
        f={k:'H' for k in IFIELDS}
        for k in IFIELDS:
            if not c.get('smiles' if k=='structure' else k):f[k]='N'
        cc.append({'compound_id':c['compound_id'],'noise':False,'fields':f,'evidence':[],
                   'human_reasons':{},'additions':{}})
    return {'schema_version':'silver-review-v1','target':d['target'],'article_id':d['article']['article_id'],
            'paper':d['article']['name'],'reviewer':reviewer,'review_method':'current_model_local_sources',
            'coverage':{'main_pages_read':[],'visual_pages':[],'identity_sources_read':[],
                        'gap_check_complete':False},'observations':oo,'identities':cc,'additions':[],
            'new_compounds':[],'human_items':[]}
def save(d,result):
    assert result['article_id']==d['article']['article_id']
    assert {r['observation_id'] for r in result['observations']}=={r['observation_id'] for r in d['observations']}
    assert {r['compound_id'] for r in result['identities']}=={r['compound_id'] for r in d['compounds']}
    assert result['coverage']['gap_check_complete']
    assert set(result['coverage']['main_pages_read'])=={p['page'] for p in d['sources'][0]['pages']}
    for kind in ('observations','identities'):
        for r in result[kind]:
            if r.get('noise'):continue
            assert all(v in {'C','W','H','N'} for v in r['fields'].values())
            if any(v in {'C','W'} for v in r['fields'].values()):
                assert r.get('evidence'), 'source reference needed for C/W'
            for k,v in r['fields'].items():
                if v=='H':assert r.get('human_reasons',{}).get(k), f'H needs reason: {k}'
    dest=OUT/'reviews'/d['target']/(d['article']['article_id']+'.json')
    dump(dest,result)
    return dest
def show(d,mode,start=0,end=0):
    if mode=='main':
        for p in d['sources'][0]['pages']:
            if (not start or p['page']>=start) and (not end or p['page']<=end):
                print('\n=== MAIN PAGE',p['page'],'===\n'+p['text'])
    elif mode=='inventory':
        print(json.dumps({'article':{k:d['article'].get(k) for k in ('name','title','doi','main')},
                          'sources':[{k:s[k] for k in ('key','path','role')} for s in d['sources']],
                          'compounds':[{k:c.get(k) for k in ('compound_id','label','name','aliases','role','iupac','smiles')} for c in d['compounds']],
                          'observations':[{k:o.get(k) for k in ('observation_id','field','labels','value','unit','target','system','time','method','evidence')} for o in d['observations']]},ensure_ascii=False,indent=2))
    elif mode=='compact':
        print('ARTICLE',d['article']['name'],d['article']['title'])
        for s in d['sources']:print('SOURCE',s['key'],s['path'],len(s['pages']))
        print('COMPOUNDS')
        for i,c in enumerate(d['compounds']):print(i,c['compound_id'],json.dumps({k:c.get(k) for k in ('label','name','aliases','role','iupac','smiles')},ensure_ascii=False))
        print('OBSERVATIONS')
        for i,o in enumerate(d['observations']):
            print(i,o['observation_id'],json.dumps({k:o.get(k) for k in ('field','labels','value','unit','target','system','time','method')},ensure_ascii=False),'pages',sorted({e.get('page') for e in o.get('evidence',[]) if isinstance(e.get('page'),int)}))
    elif mode=='metric':
        pat=r'(?i)(?:[ID][Cc]\s*50|[ID][Cc][₅5][₀0]|D\s*max|K\s*[di]|half.max|maximum.degrad|remaining.protein)'
        for p in d['sources'][0]['pages']:
            if re.search(pat,p['text']):print('\n=== MAIN PAGE',p['page'],'===\n'+p['text'])
    elif mode=='snippets':
        pat=r'(?i)(?:\b[ID]\s*C\s*[_]?(?:50|₅₀)|\bD\s*max\b|\bK\s*[di]\b|half.max|maximum.degrad)'
        for p in d['sources'][0]['pages']:
            spans=[]
            for m in re.finditer(pat,p['text']):spans.append((max(0,m.start()-250),min(len(p['text']),m.end()+450)))
            merged=[]
            for st,en in spans:
                if merged and st<=merged[-1][1]:merged[-1]=(merged[-1][0],max(en,merged[-1][1]))
                else:merged.append((st,en))
            print('\n=== MAIN PAGE',p['page'],'===')
            for st,en in merged:print(p['text'][st:en])
    elif mode=='identity':
        for s in d['sources'][1:]:
            print('\n=== SOURCE',s['key'],s['path'],'===')
            for p in s['pages']:
                print('\nPAGE',p['page'],'\n'+p['text'])
    elif mode=='render':
        import fitz
        path=Path(d['sources'][0]['path'])
        doc=fitz.open(path)
        out=OUT/'visual_checks'/d['target']/d['article']['name'];out.mkdir(parents=True,exist_ok=True)
        for page in range(start,end+1 if end else start+1):
            dest=out/f'page_{page}.png'
            doc[page-1].get_pixmap(matrix=fitz.Matrix(1.7,1.7)).save(str(dest))
            print(str(dest))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('target');p.add_argument('paper');p.add_argument('mode',choices=['main','inventory','compact','metric','snippets','identity','render']);p.add_argument('--start',type=int,default=0);p.add_argument('--end',type=int,default=0)
    a=p.parse_args();show(item(a.target,a.paper),a.mode,a.start,a.end)
