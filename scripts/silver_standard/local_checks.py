"""Local graph checks and explicitly authorized name-only PubChem lookups."""
from __future__ import annotations
import argparse
from collections import Counter
from pathlib import Path
import re
import subprocess
import sys
import time
from urllib.parse import quote
import requests

sys.path.insert(0, str(Path(__file__).resolve().parent))
from audit import ROOT, BASE, OUT, METRICS, read, dump, norm, Chem, rdMolStandardize


def graph(smiles, parent=False, stereo=True):
    m = Chem.MolFromSmiles(smiles or '')
    if m is None or not m.GetNumAtoms() or any(a.GetAtomicNum() == 0 for a in m.GetAtoms()):
        return ''
    if parent:
        m = rdMolStandardize.Uncharger().uncharge(rdMolStandardize.FragmentParent(rdMolStandardize.Cleanup(m)))
    return Chem.MolToSmiles(m, canonical=True, isomericSmiles=stereo)


def compare(a, b):
    ga, gb = graph(a), graph(b)
    if not ga or not gb:
        return 'unresolved'
    if ga == gb:
        return 'exact_graph'
    if graph(a, parent=True) == graph(b, parent=True):
        return 'parent_graph_only'
    if graph(a, parent=True, stereo=False) == graph(b, parent=True, stereo=False):
        return 'stereochemistry_or_isotope_difference'
    return 'different_connectivity'


def dataset_compounds():
    return [(t, c) for t in METRICS for c in read(BASE/'deliverables'/t/'knowledge.json')['compounds']]


def opsin():
    names = sorted({c.get('iupac') for _, c in dataset_compounds() if c.get('iupac')})
    folder = OUT / 'local_checks'
    folder.mkdir(parents=True, exist_ok=True)
    inp, output = folder/'opsin_names.txt', folder/'opsin_structures.smi'
    inp.write_text('\n'.join(re.sub(r'\s+', ' ', n).strip() for n in names)+'\n', encoding='utf-8')
    java = Path(sys.executable).parent/'Library/bin/java.exe'
    if not java.exists():
        java = 'java'
    result = subprocess.run([str(java), '-jar', str(ROOT/'opsin-cli-2.9.0-jar-with-dependencies.jar'), '-osmi', str(inp), str(output)], capture_output=True, timeout=300)
    if result.returncode or not output.exists():
        raise RuntimeError('OPSIN failed: '+result.stderr.decode(errors='replace')[-300:])
    lines = output.read_text(encoding='utf-8').splitlines()
    if len(lines) != len(names):
        raise RuntimeError(f'OPSIN alignment failure: {len(lines)} != {len(names)}')
    mapping = dict(zip(names, lines))
    dump(folder/'opsin_names.json', mapping)
    rows = []
    for target, c in dataset_compounds():
        smi = mapping.get(c.get('iupac'), '')
        rows.append({'target': target, 'article_id': c['article_id'], 'compound_id': c['compound_id'],
                     'current_iupac': c.get('iupac', ''), 'current_smiles': c.get('smiles', ''),
                     'opsin_smiles': smi, 'comparison': compare(c.get('smiles'), smi) if smi else 'no_resolved_name',
                     'current_structure_parseable': bool(graph(c.get('smiles')))})
    dump(folder/'structure_checks.json', rows)
    print(Counter(r['comparison'] for r in rows), flush=True)


def query_names():
    names = set()
    for _, c in dataset_compounds():
        # Never send arbitrary paper contents, SMILES, or source metadata.
        # Bare labels/letter-number analogues are intentionally not searched.
        for name in [c.get('name', '')] + c.get('aliases', []):
            name = str(name).strip()
            if len(name) < 4 or len(name) > 100 or not re.search('[A-Za-z]{4}', name):
                continue
            if re.search(r'(?i)^(?:compound|analogue|analog|series|control|probe)\s', name):
                continue
            if name in {'DMSO', 'vehicle', 'Vehicle', 'ATP', 'LPS'}:
                continue
            # Generic substituent descriptions are not unambiguous drug names.
            if name.count(' ') > 5 or any(x in name for x in ('/', ';', '\n')):
                continue
            names.add(name)
    return sorted(names)


def pubchem(limit=0):
    folder = OUT/'pubchem'
    folder.mkdir(parents=True, exist_ok=True)
    names = query_names()
    dump(folder/'query_names.json', names)
    session = requests.Session()
    session.trust_env = False
    if limit:
        names = names[:limit]
    done = 0
    for name in names:
        from hashlib import sha256
        path = folder/(sha256(name.encode()).hexdigest()[:20]+'.json')
        if path.exists() and read(path).get('http_status') in (200, 404):
            continue
        url = 'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/'+quote(name, safe='')+'/property/SMILES,ConnectivitySMILES,IUPACName,InChIKey,MolecularFormula/JSON'
        result = {'query_name': name, 'url': url, 'queried_at_unix': time.time()}
        for attempt in range(3):
            try:
                response = session.get(url, timeout=25)
                result['http_status'] = response.status_code
                result['properties'] = response.json().get('PropertyTable', {}).get('Properties', [])
                if response.status_code in (200, 404):
                    break
            except Exception as exc:
                result['error'] = type(exc).__name__
            time.sleep(1+attempt)
        dump(path, result)
        done += 1
        if done % 20 == 0:
            print(f'PubChem queried {done}; last HTTP {result.get("http_status")}', flush=True)
        time.sleep(.25)
    print(f'PubChem complete: {len(names)} query names', flush=True)


def evidence_inventory():
    rows=[]
    for t in METRICS:
        d=read(BASE/'deliverables'/t/'knowledge.json')
        for a in d['articles']:
            source=read(OUT/'sources'/t/(a['article_id']+'.json'))
            main=source['sources'][0]
            for o in source['observations']:
                exact=[]
                for e in o.get('evidence', []):
                    page=e.get('page')
                    if e.get('role')=='main' and isinstance(page,int) and 1<=page<=len(main['pages']):
                        if norm(e.get('quote')) and norm(e['quote']) in norm(main['pages'][page-1]['text']):
                            exact.append(page)
                rows.append({'target':t,'article_id':a['article_id'],'observation_id':o['observation_id'],
                             'field':o['field'],'labels':o.get('labels'), 'value':o.get('value'),
                             'native_pdf_quote_pages':sorted(set(exact))})
    dump(OUT/'local_checks/activity_evidence_inventory.json',rows)
    print({'observations':len(rows),'native_source_quote_matches':sum(bool(r['native_pdf_quote_pages']) for r in rows)},flush=True)


def assemble():
    """Export factual local checks, explicitly not semantic source verdicts."""
    import csv
    from collections import defaultdict
    pcs=[]
    for p in (OUT/'pubchem').glob('*.json'):
        if p.name != 'query_names.json':
            pcs.append(read(p))
    pc_by_name={p['query_name']:p for p in pcs}
    structures={(r['target'],r['compound_id']):r for r in read(OUT/'local_checks/structure_checks.json')}
    rows=[]
    anomaly=[]
    for target,c in dataset_compounds():
        base={'target':target,'article_id':c['article_id'],'compound_id':c['compound_id'],
              'label':c['label'],'name':c.get('name',''),'current_iupac':c.get('iupac',''),
              'current_smiles':c.get('smiles','')}
        s=structures[(target,c['compound_id'])]
        matches=[]
        for name in [c.get('name','')]+c.get('aliases',[]):
            hit=pc_by_name.get(name,{})
            props=hit.get('properties',[])
            if len(props)==1:
                prop=props[0]
                matches.append({'query_name':name,'cid':prop.get('CID'),'pubchem_smiles':prop.get('SMILES',''),
                                'comparison':compare(c.get('smiles'),prop.get('SMILES','')),
                                'url':hit['url']})
        rows.append({**base,'opsin_comparison':s['comparison'],'opsin_smiles':s['opsin_smiles'],
                     'pubchem_candidates':matches,'source_identity_verdict':'pending_source_audit'})
        if c.get('iupac') and len(Chem.GetMolFrags(Chem.MolFromSmiles(s['opsin_smiles'])))>1 if s.get('opsin_smiles') and Chem.MolFromSmiles(s['opsin_smiles']) else False:
            # Multi-component name is not automatically an error: salts exist.
            if '\n' in c.get('iupac',''):
                anomaly.append({**base,'status':'需要人看','reason':'当前 IUPAC 含多个换行名称，解析得到多个不相连片段；需确认名称是否错误合并。'})
    dump(OUT/'local_checks/compound_prechecks.json',rows)
    dump(OUT/'local_checks/identity_anomalies.json',anomaly)
    for name,records in [('compound_prechecks',rows),('identity_anomalies',anomaly),('activity_evidence_inventory',read(OUT/'local_checks/activity_evidence_inventory.json'))]:
        if not records:
            continue
        columns=list(dict.fromkeys(k for r in records for k in r))
        with (OUT/'local_checks'/(name+'.csv')).open('w',encoding='utf-8-sig',newline='') as f:
            w=csv.DictWriter(f,fieldnames=columns)
            w.writeheader()
            for r in records:
                w.writerow({k:__import__('json').dumps(v,ensure_ascii=False) if isinstance(v,(dict,list)) else v for k,v in r.items()})
    summary={'stage':'local_prechecks_only_not_final_silver_standard',
             'articles':len(read(OUT/'input_manifest.json')),
             'main_pdf_pages':sum(r['main_pages'] for r in read(OUT/'input_manifest.json')),
             'compound_records':len(rows),'graph_comparison':dict(Counter(r['opsin_comparison'] for r in rows)),
             'pubchem_query_names':len(read(OUT/'pubchem/query_names.json')),'pubchem_queries_completed':len(pcs),
             'pubchem_http':dict(Counter(str(r.get('http_status','error')) for r in pcs)),
             'compounds_with_pubchem_candidate':sum(bool(r['pubchem_candidates']) for r in rows),
             'semantic_activity_and_identity_audit':'pending; external model transmission not authorized',
             'original_inputs_unchanged':{t:__import__('hashlib').sha256((BASE/'deliverables'/t/'knowledge.json').read_bytes()).hexdigest() for t in METRICS}}
    dump(OUT/'local_precheck_summary.json',summary)
    print(__import__('json').dumps(summary,ensure_ascii=False),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('action',choices=['opsin','pubchem','evidence','assemble'])
    p.add_argument('--limit',type=int,default=0)
    a=p.parse_args()
    if a.action=='opsin':opsin()
    elif a.action=='pubchem':pubchem(a.limit)
    elif a.action=='evidence':evidence_inventory()
    else:assemble()
