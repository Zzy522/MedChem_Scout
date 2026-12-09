"""Keep every structure candidate; CSV is evidence, not an authority override."""
from copy import deepcopy
from pathlib import Path
import csv, io, json, re
from rdkit import Chem

def canonical(value):
    try:
        mol=Chem.MolFromSmiles(str(value or '').strip())
        return Chem.MolToSmiles(mol,canonical=True,isomericSmiles=True) if mol else ''
    except Exception:return ''

def key(value):
    return re.sub(r'[\s_-]+','',str(value or '').strip()) # preserve 1a versus 1A

class Bindings(dict):
    def __init__(self):super().__init__();self.records=[];self.issues=[]

def load_csv(directory,llm_client=None,debug_output=None):
    from medchem_scout.pipelines.full_from_parse import _detect_csv_header_v2,_llm_detect_csv_columns
    result=Bindings()
    paths=[Path(p) for p in directory] if isinstance(directory,(list,tuple)) else sorted(Path(directory).glob('*.csv'))
    for path in paths:
        text=None
        for enc in ('utf-8-sig','gbk','latin-1'):
            try:text=path.read_text(encoding=enc);break
            except (UnicodeError,OSError):continue
        if not text:continue
        delimiter='\t' if text[:2048].count('\t')>=text[:2048].count(',') else ','
        rows=list(csv.reader(io.StringIO(text),delimiter=delimiter));mapping=None
        for i,row in enumerate(rows[:8]):
            cols=_detect_csv_header_v2(row)
            if cols:mapping=(*cols,i+1);break
        if mapping is None and llm_client:
            found=_llm_detect_csv_columns(text,llm_client)
            if found:mapping=(found['name_col'],found['smiles_col'],found['data_start'])
        if mapping is None:
            result.issues.append({'file':str(path),'reason':'structure_columns_not_identified'});continue
        ni,si,start=mapping
        if min(ni,si,start)<0:continue
        for row_number,row in enumerate(rows[start:],start+1):
            if len(row)<=max(ni,si) or not row[ni].strip() or not row[si].strip():continue
            label=row[ni].strip();raw=row[si].strip();smi=canonical(raw)
            result.records.append({'label':label,'source':'csv','smiles':raw,'canonical_smiles':smi,
                'file':str(path.resolve()),'row':row_number,'validation':{'valid_smiles':bool(smi)},'confidence':'unverified_source'})
            result[label]=smi or raw;result[key(label)]=smi or raw
    if debug_output:
        from medchem_scout.core.checkpoints import atomic_json
        atomic_json(Path(debug_output),{'records':result.records,'issues':result.issues})
    return result

def add_candidate(compound,candidate):
    c=deepcopy(candidate)
    raw=c.get('smiles') or c.get('input_smiles') or c.get('canonical_smiles') or ''
    c.setdefault('smiles',raw);c.setdefault('canonical_smiles',canonical(raw));c.setdefault('source','unknown')
    items=compound.setdefault('structure_candidates',[])
    if c not in items:items.append(c)

def reconcile(compound,csv_records=()):
    c=deepcopy(compound)
    if 'smiles_before_csv' not in c or not c.get('smiles_status'):
        c['smiles_before_csv']=c.get('smiles','')
        c['verification_before_csv']=deepcopy(c.get('verification',{}))
    prior=c['smiles_before_csv'];prior_canon=canonical(prior)
    if prior:
        add_candidate(c,{'source':c.get('verification_before_csv',{}).get('method') or 'extracted',
            'smiles':prior,'validation':c.get('verification_before_csv',{}),'stage':'before_csv'})
    for record in csv_records:add_candidate(c,record)
    csvs=[r for r in c.get('structure_candidates',[]) if r['source']=='csv']
    valid={r['canonical_smiles'] for r in csvs if r.get('canonical_smiles')}
    invalid=any(not r.get('canonical_smiles') for r in csvs)
    conflict=len(valid)>1 or bool(prior_canon and any(s!=prior_canon for s in valid))
    flags=set(c.get('review_flags',[]))
    if conflict:flags.add('csv_structure_conflict')
    if invalid:flags.add('invalid_csv_smiles')
    if conflict or invalid:
        c['smiles']='';c['smiles_status']='conflict' if conflict else 'invalid_csv'
        c['verification']={**c.get('verification',{}),'status':'Review-Required','method':'csv_cross_check'}
    elif valid:
        c['smiles']=next(iter(valid));c['smiles_status']='cross_source_agreement' if prior_canon else 'csv_only_unverified'
        if not prior_canon:
            flags.add('csv_only_unverified')
            c['verification']={**c.get('verification',{}),'status':'Uncorroborated','method':'csv_only'}
    else:c.setdefault('smiles_status','extracted' if prior_canon else 'missing')
    c['review_flags']=sorted(flags)
    c['smiles_by_source']={}
    for row in c.get('structure_candidates',[]):
        c['smiles_by_source'].setdefault(row['source'],[])
        value=row.get('canonical_smiles') or row.get('smiles','')
        if value not in c['smiles_by_source'][row['source']]:c['smiles_by_source'][row['source']].append(value)
    return c

def apply_csv(compounds,bindings):
    result=[];conflicts=0;matched=0
    records=getattr(bindings,'records',None)
    if records is None:records=[{'label':k,'source':'csv','smiles':v,'canonical_smiles':canonical(v)} for k,v in bindings.items()]
    # Normalised matches must remain unique across compounds.
    def labels_for(c):
        labels={str(c.get(k,'')) for k in ('compound_id','compound_name')}-{''}
        labels|={str(a.get('compound_name','')) for a in c.get('activities',[]) if isinstance(a,dict)}-{''}
        labels|={v[6:] for v in list(labels) if v.startswith('NAME::')}
        return labels
    owners={}
    for i,c in enumerate(compounds):
        for label in labels_for(c):
            if label:owners.setdefault(key(label),set()).add(i)
    for i,original in enumerate(compounds):
        c=deepcopy(original);labels=labels_for(c)
        rows=[]
        for record in records:
            label=record['label']
            if label in labels:rows.append(record)
            elif any(key(label)==key(v) for v in labels):
                if owners.get(key(label),{i})=={i}:rows.append(record)
                else:c.setdefault('review_flags',[]).append('ambiguous_csv_binding')
        if rows:matched+=1
        c=reconcile(c,rows);conflicts+=c['smiles_status']=='conflict';result.append(c)
    return result,{'stage':'csv_cross_check','matched':matched,'conflicts':conflicts,'overridden':0,'csv_entries':len(records)}

def enrich_payload(payload,steps):
    from medchem_scout.core.checkpoints import read_json
    staged=read_json(Path(steps)/'final_structure_resolution_from_parse.json',{})
    records=staged.get('records',[])
    for i,c in enumerate(payload.get('compounds',[])):
        if c.get('smiles') and c.get('smiles_before_csv') and canonical(c['smiles'])!=canonical(c['smiles_before_csv']):
            add_candidate(c,{'source':c.get('verification',{}).get('method') or 'backfill',
                'smiles':c['smiles'],'validation':c.get('verification',{}),'stage':'after_backfill'})
        for rec in records:
            if str(rec.get('compound_id',''))!=str(c.get('compound_id','')):continue
            for item in rec.get('candidates',[]):add_candidate(c,{**item,'iupac':rec.get('iupac_name',''),'page':rec.get('page_index'),'iupac_source':rec.get('iupac_source','')})
            c.setdefault('structure_resolution_history',[]).append(rec)
        # Preserve backfill if there was no earlier structure and no CSV conflict.
        if c.get('smiles') and not c.get('smiles_before_csv') and c.get('smiles_status')=='missing':
            c['smiles_before_csv']=c['smiles'];c['verification_before_csv']=deepcopy(c.get('verification',{}))
        payload['compounds'][i]=reconcile(c)
    return payload
