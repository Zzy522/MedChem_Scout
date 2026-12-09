"""Assemble local source-review decisions without altering original exports."""
from pathlib import Path
import argparse,copy,csv,hashlib,json,re,sqlite3,sys
from collections import Counter,defaultdict
from reviewer import OUT,ROOT,read,dump,FIELDS,IFIELDS,normalize
sys.stdout.reconfigure(encoding='utf8')
METRICS={'nlrp3':{'IC50','Ki','Kd'},'gspt1':{'DC50','Dmax'}}
LABELS={'C':'正确','W':'错误','H':'需要人看','N':'原字段缺失','A':'补充'}
HASHES={'nlrp3':'8a6301d45cdb412e0191ce7a77e813783402a5521803b8e9e26b1a395fc17726','gspt1':'2e1443a1be132f709f90f92da9f109543f6dd86cf83ca2212e46b018e3fe7c4f'}
def uid(*parts):return hashlib.sha256('|'.join(map(str,parts)).encode()).hexdigest()[:24]
def val(a):return a.get('value') if isinstance(a,dict) else a
def addition_value(k,a):
    if k=='structure' and isinstance(a,dict):return a.get('smiles',a.get('value'))
    return val(a)
def csvout(path,rows,cols=None):
    path.parent.mkdir(parents=True,exist_ok=True)
    if cols is None:cols=list(dict.fromkeys(k for r in rows for k in r))
    with path.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=cols,extrasaction='ignore');w.writeheader()
        for r in rows:w.writerow({k:json.dumps(v,ensure_ascii=False) if isinstance(v,(list,dict)) else v for k,v in r.items()})
def source_ref(ev):return ' | '.join(dict.fromkeys(str(e.get('file',''))+(f"#page={e['page']}" if e.get('page') else '') for e in ev))
def current(o,k):
    if k=='metric':return o.get('field','')
    if k=='binding':return {'labels':o.get('labels',[]),'compound_ids':o.get('compound_ids',[])}
    if k=='inequality':return o.get('inequality') or (re.match(r'^\s*([<>=≤≥~≈∼]+)',str(o.get('value',''))) or ['','='])[1]
    return o.get('smiles' if k=='structure' else k,'')
def evidence_check(d,e):
    source=next((s for s in d['sources'] if s['key']==e.get('source')),None)
    assert source is not None,('unknown source',e)
    if source['pages'] and all(p['page'] is None for p in source['pages']) and e.get('page') is not None:
        e['logical_page_reference']=e['page'];e['page']=None
    assert any(p['page']==e.get('page') for p in source['pages']),('bad page',e)
    if e.get('quote_verified') is True:
        assert any(normalize(e.get('quote','')) in normalize(p['text']) for p in source['pages'] if p['page']==e.get('page')),('invalid verified quote',e)

def assemble(allow_partial=False):
    manifest=read(OUT/'input_manifest.json');missing=[];reviews={};packets={}
    for m in manifest:
        key=(m['target'],m['article_id']);p=OUT/'reviews'/key[0]/(key[1]+'.json')
        if not p.exists():missing.append({'target':key[0],'paper':m['paper'],'article_id':key[1]});continue
        reviews[key]=read(p);packets[key]=read(OUT/'sources'/key[0]/(key[1]+'.json'))
    if missing and not allow_partial:raise SystemExit(f'{len(missing)} articles still unreviewed; not publishing final library.')
    dest=OUT/('draft' if missing else 'deliverables');dest.mkdir(parents=True,exist_ok=True)
    fields=[];humans=[];supplements=[];coverage=[];compoundview=[];quant=[];errors=[];summary={}
    for target in METRICS:
        inp=ROOT/'runs/general_validation/all_papers/deliverables'/target/'knowledge.json'
        assert hashlib.sha256(inp.read_bytes()).hexdigest()==HASHES[target],('input changed',target)
        raw=read(inp);lib=copy.deepcopy(raw)
        byaid={a['article_id']:a for a in lib['articles']};cindex={c['compound_id']:c for c in lib['compounds']};oindex={o['observation_id']:o for o in lib['observations']}
        original_ids=set(cindex);originals={x['compound_id']:x for x in raw['compounds']};originals.update({x['observation_id']:x for x in raw['observations']});objids={o['observation_id'] for o in raw['observations'] if o['field'] in METRICS[target]}
        seen=set();cseen=set();metrics=Counter();addition_count=0;identity_added=0;corestates=Counter()
        for (t,aid),r in reviews.items():
            if t!=target:continue
            d=packets[t,aid];base={'target':t.upper(),'library_target':t.upper(),'paper':r['paper'],'article_id':aid}
            assert r['coverage']['gap_check_complete'] and set(r['coverage']['main_pages_read'])=={p['page'] for p in d['sources'][0]['pages']}
            assert {o['observation_id'] for o in r['observations']}=={o['observation_id'] for o in d['observations']}
            assert {o['compound_id'] for o in r['identities']}=={o['compound_id'] for o in d['compounds']}
            coverage.append(dict(base,main_pages=len(d['sources'][0]['pages']),visual_pages=r['coverage'].get('visual_pages',[]),status='已核验',observations=len(r['observations']),compounds=len(r['identities']),additions=len(r.get('additions',[]))))
            byaid[aid]['objective_audit']={'review_method':r['review_method'],'reviewer':r['reviewer'],'coverage':r['coverage']}
            labels=defaultdict(list)
            for c in lib['compounds']:
                if c['article_id']==aid:
                    for name in [c['label'],c.get('name','')]+c.get('aliases',[]):labels[normalize(name).lower()].append(c['compound_id'])
            for n,nc0 in enumerate(r.get('new_compounds',[])):
                nc=copy.deepcopy(nc0);nc['article_id']=aid;nc.setdefault('compound_id',uid(t,aid,'added-compound',nc['label'],n));nc['status']='added'
                assert nc['compound_id'] not in cindex,('duplicate new compound ID',base,nc['compound_id'])
                for f in ['name','iupac','smiles']:nc.setdefault(f,'')
                nc.setdefault('aliases',[]);nc['objective_audit']={'status':'added','structure_status':'C' if nc['smiles'] else 'H','evidence':nc.get('evidence',[])}
                for e in nc.get('evidence',[]):evidence_check(d,e)
                lib['compounds'].append(nc);cindex[nc['compound_id']]=nc;identity_added+=1
                for name in [nc['label'],nc['name']]+nc['aliases']:labels[normalize(name).lower()].append(nc['compound_id'])
                supplements.append(dict(base,kind='compound',record_id=nc['compound_id'],labels=[nc['label']],field='identity',value={k:nc.get(k) for k in ['name','iupac','smiles']},status='补充',source=source_ref(nc.get('evidence',[]))))
                if not nc['smiles']:humans.append(dict(base,kind='identity',record_id=nc['compound_id'],labels=[nc['label']],field='structure',current='',reason=nc.get('human_reasons',{}).get('structure') or nc.get('human_reason') or '新增化合物尚无已确认结构，需人工识别。',source=source_ref(nc.get('evidence',[]))))
            for row in r['identities']:
                c=cindex[row['compound_id']];cseen.add(c['compound_id']);c['objective_audit']=copy.deepcopy(row)
                for e in row.get('evidence',[]):evidence_check(d,e)
                if row.get('noise'):continue
                for k,s in row['fields'].items():
                    cv=current(c,k);assert s in LABELS
                    fields.append(dict(base,kind='identity',record_id=c['compound_id'],labels=[c['label']],field=k,current=cv,status=LABELS[s],original_present=bool(cv),source_eligible=True,reason=row.get('human_reasons',{}).get(k,'') if s=='H' else '',source=source_ref(row.get('evidence',[]))))
                    if cv:metrics[s]+=1
                    if s=='H':humans.append(dict(fields[-1],reason=row['human_reasons'][k]))
                for k,a in row.get('additions',{}).items():
                    if k not in IFIELDS+['smiles']:continue
                    fk='smiles' if k=='structure' else k;av=addition_value(k,a)
                    ev=a.get('evidence',row.get('evidence',[])) if isinstance(a,dict) else row.get('evidence',[])
                    if isinstance(a,dict) and a.get('status') in ['H','human_review']:
                        humans.append(dict(base,kind='identity',record_id=c['compound_id'],labels=[c['label']],field=k,current=current(originals[c['compound_id']],k),reason=a.get('reason') or a.get('human_reason') or '缺失结构需要人工识别。',source=source_ref(ev)));continue
                    assert av is not None,('missing added value',base,k,a)
                    assert not c.get(fk),('attempt to replace existing identity',aid,c['label'],fk)
                    c[fk]=copy.deepcopy(av);supplements.append(dict(base,kind='identity_field',record_id=c['compound_id'],labels=[c['label']],field=fk,value=av,status='补充',source=source_ref(ev)))
                    for e in a.get('evidence',[]) if isinstance(a,dict) else []:evidence_check(d,e)
            for row in r['observations']:
                o=oindex[row['observation_id']];seen.add(o['observation_id']);o['objective_audit']=copy.deepcopy(row)
                eligible=row.get('source_eligible',True);sf=row['fields'];assert set(FIELDS)<=set(sf)
                for e in row.get('evidence',[]):evidence_check(d,e)
                for k,s in sf.items():
                    cv=current(o,k)
                    present=bool(cv) and s!='N'
                    fields.append(dict(base,kind='observation',record_id=o['observation_id'],labels=o.get('labels',[]),metric=o['field'],field=k,current=cv if present else '',status=LABELS[s],original_present=present,source_eligible=eligible,reason=row.get('human_reasons',{}).get(k,'') if s=='H' else '',source=source_ref(row.get('evidence',[]))))
                    if present and eligible:metrics[s]+=1
                    if s=='H':humans.append(dict(fields[-1],reason=row['human_reasons'][k]))
                for k,a in row.get('missing_fields',{}).items():
                    if k not in FIELDS+['tracer']:continue
                    for e in a.get('evidence',[]) if isinstance(a,dict) else []:evidence_check(d,e);assert e['source']=='MAIN',('SI activity metadata addition',base,k)
                    if not o.get(k):o[k]=copy.deepcopy(val(a))
                    supplements.append(dict(base,kind='observation_field',record_id=o['observation_id'],labels=o.get('labels',[]),field=k,value=val(a),status='补充',source=source_ref(a.get('evidence',row.get('evidence',[])) if isinstance(a,dict) else row.get('evidence',[]))))
                core=['metric','value','unit','inequality','binding']
                state='excluded_SI' if not eligible else 'W' if any(sf.get(k)=='W' for k in core) else 'H' if any(sf.get(k)=='H' for k in core) else 'C'
                corestates[state]+=1
                if state=='C':
                    v=copy.deepcopy(o)
                    for k in ['target','system','time','method']:
                        if sf[k] in ['H','W']:v[k]=''
                    v['source_eligible']=True;v['verification_status']='verified';v['verified_evidence']=row.get('evidence',[]);quant.append(dict(base,**{k:v.get(k) for k in ['observation_id','compound_ids','labels','field','value','unit','target','system','time','method','secondary_target']},status='正确',field_statuses=sf,evidence=v['verified_evidence']))
            for n,addition in enumerate(r.get('additions',[])):
                a=copy.deepcopy(addition);assert a['field'] in METRICS[t]
                assert a.get('evidence'),('missing added evidence',base,a)
                for e in a['evidence']:evidence_check(d,e);assert e['source']=='MAIN',('SI activity addition',base,a)
                ids=[];unresolved=[]
                for lab in a.get('labels',[]):
                    found=list(dict.fromkeys(labels.get(normalize(lab).lower(),[])))
                    if not found:unresolved.append(lab)
                    ids.extend(found)
                a['article_id']=aid;a['observation_id']=uid(t,aid,'added-observation',n,a['field'],a['labels']);a['compound_ids']=list(dict.fromkeys(ids));a['derivation']='source_review_added';a['entry_origin']='added'
                a['objective_audit']={'status':a.get('status','added'),'source_eligible':True,'binding_unresolved':unresolved,'evidence':a['evidence']}
                if unresolved:errors.append(dict(base,error='unresolved_added_binding',labels=unresolved,record_id=a['observation_id']))
                lib['observations'].append(a);addition_count+=1
                supplements.append(dict(base,kind='observation',record_id=a['observation_id'],labels=a['labels'],field=a['field'],value=a['value'],unit=a.get('unit',''),target_name=a.get('target',''),status='补充',review_status='需要人看' if a.get('human_reason') or a.get('status') in ['H','human_review'] else '已确认',source=source_ref(a['evidence'])))
                if a.get('human_reason') or a.get('status') in ['H','human_review']:humans.append(dict(base,kind='observation',record_id=a['observation_id'],labels=a['labels'],field='value',current=a['value'],reason=a.get('human_reason','需人工确认新增数据。'),source=source_ref(a['evidence'])))
                elif not unresolved:quant.append(dict(base,**{k:a.get(k) for k in ['observation_id','compound_ids','labels','field','value','unit','target','system','time','method','secondary_target','reported_scale','reported_value','conversion']},status='补充',evidence=a['evidence']))
            for h in r.get('human_items',[]):
                hh=copy.deepcopy(h)
                if hh.get('kind') in ['scope','duplicate_identity']:continue
                cid=hh.get('compound_id','');oid=hh.get('observation_id','')
                if not cid and not oid:
                    hl=hh.get('labels') or ([hh['label']] if hh.get('label') else [])
                    found=list(dict.fromkeys(i for lab in hl for i in labels.get(normalize(lab).lower(),[])))
                    if len(found)==1:cid=found[0]
                rec=originals.get(cid) or originals.get(oid) or cindex.get(cid) or {}
                labs=hh.get('labels') or ([hh['label']] if hh.get('label') else ([rec['label']] if rec.get('label') else rec.get('labels',[])))
                ev=hh.get('evidence',[])
                if not ev and cid:ev=next((x.get('evidence',[]) for x in r['identities'] if x['compound_id']==cid),[])
                f=hh.get('field','binding')
                cv=hh.get('current',hh.get('current_value',current(rec,f) if rec else ''))
                hs=hh.get('source',d['sources'][0]['path']);hs=next((s['path'] for s in d['sources'] if s['key']==hs),hs)
                hs=str(hs)+(f"#page={hh['page']}" if hh.get('page') else '')
                humans.append(dict(base,kind=hh.get('kind','human_item'),record_id=cid or oid,labels=labs,field=f,current=cv,reason=hh['reason'],source=hs if hh.get('source') or hh.get('page') else source_ref(ev) or hs))
        # SAR and all unselected observations must remain byte-equivalent as JSON values.
        assert lib['sar_statements']==raw['sar_statements']
        assert [o for o in lib['observations'] if o['field'] not in METRICS[target]]==[o for o in raw['observations'] if o['field'] not in METRICS[target]]
        for a,old in zip(lib['articles'],raw['articles']):assert {k:v for k,v in a.items() if k!='objective_audit'}==old
        # Every populated source field is immutable, including wrong objective values.
        for table,key in [('compounds','compound_id'),('observations','observation_id')]:
            oldindex={x[key]:x for x in raw[table]}
            for rec in lib[table]:
                if rec[key] not in oldindex:continue
                for k,v in oldindex[rec[key]].items():
                    if v not in ['',None,[],{}]:assert rec.get(k)==v,('changed original field',target,rec[key],k)
        if not missing:assert seen==objids and cseen==original_ids,(target,'coverage mismatch',len(seen),len(objids))
        assert len({o['observation_id'] for o in lib['observations']})==len(lib['observations'])
        assert len({o['compound_id'] for o in lib['compounds']})==len(lib['compounds'])
        for c in lib['compounds']:
            audit=c.get('objective_audit',{});structure_status=audit.get('fields',{}).get('structure')
            added_structure=bool(audit.get('additions',{}).get('smiles')) or bool(addition_value('structure',audit.get('additions',{}).get('structure',{}))) or c.get('status')=='added' and bool(c.get('smiles'))
            usable=structure_status=='C' or added_structure
            if audit.get('noise'):usable=False
            compoundview.append({'target':target.upper(),'library_target':target.upper(),'article_id':c['article_id'],'compound_id':c['compound_id'],'label':c['label'],'name':c.get('name',''),'aliases':c.get('aliases',[]),'iupac':c.get('iupac',''),'smiles':c.get('smiles',''),'noise':bool(audit.get('noise')),'verified_structure':usable,'status':'补充' if c.get('status')=='added' else '已核验' if audit else '待核验'})
        lib['silver_standard']={'schema_version':'silver-standard-v1','complete':not missing,'scope':sorted(METRICS[target]),'activity_source_policy':'main_article_only; embedded supplementary sections excluded','existing_values_policy':'retain and label C/W/H/N; only empty fields supplemented','subjective_fields_policy':'unchanged, not audited, excluded from accuracy','review_method':'current_model_local_sources','input_sha256':HASHES[target]}
        dump(dest/target/'silver_knowledge.json',lib)
        summary[target]={'articles':len(raw['articles']),'reviewed_articles':sum(t==target for t,aid in reviews),'original_compound_article_records':len(raw['compounds']),'original_objective_observations':len(objids),'added_compound_article_records':identity_added,'added_objective_observations':addition_count,'existing_objective_observation_core_status':dict(corestates),'existing_nonempty_objective_field_status':dict(metrics),'existing_nonempty_field_accuracy_decidable_only':round(metrics['C']/(metrics['C']+metrics['W']),6) if metrics['C']+metrics['W'] else None}
    # Deduplicate exact human queue rows, retaining every distinct reason/current value.
    unique={json.dumps(h,sort_keys=True,ensure_ascii=False,default=str):h for h in humans};humans=list(unique.values())
    breakdown=[]
    for (t,kind,f),rows in __import__('itertools').groupby(sorted(fields,key=lambda x:(x['target'],x['kind'],x['field'])),key=lambda x:(x['target'],x['kind'],x['field'])):
        cc=Counter(x['status'] for x in rows if x['original_present'] and x['source_eligible']);den=cc['正确']+cc['错误']
        breakdown.append({'target':t,'kind':kind,'field':f,'correct':cc['正确'],'wrong':cc['错误'],'human':cc['需要人看'],'decidable_denominator':den,'accuracy_decidable_only':round(cc['正确']/den,6) if den else None})
    dump(dest/'summary.json',{'complete':not missing,'reviewed_articles':len(reviews),'total_articles':len(manifest),'targets':summary,'missing_articles':missing,'human_review_items':len(humans),'assembly_errors':errors,'accuracy_by_kind_and_field':breakdown})
    for q in quant:q['value_type']='quantitative' if re.match(r'^\s*[<>=≤≥~≈∼]*\s*[-+]?(?:\d|\.\d)',str(q.get('value',''))) else 'nonquantitative_report'
    dump(dest/'human_review.json',humans);dump(dest/'supplements.json',supplements);dump(dest/'verified_observations.json',quant)
    csvout(dest/'objective_field_audit.csv',fields);csvout(dest/'human_review.csv',humans);csvout(dest/'supplements.csv',supplements);csvout(dest/'article_coverage.csv',coverage);csvout(dest/'compounds.csv',compoundview);csvout(dest/'verified_observations.csv',quant)
    csvout(dest/'accuracy_by_field.csv',breakdown)
    verified_c={c['compound_id']:c for c in compoundview if c['verified_structure']}
    paired=[]
    for o in quant:
        if o['value_type']!='quantitative' or not o.get('unit') or not o.get('target'):continue
        for cid in o['compound_ids']:
            if cid in verified_c:
                paired.append(dict(o,compound_id=cid,compound_label=verified_c[cid]['label'],smiles=verified_c[cid]['smiles']))
    dump(dest/'verified_structure_activity.json',paired);csvout(dest/'verified_structure_activity.csv',paired)
    # CSV/JSON are the interchange files; SQLite provides searchable tables with full payloads.
    db=dest/'silver_standard.sqlite'
    if db.exists():db.unlink()
    with sqlite3.connect(db) as conn:
        for table,rows in [('objective_field_audit',fields),('human_review',humans),('supplements',supplements),('compounds',compoundview),('verified_observations',quant),('verified_structure_activity',paired),('article_coverage',coverage)]:
            conn.execute(f'CREATE TABLE {table} (id INTEGER PRIMARY KEY, target TEXT, article_id TEXT, payload TEXT NOT NULL)')
            conn.executemany(f'INSERT INTO {table} (target,article_id,payload) VALUES (?,?,?)',[(r.get('library_target',r.get('target')),r.get('article_id'),json.dumps(r,ensure_ascii=False)) for r in rows])
            conn.execute(f'CREATE INDEX idx_{table}_article ON {table}(target,article_id)')
    if errors:dump(dest/'assembly_errors.json',errors)
    print(json.dumps({'destination':str(dest),'reviewed':len(reviews),'missing':len(missing),'errors':errors,'targets':summary},ensure_ascii=False))
    return dest
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--allow-partial',action='store_true');args=p.parse_args();assemble(args.allow_partial)
