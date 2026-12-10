"""Consistent JSON/SQLite/CSV/XLSX generations, published by a final manifest."""
from pathlib import Path
import csv,io,json,sqlite3,uuid,zipfile
from xml.sax.saxutils import escape
from medchem_scout.core.checkpoints import atomic_json,atomic_bytes,read_json,digest
from copy import deepcopy
from medchem_scout.general.measurements import normalize_results


def cell(value):
    return json.dumps(value,ensure_ascii=False) if isinstance(value,(dict,list)) else '' if value is None else str(value)


def table_bytes(rows,columns):
    buf=io.StringIO(newline='');writer=csv.DictWriter(buf,fieldnames=columns,lineterminator='\n',extrasaction='ignore');writer.writeheader()
    for row in rows:writer.writerow({k:cell(row.get(k,'')) for k in columns})
    return buf.getvalue().encode('utf-8-sig')


def workbook(tables):
    """Dependency-free workbook; all source values are literal strings, never formulas."""
    output=io.BytesIO();ns='http://schemas.openxmlformats.org/spreadsheetml/2006/main'
    with zipfile.ZipFile(output,'w',zipfile.ZIP_DEFLATED) as z:
        types=['<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>','<Default Extension="xml" ContentType="application/xml"/>', '<Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>']
        sheets=[];rels=[]
        for i,(name,rows,columns) in enumerate(tables,1):
            sheets.append(f'<sheet name="{escape(name)}" sheetId="{i}" r:id="rId{i}"/>')
            rels.append(f'<Relationship Id="rId{i}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet{i}.xml"/>')
            types.append(f'<Override PartName="/xl/worksheets/sheet{i}.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>')
            xml=[]
            for n,row in enumerate([dict(zip(columns,columns))]+rows,1):
                cells=[]
                for j,k in enumerate(columns,1):
                    col='';v=j
                    while v:v,r=divmod(v-1,26);col=chr(65+r)+col
                    text=cell(row.get(k,''))[:32767]
                    text=''.join(c for c in text if ord(c)>=32 or c in '\t\n\r')
                    cells.append(f'<c r="{col}{n}" t="inlineStr"><is><t xml:space="preserve">{escape(text)}</t></is></c>')
                xml.append(f'<row r="{n}">'+''.join(cells)+'</row>')
            z.writestr(f'xl/worksheets/sheet{i}.xml',f'<worksheet xmlns="{ns}"><sheetViews><sheetView workbookViewId="0"><pane ySplit="1" topLeftCell="A2" state="frozen"/></sheetView></sheetViews><sheetData>'+''.join(xml)+'</sheetData></worksheet>')
        z.writestr('[Content_Types].xml','<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'+''.join(types)+'</Types>')
        z.writestr('_rels/.rels','<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships"><Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/></Relationships>')
        z.writestr('xl/workbook.xml',f'<workbook xmlns="{ns}" xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"><sheets>'+''.join(sheets)+'</sheets></workbook>')
        z.writestr('xl/_rels/workbook.xml.rels','<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'+''.join(rels)+'</Relationships>')
    return output.getvalue()


def export_knowledge(root,results,profile,state):
    root=Path(root);generation=uuid.uuid4().hex[:12];folder=root/'exports'/generation;folder.mkdir(parents=True)
    results=normalize_results(results,profile);overrides=read_json(root/'review_overrides.json',{})
    for result in results:
        aid=result['article']['article_id'];retained=[]
        article_review=overrides.get(aid+':article')
        if article_review:result['article']['manual_review']=article_review
        for c in result['compounds']:
            decision=overrides.get(aid+':'+c['compound_id'])
            if decision:c['manual_review']=decision
            if not decision or decision['decision']!='exclude':retained.append(c)
        allowed={c['compound_id'] for c in retained}
        result['compounds']=retained
        result['observations']=[r for r in result['observations'] if r['scope']!='compound' or set(r['compound_ids'])<=allowed]
        labels={c['compound_id']:c['label'] for c in retained}
        for r in result['observations']:
            r['compound_ids']=[cid for cid in r['compound_ids'] if cid in allowed]
            r['labels']=[labels[cid] for cid in r['compound_ids']]
    articles=[];compounds=[];observations=[];statements=[];evidence={};reviews=[]
    selected=[f['name'] for f in profile['fields'] if f['enabled']]
    text_fields={f['name'] for f in profile['fields'] if f['enabled'] and f['type']=='text'}
    for result in results:
        a=dict(result['article']);aid=a['article_id'];values=result['observations']
        # Shared SI files may be cited by distinct papers; evidence membership
        # remains article-specific while source_id still identifies the source.
        def scoped(items):
            return [{**e,'evidence_id':digest([aid,e['evidence_id']])[:24],'article_id':aid} for e in items]
        for c in result['compounds']:c['evidence']=scoped(c['evidence'])
        for v in values:v['evidence']=scoped(v['evidence'])
        classification=a.get('classification',a)
        a['classification_reason']=classification.get('reason','')
        classification_ev=scoped(classification.get('evidence',[]))
        a['evidence_ids']=[e['evidence_id'] for e in classification_ev]
        for e in classification_ev:evidence[e['evidence_id']]=e
        sars=[v for v in values if v['field']=='SAR']
        a['SAR_summary']='\n'.join(dict.fromkeys(v['design_summary'] or v['statement'] or v['value'] for v in sars))
        a['SAR_summary_derivation']='evidence_linked_synthesis' if sars else 'not_reported_or_not_verified'
        a['SAR_statement_ids']=[v['observation_id'] for v in sars]
        a['article_properties']={f:[v['value'] for v in values if v['field']==f and v['scope']=='article'] for f in selected}
        articles.append(a)
        if a.get('review_flags'):reviews.append({'article_id':aid,'record_id':aid,'kind':'article','reason':a['review_flags'],'candidate':a.get('title','')})
        if a['status']=='needs_classification_review':reviews.append({'article_id':aid,'record_id':aid,'kind':'article','reason':'uncertain_article_type','candidate':a['classification_reason']})
        for s in a.get('si_status',[]):
            if s['status']!='text_available':reviews.append({'article_id':aid,'record_id':aid,'kind':'si_text','reason':s['status'],'candidate':s})
        for t in result.get('tables',[]):
            if t['status'] in {'read_error','unsupported_spreadsheet_review','unrelated_or_unmapped'}:reviews.append({'article_id':aid,'record_id':aid,'kind':'table','reason':t['status'],'candidate':t})
        for c in result['compounds']:
            row={**c,'article_id':aid}
            for name in selected:
                if name=='SAR':continue
                observations_for_c=[v for v in values if c['compound_id'] in v['compound_ids'] and v['field']==name]
                row[name]='\n'.join(' | '.join(x for x in [v['value'],v['unit'],v['target'],v['system'],v['time'],v['method']] if x) for v in observations_for_c)
            row['sar_statement_ids']=[v['observation_id'] for v in sars if c['compound_id'] in v['compound_ids']]
            row['evidence_ids']=[e['evidence_id'] for e in c['evidence']]
            compounds.append(row)
            for e in c['evidence']:evidence[e['evidence_id']]={**e,'article_id':aid}
            if c['review_flags']:reviews.append({'article_id':aid,'record_id':c['compound_id'],'kind':'compound','reason':c['review_flags'],'candidate':c['label']})
        for v in values:
            row={**v,'evidence_ids':[e['evidence_id'] for e in v['evidence']]}
            observations.append(row)
            if v.get('review_flags'):reviews.append({'article_id':aid,'record_id':v['observation_id'],'kind':'observation','reason':v['review_flags'],'candidate':v.get('value','')})
            if v['field']=='SAR' or v['field'] in text_fields:statements.append({**row,'statement_id':v['observation_id']})
            for e in v['evidence']:evidence[e['evidence_id']]={**e,'article_id':aid}
        for r in result['rejected']+result['unmatched_names']:
            reviews.append({'article_id':aid,'record_id':'','kind':'rejected_candidate','reason':r.get('reason',''),'candidate':r})
    columns={
        'articles':['article_id','name','title','doi','dataset','document_type','status','review_flags','classification_reason','evidence_ids','SAR_summary','SAR_summary_derivation','SAR_statement_ids','article_properties','field_status','coverage','si_status','main'],
        'compounds':['compound_id','article_id','label','name','role','aliases','iupac','smiles','smiles_status','smiles_before_csv','smiles_by_source','verification','verification_before_csv']+[n for n in selected if n!='SAR']+['sar_statement_ids','review_flags','manual_review','evidence_ids','structure_candidates'],
        'observations':['observation_id','article_id','compound_ids','field','scope','labels','value','unit','target','system','time','method','evidence_ids','review_flags'],
        'sar_statements':['statement_id','article_id','field','scope','series','compound_ids','labels','statement','value','design_summary','derivation','evidence_ids','review_flags'],
        'evidence':['evidence_id','article_id','document_id','source_id','source_ids','file','page','page_end','locator','role','quote'],
        'review_queue':['article_id','record_id','kind','reason','candidate']}
    data={'articles':articles,'compounds':compounds,'observations':observations,'sar_statements':statements,'evidence':list(evidence.values()),'review_queue':reviews}
    for name,rows in data.items():atomic_bytes(folder/(name+'.csv'),table_bytes(rows,columns[name]))
    atomic_json(folder/'knowledge.json',{'schema_version':2,'profile':profile,**data})
    atomic_json(folder/'run_summary.json',state)
    con=sqlite3.connect(folder/'knowledge.sqlite')
    try:
        con.execute('PRAGMA foreign_keys=ON')
        con.execute('CREATE TABLE articles (article_id TEXT PRIMARY KEY, payload TEXT NOT NULL)')
        for row in articles:con.execute('INSERT INTO articles VALUES (?,?)',(row['article_id'],json.dumps(row,ensure_ascii=False)))
        for table,idcol in [('compounds','compound_id'),('observations','observation_id'),('sar_statements','statement_id'),('evidence','evidence_id')]:
            con.execute(f'CREATE TABLE {table} ({idcol} TEXT PRIMARY KEY, article_id TEXT REFERENCES articles(article_id), payload TEXT NOT NULL)')
            for row in data[table]:con.execute(f'INSERT INTO {table} VALUES (?,?,?)',(row[idcol],row['article_id'],json.dumps(row,ensure_ascii=False)))
        con.execute('CREATE TABLE review_queue (review_id INTEGER PRIMARY KEY, article_id TEXT REFERENCES articles(article_id), payload TEXT NOT NULL)')
        for row in reviews:con.execute('INSERT INTO review_queue (article_id,payload) VALUES (?,?)',(row['article_id'],json.dumps(row,ensure_ascii=False)))
        con.commit()
    finally:con.close()
    atomic_bytes(folder/'knowledge.xlsx',workbook([(n,rows,columns[n]) for n,rows in data.items()]))
    files=[n+'.csv' for n in data]+['knowledge.json','knowledge.sqlite','knowledge.xlsx','run_summary.json']
    manifest={'generation':generation,'counts':{k:len(v) for k,v in data.items()},'files':{n:f'exports/{generation}/{n}' for n in files},
              'xlsx_note':'Cells exceeding 32,767 characters are truncated for display; full content is retained in JSON / SQLite / CSV.'}
    atomic_json(root/'export_manifest.json',manifest)
    return manifest
