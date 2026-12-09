from pathlib import Path
import json,fitz
R=Path(__file__).resolve().parents[1];O=R/'outputs/dispatch_token_estimate_20260918'
def read(p):return json.loads(Path(p).read_text(encoding='utf-8-sig'))
a=read(O/'analysis.json');rows=[];inventory=[]
def scope_counts(s,total):
 ap=set(s.get('activity_scope',{}).get('expanded_pages',[]));ip=set(s.get('iupac_scope',{}).get('expanded_pages',[]))
 assert all(1<=x<=total for x in ap|ip),(total,ap,ip)
 return dict(activity=len(ap),iupac=len(ip),overlap=len(ap&ip),union=len(ap|ip),activity_pages=sorted(ap),iupac_pages=sorted(ip))
for ar in a['articles']:
 aid=ar['article_uid'];steps=Path(ar['run_dir'])/'steps';sample=Path(ar['parse_path']).parent
 saved=read(steps/'iupac_extraction_from_parse.json');src=Path(saved['pdf_text_diagnostics']['source_pdf'])
 with fitz.open(src) as doc:pages=len(doc)
 row=dict(article_uid=aid,document='main',source=str(src),page_basis='PDF physical',total_pages=pages,scope_available=True,**scope_counts(read(steps/'page_scope.json'),pages));rows.append(row)
 known={}
 for m in sample.glob('*si_text_stream.json'):
  meta=read(m);si_src=Path(meta.get('source_pdf') or meta['source_doc']);known[str(si_src.resolve()).lower()]=(meta,m)
 files=[p for p in src.parent.iterdir() if p.is_file() and p.suffix.lower() in ['.pdf','.docx','.doc'] and p.resolve()!=src.resolve()]
 for p in files:
  key=str(p.resolve()).lower();metadata=known.get(key)
  row=dict(article_uid=aid,document=p.name,source=str(p),page_basis='PDF physical' if p.suffix.lower()=='.pdf' else 'Word physical unavailable',total_pages=None,scope_available=False)
  if p.suffix.lower()=='.pdf':
   with fitz.open(p) as doc:row['total_pages']=len(doc)
  if metadata:
   meta,m=metadata;sp=sample/'runs'/(meta['doc_key']+'_si_steps')/'si_page_scope.json'
   if p.suffix.lower()!='.pdf':row['page_basis']='Word logical';row['total_pages']=meta['total_pages']
   row.update(scope_available=sp.exists(),scope_source=str(sp))
   if sp.exists():row.update(scope_counts(read(sp),row['total_pages']))
  rows.append(row)
 inventory.append(dict(article_uid=aid,source_folder=str(src.parent),si_document_files=len(files),traced_si_files=len(known)))
def agg(rs):
 return dict(documents=len(rs),pages=sum(r['total_pages'] or 0 for r in rs),unknown_page_documents=sum(r['total_pages'] is None for r in rs),activity=sum(r.get('activity',0) for r in rs),iupac=sum(r.get('iupac',0) for r in rs),overlap=sum(r.get('overlap',0) for r in rs),union=sum(r.get('union',0) for r in rs))
summ={k:agg(rs) for k,rs in {'main':[r for r in rows if r['document']=='main'],'si_all_local':[r for r in rows if r['document']!='main'],'si_traced':[r for r in rows if r['document']!='main' and r['scope_available']],'si_untraced':[r for r in rows if r['document']!='main' and not r['scope_available']],'all_traced':[r for r in rows if r['scope_available']]}.items()}
(O/'PageScope_page_counts.json').write_text(json.dumps(dict(summary=summ,documents=rows,inventory=inventory),ensure_ascii=False,indent=2),encoding='utf8')
print(json.dumps(summ,ensure_ascii=False,indent=2));print('untraced',[(r['article_uid'],r['document'],r['total_pages']) for r in rows if not r['scope_available']])
