"""Three PNG supplements from frozen V6 judgments; no new extraction or scoring."""
from pathlib import Path
from collections import Counter,defaultdict
import json,csv,hashlib
import numpy as np
from PIL import Image,ImageDraw,ImageFont

R=Path(__file__).resolve().parents[1];O=R/'outputs/MedChemAgent_FINAL_20260917'
def read(p):return json.loads(Path(p).read_text(encoding='utf-8'))
def records(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
A=read(O/'activity_analysis.json');S=read(O/'structure_analysis.json');B=read(O/'biominer_precision_audit.json')
assert A['version']=='V6_LEGACY_DECISION_PRESERVING'
INK='#203342';MUTED='#586B78';GRID='#DFE6EC'
COL=['#246A94','#269B8E','#DF9750','#9E6CAE','#D26165','#687B91']
MODELS=['hy3','qwen3.5-plus','qwen3.5-flash','deepseek-v3.2','glm-5.3-flash','GPT-5.6-luna']
NAMES=['HY3','Qwen3.5\nPlus','Qwen3.5\nFlash','DeepSeek\nv3.2','GLM-5.3\nFlash','GPT-5.6\nLuna']
def font(n=28,bold=False):return ImageFont.truetype('C:/Windows/Fonts/arialbd.ttf' if bold else 'C:/Windows/Fonts/arial.ttf',n)
def text(d,x,y,s,n=28,color=INK,bold=False,anchor=None):d.text((x,y),str(s),font=font(n,bold),fill=color,anchor=anchor)
def canvas(title,subtitle,h=1760):
 im=Image.new('RGB',(2800,h),'white');d=ImageDraw.Draw(im)
 text(d,75,40,title,44,bold=True);text(d,75,105,subtitle,28,MUTED)
 d.line((75,158,2725,158),fill=GRID,width=3)
 return im,d
def panel(d,x,y,label,title):text(d,x,y,label,38,bold=True);text(d,x+58,y+3,title,32,bold=True)
def save(im,id,rows,description,placement):
 folder=('02_SI' if placement=='SI' else '01_Main')+'/'+id
 (O/folder).mkdir(parents=True,exist_ok=True)
 im.save(O/folder/(id+'.png'),dpi=(300,300))
 return dict(file=folder+'/'+id+'.png',csv=folder+'/'+id+'.csv',placement=placement,title=description,rows=rows)
new={}

# Reconstruct the old violin figure using the current per-paper judgments.
im,d=canvas('Article-level variation across six extraction models','Full expert rules. One dot per test paper; every model uses the same 48 papers.',h=1620)
vr=[];rng=np.random.default_rng(20260917);cohort=None
mechanisms=['AGONIST','DEGRADER','INHIBITOR'];mc=dict(zip(mechanisms,[COL[0],COL[1],COL[2]]))
for pi,task in enumerate(['activity_entry','activity_compound']):
 x0=75+pi*1390;panel(d,x0,205,chr(65+pi),'Activity-entry F1' if pi==0 else 'Complete-activity F1')
 left=x0+100;right=x0+1260;top=335;bottom=1300
 for val in range(0,101,20):
  y=bottom-(bottom-top)*val/100;d.line((left,y,right,y),fill=GRID,width=2);text(d,left-15,y,val,25,MUTED,anchor='rm')
 text(d,left,267,'F1 (%)',26,MUTED)
 for mi,model in enumerate(MODELS):
  rr=sorted([r for r in A['models'][model+'__full']['article_metrics'] if r['task']==task],key=lambda r:r['article_uid'])
  assert len(rr)==48 and all(r['f1'] is not None for r in rr)
  ids={r['article_uid'] for r in rr}
  if cohort is None:cohort=ids
  assert ids==cohort
  vals=np.array([r['f1'] for r in rr]);cx=left+(mi+.5)*(right-left)/6
  # Fixed-bandwidth reflected Gaussian KDE. All observed values remain visible.
  grid=np.linspace(0,1,251);bw=.06
  density=sum(np.exp(-.5*((grid-v)/bw)**2)+np.exp(-.5*((grid+v)/bw)**2)+np.exp(-.5*((grid-(2-v))/bw)**2) for v in vals)
  widths=density/density.max()*70;ys=bottom-grid*(bottom-top)
  poly=[(cx-w,float(y)) for w,y in zip(widths,ys)]+[(cx+w,float(y)) for w,y in zip(widths[::-1],ys[::-1])]
  d.polygon(poly,fill='#DFEAF1',outline='#9CB6C8')
  q1,median,q3=np.quantile(vals,[.25,.5,.75]);yy=lambda v:bottom-float(v)*(bottom-top)
  d.line((cx,yy(q1),cx,yy(q3)),fill=INK,width=9)
  for r in rr:
   jitter=float(rng.uniform(-50,50));y=yy(r['f1']);c=mc[r['article_uid'].split('_')[1]]
   d.ellipse((cx+jitter-5,y-5,cx+jitter+5,y+5),fill=c)
   vr.append(dict(record_type='paper',panel=chr(65+pi),model=model,configuration='full',journal=r['article_uid'].split('_')[0],mechanism=r['article_uid'].split('_')[1],**r))
  d.ellipse((cx-8,yy(median)-8,cx+8,yy(median)+8),fill='white',outline=INK,width=3)
  text(d,cx,top-28,f'med {median*100:.1f}',23,MUTED,anchor='mm')
  for k,line in enumerate(NAMES[mi].split('\n')):text(d,cx,bottom+27+k*30,line,26,anchor='mt')
  pooled=next(r for r in A['results'] if r['model']==model and r['arm']=='full' and r['task']==task)
  vr.append(dict(record_type='summary',panel=chr(65+pi),model=model,configuration='full',task=task,n_articles=48,median_f1=float(median),q1_f1=float(q1),q3_f1=float(q3),macro_f1=float(vals.mean()),micro_f1=pooled['f1'],kde_bandwidth=.06))
for i,m in enumerate(mechanisms):
 x=690+i*400;d.ellipse((x,1460,x+18,1478),fill=mc[m]);text(d,x+32,1453,m.capitalize(),27)
text(d,1400,1525,'White point: median; dark segment: interquartile range. Distribution summaries are not pooled (micro) F1.',27,MUTED,anchor='mm')
new['Figure_S11']=save(im,'Figure_S11',vr,'A：六模型Full逐篇活性词条F1分布。B：逐篇完整活性F1分布。每点一篇，颜色区分机制，白点为中位数、粗线为四分位距。48篇等权，不能用中位数代替总体micro F1。平滑使用0–1边界反射核密度，带宽0.06；每个小提琴宽度单独标准化。','SI')

# Source traceability for entities correctly recovered only by MedChemAgent.
root=R/'outputs/MedChemAgent_manuscript_complete_20260910/03_data/biominer_comparison/audit_and_sources'
pred={r['prediction_uid']:r for r in records(root/'medchem_prediction_entities.csv')}
native=read(R/'outputs/benchmark_release_20260907/audit/native_records.json')
native_index={(aid,str(r['csv_row'])):r for aid,rr in native['final_csv'].items() for r in rr}
recovered={system:{r['gold_entity_id'] for r in B['assertions'] if r['system']==system and r['correct']} for system in ['MedChemAgent','BioMiner']}
only=recovered['MedChemAgent']-recovered['BioMiner'];assert len(only)==690
byentity=defaultdict(list)
for r in B['assertions']:
 if r['system']=='MedChemAgent' and r['correct'] and r['gold_entity_id'] in only:byentity[r['gold_entity_id']].append(r)
stageindex={(r['gold_entity_id'],r['stage']):r for r in S['stage_entities']};stages=['A','B','C','D','E','Final']
cats=['OPSIN','Author CSV','CSV + OPSIN labels','PubChem by name'];colors=[COL[0],COL[1],COL[3],COL[2]];entities=[]
for gid,claims in sorted(byentity.items()):
 pp=[pred[r['prediction_uid']] for r in claims]
 tags={t for p in pp for t in p['smiles_source'].split(';') if t}
 if tags=={'staged_structure:OPSIN_LOCAL'}:cat=cats[0]
 elif tags=={'csv_authoritative'}:cat=cats[1]
 elif tags=={'csv_authoritative','staged_structure:OPSIN_LOCAL'}:cat=cats[2]
 elif tags=={'backfill:pubchem_by_name'}:cat=cats[3]
 else:raise ValueError(('Unclassified source',gid,tags))
 states={st:stageindex[gid,st]['state'] for st in stages};assert states['Final']=='CORRECT'
 first=next(st for st in stages if states[st]=='CORRECT')
 nr=[native_index[p['article_uid'],p['source_row']] for p in pp]
 assert all(n['smiles']==p['smiles'] for n,p in zip(nr,pp))
 entities.append(dict(record_type='entity',panel='AUDIT',gold_entity_id=gid,article_uid=claims[0]['article_uid'],journal=claims[0]['article_uid'].split('_')[0],source_category=cat,raw_source_tags=';'.join(sorted(tags)),correct_prediction_uids=' | '.join(sorted({p['prediction_uid'] for p in pp})),source_csv_rows=' | '.join(sorted({p['source_row'] for p in pp})),predicted_labels=' | '.join(sorted({p['predicted_label'] for p in pp})),submitted_smiles=' | '.join(sorted({p['smiles'] for p in pp})),gold_smiles=stageindex[gid,'Final']['gold_smiles'],iupac_document_labels=' | '.join(sorted({n.get('iupac_source','') or 'not_recorded' for n in nr})),first_correct_stage=first,**{f'state_{st}':v for st,v in states.items()},source_file=str((root/'medchem_prediction_entities.csv').relative_to(R))))
sc=Counter(r['source_category'] for r in entities);fc=Counter(r['first_correct_stage'] for r in entities)
im,d=canvas('Sources of structures recovered only by MedChemAgent','690 distinct Gold entities within the common reference (JMC: 461; EJMC: 229).',h=1810)
sr=[]
panel(d,75,205,'A','Final recorded source labels')
for i,c in enumerate(cats):
 y=310+i*120;count=sc[c];x=440;width=760*count/300
 text(d,405,y+28,c,27,anchor='rm');d.rounded_rectangle((x,y,x+width,y+60),radius=5,fill=colors[i]);text(d,x+width+18,y+30,f'{count}  ({count/690:.1%})',26,anchor='lm')
 sr.append(dict(record_type='aggregate',panel='A',source_category=c,count=count,denominator=690,proportion=count/690))
panel(d,1450,205,'B','Source composition by journal')
for ji,journal in enumerate(['JMC','EJMC']):
 rr=[r for r in entities if r['journal']==journal];n=len(rr);x=1570;y=330+ji*180
 text(d,1525,y+45,journal,30,anchor='rm');cur=x
 for i,c in enumerate(cats):
  count=sum(r['source_category']==c for r in rr);w=count/n*1080
  if w:d.rectangle((cur,y,cur+w,y+90),fill=colors[i]);text(d,cur+w/2,y+45,count,27,'white',True,anchor='mm')
  cur+=w;sr.append(dict(record_type='aggregate',panel='B',journal=journal,source_category=c,count=count,denominator=n,proportion=count/n))
 text(d,x,y+110,f'n = {n}; segment labels are entity counts',25,MUTED)
text(d,1450,770,'Colors match panel A. Composite labels do not prove independent agreement.',25,MUTED)
panel(d,75,900,'C','First checkpoint with a correct structure')
left=180;right=1330;top=1050;bottom=1540
for v in [0,100,200,300,400,500]:
 y=bottom-v/500*(bottom-top);d.line((left,y,right,y),fill=GRID,width=2);text(d,left-15,y,v,25,MUTED,anchor='rm')
for i,st in enumerate(stages):
 x=left+(i+.5)*(right-left)/6;count=fc[st];y=bottom-count/500*(bottom-top)
 d.rectangle((x-57,y,x+57,bottom),fill=COL[i]);text(d,x,y-17,count,28,anchor='mb');text(d,x,bottom+25,'CP-'+st if st!='Final' else st,26,anchor='mt')
 sr.append(dict(record_type='aggregate',panel='C',first_correct_stage=st,count=count,denominator=690,proportion=count/690))
panel(d,1450,900,'D','Final source label versus first correct stage')
x0=1810;y0=1060;cw=144;ch=112
for k,st in enumerate(stages):text(d,x0+(k+.5)*cw,y0-30,'CP-'+st if st!='Final' else st,24,anchor='mm')
for i,c in enumerate(cats):
 text(d,x0-20,y0+(i+.5)*ch,c,25,anchor='rm')
 for k,st in enumerate(stages):
  count=sum(r['source_category']==c and r['first_correct_stage']==st for r in entities)
  weight=min(1,count/256);fill=tuple(int(244*(1-weight)+v*weight) for v in [36,106,148])
  d.rectangle((x0+k*cw,y0+i*ch,x0+(k+1)*cw-3,y0+(i+1)*ch-3),fill=fill)
  text(d,x0+(k+.5)*cw,y0+(i+.5)*ch,count,29,'white' if weight>.5 else INK,True,anchor='mm')
  sr.append(dict(record_type='aggregate',panel='D',source_category=c,first_correct_stage=st,count=count,denominator=690))
text(d,75,1660,f'{690-fc["A"]} / 690 ({(690-fc["A"])/690:.1%}) first recovered after CP-A. Source labels and checkpoint gains describe the observed pipeline.',28,MUTED)
text(d,75,1710,'These comparisons do not isolate source availability from extraction, identity alignment, or source-selection effects.',27,MUTED)
sr.extend(entities)
new['Figure_05_Supplement_sources']=save(im,'Figure_05_Supplement_sources',sr,'Figure 5补充。A：690个MedChem-only实体的最终来源标签，按实体去重。B：按JMC/EJMC分层。C：首次正确恢复阶段。D：最终来源标签与首次正确阶段交叉表。AUDIT行给出每个实体、匹配预测ID、来源行、结构及阶段状态。组合来源标签是日志来源，不自动等于两个渠道独立证实。阶段增益是观察性归因，不是受控来源消融。','Main')

# Detailed transition decomposition, preserving all three correctness states.
tcats=['correct_fill','wrong_fill','corrected_error','introduced_error']
tnames=['New, correct','New, wrong','Wrong to correct','Correct to wrong']
tcolors=['#269B8E','#DF9750','#246A94','#D26165']
tt=[r for r in S['transitions'] if r['split']=='test'];tr=[]
im,d=canvas('Structure changes at successive checkpoints','Fixed test reference: 2,037 entities. CP-A starts with 1,610 correct and 70 wrong submitted structures.',h=1710)
panel(d,75,210,'A','Changed entities, separated by outcome')
left=180;right=1390;top=335;bottom=1230
for v in range(0,251,50):
 y=bottom-v/250*(bottom-top);d.line((left,y,right,y),fill=GRID,width=2);text(d,left-15,y,v,26,MUTED,anchor='rm')
for i,r in enumerate(tt):
 x=left+(i+.5)*(right-left)/5;stack=0
 for c,color in zip(tcats,tcolors):
  n=r.get(c,0);y1=bottom-stack/250*(bottom-top);y2=bottom-(stack+n)/250*(bottom-top)
  if n:d.rectangle((x-72,y2,x+72,y1),fill=color)
  if n>=5:text(d,x,(y1+y2)/2,n,27,'white',True,anchor='mm')
  stack+=n
 text(d,x,bottom-stack/250*(bottom-top)-22,f'{stack} changed',24,anchor='mb')
 for k,line in enumerate(r['transition'].replace('->',' to\n').split('\n')):text(d,x,bottom+30+k*30,line,27,anchor='mt')
 text(d,x,bottom+112,f'net +{r["net_correct_gain"]}',25,MUTED,anchor='mt')
panel(d,1480,210,'B','Exact counts and reconciliation')
x=1480;y=335;rowh=125;labelw=410;cw=150
for k,r in enumerate(tt):text(d,x+labelw+(k+.5)*cw,y+30,r['transition'].replace('->',' > '),25,anchor='mm')
for i,(c,name,color) in enumerate(zip(tcats,tnames,tcolors)):
 yy=y+80+i*rowh;d.rounded_rectangle((x,yy,x+labelw-18,yy+rowh-12),radius=7,fill=color);text(d,x+22,yy+50,name,28,'white',True,anchor='lm')
 for k,r in enumerate(tt):text(d,x+labelw+(k+.5)*cw,yy+50,r.get(c,0),32,color,True,anchor='mm')
for z,(key,label) in enumerate([('net_correct_gain','Net correct gain'),('unchanged','Unchanged state')]):
 yy=y+80+(4+z)*rowh;text(d,x+22,yy+50,label,28,anchor='lm')
 for k,r in enumerate(tt):
  value=r[key] if key!='unchanged' else sum(r.get(t,0) for t in ['remained_correct','remained_missing','still_wrong'])
  text(d,x+labelw+(k+.5)*cw,yy+50,value,31,anchor='mm')
for r in tt:
 counts={c:r.get(c,0) for c in tcats}
 assert r.get('correct_to_missing',0)==r.get('wrong_to_missing',0)==0
 assert r['net_correct_gain']==counts['correct_fill']+counts['corrected_error']-counts['introduced_error']
 assert sum(counts.values())+sum(r.get(t,0) for t in ['remained_correct','remained_missing','still_wrong'])==2037
 for c in tcats:tr.append(dict(record_type='aggregate',panel='A;B',transition=r['transition'],outcome=c,count=counts[c],n_gold=2037,net_correct_gain=r['net_correct_gain']))
 for c in ['remained_correct','remained_missing','still_wrong','correct_to_missing','wrong_to_missing']:
  tr.append(dict(record_type='aggregate',panel='B',transition=r['transition'],outcome=c,count=r.get(c,0),n_gold=2037,net_correct_gain=r['net_correct_gain']))
tr.extend(dict(record_type='entity',panel='AUDIT',**r) for r in S['transition_entities'] if r['split']=='test')
for st in ['A','Final']:
 rr=next(r for r in S['stages'] if r['stage']==st and r['split']=='test');tr.append(dict(record_type='stage_total',panel='CONTEXT',**rr))
text(d,75,1480,'Net correct gain = new correct + wrong-to-correct - correct-to-wrong - correct-to-missing.',30,MUTED)
text(d,75,1535,'New wrong structures increase coverage but do not increase correct recovery. No correct-to-missing or wrong-to-missing events occurred.',27,MUTED)
text(d,75,1590,'Wrong includes invalid, conflicting, or nonmatching structures. Unchanged wrong states do not necessarily mean identical wrong SMILES.',27,MUTED)
new['Figure_03_Supplement_transitions']=save(im,'Figure_03_Supplement_transitions',tr,'Figure 3补充。A：相邻阶段变动实体按新增正确、新增错误、错误改对、正确改错四色分解。B：同一计数的精确表与正确数净增量、状态未变数量。只统计固定2037个可评分结构实体，Gold外新分子不纳入。CP-A为初始基线，未假定之前存在一个提取阶段。AUDIT逐条列出各实体前后状态；本轮没有正确转缺失或错误转缺失。','Main')

for id,f in new.items():
 (O/Path(f['file']).parent/(id+'_说明.md')).write_text(f'# {id}\n\n'+f['title']+'\n\n同名CSV中record_type=aggregate或summary为汇总，paper或entity为逐篇/逐实体明细；panel指示子图。比例为0–1，计数均为整数。\n',encoding='utf-8')
(O/'additional_figure_data.json').write_text(json.dumps(new,ensure_ascii=False,indent=2),encoding='utf-8')
existing=read(O/'figure_data.json');existing.update(new)
(O/'figure_data.json').write_text(json.dumps(existing,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(dict(figures=list(new),source_counts=sc,first_correct=fc,total_figures=len(existing)),ensure_ascii=False))
