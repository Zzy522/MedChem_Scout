"""PNG-only scientific figures; plotted values also emitted as artifact-tool input.

Figure data and rendering share one in-memory source; no numbers embedded from
obsolete manuscripts. Pending analyses are omitted rather than fabricated.
"""
from pathlib import Path
import json,csv,math,textwrap
from collections import Counter,defaultdict
from PIL import Image,ImageDraw,ImageFont
import numpy as np
R=Path(__file__).resolve().parents[1];O=R/'outputs/MedChemAgent_FINAL_20260917';O.mkdir(exist_ok=True)
COL=['#246A94','#269B8E','#DF9750','#9E6CAE','#D26165','#687B91']
INK='#203342';MUTED='#586B78';GRID='#DCE4E9';BG='#FFFFFF'
NAMES={'hy3':'HY3','qwen3.5-plus':'Qwen Plus','qwen3.5-flash':'Qwen Flash','deepseek-v3.2':'DeepSeek v3.2','glm-5.3-flash':'GLM Flash','GPT-5.6-luna':'GPT Luna'}
ORDER=list(NAMES)
def read(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def font(n=28,bold=False):return ImageFont.truetype('C:/Windows/Fonts/arialbd.ttf' if bold else 'C:/Windows/Fonts/arial.ttf',n)
def put(d,xy,s,n=28,fill=INK,bold=False,anchor=None):d.text(xy,str(s),font=font(n,bold),fill=fill,anchor=anchor)
def wrap(d,x,y,s,width=80,n=27,fill=MUTED):
 for line in textwrap.wrap(s,width):put(d,(x,y),line,n,fill);y+=n+9
 return y
class Figure:
 def __init__(self,id,title,rows=2,cols=2):
  self.id=id;self.rows=rows;self.cols=cols;self.w=2600;self.h=200+rows*740
  self.im=Image.new('RGB',(self.w,self.h),BG);self.d=ImageDraw.Draw(self.im)
  put(self.d,(75,40),id.replace('_',' ')+'  |  '+title,43,bold=True)
  self.d.line((75,115,2525,115),fill=GRID,width=3)
 def panel(self,i,title):
  w=2480/self.cols;x=65+(i%self.cols)*w;y=150+(i//self.cols)*740
  put(self.d,(x+10,y),chr(65+i),40,bold=True)
  put(self.d,(x+65,y+4),title,30,bold=True)
  return (x+20,y+90,w-60,540)
 def save(self,placement='Main'):
  p=O/('01_Main' if placement=='Main' else '02_SI')/self.id;p.mkdir(parents=True,exist_ok=True)
  self.im.save(p/(self.id+'.png'),dpi=(300,300))
  return p
def axes(fig,box,labels,ymax=1,ymin=0,percent=False,ylabel='',ticks=5):
 d=fig.d;x,y,w,h=box;left=x+95;top=y+15;right=x+w-10;bottom=y+h-105
 tv=[i/5 for i in range(6)] if percent and ymin==0 and 1<=ymax<=1.1 else [ymin+(ymax-ymin)*i/ticks for i in range(ticks+1)]
 for v in tv:
  py=bottom-(bottom-top)*(v-ymin)/(ymax-ymin)
  d.line((left,py,right,py),fill=GRID,width=2)
  s=f'{v*100:.0f}' if percent else f'{v:.0f}' if abs(v)>=1 or v==0 else f'{v:.2f}'
  put(d,(left-14,py),s,23,MUTED,anchor='rm')
 d.line((left,top,left,bottom),fill=MUTED,width=2)
 if ylabel:put(d,(left,top-37),ylabel,24,MUTED)
 xx=[left+(i+.5)*(right-left)/len(labels) for i in range(len(labels))]
 for xc,s in zip(xx,labels):
  for j,line in enumerate(str(s).split('\n')):put(d,(xc,bottom+20+j*28),line,24,MUTED,anchor='mt')
 return left,top,right,bottom,xx
def bars(fig,box,labels,series,percent=False,ymax=None,ymin=0,labels_on=True,ylabel=None):
 vals=[v for _,vs,_ in series for v in vs if v is not None]
 if ymax is None:
  if percent:ymax=1.08
  else:
   raw=max(vals+[1])*1.15;power=10**math.floor(math.log10(raw));ymax=math.ceil(raw/power*2)*power/2
 left,top,right,bottom,xx=axes(fig,box,labels,ymax,ymin,percent,ylabel or ('Percent (%)' if percent else 'Count'))
 d=fig.d;gw=(right-left)/len(labels)*.75;bw=gw/len(series)
 yy=lambda v:bottom-(v-ymin)/(ymax-ymin)*(bottom-top)
 for j,(name,vs,c) in enumerate(series):
  for xc,v in zip(xx,vs):
   if v is None:continue
   bx=xc-gw/2+j*bw;py=yy(v)
   d.rectangle((bx,min(py,yy(0)),bx+bw*.86,max(py,yy(0))),fill=c)
   if labels_on:
    s=f'{100*v:.1f}' if percent else f'{v:g}'
    put(d,(bx+bw*.43,py-10 if v>=0 else py+10),s,22,INK,anchor='mb' if v>=0 else 'mt')
 # Legend at bottom of panel, separated from x labels.
 ly=box[1]+box[3]-8;lx=left
 for name,_,c in series:
  d.rectangle((lx,ly,lx+24,ly+20),fill=c);put(d,(lx+34,ly-5),name,23,MUTED)
  lx+=max(170,ImageDraw.Draw(fig.im).textlength(name,font=font(23))+75)
def lines(fig,box,labels,series,percent=True,ymax=1.05,ymin=0,ylabel=''):
 left,top,right,bottom,xx=axes(fig,box,labels,ymax,ymin,percent,ylabel or ('Percent (%)' if percent else 'Count'))
 d=fig.d
 for name,vs,c in series:
  segment=[]
  for x,v in list(zip(xx,vs))+[(None,None)]:
   if v is None:
    if len(segment)>1:d.line(segment,fill=c,width=5)
    for xx0,yy0 in segment:d.ellipse((xx0-7,yy0-7,xx0+7,yy0+7),fill=c)
    segment=[]
   else:segment.append((x,bottom-(v-ymin)/(ymax-ymin)*(bottom-top)))
 ly=box[1]+box[3]-8;lx=left
 for name,_,c in series:
  d.line((lx,ly+10,lx+28,ly+10),fill=c,width=5);put(d,(lx+40,ly-5),name,23,MUTED);lx+=max(220,len(name)*14+75)
def heat(fig,box,rowlabels,collabels,values,percent=False):
 d=fig.d;x,y,w,h=box;left=x+230;top=y+70;cw=(w-245)/len(collabels);ch=(h-140)/len(rowlabels)
 for j,s in enumerate(collabels):put(d,(left+(j+.5)*cw,top-25),s,25,MUTED,anchor='mb')
 maxv=max(v for rr in values for v in rr) or 1
 for i,(label,rr) in enumerate(zip(rowlabels,values)):
  put(d,(left-20,top+(i+.5)*ch),label,25,MUTED,anchor='rm')
  for j,v in enumerate(rr):
   t=v/maxv;fill=tuple(int(a+(b-a)*t) for a,b in zip((239,245,248),(43,112,149)))
   d.rectangle((left+j*cw,top+i*ch,left+(j+1)*cw-4,top+(i+1)*ch-4),fill=fill)
   s=f'{100*v:.2f}%' if percent else str(v)
   put(d,(left+(j+.5)*cw,top+(i+.5)*ch),s,32,'white' if t>.55 else INK,bold=True,anchor='mm')
def note(fig,box,s):wrap(fig.d,box[0]+30,box[1]+box[3]+40,s,width=int((box[2]-45)/12),n=22)

S=json.loads((O/'structure_analysis.json').read_text(encoding='utf-8'))
figures={}
def register(fig,rows,description,placement='Main'):
 p=fig.save(placement)
 figures[fig.id]={'placement':placement,'title':description,'file':str(p.relative_to(O)/(fig.id+'.png')),'csv':str(p.relative_to(O)/(fig.id+'.csv')),'rows':rows,'description':description}

curated=json.loads((R/'outputs/GOLD_V5_REFERENCE_SCOPED_20260917/publication_input.json').read_text(encoding='utf-8'))
split={r['article_uid']:r['split'] for r in read(R/'outputs/benchmark_release_20260907/split_manifest.csv')}
ng=sum(split[(r.get('article_uid') or r.get('article_id'))]=='test' for ff in curated['files'] for r in ff['rows'])
f=Figure('Figure_01','MedChemAgent workflow and benchmark design')
b=f.panel(0,'Structure and activity extraction')
d=f.d;x,y,w,h=b
boxes=[(x+25,y+35,340,140,'Systematic names\nOPSIN parsing',COL[0]),(x+425,y+35,650,140,'Multi-source structure recovery\nChemical consistency checks',COL[0]),
       (x+25,y+235,340,140,'Full text and tables\nExpert activity rules',COL[1]),(x+425,y+235,650,140,'Compound identity alignment\nStructure-activity records',COL[1])]
for bx,by,bw,bh,label,color in boxes:
 d.rounded_rectangle((bx,by,bx+bw,by+bh),radius=16,fill=color)
 for j,line in enumerate(label.split('\n')):put(d,(bx+bw/2,by+43+j*40),line,27,'white',anchor='mm')
for yy in [y+105,y+305]:
 d.line((x+372,yy,x+415,yy),fill=MUTED,width=5);d.polygon([(x+415,yy),(x+402,yy-9),(x+402,yy+9)],fill=MUTED)
note(f,b,'Structures: frozen v4f output. Activity: frozen GLM-5.3-Flash Full output. No OCSR module.')
b=f.panel(1,'60 papers: 12 development, 48 test')
labels=['EJMC\nAgonist','EJMC\nDegrader','EJMC\nInhibitor','JMC\nAgonist','JMC\nDegrader','JMC\nInhibitor']
bars(f,b,labels,[('Development',[2]*6,COL[2]),('Test',[8]*6,COL[0])])
b=f.panel(2,'Test-set reference denominators')
den=[2037,ng,1205,1204]
bars(f,b,['Structure\nentities','Activity\nrecords','Activity\nentities','Joint\nentities'],[('Gold count',den,COL[0])])
note(f,b,'Separate evaluation units; P-SETDB1-4 remains an activity-only entity.')
b=f.panel(3,'Reference-scoped evaluation rules')
rules=[('Complete one-to-one record match','TP'),('Non-equivalent scored record','FP'),('Unmatched retained Gold record','FN'),('Outside Gold compounds / excluded','Unscored')]
for i,(label,status) in enumerate(rules):
 yy=b[1]+35+i*110;d.rounded_rectangle((b[0]+25,yy,b[0]+b[2]-15,yy+88),radius=12,fill='#F0F5F8')
 put(d,(b[0]+50,yy+25),label,28);put(d,(b[0]+b[2]-45,yy+25),status,29,COL[0],bold=True,anchor='ra')
register(f,[dict(panel='A',component=l.replace('\n','; '),record_type='workflow') for _,_,_,_,l,_ in boxes]+[dict(panel='B',group=lab.replace('\n',' '),development=2,test=8) for lab in labels]+[dict(panel='C',evaluation_unit=k,n_gold=v) for k,v in zip(['structure_entities','activity_records','activity_entities','joint_entities'],den)]+[dict(panel='D',condition=k,decision=v) for k,v in rules],
 'A：实际结构和活性通路，未引入OCSR。B：六组文献及12/48划分。C：四类测试分母。D：严格完整词条一对一匹配；未受Gold变更影响的历史TP/FP判定保留。')

# CP stages and chemistry are independent of pending activity semantics.
f=Figure('Figure_03','Structure recovery and chemical checks')
st=[r for r in S['stages'] if r['split']=='test'];cp=[r for r in st if r['stage']!='Final']
b=f.panel(0,'CP-A to CP-E: fixed Gold denominator')
lines(f,b,['CP-'+r['stage'] for r in cp],[('Coverage',[r['coverage'] for r in cp],COL[2]),('Correct / Gold',[r['recall'] for r in cp],COL[0])])
note(f,b,'All five stages use 2,037 structure entities. Checkpoint outputs are frozen.')
tr=[r for r in S['transitions'] if r['split']=='test' and not r['transition'].startswith('E')]
b=f.panel(1,'Net gain in correct structures')
bars(f,b,[r['transition'] for r in tr],[('Net gain',[r['net_correct_gain'] for r in tr],COL[1])])
note(f,b,'Sequential stage changes; these are not isolated component ablations.')
d=next(r for r in tr if r['transition']=='C->D');keys=['correct_fill','corrected_error','wrong_fill','introduced_error']
b=f.panel(2,'Author CSV stage: CP-C to CP-D')
bars(f,b,['Correct\nfill','Error\ncorrected','Wrong\nfill','Error\nintroduced'],[('Entities',[d.get(k,0) for k in keys],COL[0])])
note(f,b,'Unchanged records are omitted here; all transitions are included in the CSV.')
b=f.panel(3,'Formula and mass consistency')
m={(r['check_pass'],r['structure_correct']):r['count'] for r in S['chemical_matrix']}
heat(f,b,['Checks pass','Checks fail'],['Correct structure','Wrong structure'],[[m[1,1],m[1,0]],[m[0,1],m[0,0]]])
note(f,b,'n = 1,204 saved candidates with both checks; candidate rows, not unique entities.')
register(f,[dict(panel='A',**r) for r in cp]+[dict(panel='B',**r) for r in tr]+[dict(panel='C',**d)]+[dict(panel='D',**r) for r in S['chemical_matrix']],
 'A：固定Gold分母下的CP-A～E覆盖率和正确结构召回率。B：顺序阶段净增益。C：作者CSV阶段的修复与错误。D：分子式和质谱一致性与结构正确性的交叉分布。')
f=Figure('Figure_S04','Detailed CP-A-E and final-export results',rows=1)
b=f.panel(0,'Precision, recall and F1 by stage')
lines(f,b,[r['stage'] for r in st],[(name,[r[k] for r in st],c) for name,k,c in [('Precision','precision',COL[0]),('Recall','recall',COL[1]),('F1','f1',COL[2])]])
note(f,b,'Final export is shown separately from CP-E and is not a backfill-stage effect.')
b=f.panel(1,'Correct, incorrect and missing structures')
bars(f,b,[r['stage'] for r in st],[('Correct',[r['tp'] for r in st],COL[0]),('Incorrect',[r['fp'] for r in st],COL[4]),('Missing',[r['n_gold']-r['n_pred_scored'] for r in st],COL[5])],labels_on=False)
register(f,[dict(panel='A',**r) for r in st]+[dict(panel='B',**r) for r in st],'A：CP-A～E及最终导出的P/R/F1。B：正确、错误与缺失计数，分母均为2037。','SI')
f=Figure('Figure_S05','Confidence tiers and review coverage',rows=1)
ts=S['tiers'];sel=[r for r in ts if r['tier'] in ['High only','Medium only','Tentative','All submitted']]
b=f.panel(0,'Correct fraction within each tier')
bars(f,b,['High','Medium','Tentative','All'],[('Correct / submitted',[r['precision'] for r in sel],COL[0])],percent=True)
note(f,b,'Tier assignment uses frozen prediction metadata; correctness uses revised Gold.')
b=f.panel(1,'Acceptance coverage and observed error risk')
rr=[next(r for r in ts if r['tier']==t) for t in ['High only','High + Medium','All submitted']]
bars(f,b,['High','High +\nMedium','All'],[('Coverage',[r['decision_coverage'] for r in rr],COL[1]),('Error risk',[r['risk'] for r in rr],COL[4])],percent=True)
note(f,b,'Coverage denominator: submitted Gold-aligned structures. Observed zero error is not proof of zero risk.')
register(f,[dict(panel='A',**r) for r in sel]+[dict(panel='B',**r) for r in rr],'A：冻结置信等级内的结构正确比例。B：接受覆盖率与观察错误率；不是无条件的人工审核节省。','SI')

# Common-reference structural recovery is unchanged by removing three activity composites.
B=json.loads((R/'outputs/GOLD_RECONCILIATION_20260917/structure_joint_rescore.json').read_text(encoding='utf-8'))
bio=[r for r in B['biominer_entities'] if r['policy']=='adjudicated_policy']
f=Figure('Figure_05','Structure comparison within the common reference',rows=2,cols=3)
bm=json.loads((O/'biominer_precision_audit.json').read_text(encoding='utf-8'))
fr=[]
for i,journal in enumerate(['ALL','JMC','EJMC']):
 rr=[r for r in bm['metrics'] if r['journal']==journal]
 b=f.panel(i,('Overall' if journal=='ALL' else journal)+' precision / recall / F1')
 bars(f,b,['MedChem\nAgent','BioMiner'],[(name,[r[key] for r in rr],color) for name,key,color in [('Precision','precision',COL[0]),('Recall','recall',COL[1]),('F1','f1',COL[2])]],percent=True,labels_on=False)
 note(f,b,f"Gold n = {rr[0]['n_gold']:,}. Unique identity-structure assertions; outside-reference outputs unscored.")
 fr.extend(dict(panel=chr(65+i),**r) for r in rr)
 entities=[r for r in bio if journal=='ALL' or r['article_uid'].split('_')[0]==journal]
 counts=Counter((r['MedChemAgent_hit'],r['BioMiner_hit']) for r in entities)
 b=f.panel(3+i,('Overall' if journal=='ALL' else journal)+' recovery overlap')
 bars(f,b,['Both','MedChem\nonly','BioMiner\nonly','Neither'],[('Entities',[counts[k] for k in [(1,1),(1,0),(0,1),(0,0)]],COL[1])])
 note(f,b,f'n = {len(entities):,} reference entities. Recovery means at least one correct matched structure.')
 fr.extend(dict(panel=chr(68+i),journal=journal,n_gold=len(entities),medchem_hit=k[0],biominer_hit=k[1],count=counts[k]) for k in [(1,1),(1,0),(0,1),(0,0)])
register(f,fr,'A–C：总体、JMC、EJMC共同参考内的Precision/Recall/F1。D–F：对应范围的恢复重叠。多编号输出按每个明确编号展开为结构断言，相同编号–结构去重，范围外不评分；存在正确与错误版本时分别保留TP和FP。此分母不同于全部结构测试集，不能与Figure 2结构F1混用。')
f=Figure('Figure_S08','Common-reference recovery by article',rows=1,cols=1)
ar=[]
for aid in sorted({r['article_uid'] for r in bio}):
 rr=[r for r in bio if r['article_uid']==aid]
 ar.append(dict(article_uid=aid,n_gold=len(rr),medchem_recall=sum(r['MedChemAgent_hit'] for r in rr)/len(rr),biominer_recall=sum(r['BioMiner_hit'] for r in rr)/len(rr),medchem_only=sum(r['MedChemAgent_hit'] and not r['BioMiner_hit'] for r in rr),biominer_only=sum(r['BioMiner_hit'] and not r['MedChemAgent_hit'] for r in rr)))
ar.sort(key=lambda r:r['medchem_recall']-r['biominer_recall'])
b=f.panel(0,'Per-paper recall, ordered by paired difference')
lines(f,b,[str(i+1) if i%4==0 else '' for i in range(len(ar))],[('MedChemAgent',[r['medchem_recall'] for r in ar],COL[0]),('BioMiner',[r['biominer_recall'] for r in ar],COL[2])])
note(f,b,'47 papers have scorable structure entities; all paper IDs and counts are in the CSV.')
register(f,[dict(panel='A',plot_index=i+1,**r) for i,r in enumerate(ar)],'逐篇比较共同参考分母内的召回率，并按配对差值排序；横轴编号与CSV中的article_uid一一对应。','SI')

# Unchanged timing data: extraction runs are not repeated by this correction.
resource=read(O/'03_Audit/frozen_resource_runs.csv')
timing=[r for r in resource if r['panel']=='A' and r['arm']=='full']
timing.sort(key=lambda r:ORDER.index(r['model']))
f=Figure('Figure_S07','Frozen Full-run resource use',rows=1,cols=2)
b=f.panel(0,'Median extraction latency per paper')
bars(f,b,[NAMES[r['model']].replace(' ','\n') for r in timing],[('Seconds',[float(r['elapsed_median_seconds']) for r in timing],COL[0])],ylabel='Seconds')
note(f,b,'Original Full extraction runs; semantic re-evaluation time is excluded.')
b=f.panel(1,'Mean tokens per paper')
bars(f,b,[NAMES[r['model']].replace(' ','\n') for r in timing],[('Thousand tokens',[float(r['total_tokens'])/float(r['articles'])/1000 for r in timing],COL[1])],ylabel='Thousand tokens')
register(f,[dict(panel='A',**{k:v for k,v in r.items() if k!='panel'}) for r in timing]+[dict(panel='B',model=r['model'],articles=int(r['articles']),total_tokens=int(r['total_tokens']),thousand_tokens_per_article=float(r['total_tokens'])/float(r['articles'])/1000) for r in timing],'A：六模型Full原始运行的中位文献处理时长（秒）。B：每篇平均token用量（千token）。原始运行未变，因此沿用日志数据。','SI')

f=Figure('Figure_S09','Saved checkpoint definitions',rows=1,cols=1)
b=f.panel(0,'Sequential structure-processing checkpoints')
steps=[('CP-A','Initial name-to-structure\nconversion'),('CP-B','Name / stereochemical\nrepair and reparsing'),('CP-C','Identity alignment\nand record merging'),('CP-D','Author-provided\nCSV structure overrides'),('CP-E','Structure backfill\nand source integration'),('Final','Frozen exported\nstructure records')]
dd=f.d;xx=b[0]+20;yy=b[1]+90;ww=(b[2]-130)/6
for i,(stage,label) in enumerate(steps):
 bx=xx+i*(ww+20);dd.rounded_rectangle((bx,yy,bx+ww,yy+245),radius=15,fill=COL[i])
 put(dd,(bx+ww/2,yy+48),stage,36,'white',True,anchor='mm')
 for j,line in enumerate(label.split('\n')):put(dd,(bx+ww/2,yy+128+j*40),line,25,'white',anchor='mm')
 if i<5:dd.polygon([(bx+ww+16,yy+122),(bx+ww+3,yy+113),(bx+ww+3,yy+131)],fill=MUTED)
note(f,b,'Stages describe the frozen run sequence. CP-E and the final export are distinct snapshots; sequential gains are not isolated ablations.')
register(f,[dict(panel='A',stage=s,operation=t.replace('\n','; '),source='Frozen benchmark CP snapshots and benchmark stage definitions') for s,t in steps],'保存快照的阶段定义，便于解释CP贡献。最终导出与CP-E单列；不把顺序阶段比较写成独立消融。','SI')

# Activity-dependent figures are built only after all changed cases are resolved.
ap=O/'activity_analysis.json';jp=O/'joint_analysis.json'
if ap.exists() and jp.exists():
 A=json.loads(ap.read_text(encoding='utf-8'));J=json.loads(jp.read_text(encoding='utf-8'))
 main=A['models']['glm-5.3-flash__full'];mr=J['main_metrics']
 f=Figure('Figure_02','Performance within the adjudicated reference')
 b=f.panel(0,'Four evaluation levels')
 bars(f,b,['Structure','Activity\nrecord','Complete\nactivity','Joint\nrecord'],[(name,[r[k] for r in mr],c) for name,k,c in [('Precision','precision',COL[0]),('Recall','recall',COL[1]),('F1','f1',COL[2])]],percent=True)
 note(f,b,'Complete-record matching; unchanged legacy TP and FP decisions retained.')
 counts=Counter(r['status'] for r in main['compounds'])
 b=f.panel(1,'Gold-scoped activity completeness')
 states=['COMPLETE_CORRECT','MISSING_ONLY','ERROR_ONLY','MISSING_AND_ERROR']
 bars(f,b,['Complete','Missing\nonly','Error\nonly','Missing +\nerror'],[('Compounds',[counts[k] for k in states],COL[0])])
 b=f.panel(2,'Joint structure and activity outcomes')
 jj=J['entities'];cats=['CORRECT','WRONG','MISSING']
 vals=[[sum(r['structure_group']==s and bool(r['activity_correct'])==ok for r in jj) for ok in [True,False]] for s in cats]
 heat(f,b,['Correct structure','Wrong structure','Missing structure'],['Complete activity','Incomplete activity'],vals)
 b=f.panel(3,'Prediction scope accounting')
 acc=Counter(p['v4_status'] for p in main['predictions'])
 bars(f,b,['Matched','Unmatched','Unscored'],[('Raw records',[acc[k] for k in ['SUPPORTED','FP','UNSCORED']],COL[1])])
 note(f,b,'Unmatched records are FP under the legacy protocol, not necessarily source-proven false facts.')
 register(f,[dict(panel='A',**r) for r in mr]+[dict(panel='B',status=k,count=counts[k]) for k in states]+[dict(panel='C',structure_state=s,activity_correct=int(ok),count=vals[i][j]) for i,s in enumerate(cats) for j,ok in enumerate([True,False])]+[dict(panel='D',status=k,count=v) for k,v in acc.items()],
  'A：四层级P/R/F1。B：Gold范围内活性完整性。C：联合记录失败来源。D：原始预测中匹配、不匹配和不评分记录数量；不匹配包括额外未匹配端点，不均代表原文证实的错误事实。')
 matrix={(r['model'],r['arm']):r for r in A['results'] if r['task']=='activity_entry'}
 f=Figure('Figure_04','Six-model expert-rule and table-boost comparisons')
 frows=[]
 for i,(arm,title) in enumerate([('full','Full expert rules'),('no_expert','Without expert rules'),('no_table_boost','Without table boost')]):
  b=f.panel(i,title);rr=[matrix[m,arm] for m in ORDER]
  bars(f,b,[NAMES[m].replace(' ','\n') for m in ORDER],[(name,[r[k] for r in rr],c) for name,k,c in [('Precision','precision',COL[0]),('Recall','recall',COL[1]),('F1','f1',COL[2])]],percent=True,labels_on=False)
  frows.extend(dict(panel=chr(65+i),**r) for r in rr)
 b=f.panel(3,'F1 difference: Full minus ablation')
 effects=[dict(model=m,expert_delta_pp=100*(matrix[m,'full']['f1']-matrix[m,'no_expert']['f1']),table_delta_pp=100*(matrix[m,'full']['f1']-matrix[m,'no_table_boost']['f1'])) for m in ORDER]
 bars(f,b,[NAMES[m].replace(' ','\n') for m in ORDER],[('Expert rules',[r['expert_delta_pp'] for r in effects],COL[0]),('Table boost',[r['table_delta_pp'] for r in effects],COL[2])],ymin=-10,ymax=40,labels_on=False,ylabel='Percentage points')
 note(f,b,'Delta = Full minus ablation, in percentage points. All arms use the same reference.')
 register(f,frows+[dict(panel='D',**r) for r in effects],'A–C：六模型在Full、No expert和No table boost下的P/R/F1。D：Full减去对应消融的F1差（百分点）。')
 f=Figure('Figure_S06','Complete six-model metric matrices',rows=1,cols=3);fr=[]
 for i,key in enumerate(['precision','recall','f1']):
  b=f.panel(i,key.capitalize());vals=[[matrix[m,arm][key] for arm in ['full','no_expert','no_table_boost']] for m in ORDER]
  heat(f,b,[NAMES[m] for m in ORDER],['Full','No expert','No table'],vals,percent=True)
  fr.extend(dict(panel=chr(65+i),model=m,arm=arm,metric=key,value=matrix[m,arm][key]) for m in ORDER for arm in ['full','no_expert','no_table_boost'])
 register(f,fr,'六模型三种配置的Precision、Recall、F1完整矩阵。','SI')
 # Article-level plots and stratification.
 article=J['article_metrics'];tasks=['structure','activity_entry','activity_compound','joint_record']
 f=Figure('Figure_S01','Performance by journal and mechanism',rows=1,cols=2);fr=[]
 for i,(field,categories) in enumerate([('journal',['EJMC','JMC']),('mechanism',['AGONIST','DEGRADER','INHIBITOR'])]):
  b=f.panel(i,'Journal' if i==0 else 'Mechanism');series=[]
  for k,task in enumerate(tasks):
   vs=[]
   for category in categories:
    rr=[r for r in article if r['task']==task and r['article_uid'].split('_')[0 if i==0 else 1]==category]
    tp=sum(r['tp'] for r in rr);fp=sum(r['fp'] for r in rr);ng=sum(r['n_gold'] for r in rr);v=2*tp/(tp+fp+ng) if tp+fp+ng else 0
    vs.append(v);fr.append(dict(panel=chr(65+i),stratum=category,task=task,tp=tp,fp=fp,n_gold=ng,f1=v))
   series.append((['Structure','Activity','Complete','Joint'][k],vs,COL[k]))
  bars(f,b,categories,series,percent=True,labels_on=False)
 register(f,fr,'按期刊和机制分层的四层级F1，使用各分层内计数重新汇总。','SI')
 f=Figure('Figure_S02','Article-level performance',rows=1,cols=1)
 aids=sorted({r['article_uid'] for r in article});b=f.panel(0,'F1 by paper')
 lines(f,b,[str(i+1) if i%4==0 else '' for i in range(len(aids))],[(task,[next(r['f1'] for r in article if r['task']==task and r['article_uid']==aid) for aid in aids],COL[i]) for i,task in enumerate(tasks)])
 register(f,[dict(panel='A',plot_index=aids.index(r['article_uid'])+1,**r) for r in article],'逐篇四层级F1。无可评分结构的文章在CSV中为不可用，图中留空而不是画成零。','SI')
 f=Figure('Figure_S03','Gold-scoped activity failures by mechanism',rows=1,cols=1);fr=[]
 b=f.panel(0,'Compound status counts')
 series=[]
 for i,stt in enumerate(states):
  vals=[]
  for typ in ['AGONIST','DEGRADER','INHIBITOR']:
   n=sum(c['article_uid'].split('_')[1]==typ and c['status']==stt for c in main['compounds']);vals.append(n);fr.append(dict(panel='A',article_type=typ,status=stt,count=n))
  series.append((['Complete','Missing only','Error only','Missing + error'][i],vals,COL[i]))
 bars(f,b,['AGONIST','DEGRADER','INHIBITOR'],series)
 register(f,fr,'三种机制下的完整恢复、仅遗漏、仅错误和同时遗漏及错误的实体数量。','SI')

if (O/'additional_figure_data.json').exists():
 figures.update(json.loads((O/'additional_figure_data.json').read_text(encoding='utf-8')))
(O/'figure_data.json').write_text(json.dumps(figures,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'created':list(figures),'activity_ready':ap.exists() and jp.exists()},ensure_ascii=False))
