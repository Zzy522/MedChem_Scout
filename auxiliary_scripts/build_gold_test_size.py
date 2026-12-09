from pathlib import Path
import json,csv,collections,statistics,math
from PIL import Image,ImageDraw,ImageFont
R=Path(__file__).resolve().parents[1];B=R/'outputs/MedChemAgent_FINAL_20260917';O=B/'05_Test_Gold_Size';O.mkdir(exist_ok=True)
def read(p):return json.loads(p.read_text(encoding='utf8'))
with (R/'outputs/benchmark_release_20260907/split_manifest.csv').open(encoding='utf-8-sig') as f:manifest={r['article_uid']:r for r in csv.DictReader(f) if r['split']=='test'}
a=read(B/'activity_analysis.json');s=read(B/'structure_analysis.json');g=read(R/'outputs/GOLD_V5_REFERENCE_SCOPED_20260917/publication_input.json')
gold=[r for r in a['models']['glm-5.3-flash__full']['gold'] if r['article_uid'] in manifest]
raw=[r for f in g['files'] for r in f['rows'] if r.get('gold_record_uid','').split(':')[0] in manifest]
assert {r['row_uid'] for r in gold}=={r['gold_record_uid'] for r in raw}
assert len(gold)==len({r['row_uid'] for r in gold})==2685
for label,m in a['models'].items():assert {r['row_uid'] for r in m['gold'] if r['article_uid'] in manifest}=={r['row_uid'] for r in gold},label
se=[r for r in s['stage_entities'] if r['split']=='test' and r['stage']=='A'];assert len(se)==len({r['gold_entity_id'] for r in se})==2037
j=read(B/'joint_analysis.json')['entities']
print('joint sample keys',list(j[0]))
rows=[]
for aid in sorted(manifest):
 gg=[r for r in gold if r['article_uid']==aid];sr=[r for r in se if r['article_uid']==aid]
 n=len({r['compound_key'] for r in gg})
 rows.append(dict(article_uid=aid,journal=aid.split('_')[0],mechanism=aid.split('_')[1],split='test',structure_gold_compounds=len(sr),activity_gold_compounds=n,activity_gold_entries=len(gg),entries_per_activity_compound=round(len(gg)/n,4) if n else 0))
assert len(rows)==48 and sum(r['activity_gold_compounds'] for r in rows)==1205
groups=[]
for journal in ['EJMC','JMC']:
 for mech in ['AGONIST','DEGRADER','INHIBITOR']:
  rs=[r for r in rows if r['journal']==journal and r['mechanism']==mech]
  groups.append(dict(journal=journal,mechanism=mech,articles=len(rs),**{k:sum(r[k] for r in rs) for k in ['structure_gold_compounds','activity_gold_compounds','activity_gold_entries']}))
(O/'export_tables.json').write_text(json.dumps({'Test_Gold_per_article.csv':rows,'Test_Gold_by_group.csv':groups},ensure_ascii=False,indent=2),encoding='utf8')
colors=['#64748B','#167DAD','#DD8534'];ink='#233343';gray='#667788'
def font(n,b=False):return ImageFont.truetype('C:/Windows/Fonts/arialbd.ttf' if b else 'C:/Windows/Fonts/arial.ttf',n)
def txt(d,x,y,t,n=28,c=ink,b=False,anchor=None):d.text((x,y),str(t),font=font(n,b),fill=c,anchor=anchor)
def legend(d,y):
 for x,c,l in zip([80,870,1690],colors,['Structure Gold entities','Activity Gold entities','Activity Gold entries']):
  d.rectangle((x,y,x+27,y+27),fill=c);txt(d,x+42,y-4,l,29)
metrics=['structure_gold_compounds','activity_gold_compounds','activity_gold_entries']
im=Image.new('RGB',(2800,2300),'white');d=ImageDraw.Draw(im)
txt(d,80,40,'Test-set Gold size by article',54,b=True);txt(d,80,116,'48 papers | 2,037 structure entities | 1,205 activity entities | 2,685 activity entries',31,c=gray);legend(d,182)
mx=math.ceil(max(r[k] for r in rows for k in metrics)/20)*20
for gi,gp in enumerate(groups):
 col=gi%3;row=gi//3;x=80+col*910;y=280+row*935
 txt(d,x,y,f"{chr(65+gi)}  {gp['journal']} / {gp['mechanism'].title()}",34,b=True)
 rs=[r for r in rows if r['journal']==gp['journal'] and r['mechanism']==gp['mechanism']]
 left=x+78;right=x+790;top=y+85;bottom=top+len(rs)*91
 for tick in range(0,mx+1,40):
  xx=left+(right-left)*tick/mx;d.line((xx,top-12,xx,bottom-6),fill='#E7ECF0',width=2);txt(d,xx,bottom+5,tick,23,c=gray,anchor='mt')
 for i,r in enumerate(rs):
  yy=top+i*91;txt(d,x,yy+16,r['article_uid'].split('_')[-1],27,b=True)
  for z,k in enumerate(metrics):
   val=r[k];yb=yy+z*23;end=left+(right-left)*val/mx
   d.rectangle((left,yb,end,yb+17),fill=colors[z]);txt(d,end+7,yb-5,val,21)
 txt(d,left+(right-left)/2,bottom+42,'Count',24,c=gray,anchor='mt')
txt(d,80,2220,'Paper labels show the final two digits of article_uid. Entities are counted within each paper; no cross-paper deduplication.',25,c=gray)
im.save(O/'Test_Gold_per_article.png',dpi=(300,300))
im=Image.new('RGB',(2800,1540),'white');d=ImageDraw.Draw(im)
txt(d,80,40,'Test-set Gold composition',54,b=True);txt(d,80,118,'48 test papers, grouped by journal and mechanism | Gold entity counts, not unique molecular structures',30,c=gray);legend(d,185)
left=650;right=2530;top=310;mx=math.ceil(max(g[k] for g in groups for k in metrics)/100)*100
for tick in range(0,mx+1,100):
 xx=left+(right-left)*tick/mx;d.line((xx,top-30,xx,1370),fill='#E7ECF0',width=2);txt(d,xx,1390,tick,28,c=gray,anchor='mt')
for i,gp in enumerate(groups):
 yy=top+i*175;txt(d,80,yy+20,f"{gp['journal']} / {gp['mechanism'].title()}",33,b=True);txt(d,80,yy+66,f"n = {gp['articles']} papers",28,c=gray)
 for z,k in enumerate(metrics):
  end=left+(right-left)*gp[k]/mx;yb=yy+z*42;d.rectangle((left,yb,end,yb+29),fill=colors[z]);txt(d,end+15,yb-4,gp[k],28)
txt(d,80,1480,'Activity entities have at least one retained Gold activity entry. Structure Gold additionally covers other scored structures.',25,c=gray)
im.save(O/'Test_Gold_by_group.png',dpi=(300,300))
md='# 测试集Gold数据量统计\n\n来源为最终V6评价使用的保留Gold及48篇测试划分；逐条活性UID与修订版publication_input.json一致，18个模型配置的Gold UID集合相同。结构按固定Gold实体计数，与模型预测是否成功无关。\n\n化合物按文献内裁定实体计数，已合并同义名；不同文献之间不去重，同一连接图但裁定为不同实体的编号保留。2037个结构实体和1205个活性实体是两个有交集的评价范围，不能相加作为总化合物数。1205个活性实体中1204个有可评分结构，另1个为允许仅保留活性的p-setdb1-4。活性词条是最终保留Gold记录行，不拆分为原子事实。\n\n| 期刊 | 机制 | 文章 | 结构实体 | 活性实体 | 活性词条 |\n|---|---|---:|---:|---:|---:|\n'
for r in groups:md+=f"| {r['journal']} | {r['mechanism']} | {r['articles']} | {r['structure_gold_compounds']} | {r['activity_gold_compounds']} | {r['activity_gold_entries']} |\n"
md+='| 合计 | — | 48 | 2037 | 1205 | 2685 |\n\n'
for k in metrics:
 vals=[r[k] for r in rows];md+=f'- {k}：每篇均值{statistics.mean(vals):.2f}，中位数{statistics.median(vals):.2f}，范围{min(vals)}–{max(vals)}。\n'
md+='\nTest_Gold_per_article.png与同名CSV逐篇对应，适合SI。Test_Gold_by_group.png与同名CSV按期刊×机制汇总，适合正文数据集介绍或Figure 1子图。两图均为PNG、300 dpi，不生成PDF/SVG。每个图中的三类数据是并列计数而非组成部分，因此使用并列条形，不使用堆叠。\n\n逐篇ID完整保留在CSV，图中按期刊/机制分面后仅标末尾编号。CSV中的entries_per_activity_compound表示每个有活性实体平均记录条数。未改变任何Gold、预测或既有评价结果。\n'
(O/'测试集Gold数据量与作图说明.md').write_text(md,encoding='utf8')
print(json.dumps(groups,ensure_ascii=False));print('PASS totals 48 / 2037 / 1205 / 2685')
