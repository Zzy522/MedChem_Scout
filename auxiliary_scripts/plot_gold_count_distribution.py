from pathlib import Path
import csv,json,math
from PIL import Image,ImageDraw,ImageFont
R=Path(__file__).resolve().parents[1];P=R/'outputs/MedChemAgent_FINAL_20260917/05_Test_Gold_Size';O=P/'Count_distribution';O.mkdir(exist_ok=True)
with (P/'Test_Gold_per_article.csv').open(encoding='utf-8-sig') as f:source=list(csv.DictReader(f))
rows=[]
for lo in range(0,200,10):
 lower=0 if lo==0 else lo+1;upper=lo+10
 aa=[r['article_uid'] for r in source if lower<=int(r['activity_gold_entries'])<=upper]
 ss=[r['article_uid'] for r in source if lower<=int(r['structure_gold_compounds'])<=upper]
 rows.append(dict(count_range=f'{lower}-{upper}',lower_bound=lower,upper_bound=upper,activity_entry_papers=len(aa),structure_entity_papers=len(ss),activity_article_ids=';'.join(aa),structure_article_ids=';'.join(ss)))
assert sum(r['activity_entry_papers'] for r in rows)==sum(r['structure_entity_papers'] for r in rows)==48
(O/'export_tables.json').write_text(json.dumps({'Test_Gold_count_distribution.csv':rows},ensure_ascii=False,indent=2),encoding='utf8')
im=Image.new('RGB',(3000,1700),'white');d=ImageDraw.Draw(im)
def f(n,b=False):return ImageFont.truetype('C:/Windows/Fonts/arialbd.ttf' if b else 'C:/Windows/Fonts/arial.ttf',n)
def t(x,y,s,n=30,c='#233343',b=False,anchor=None):d.text((x,y),s,font=f(n,b),fill=c,anchor=anchor)
blue='#167DAD';orange='#DD8534';left=230;right=2780;top=340;bottom=1290
t(100,55,'Distribution of Gold counts across test papers',54,b=True)
t(100,135,'48 papers | Non-overlapping count intervals | Each series sums to 48 papers',32,c='#667788')
for x,c,label in [(650,orange,'Activity entries (left axis)'),(1650,blue,'Structure entities (right axis)')]:
 d.rectangle((x,220,x+35,250),fill=c);t(x+50,217,label,32)
ymax=math.ceil(max(max(r['activity_entry_papers'],r['structure_entity_papers']) for r in rows)/2)*2
for k in range(0,ymax+1,2):
 y=bottom-(bottom-top)*k/ymax;d.line((left,y,right,y),fill='#E2E8ED',width=2)
 t(left-25,y,str(k),29,c=orange,anchor='rm');t(right+25,y,str(k),29,c=blue,anchor='lm')
d.line((left,top,left,bottom),fill=orange,width=3);d.line((right,top,right,bottom),fill=blue,width=3)
d.line((left,bottom,right,bottom),fill='#667788',width=3)
step=(right-left)/len(rows)
for i,r in enumerate(rows):
 center=left+(i+.5)*step
 for offset,key,c in [(-23,'activity_entry_papers',orange),(23,'structure_entity_papers',blue)]:
  val=r[key];x=center+offset;y=bottom-(bottom-top)*val/ymax
  if val:d.rectangle((x-18,y,x+18,bottom),fill=c)
  t(x,y-16,str(val),24,c=c,anchor='mb')
 label=Image.new('RGBA',(180,50),(255,255,255,0));ld=ImageDraw.Draw(label);ld.text((0,0),r['count_range'],font=f(27),fill='#233343')
 label=label.rotate(45,expand=True,resample=Image.Resampling.BICUBIC);im.paste(label,(int(center)-80,bottom+18),label)
t(left,top-65,'Papers by activity-entry count',29,c=orange)
t(right,top-65,'Papers by structure-entity count',29,c=blue,anchor='ra')
t(1500,1510,'Number of Gold entries / entities per paper',33,anchor='mt')
t(100,1610,'Both vertical axes use the same scale. Structure entities are counted within papers; activity counts are retained Gold records.',27,c='#667788')
im.save(O/'Test_Gold_count_distribution.png',dpi=(300,300))
(O/'作图说明.md').write_text('# 测试集Gold数量区间分布\n\n48篇测试文献，每篇在每个系列中仅计数一次。横轴为0–10、11–20、21–30……191–200的整数闭区间，避免区间重叠。橙色为活性Gold词条数量分布，读取左轴；蓝色为结构Gold实体数量分布，读取右轴。两纵轴均为文献数并使用相同范围，以免不同缩放产生误导。活性数量不是有活性化合物数。两组频数各自合计48。\n\n同名CSV保留区间上下界、两组频数以及落入区间的完整文献ID，可逐项复核。来源为上一轮Test_Gold_per_article.csv，Gold和评价结果未改变。\n',encoding='utf8')
print(json.dumps(rows,ensure_ascii=False))
