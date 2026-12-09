"""Read-only summary of text and image evidence in the final combined export."""
import csv,json
from pathlib import Path
from collections import Counter
from reportlab.graphics.shapes import Drawing,String,Rect
from reportlab.graphics import renderPDF
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor,white

ROOT=Path(__file__).resolve().parents[1]/'runs/molglue/09260926a4794b10b893d3d07314cadc'
OUT=ROOT/'summary_charts';OUT.mkdir(exist_ok=True)
SOURCE=ROOT/'vision/molgluedb_annotated_0926_with_images.csv'
with SOURCE.open(encoding='utf-8-sig',newline='') as f: rows=list(csv.DictReader(f))
def present(v): return bool(v.strip()) and v.strip().lower() not in {'nan','none','null','n/a','na','unknown','not reported','未报告','未知','-'}
TEXT=['PrimaryTargetDegInfo','SecondaryTargetDegInfo','AntiCellProliferation','RecruitingProtein_Affinity']
IMAGE=['ProteomicsActivityDescription']+[f'WB_Activity_{i}' for i in range(1,5)]
classes=Counter(); active=Counter(); counts={f:sum(present(r[f]) for r in rows) for f in rows[0]}
for r in rows:
    t=any(present(r[f]) for f in TEXT);i=any(present(r[f]) for f in IMAGE)
    classes['文本与图片均有' if t and i else '仅文本描述' if t else '仅图片描述' if i else '未记录相关描述']+=1
    v=r['IsActive'].strip()
    active['明确标记 1' if v=='1' else '明确标记 0' if v=='0' else '条件性或其他描述' if v else '未填写']+=1
total=len(rows); evidence=total-classes['未记录相关描述']; docs=len({r['DocumentID'] for r in rows})
structures=sum(present(r['CanonicalSMILES']) or present(r['SMILES']) for r in rows)
unique=len({r['CanonicalSMILES'].strip() for r in rows if present(r['CanonicalSMILES'])})
assert len({(r['DocumentID'],r['RecordID']) for r in rows})==total
stats=dict(documents=docs,compound_records=total,records_with_structure=structures,distinct_canonical_smiles_strings=unique,
    records_with_activity_description=evidence,text_description_fields=TEXT,image_description_fields=IMAGE,
    description_coverage=dict(classes),is_active_values=dict(active),nonempty_fields=counts)
(OUT/'full_data_statistics.json').write_text(json.dumps(stats,ensure_ascii=False,indent=2),encoding='utf-8')
pdfmetrics.registerFont(TTFont('Chinese','C:/Windows/Fonts/msyh.ttc'))
d=Drawing(1440,1120);d.add(Rect(0,0,1440,1120,fillColor=white,strokeColor=None))
BLUE='#2878B5';TEAL='#249A8B';PURPLE='#7767AC';GREY='#ACB8C5';INK='#142A40';MUTED='#627386'
def text(x,y,s,size=12,color=INK): d.add(String(x,y,str(s),fontName='Chinese',fontSize=size,fillColor=HexColor(color)))
text(40,1066,'文献提取全部数据 · 结果汇总',30)
text(40,1032,'0926 文本提取结果 + WB / 蛋白组学图片补充',15,MUTED)
metrics=[('文献',str(docs)),('化合物记录',f'{total:,}'),('有结构信息',f'{structures:,}'),('有活性/实验描述',f'{evidence:,}'),('关联图片',str(classes['文本与图片均有']+classes['仅图片描述']))]
for i,(label,value) in enumerate(metrics):
    x=40+i*280;d.add(Rect(x,921,260,83,fillColor=HexColor('#F1F5F9'),strokeColor=None,rx=8));text(x+16,977,label,13,MUTED);text(x+16,938,value,28)
def bars(x,y,title,labels,vals,colors,width=340,step=48,labelwidth=145):
    text(x,y,title,19)
    maxval=max(vals+[1])
    for j,(lab,val,col) in enumerate(zip(labels,vals,colors)):
        yy=y-47-j*step;text(x,yy+4,lab,12)
        length=val/maxval*width;d.add(Rect(x+labelwidth,yy,length,22,fillColor=HexColor(col),strokeColor=None))
        text(x+labelwidth+length+9,yy+4,f'{val:,}  ({val/total:.1%})',11)
labels=['仅文本描述','文本与图片均有','仅图片描述','未记录相关描述']
bars(40,864,'活性 / 实验结果描述覆盖',labels,[classes[k] for k in labels],[BLUE,PURPLE,TEAL,GREY],width=330,step=58)
text(40,565,f'描述覆盖率 {evidence/total:.1%}。文本覆盖 {classes["仅文本描述"]+classes["文本与图片均有"]} 条；图片新增覆盖 {classes["仅图片描述"]} 条。',12,MUTED)
labels=['明确标记 1','明确标记 0','条件性或其他描述','未填写']
bars(40,497,'原表 IsActive 标记分布',labels,[active[k] for k in labels],[TEAL,BLUE,PURPLE,GREY],width=330,step=51)
text(40,235,'仅按原字段值分类，未从图片推断或改写 IsActive。',11,MUTED)
fields=[('主靶点信息','PrimaryTarget'),('主靶点降解描述','PrimaryTargetDegInfo'),('次靶点降解描述','SecondaryTargetDegInfo'),('细胞增殖结果','AntiCellProliferation'),('招募蛋白信息','RecruitingProtein'),('招募蛋白亲和/结合','RecruitingProtein_Affinity'),('三元复合物相关描述','TernaryEC50'),('药代动力学 PK','PK'),('ADMET 描述','ADMET_profile'),('安全药理描述','SafetyPharmacology'),('体内药效描述','InVivoPD')]
bars(750,864,'关键数据库字段覆盖', [x[0] for x in fields],[counts[x[1]] for x in fields],[BLUE]*len(fields),width=335,step=48,labelwidth=155)
text(750,257,'字段按非空计数，可重叠；有描述不代表有定量数值。',11,MUTED)
text(750,235,'TernaryEC50 字段含定性/结构描述，未全部视为 EC50 数值。',11,MUTED)
text(40,166,'统计口径',13)
text(40,141,f'化合物按文章内 DocumentID + RecordID 计数，同一化合物跨文献可重复。{structures:,} 条有 SMILES / CanonicalSMILES；',11,MUTED)
text(40,120,f'其中有 {unique:,} 个不同的 CanonicalSMILES 字符串。无结构记录未参与结构去重，不据此推算全部独立化合物数。',11,MUTED)
text(40,92,'“有活性/实验描述”＝主/次靶点降解、细胞增殖、招募蛋白亲和/结合四字段之一，或图片活性描述非空。',11,MUTED)
text(40,71,'包含定性、阴性及无明显变化结果，不等于确认有活性；未填写也不等于无活性。所有条形百分比的分母均为 1,855 条。',11,MUTED)
text(40,37,'来源：molgluedb_annotated_0926_with_images.csv。原图片任务：2,425 / 2,426 张成功，1 张失败。',10,MUTED)
renderPDF.drawToFile(d,str(OUT/'full_data_overview.pdf'))
print(json.dumps({k:v for k,v in stats.items() if k!='nonempty_fields'},ensure_ascii=False,indent=2))
