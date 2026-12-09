import csv, json
from pathlib import Path
from collections import Counter
from reportlab.graphics.shapes import Drawing, String, Rect, Group
from reportlab.graphics import renderPDF
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor, white

ROOT=Path(__file__).resolve().parents[1]/'runs/molglue/09260926a4794b10b893d3d07314cadc'
V=ROOT/'vision'; OUT=ROOT/'summary_charts'; OUT.mkdir(exist_ok=True)
def read(p): return json.loads(p.read_text(encoding='utf-8'))
with (V/'molgluedb_annotated_0926_with_images.csv').open(encoding='utf-8-sig',newline='') as f: rows=list(csv.DictReader(f))
assert len({(r['DocumentID'],r['RecordID']) for r in rows})==len(rows)
coverage=Counter(); status=Counter(); types=Counter(); paths={'WB':set(),'Proteomic':set()}; articles=[]; flagged=set(); errors=[]
for r in rows:
    w=any(r.get(f'WB_{i}') for i in range(1,5)); p=bool(r.get('ProteomicsFolderName'))
    coverage['两类均有' if w and p else '仅 WB' if w else '仅蛋白组学' if p else '未关联图片']+=1
for a in read(V/'manifest.json')['articles']:
    folder=V/a['folder']; inv=read(folder/'figures.json'); counts=Counter(); local={'WB':set(),'Proteomic':set()}
    for fig in inv:
        p=folder/'results'/(fig['figure_id']+'.json'); r=read(p) if p.exists() else {'status':'missing'}
        status[r['status']]+=1; counts[r['status']]+=1
        types[('含目标实验面板' if r.get('observations') else '未识别出目标面板') if r['status']=='complete' else '失败或未完成']+=1
        if r['status']!='complete': errors.append({'ArticleID':a['name'],'figure':fig['figure_id'],'error':r.get('error',r['status'])})
    for ob in read(folder/'observations.json'):
        path=a['folder']+'/'+ob['path']; assert (V/path).exists()
        paths[ob['kind']].add(path);local[ob['kind']].add(path)
        if any(x!='manual_reviewed' for x in ob.get('review_flags',[])): flagged.add(path)
    ar=[r for r in rows if r['DocumentID']==a['id']]
    articles.append(dict(ArticleID=a['name'],source_images=len(inv),complete=counts['complete'],errors=len(inv)-counts['complete'],WB=len(local['WB']),Proteomic=len(local['Proteomic']),records=len(ar),records_with_images=sum(bool(r.get('ProteomicsFolderName')) or any(r.get(f'WB_{i}') for i in range(1,5)) for r in ar)))
stats=dict(articles=len(articles),source_images=sum(status.values()),status=dict(status),source_classes=dict(types),unique_images={k:len(v) for k,v in paths.items()},records=len(rows),coverage=dict(coverage),records_with_images=len(rows)-coverage['未关联图片'],flagged_unique_images=len(flagged),errors=errors,by_article=articles)
assert sum(coverage.values())==len(rows)==sum(a['records'] for a in articles)
(OUT/'statistics.json').write_text(json.dumps(stats,ensure_ascii=False,indent=2),encoding='utf-8')
with (OUT/'article_statistics.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(articles[0]));w.writeheader();w.writerows(articles)
pdfmetrics.registerFont(TTFont('Chinese','C:/Windows/Fonts/msyh.ttc'))
BLUE='#2878B5'; TEAL='#249A8B'; GREY='#A8B5C3'; MUTED='#627386'
def txt(d,x,y,s,size=12,color='#142A40'): d.add(String(x,y,str(s),fontName='Chinese',fontSize=size,fillColor=HexColor(color)))
def drawing(w,h):
    d=Drawing(w,h);d.add(Rect(0,0,w,h,fillColor=white,strokeColor=None));return d
def bars(title,labels,values,colors,note):
    d=drawing(680,310);txt(d,24,280,title,18);scale=385/max(values+[1])
    for i,(lab,val,col) in enumerate(zip(labels,values,colors)):
        y=230-i*min(56,178/len(labels));txt(d,24,y+5,lab)
        d.add(Rect(182,y,val*scale,22,fillColor=HexColor(col),strokeColor=None));txt(d,190+val*scale,y+5,f'{val:,}')
    txt(d,24,26,note,10,MUTED);return d
labels=['含目标实验面板','未识别出目标面板','失败或未完成']
figs=[('01_source_images',bars('源图片处理结果',labels,[types[k] for k in labels],[TEAL,GREY,'#D89434'],'目标面板限定为 WB / 实验性蛋白组学；单位：源图片。')),
('02_experiment_images',bars('提取的实验图片',['WB','蛋白组学'],[len(paths['WB']),len(paths['Proteomic'])],[BLUE,TEAL],'按输出路径去重；多个化合物共享同一图片仅计一次。'))]
labels=['仅 WB','仅蛋白组学','两类均有','未关联图片']
figs.append(('03_compound_coverage',bars('原 CSV 记录的图片关联覆盖',labels,[coverage[k] for k in labels],[BLUE,TEAL,'#7767AC',GREY],f'分母：{len(rows):,} 条文章内化合物记录；未关联图片不代表无活性。')))
top=sorted(articles,key=lambda a:-(a['WB']+a['Proteomic']))[:10]
def article_bars(d,data,x0,y0,step,width,maxn):
    for i,a in enumerate(data):
        y=y0-i*step;txt(d,x0,y+3,a['ArticleID'],11);x=x0+65
        for key,col in [('WB',BLUE),('Proteomic',TEAL)]:
            length=a[key]*width/max(maxn,1);d.add(Rect(x,y,length,16,fillColor=HexColor(col),strokeColor=None));x+=length
        txt(d,x+8,y+3,a['WB']+a['Proteomic'],10)
d=drawing(680,370);txt(d,24,340,'实验图片数量最多的 10 篇文章',18)
maximum=max(a['WB']+a['Proteomic'] for a in articles)
article_bars(d,top,24,298,25,465,maximum);txt(d,24,23,'左侧为文章号。蓝色：WB    绿色：蛋白组学。',10,MUTED)
figs.append(('04_top_articles',d))
overview=drawing(1440,980);txt(overview,40,927,'文献图片活性提取 · 结果汇总',30)
txt(overview,40,893,'48 篇文章 / 0926 文本结果补充 / WB 与实验性蛋白组学',14,MUTED)
metrics=[('源图片',f'{stats["source_images"]:,}'),('处理成功',f'{status["complete"]:,}'),('实验图片（去重）',str(sum(map(len,paths.values())))),('原记录图片覆盖',f'{stats["records_with_images"]:,} / {len(rows):,}')]
for i,(label,value) in enumerate(metrics):
    x=40+i*350;overview.add(Rect(x,782,330,84,fillColor=HexColor('#F1F5F9'),strokeColor=None,rx=8));txt(overview,x+18,838,label,12,MUTED);txt(overview,x+18,800,value,26)
for (name,d),(x,y) in zip(figs,[(30,450),(730,450),(30,100),(730,50)]):
    renderPDF.drawToFile(d,str(OUT/(name+'.pdf')));g=Group(d);g.translate(x,y);overview.add(g)
txt(overview,40,29,f'处理成功率 {status["complete"]/stats["source_images"]:.2%}；失败 {len(errors)} 张。图片关联率 {stats["records_with_images"]/len(rows):.1%}。实验图片包含待核查结果。',11,MUTED)
renderPDF.drawToFile(overview,str(OUT/'summary_overview.pdf'))
detail=drawing(1200,930);txt(detail,35,887,'全部 48 篇文章的实验图片分布',26);txt(detail,35,853,'蓝色：WB   绿色：蛋白组学；按文章内输出路径去重。',12,MUTED)
ordered=sorted(articles,key=lambda a:int(a['ArticleID']))
article_bars(detail,ordered[:24],35,805,31,400,maximum);article_bars(detail,ordered[24:],625,805,31,400,maximum)
renderPDF.drawToFile(detail,str(OUT/'05_all_articles.pdf'))
c=Canvas(str(OUT/'extraction_summary.pdf'),pagesize=(1440,980));renderPDF.draw(overview,c,0,0);c.showPage();c.setPageSize((1200,930));renderPDF.draw(detail,c,0,0);c.showPage();c.save()
notes='源图片：figures.json 图片条目及逐条 results 状态。实验图片：observations.json 输出路径去重，共享图片不重复计数。覆盖率：最终合并 CSV 的 DocumentID + RecordID，同一化合物跨文章不合并。未关联图片不能解释为无活性。图片数包含待核查结果，不代表全部通过人工核查。\n失败：259 / p25-b450（JSONDecodeError）。本次统计未重跑模型、未修改提取数据。\n数据来源：vision/manifest.json、各文章 figures.json/results/observations.json、vision/molgluedb_annotated_0926_with_images.csv。'
(OUT/'统计口径.txt').write_text(notes,encoding='utf-8')
print(json.dumps({k:v for k,v in stats.items() if k!='by_article'},ensure_ascii=False,indent=2))
