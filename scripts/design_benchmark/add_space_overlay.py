"""Add cached-coordinate overlays and provenance labels without refitting or generation."""
import os,json,hashlib,math,shutil,zipfile
from pathlib import Path
from collections import defaultdict
os.environ.setdefault('MPLBACKEND','Agg')
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.path import Path as MplPath
from matplotlib.lines import Line2D
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'outputs/design_evaluation_20261016/strategy_and_space';TPL=ROOT/'scripts/design_benchmark/chemical_space_template.html'
NAMES={'A':'R 基团枚举','B1':'LibINVENT','B2':'GenMol V2','B3':'双模型混合','C':'通用固定核心设计','D':'测定实例指导','E':'显式 SAR 指导','F':'全知识开放框架设计'}
DESC={'A':'保留固定核心，用预设 R 基团组合枚举。','B1':'LibINVENT 在指定核心及连接位点生成取代片段。','B2':'GenMol V2 在指定核心约束下补全或替换片段。','B3':'两模型各计划采样 500 个，再合并去重；实际数量见统计。','C':'Agent 提出通用固定核心设计，程序扩增及预选择；未在清单中引用项目 SAR，但上下文未严格隔离。','D':'在固定核心设计中参考已知类似物和测定实例，再由程序扩增及预选择。','E':'在 D 基础上加入显式 SAR 指导，再由程序扩增及预选择。','F':'结合全部精品知识设计新框架或连接方式，可组合多种动作，再由程序扩增及预选择。'}
EN={'A':'R-group enumeration','B1':'LibINVENT','B2':'GenMol V2','B3':'LibINVENT + GenMol V2','C':'Generic fixed-core Agent design','D':'Measured-example-guided Agent design','E':'Explicit-SAR-guided Agent design','F':'Full-KB open-framework Agent design'}
OVERLAY_JS=r'''
function paintOverlay(){const c=$('overlay'),ctx=c.getContext('2d'),d=current(),proj=$('projection').value,stage=$('stage').value,b=d.bounds[proj],w=1200,h=690,pad=28,chosen=DATA.methods.filter(m=>overlayMethods.has(m));c.width=w;c.height=h;ctx.clearRect(0,0,w,h);ctx.fillStyle='white';ctx.fillRect(0,0,w,h);
const pos=p=>[pad+(p[proj][0]-b[0])/(b[1]-b[0])*(w-2*pad),h-pad-(p[proj][1]-b[2])/(b[3]-b[2])*(h-2*pad)];let visible=[],memberships=0,shared=0;
for(const p of d.points){const methods=chosen.filter(m=>selected(p,m,stage));if(!methods.length)continue;visible.push(p);memberships+=methods.length;if(methods.length>1)shared++;const [x,y]=pos(p),r=stage.startsWith('final')?5:3;ctx.globalAlpha=.68;methods.forEach((m,i)=>{ctx.fillStyle=DATA.colors[DATA.methods.indexOf(m)];ctx.beginPath();ctx.moveTo(x,y);ctx.arc(x,y,r,2*Math.PI*i/methods.length,2*Math.PI*(i+1)/methods.length);ctx.closePath();ctx.fill()})}
if($('reference').checked){ctx.globalAlpha=.55;ctx.strokeStyle='#1b2933';ctx.lineWidth=.8;for(const p of d.points)if(p.reference){const [x,y]=pos(p);ctx.beginPath();ctx.moveTo(x-2,y-2);ctx.lineTo(x+2,y+2);ctx.moveTo(x-2,y+2);ctx.lineTo(x+2,y-2);ctx.stroke();visible.push(p)}ctx.globalAlpha=1;ctx.fillStyle='#111';for(const p of d.points)if(p.start.length){const [x,y]=pos(p);ctx.beginPath();ctx.moveTo(x,y-6);ctx.lineTo(x-5,y+4);ctx.lineTo(x+5,y+4);ctx.closePath();ctx.fill();visible.push(p)}}ctx.globalAlpha=1;
const unique=memberships===0?0:d.points.filter(p=>chosen.some(m=>selected(p,m,stage))).length;$('overlayStatus').textContent=`${chosen.length} 条路线 · ${unique} 个独立候选 · ${memberships} 条路线归属 · ${shared} 个多路线共享结构。多色扇形表示同一结构的多个来源，不偏移坐标。`;
plots.overlay={method:'all_routes',stage,count:unique,memberships,shared};c.onclick=e=>{const box=c.getBoundingClientRect(),x=(e.clientX-box.left)*w/box.width,y=(e.clientY-box.top)*h/box.height;let best=null,dist=144;for(const p of visible){const [a,b]=pos(p),dd=(x-a)**2+(y-b)**2;if(dd<dist){dist=dd;best=p}}if(best)detail(best)};
const base=`figures/${$('target').value}_${proj}_${stage}_overlay`;$('overlayLinks').innerHTML=`<a href="${base}.png">叠加图 PNG（全部路线）</a> · <a href="${base}.pdf">PDF</a>`;
}
'''
def main():
    data=json.loads((OUT/'space_data.json').read_text(encoding='utf-8'));template=TPL.read_text(encoding='utf-8')
    # Idempotent: do not duplicate the added section if rerun.
    if 'function paintOverlay()' not in template:
        template=template.replace('<h2>1 · 同一阶段，比较八条路线</h2>','<h2>1 · 八条路线叠加比较</h2>')
        template=template.replace('<p class="linkrow" id="overviewLinks"></p>', '<div class="controls" id="overlayToggles"></div><p class="muted" id="overlayStatus"></p><article class="panel"><button class="smallbutton" data-export="overlay">保存当前叠加图</button><canvas id="overlay" style="max-height:760px"></canvas></article><p id="overlayLinks"></p><details open><summary>各路线如何生成</summary><div id="routeNotes" class="grid"></div><p class="muted">C/D/E/F 均为 Agent 提出设计假设后，由本地程序扩增及预选择；不代表每个分子均为一次独立 LLM 输出。</p></details><h2>2 · 各路线单独查看</h2><p class="linkrow" id="overviewLinks"></p>')
        template=template.replace('2 · 同一路线，查看各筛选阶段','3 · 同一路线，查看各筛选阶段').replace('3 · 选中分子','4 · 选中分子')
        template=template.replace('const LABELS=',f'const ROUTE_NAMES={json.dumps(NAMES,ensure_ascii=False)},ROUTE_DESC={json.dumps(DESC,ensure_ascii=False)};let overlayMethods=new Set(DATA.methods);\nconst LABELS=')
        template=template.replace('function detail(p)',OVERLAY_JS+'\nfunction detail(p)')
        template=template.replace('${m}</span>','${m} · ${esc(ROUTE_NAMES[m])}</span>')
        template=template.replace('`${m} · ${LABELS[s]} · n=', '`${m} · ${esc(ROUTE_NAMES[m])} · ${LABELS[s]} · n=')
        template=template.replace("$('overview').innerHTML=", "$('overlayToggles').innerHTML=DATA.methods.map(m=>`<label><input type=\"checkbox\" data-overlay=\"${m}\" ${overlayMethods.has(m)?'checked':''}>${m} · ${esc(ROUTE_NAMES[m])}</label>`).join('');$('routeNotes').innerHTML=DATA.methods.map(m=>`<p><b>${m} · ${esc(ROUTE_NAMES[m])}</b><br>${esc(ROUTE_DESC[m])}</p>`).join('');paintOverlay();\n$('overview').innerHTML=")
        template=template.replace("document.addEventListener('click'", "$('overlayToggles').addEventListener('change',e=>{const m=e.target.dataset.overlay;if(!m)return;if(e.target.checked)overlayMethods.add(m);else overlayMethods.delete(m);paintOverlay()});\ndocument.addEventListener('click'")
        TPL.write_text(template,encoding='utf-8')
    (OUT/'chemical_space.html').write_text(template.replace('__DATA__',json.dumps(data,ensure_ascii=False,separators=(',',':')).replace('</','<\\/')),encoding='utf-8')
    # Label the unblinded review copy without altering its data token or ratings namespace.
    rp=OUT/'review_by_strategy.html';review=rp.read_text(encoding='utf-8')
    if 'id="routeGenerationNotes"' not in review:
        notes='<details id="routeGenerationNotes"><summary>各路线的生成方式</summary>'+''.join(f'<p><b>{m} · {NAMES[m]}</b>：{DESC[m]}</p>' for m in data['methods'])+'</details>'
        review=review.replace('<p id="brief"></p>','<p id="brief"></p>'+notes)
        for m in data['methods']:review=review.replace(f'<option value="{m}">{m}</option>',f'<option value="{m}">{m} · {NAMES[m]}</option>')
        rp.write_text(review,encoding='utf-8')
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42})
    summary=[]
    for target,d in data['targets'].items():
        ps=d['points']
        for proj in ['pca','tsne']:
            xy=np.array([p[proj] for p in ps]);b=d['bounds'][proj]
            for stage in data['stages']:
                groups=defaultdict(list);counts={m:0 for m in data['methods']}
                for i,p in enumerate(ps):
                    ms=tuple(m for m in data['methods'] if any(e['method']==m and stage in e['stages'] for e in p['entries']))
                    if ms:groups[ms].append(i)
                    for m in ms:counts[m]+=1
                fig,ax=plt.subplots(figsize=(13,8));size=28 if stage.startswith('final') else 13
                for ms,ix in groups.items():
                    for j,m in enumerate(ms):
                        angles=np.linspace(2*math.pi*j/len(ms),2*math.pi*(j+1)/len(ms),20)
                        vertices=[(-1,-1),(1,1),(0,0)]+list(zip(np.cos(angles),np.sin(angles)))+[(0,0)]
                        codes=[MplPath.MOVETO]*3+[MplPath.LINETO]*len(angles)+[MplPath.CLOSEPOLY]
                        marker='o' if len(ms)==1 else MplPath(vertices,codes)
                        ax.scatter(xy[ix,0],xy[ix,1],s=size,marker=marker,c=data['colors'][data['methods'].index(m)],alpha=.63,linewidths=0,rasterized=True)
                ref=np.array([p['reference'] for p in ps]);start=np.array([bool(p['start']) for p in ps])
                ax.scatter(xy[ref,0],xy[ref,1],c='#202a34',marker='x',s=12,linewidths=.65,alpha=.5,rasterized=True)
                ax.scatter(xy[start,0],xy[start,1],c='black',marker='^',s=50)
                handles=[Line2D([],[],marker='o',ls='',color=data['colors'][i],label=f'{m}: {EN[m]} (n={counts[m]})') for i,m in enumerate(data['methods'])]
                handles += [Line2D([],[],marker='x',ls='',color='#202a34',label='Curated knowledge'),Line2D([],[],marker='^',ls='',color='black',label='Starting points')]
                ax.legend(handles=handles,loc='upper left',bbox_to_anchor=(1.01,1),frameon=False,fontsize=9)
                ax.set_xlim(b[:2]);ax.set_ylim(b[2:]);ax.set_xticks([]);ax.set_yticks([]);ax.spines[['top','right']].set_visible(False)
                n=sum(map(len,groups.values()));shared=sum(len(v) for k,v in groups.items() if len(k)>1)
                ax.set_title(f'{target.upper()} | {proj.upper()} | {stage}\nAll {len(data["methods"])} routes in shared coordinates',fontsize=15)
                fig.text(.02,.025,f'{n} unique candidates; {sum(counts.values())} route memberships; {shared} shared structures. Multicolor sectors indicate shared origin.',fontsize=9)
                fig.text(.02,.005,'No coordinate jitter or refitting. C/D/E/F/F0: Agent-authored hypotheses with local expansion and preselection. 2D distances are not potency.',fontsize=8)
                fig.tight_layout(rect=(0,.065,1,1))
                stem=f'{target}_{proj}_{stage}_overlay'
                for ext in ['png','pdf']:fig.savefig(OUT/'figures'/f'{stem}.{ext}',dpi=160,facecolor='white')
                plt.close(fig);summary.append({'target':target,'projection':proj,'stage':stage,'unique':n,'memberships':sum(counts.values()),'shared':shared,'by_method':counts})
        print(target+' overlays complete',flush=True)
    (OUT/'overlay_counts.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
    (OUT/'route_descriptions.json').write_text(json.dumps({m:{'name':NAMES[m],'description':DESC[m]} for m in NAMES},ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps({'overlays':len(summary),'image_files':2*len(summary),'coordinates_refitted':False}))
if __name__=='__main__':main()
