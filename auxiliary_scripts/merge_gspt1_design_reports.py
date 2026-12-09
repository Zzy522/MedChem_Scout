"""Merge the locked-core batch and show a rationale-led shortlist, not predicted potency."""
import html
import json
import re
import subprocess
from collections import Counter
from rdkit import Chem
from build_gspt1_seed_designs import OUT
from build_gspt1_locked_core import svg, locked

PICKS=[
('F01','从已有3-Cl/4-Me（1 nM）保留对位Me，仅将间位Cl缩为F；原核心及两个脲NH均保留，局部变量最清楚。','Cl→F可能损失接触面积，不能推断优于1 nM。','E2'),
('F05','以已有4-Cl（3 nM）为参照，仅在间位加小F；比扩环、插氧等核心改造更接近已出现活性的架构。','新增F未必有益，可能改变电子与构象。','E1,E2'),
('F06','保留已有4-F（3 nM）方向并加入间位Cl，结合已观察到的间位Cl容忍线索。','两个位点不能假设具有加和增益。','E1,E2'),
('F07','保留对位F并用间位F作小体积扫描；比多Cl或大芳环的体积增长更克制。','双F组合无直接活性记录。','E1,E2'),
('F14','围绕已有3-Cl/4-Me组合，将Me替换为CHF2，保留碳连接和取代方向，探索局部电子/体积调整。','CHF2更大且改变极性，不能保证维持原接触。','E2'),
('F02','对已有3-Cl/4-Me仅将Me延长为Et，是检验对位疏水空间的清楚单点扩展。','数据中增大芳香面积可变弱，过度占据空间是主要风险。','E2,E3'),
('F08','在已有4-Cl架构上用邻位小F作构象探针；保留核心及脲NH，不同时改变环系。','邻位取代可能使芳基脲扭转到不利角度。','E1,E2'),
('F15','以较小间位F搭配对位CHF2，作为F14的Cl/F配对；若需要缩小间位体积，这是直接的比较方向。','属于组合外推，依据弱于F01/F05。','E2'),
('F09','邻位F/对位Me保留较紧凑的芳基末端，作为F01的取代位置异构对照，检验位置而非仅增加取代。','对位Me单独作用及邻位F作用均未由CSV充分分离。','E2'),
('C14','外侧核心A9位仅H→F，其余母体与戊二酰亚胺完全不变；作为少量核心探索中改动最小的一类。','末端F的SAR不能直接迁移到核心；其依据比前述外围候选弱。','E1,E5'),
]

def merge():
    path=OUT/'design_report.html';page=path.read_text(encoding='utf-8')
    if 'id="expert-shortlist"' in page:
        raise RuntimeError('Already merged. Rebuild with build_gspt1_seed_designs.py to refresh safely.')
    base=json.loads((OUT/'designs.json').read_text(encoding='utf-8'))['designs']
    added=json.loads((OUT/'locked_core_designs.json').read_text(encoding='utf-8'))
    for d in added:
        d.update(code='L',category='锁定弹头母核优化',priority='探索',evidence_ids=['E4','E5'],stereo_unassigned=d['unassigned_stereo'])
    records=base+added
    assert len(records)==80 and len({d['id'] for d in records})==80
    assert len({Chem.MolToSmiles(Chem.MolFromSmiles(d['smiles']),isomericSmiles=False) for d in records})==80
    rows=[]
    for d in added:
        rows.append(f'''<tr class="candidate" data-id="{d['id']}" data-priority="探索"><td class="structure">{svg(Chem.MolFromSmiles(d['smiles']))}<details><summary>SMILES / 复制</summary><code>{d['smiles']}</code><button class="copy" data-id="{d['id']}">复制SMILES</button></details></td><td><span class="id">{d['id']}</span><h3>{d['name']}</h3><p>{d['family']}</p><p>MW {d['mw']} · cLogP {d['clogp']}<br>TPSA {d['tpsa']} Å²<br>未指定立体中心 {d['unassigned_stereo']} 个</p></td><td>{d['rationale']}<p>数据边界：<a class="ref" href="#E4">E4</a><a class="ref" href="#E5">E5</a>。并非新改造的活性证据。</p></td><td>{d['risk']}<p><b>无候选实验DC50</b></p></td></tr>''')
    section='<section class="design-section" data-category="L"><h2>锁定弹头母核优化 <span>新增20个</span></h2><p>蓝色为完全保留的戊二酰亚胺；橙色为计算差异。全部保留两个羰基、NH、环上氢数和原C–N连接。环不变不代表已证实CRBN结合不变。</p><div class="scroll"><table class="design-table"><thead><tr><th>结构</th><th>改造与计算性质</th><th>设计理由</th><th>风险与活性状态</th></tr></thead><tbody>'+''.join(rows)+'</tbody></table></div></section>'
    page=page.replace('<footer>',section+'<footer>',1)
    shortlist=[];shortrows=[];lookup={d['id']:d for d in records}
    for i,(ident,why,risk,refs) in enumerate(PICKS,1):
        d=lookup[ident];locked(Chem.MolFromSmiles(d['smiles']))
        shortlist.append(dict(d,review_order=i,selection_reason=why,selection_risk=risk))
        links=' '.join(f'<a class="ref" href="#{r}">{r}</a>' for r in refs.split(','))
        shortrows.append(f'''<tr><td class="structure">{svg(Chem.MolFromSmiles(d['smiles']))}<details><summary>SMILES</summary><code>{d['smiles']}</code><button class="copy" data-id="{ident}">复制SMILES</button></details></td><td><span class="id">{ident}</span><h3>{d['name']}</h3><p>审阅顺序 {i}，非效力排名</p></td><td>{why}<p>{links}</p></td><td>{risk}<p><b>未测定；未预测DC50</b></p></td></tr>''')
    block='''<section id="expert-shortlist"><h2>药物化学视角：优先考虑的10个候选</h2><p>这是基于当前CSV的SAR距离、改动幅度及关键基团保留作出的定性选择，不是经过验证的专家共识、预测效力排名或成功概率。10个候选都通过严格的戊二酰亚胺完整性检查。</p><p>选择偏向9个外围片段设计，加1个小幅核心改造。新增L系列虽更具结构探索性，但扩环、杂环置换和去芳构化对结合几何影响更大，故本轮不为凑齐类别而选入。C17–C19改动锚定环，明确排除；其他未入选不代表无活性。</p><details open><summary>展开/收起10个结构及入选理由</summary><div class="scroll"><table class="design-table"><thead><tr><th>候选结构</th><th>编号 / 改造</th><th>为什么优先考虑</th><th>保留的疑虑</th></tr></thead><tbody>'''+''.join(shortrows)+'</tbody></table></div></details></section>'
    page=page.replace('<div class="toolbar">',block+'<div class="toolbar">',1)
    page=page.replace('60 个','80 个').replace('全部 60','全部 80').replace("+' / '+records.length+' 个候选'", "+' / '+records.length+' 个候选'")
    page=page.replace("n+' / 60 个候选'","n+' / 80 个候选'").replace('gspt1_60_design_hypotheses.json','gspt1_80_design_hypotheses.json')
    page=page.replace('母核优化 20 个。设计目标','原母核优化 20 个，新增锁定弹头母核优化 20 个。设计目标')
    page=page.replace('GSPT1 母体衍生设计 · 60 个假设','GSPT1 母体衍生设计 · 80 个假设')
    page=page.replace('<button class="tab" data-cat="all">','<button class="tab" data-cat="L">锁定弹头 20</button><button class="tab" data-cat="all">',1)
    page=page.replace('<h2>数据如何约束设计</h2>','<p class="notice">历史C17–C19改变了戊二酰亚胺环，不符合当前锁定弹头策略，仅保留用于追溯，不进入10个优先候选。新增L01–L20全部锁定该环。</p><h2>数据如何约束设计</h2>',1)
    payload=json.dumps(records,ensure_ascii=False).replace('</','<\\/')
    page=re.sub(r'(<script id="data" type="application/json">).*?(</script>)',lambda m:m[1]+payload+m[2],page,flags=re.S)
    page=page.replace("a.download='gspt1_80_design_hypotheses.json'","a.download='gspt1_80_design_hypotheses.json'")
    page=page.replace('<button id="download">','<a href="#expert-shortlist">查看优先10个</a><button id="download">',1)
    assert page.count('class="candidate"')==80
    assert page.count('class="design-section"')==4
    assert len(shortlist)==10
    for js in re.findall(r'<script>(.*?)</script>',page,re.S):
        subprocess.run(['node','--check'],input=js,text=True,capture_output=True,check=True)
    path.write_text(page,encoding='utf-8')
    (OUT/'merged_designs.json').write_text(json.dumps(records,ensure_ascii=False,indent=2),encoding='utf-8')
    (OUT/'priority10.json').write_text(json.dumps(shortlist,ensure_ascii=False,indent=2),encoding='utf-8')
    print('Merged: 80 unique candidates, 4 categories, 10 exact-glutarimide-locked shortlist members; JavaScript syntax passed.')

if __name__=='__main__':merge()
