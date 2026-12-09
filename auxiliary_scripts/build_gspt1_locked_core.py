"""Twenty additional core hypotheses with an exact, unsubstituted glutarimide lock."""
import csv
import hashlib
import html
import json
import re
import subprocess
from pathlib import Path
from rdkit import Chem, DataStructs
from rdkit.Chem import Descriptors, Crippen, rdMolDescriptors, Draw, rdFMCS
from build_gspt1_seed_designs import ROOT, SOURCE, BASE, SEED, GEN, EVIDENCE

OUT=ROOT/'outputs/gspt1_seed_designs'
SIDE='CNC(=O)Nc4ccccc4'
# Exact H count, degree and ring size prevent a merely partial substructure match.
LOCK=Chem.MolFromSmarts('[O;D1]=[C;R;D3]1[CH2;R;D2][CH2;R;D2][CH;R;D3]([N;D3])[C;R;D3](=[O;D1])[NH;R;D2]1')
SPECS=[
('环扩张','苄位插入CH2，五元内酰胺→六元','N2CCc3cc({R})ccc3C2=O','改变核心弯折与侧链出口的相对角度，保留内酰胺羰基作为局部受体。','多一个可动键可能增加结合构象代价。'),
('环扩张','羰基侧插入CH2，五元→六元','N2Cc3cc({R})ccc3CC2=O','与L01作插入位置配对，探索羰基离开芳环平面后的空间容忍。','失去原芳环—羰基共轭，核心识别可能改变。'),
('环扩张','苄位延长为三碳，五元→七元','N2CCCc3cc({R})ccc3C2=O','更大环允许不同外露表面，作为六元扩环的几何上界探针。','较高柔性与更大体积可能显著削弱活性。'),
('环扩张','两侧各插入CH2，五元→七元','N2CCc3cc({R})ccc3CC2=O','把新增长度分散到两侧，探索与L03不同的羰基方向和核心轮廓。','两个位置同时改变，不能归因于单一结构变量。'),
('杂原子插环','苄位与芳环间插入O','N2COc3cc({R})ccc3C2=O','在扩环同时引入醚氧，尝试以不同偶极方向组织外侧核心。','N–CH2–O片段稳定性以及新增受体的脱溶剂化均需关注。'),
('杂原子插环','七元含氧内酰胺','N2CCOc3cc({R})ccc3C2=O','与L05形成环长配对，将醚氧与核心N分隔，保留含氧扩环思路。','核心柔性增加，受体方向不一定适配。'),
('杂原子插环','插入砜桥形成六元环','N2CS(=O)(=O)c3cc({R})ccc3C2=O','四面体砜桥提供不同三维外形与强偶极，探索原平面外侧核心之外的空间。','两个砜氧增加极性；N–CH2–SO2区域的化学稳定性及通透性未验证。'),
('杂原子插环','CH2–O–CH2含氧七元环','N2COCc3cc({R})ccc3C2=O','用两个亚甲基包围醚氧，改变与L06相比的氧位置，构成插氧位置探针。','N–CH2–O稳定性和较高柔性可能不利。'),
('双氮稠合核','核心芳环A9/A22：双CH→N','N2Cc3nc({R})ncc3C2=O','两个环N重排核心受体分布；保留环尺寸、内酰胺和原末端以聚焦电子表面。','双N不等于两个单N效应相加，可能增加脱溶剂化代价。'),
('双氮稠合核','核心芳环A9/A23：双CH→N','N2Cc3nc({R})cnc3C2=O','改变两个受体的相对夹角，与L09比较不同N布局而非重复单N扫描。','电子贫化可能影响邻接连接基构象。'),
('双氮稠合核','核心芳环A22/A23：双CH→N','N2Cc3cc({R})nnc3C2=O','邻接双N形成新的核心偶极面，探索与分隔双N不同的识别表面。','邻接N布局缺少本CSV直接支持；稳定性与结合均不确定。'),
('稠合环跃迁','苯并核→噻吩并核，S邻近苄位','N2Cc3sc({R})cc3C2=O','六元芳环缩为五元含硫环，改变出口间距并保留芳香面。','出口矢量改变；噻吩代谢风险及活性损失均可能。'),
('稠合环跃迁','噻吩并核的S位置异构体','N2Cc3cc({R})sc3C2=O','将硫移向羰基侧，作为L12的区域异构配对，探查极化表面的方向性。','微小位置差异仍可能破坏三元复合物几何。'),
('稠合环跃迁','苯并核→呋喃并核','N2Cc3oc({R})cc3C2=O','用较小氧替代L12的硫，探索缩环后体积与极性的另一端。','呋喃稳定性与受体脱溶剂化可能成为限制。'),
('稠合环跃迁','苯并核→异噁唑并核','N2Cc3noc({R})c3C2=O','五元N/O杂环同时改变环尺寸和偶极方向，拓展不同于苯/单氮苯的核心。','改动幅度大且缺少直接SAR；N–O环稳定性也需关注。'),
('螺环三维化','核心苄位螺环丁基','N2C5(CCC5)c3cc({R})ccc3C2=O','在既有苄位引入紧凑三维环，尝试约束外侧核心形状而不动锚定环。','比先前螺环丙基更大，可能产生空间冲突。'),
('螺环三维化','核心苄位螺氧杂环丁基','N2C5(COC5)c3cc({R})ccc3C2=O','与L16作碳/氧配对，保持四元螺环轮廓并提供一个偏离原平面的受体。','醚氧不一定有匹配位点，螺环张力及合成难度增加。'),
('去芳构化','苯并核→饱和六元稠合核','N2CC3CC({R})CCC3C2=O','保留稠合拓扑但去除芳香平面，探索更多三维形状和非芳香识别面。','新增多个未指定立体中心；失去芳香面可能完全失活。'),
('去芳构化','部分饱和稠合核，保留一个双键','N2CC3=CC({R})CCC3C2=O','在全芳香与全饱和之间限制部分构象，作为L18的刚性配对探针。','双键位置及新增立体中心可能导致完全不同构象。'),
('螺环三维化','核心苄位螺四氢呋喃','N2C5(CCOC5)c3cc({R})ccc3C2=O','用五元含氧螺环展开三维表面，与L17比较环大小及醚氧方向。','较大螺环可能挤占蛋白表面；新增立体异构问题。'),
]

def locked(m):
    matches=m.GetSubstructMatches(LOCK)
    assert len(matches)==1,'exact glutarimide lock failed'
    match=matches[0]
    # 8 ring/carbonyl atoms plus the external connecting N; no extra substitution permitted.
    protected=set(match)-{match[5]}
    assert len(protected)==8
    return protected

def svg(m):
    blue=locked(m)
    res=rdFMCS.FindMCS([BASE,m],timeout=2,ringMatchesRingOnly=True,
        atomCompare=rdFMCS.AtomCompare.CompareElements,bondCompare=rdFMCS.BondCompare.CompareOrderExact)
    q=Chem.MolFromSmarts(res.smartsString); common=set(m.GetSubstructMatch(q))
    changed=set(range(m.GetNumAtoms()))-common-blue
    colors={i:(.67,.84,1.) for i in blue}|{i:(1.,.76,.40) for i in changed}
    bc={}
    for b in m.GetBonds():
        a,c=b.GetBeginAtomIdx(),b.GetEndAtomIdx()
        if a in blue and c in blue: bc[b.GetIdx()]=(.67,.84,1.)
        elif a in changed or c in changed:bc[b.GetIdx()]=(1.,.76,.40)
    d=Draw.rdMolDraw2D.MolDraw2DSVG(420,260)
    d.DrawMolecule(m,highlightAtoms=list(colors),highlightBonds=list(bc),highlightAtomColors=colors,highlightBondColors=bc)
    d.FinishDrawing();return d.GetDrawingText().split('?>')[-1]

def build():
    old=json.loads((OUT/'designs.json').read_text(encoding='utf-8'))
    assert old['source_sha256']==hashlib.sha256(SOURCE.read_bytes()).hexdigest()
    prior={Chem.MolToSmiles(Chem.MolFromSmiles(d['smiles']),isomericSmiles=False) for d in old['designs']}
    with SOURCE.open(encoding='utf-8-sig') as f:
        for row in csv.DictReader(f):
            m=Chem.MolFromSmiles(row['smiles'])
            if m:prior.add(Chem.MolToSmiles(m,isomericSmiles=False))
    records=[];rows=[];seen=set()
    for i,(family,name,core,why,risk) in enumerate(SPECS,1):
        smi='O=C1CCC('+core.replace('{R}',SIDE)+')C(=O)N1'
        m=Chem.MolFromSmiles(smi);assert m is not None,name
        Chem.SanitizeMol(m);locked(m)
        assert not any(a.GetNumRadicalElectrons() for a in m.GetAtoms())
        assert len(Chem.GetMolFrags(m))==1
        canonical=Chem.MolToSmiles(m);key=Chem.MolToSmiles(m,isomericSmiles=False)
        assert key not in prior|seen,('duplicate',name);seen.add(key)
        assert m.HasSubstructMatch(Chem.MolFromSmiles('CNC(=O)Nc1ccccc1'))
        r=dict(id=f'L{i:02d}',family=family,name=name,smiles=canonical,rationale=why,risk=risk,
               locked_glutarimide=True,activity=None,predicted_activity=None,
               mw=round(Descriptors.MolWt(m),1),clogp=round(Crippen.MolLogP(m),2),
               tpsa=round(rdMolDescriptors.CalcTPSA(m),1),
               unassigned_stereo=sum(x[1]=='?' for x in Chem.FindMolChiralCenters(m,includeUnassigned=True)),
               evidence_rows=[1099,1105,1111,1117,1123,1129,1135,1141,1189,1067,1073])
        records.append(r)
        rows.append(f'''<tr class="candidate" data-family="{family}"><td>{svg(m)}<details><summary>SMILES</summary><code>{canonical}</code></details></td><td><b>{r['id']}</b><h3>{name}</h3><p>{family}</p><p>MW {r['mw']}<br>cLogP {r['clogp']}<br>TPSA {r['tpsa']} Å²</p><small>未指定立体中心：{r['unassigned_stereo']} 个</small></td><td><p>{why}</p><p><a href="#evidence">来源E4/E5</a>：提供保留脲NH与谨慎改核的边界；并非证明本候选改造有益。</p><strong>无候选实验DC50</strong></td><td>{risk}</td></tr>''')
    assert len(records)==20
    evidence=json.loads((ROOT/'outputs/gspt1_sar/sar_evidence.json').read_text(encoding='utf-8'))
    byrow={o['row']['source_row']:o for o in evidence['observations']}
    ev=[]
    for row in records[0]['evidence_rows']:
        o=byrow[row]
        ev.append(f"<tr><td>{html.escape(o['name'])}</td><td>{html.escape(o['segment'])}</td><td>样本{o['article']}，页{o['row']['page_index']}，CSV记录{row}</td></tr>")
    css=re.search(r'<style>(.*?)</style>',(OUT/'design_report.html').read_text(encoding='utf-8'),re.S)[1]
    options=''.join(f'<option>{x}</option>' for x in dict.fromkeys(d['family'] for d in records))
    page=f'''<!doctype html><html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>锁定戊二酰亚胺：20个外侧核心设计</title><style>{css}td svg{{width:100%;height:auto}}.design-table th:first-child{{width:35%}}.design-table th:nth-child(2){{width:20%}}</style></head><body><main>
<header><div class="eyebrow">GSPT1 / LOCKED GLUTARIMIDE</div><h1>锁定CRBN锚定环，改造外侧核心</h1><p>新增20个候选，不重复上一批60个或当前CSV可解析结构。全部保留六元戊二酰亚胺的环原子、两个羰基、NH、环上氢数及原碳—N连接，不做环上取代、扩缩环或NH封闭。</p><p class="notice">蓝色：锁定的戊二酰亚胺。橙色：相对输入母体的计算结构差异。保留关键锚定环不等于证明CRBN结合或GSPT1降解仍然有效。所有新候选均为设计假设，未预测DC50，也未检索专利新颖性。</p></header>
<section class="seed"><div>{svg(BASE)}</div><div><h2>固定部分与可变部分</h2><p>母体：样本5化合物7，DC50 12 nM，CSV记录1099，页4。所有候选同时保留原末端苯基脲与两个脲NH，将变量集中在外侧核心。</p><p>戊二酰亚胺是本系列CRBN识别的关键锚定部分，而非共价反应弹头；其余结构影响外露界面和底物招募。依据：<a href="https://www.nature.com/articles/nsmb.2874">CRBN结构研究</a>与<a href="https://www.nature.com/articles/nature18611">GSPT1三元复合物研究</a>。不将这些背景文献当成新候选的活性证据。</p></div></section>
<div class="routes"><div><h3>L01–L08：扩环与插环</h3><p>探索插入位置、环尺寸以及O/砜桥布局；优先比较L01/L02及L05/L06。优先指信息获取顺序，不代表效力排名。</p></div><div><h3>L09–L15：杂芳稠合核</h3><p>双N布局、五元杂芳环及区域异构体，改变外侧核心的电子与几何表面，不重复先前的单N扫描。</p></div><div><h3>L16–L20：三维化</h3><p>螺环与去芳构化扩大形状空间；属于高风险探索，新增立体中心未指定，不宣称所有异构体等效。</p></div></div>
<details id="evidence"><summary>CSV设计边界与来源（E4/E5）</summary><p>{html.escape(EVIDENCE[3][3])}</p><p>{html.escape(EVIDENCE[4][3])}</p><p>这些为条件性观察；条件字段不充分。核心氧化改变变弱的记录提示改核风险，而不是任何新核心有效的证据。</p><table><thead><tr><th>化合物</th><th>原始DC50</th><th>来源</th></tr></thead><tbody>{''.join(ev)}</tbody></table></details>
<div class="toolbar"><input id="q" placeholder="搜索编号、核心或理由" aria-label="搜索"><select id="family" aria-label="改造类型"><option value="">全部改造类型</option>{options}</select><span id="count">20 / 20</span><button onclick="window.print()">打印</button></div>
<div class="scroll"><table class="design-table"><thead><tr><th>候选结构 / 锁定环</th><th>具体改造 / 计算描述符</th><th>潜在理由与依据</th><th>主要风险</th></tr></thead><tbody>{''.join(rows)}</tbody></table></div>
<footer><p>原子/键高亮由最大共同子结构计算得到，对称映射与删除部分须结合完整结构阅读。描述符为RDKit计算，不是实验测量。未做对接、活性预测、合成可行性或专利检索。CSV含12条不可解析结构记录，不能对它们完成去重；新颖性仅限已解析集合与上一批设计。</p><p>保留输入母体的立体未指定状态；“环不变”指二维结构与连接不变，不是已确认结合构象不变。原报告中的C17–C19为旧的环上氟化探索，本批明确不采用；历史报告保留未覆盖。</p></footer></main>
<script>function filter(){{let n=0;const q=document.getElementById('q').value.toLowerCase(),f=document.getElementById('family').value;document.querySelectorAll('.candidate').forEach(r=>{{r.hidden=!!((f&&r.dataset.family!==f)||(q&&!r.textContent.toLowerCase().includes(q)));if(!r.hidden)n++}});document.getElementById('count').textContent=n+' / 20'}}document.getElementById('q').addEventListener('input',filter);document.getElementById('family').addEventListener('change',filter);document.querySelectorAll('a[href="#evidence"]').forEach(a=>a.addEventListener('click',()=>document.getElementById('evidence').open=true));</script></body></html>'''
    (OUT/'locked_core_report.html').write_text(page,encoding='utf-8')
    (OUT/'locked_core_designs.json').write_text(json.dumps(records,ensure_ascii=False,indent=2),encoding='utf-8')
    w=Chem.SDWriter(str(OUT/'locked_core_designs.sdf'))
    for d in records:
        m=Chem.MolFromSmiles(d['smiles']);m.SetProp('_Name',d['id']);m.SetProp('Status','Hypothesis only; exact glutarimide retained');w.write(m)
    w.close()
    loaded=list(Chem.SDMolSupplier(str(OUT/'locked_core_designs.sdf')))
    assert len(loaded)==20
    for m,r in zip(loaded,records):
        locked(m);assert Chem.MolToSmiles(m)==r['smiles']
    js=re.search(r'<script>(.*?)</script>',page,re.S)[1]
    subprocess.run(['node','--check'],input=js,text=True,check=True,capture_output=True)
    Draw.MolsToGridImage([Chem.MolFromSmiles(r['smiles']) for r in records],molsPerRow=4,subImgSize=(420,270),legends=[r['id'] for r in records]).save(str(OUT/'locked_core_check.png'))
    print('20 unique new candidates; exact glutarimide lock, SDF roundtrip and JS syntax passed.')

if __name__=='__main__':build()
