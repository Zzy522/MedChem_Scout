"""Scaffold pages rendered exclusively from the audited SAR evidence file."""
import html
import json
from collections import defaultdict
from pathlib import Path
from rdkit import Chem
from rdkit.Chem import Draw
from rdkit.Chem.Scaffolds import MurckoScaffold
from gspt1_sar_designs import propose

def svg(mol, core=None):
    d=Draw.rdMolDraw2D.MolDraw2DSVG(300,190)
    matched=set(mol.GetSubstructMatch(core)) if core is not None else set(range(mol.GetNumAtoms()))
    atoms=[a.GetIdx() for a in mol.GetAtoms() if a.GetIdx() not in matched]
    bonds=[b.GetIdx() for b in mol.GetBonds() if b.GetBeginAtomIdx() not in matched or b.GetEndAtomIdx() not in matched]
    d.DrawMolecule(mol,highlightAtoms=atoms,highlightBonds=bonds,highlightAtomColors={i:(1,.72,.30) for i in atoms},highlightBondColors={i:(1,.72,.30) for i in bonds}); d.FinishDrawing()
    return d.GetDrawingText().split('?>')[-1]

def add_scaffold_pages(output):
    data=json.loads((output/'sar_evidence.json').read_text(encoding='utf-8'))
    groups=defaultdict(list); keys={}; cores={}
    for o in data['observations']:
        m=Chem.MolFromSmiles(o['smiles'])
        core=MurckoScaffold.GetScaffoldForMol(m)
        # Scaffold topology is grouped without stereochemistry; original structures retain it.
        Chem.RemoveStereochemistry(core)
        s=Chem.MolToSmiles(core)
        key=s or ('acyclic:'+o['smiles'])
        keys[o['smiles']]=key; cores[key]=core if s else m
        groups[key].append(o)
    ordered=sorted(groups,key=lambda k:(-len({o['smiles'] for o in groups[k]}),k))
    ids={k:f'S{i:02d}' for i,k in enumerate(ordered,1)}
    e=lambda s:html.escape(str(s))
    def ref(o):
        return f"样本 {e(o['article'])} · CSV记录 {o['row']['source_row']} · 页 {e(o['row'].get('page_index') or '未提供')}"
    def value(o): return f"{e(o['segment'])}（{e(o['qualifier'])}{o['nm']:.6g} nM）"
    panels=[]; index=[]; all_designs=[]
    # Exclude every raw input structure, including entries without DC50, from novel proposals.
    import csv
    existing=set(keys)
    for row in csv.DictReader(Path(data['meta']['source']).open(encoding='utf-8-sig')):
        m=Chem.MolFromSmiles(row.get('smiles',''))
        if m is not None: existing.add(Chem.MolToSmiles(m,isomericSmiles=True))
    for k in ordered:
        obs=groups[k]; sid=ids[k]; members=defaultdict(list)
        for o in obs: members[o['smiles']].append(o)
        related=[p for p in data['pairs'] if k in (keys[p['a']['smiles']],keys[p['b']['smiles']])]
        internal=[p for p in related if keys[p['a']['smiles']]==keys[p['b']['smiles']]]
        distinct={(min(p['a']['smiles'],p['b']['smiles']),max(p['a']['smiles'],p['b']['smiles'])) for p in internal}
        trs=[]
        exact=[o['nm'] for o in obs if o['qualifier']=='=']
        extrema={min(exact),max(exact)} if exact else set()
        def emphasized(o):
            val=value(o)
            return '<strong class="extreme">'+val+'</strong>' if o['qualifier']=='=' and o['nm'] in extrema else val
        for smi, entries in sorted(members.items(),key=lambda item:min(o['nm'] for o in item[1])):
            names=sorted({o['name'] for o in entries})
            evidence=''.join(f"<p><b>{e(o['name'])}</b> · {emphasized(o)}<br>{e(o['cell'] or '细胞系未知')} / {e(o['time_h'] if o['time_h'] is not None else '时间未知')} / {e(o['assay'] or '方法未知')}<br><small>{ref(o)}</small></p>" for o in entries)
            trs.append(f'<tr><td class="molecule">{svg(Chem.MolFromSmiles(smi),cores[k])}<details><summary>原始分子SMILES</summary><code>{e(smi)}</code></details></td><td><b>{e(" / ".join(names))}</b></td><td>{evidence}</td><td>证据不足以跨条件排名。仅按已报告DC50的数值排序用于浏览；全部记录均保留。</td></tr>')
        paths=[]; suggestions=[]; seen=set()
        for p in related:
            a,b=p['a'],p['b']; cross=keys[a['smiles']]!=keys[b['smiles']]
            label='跨母核比较' if cross else '同母核局部比较'
            paths.append(f"<li><b>{label} · {e(a['name'])} → {e(b['name'])}</b>：{value(a)} → {value(b)}。{e(p['trend'])}。<br>计算差异片段：<code>{e(p['change']['fragments'][0])} → {e(p['change']['fragments'][1])}</code>（片段不是完整取代基命名）。<br><span class='badge'>{e(p['status'])}</span> {e(p['limitations'])}；反向趋势记录：{e(p['counter_rows'] or '候选范围未发现')}。<br><small>{ref(a)}；{ref(b)}</small></li>")
            token=(a['smiles'],b['smiles'])
            if cross or token in seen or not p['fold'] or p['fold']==1: continue
            seen.add(token)
            best=b if p['fold']>1 else a; other=a if p['fold']>1 else b
            fbest=p['change']['fragments'][1] if p['fold']>1 else p['change']['fragments'][0]
            fother=p['change']['fragments'][0] if p['fold']>1 else p['change']['fragments'][1]
            suggestions.append(f"片段优化方向：从 {e(other['name'])} 的外围差异 <code>{e(fother)}</code> 向 {e(best['name'])} 的 <code>{e(fbest)}</code> 调整；以该较低DC50结构的侧链形态作为后续小幅替换起点。已有记录为 {value(other)} → {value(best)}。这是本对支持的数值方向，不保证新分子同向改善；片段连接位置应以高亮全结构为准。<span class='assessment'>{e(p['limitations'])}</span> 来源：{ref(other)}；{ref(best)}。")
        summary=f"该母核覆盖 {len(members)} 个已有结构、{len(obs)} 条DC50观测，形成 {len(distinct)} 对同母核局部结构比较（观测级 {len(internal)} 条）。"
        if not distinct:
            summary+=' 当前没有满足局部变化筛选的同母核支持对，无法建立母核内优化趋势。'
        else:
            summary+=' 所列箭头为支持记录的比较方向，不代表合成顺序；条件缺失限制了因果归因，重复观测及疑似重复样本不能增加独立证据强度。'
        if not suggestions:
            suggestions=['当前母核缺少局部结构对，暂不能从CSV确定哪一个外围片段应增大、缩小或替换；该页保留结构—活性对照，不指定有利变化。']
        suggestion_html=''.join('<li>'+s+'</li>' for s in suggestions[:3])
        designs=propose(k,internal,existing) if internal else []
        design_rows=[]
        for j,d in enumerate(designs,1):
            d.update(id=f'{sid}-H{j:02d}',scaffold_id=sid,scaffold_smiles=k)
            all_designs.append(d);existing.add(d['smiles'])
            design_rows.append(f"<tr><td class='molecule'>{svg(Chem.MolFromSmiles(d['smiles']),cores[k])}<details><summary>候选SMILES</summary><code>{e(d['smiles'])}</code></details></td><td><b>{d['id']}</b><br>基于 {e(d['parent'])}<p>{e(d['edit'])}（原子编号为母体SMILES解析后1起始编号）</p></td><td><b>DC50：未测定</b><p>{e(d['rationale'])}</p><small>设计依据：样本 {e(d['article'])}，CSV记录 {e(d['source_rows'])}；{e(d['parent'])} {e(d['parent_dc50'])} vs {e(d['comparator'])} {e(d['comparator_dc50'])}。此来源支持已有分子，不是新候选的实验证据。</small></td></tr>")
        design_html=("<h3>同母核设计候选 · 非实验数据</h3><p>由助手提出小范围片段编辑，RDKit校验结构和母核一致性；未使用活性预测模型。以下候选均不在原CSV可解析结构中，不代表具有更高活性或已知合成可行性。</p><div class='scroll'><table class='design-table'><thead><tr><th>候选结构（外围高亮）</th><th>具体编辑</th><th>活性状态与设计理由</th></tr></thead><tbody>"+''.join(design_rows)+"</tbody></table></div>") if designs else ''
        pages=f'''<section class="scaffold-page" id="{sid}" hidden><h2>{sid} · 母核SAR</h2><div class="core-head"><div class="molecule">{svg(cores[k])}</div><div><p>{summary}</p><details><summary>母核定义与SMILES</summary><code>{e(k)}</code></details><p>建议性质：待验证假设；当前无较高置信度结论。</p></div></div><h3>基于现有数据的优化路径</h3><p>按实验条件逐对阅读，不将不同条件串成连续改进路线。跨母核边单独标识；相同骨架不等于实验可比。</p><details open><summary>{len(paths)} 条证据连接</summary><ol class="path-list">{''.join(paths) or '<li>暂无局部结构对；本页仅作已有活性证据目录。</li>'}</ol></details><h3>药物化学视角：优先验证的优化建议</h3><ol>{suggestion_html}</ol><p>先确认结构与DC50重复性，再沿证据支持的局部差异逐步验证。Dmax、其他靶点和PK仅在原CSV已提供时作为后续评价依据；不能从DC50单独推断选择性、机制或成药性。</p><h3>结构—活性明细（结构首列）</h3><div class="scroll"><table><thead><tr><th>已有分子结构</th><th>支持化合物</th><th>全部DC50与来源</th><th>解释边界</th></tr></thead><tbody>{''.join(trs)}</tbody></table></div></section>'''
        pages=pages.replace('先确认结构与DC50重复性，再沿证据支持的局部差异逐步验证。Dmax、其他靶点和PK仅在原CSV已提供时作为后续评价依据；不能从DC50单独推断选择性、机制或成药性。','具体设计优先保留母核，围绕上列较低DC50分子的外围片段作小范围替换；新候选为设计假设。')
        pages=pages.replace('<h3>结构—活性明细（结构首列）</h3>','<h3>结构—活性明细（结构首列）</h3><p>橙色高亮：母核外原子及连接键。<strong>黑体</strong>：本页精确数值中最低/最高DC50（仅数值极值；上下限不参与排名）。</p>')
        pages=pages.replace('</div></section>','</div>'+design_html+'</section>')
        panels.append(pages);index.append(dict(id=sid,scaffold=k,structures=len(members),observations=len(obs),internal_pairs=len(internal),design_candidates=len(designs)))
    nav='<div class="controls"><button id="scaffold-prev">上一母核</button><label>母核分页 <select id="scaffold-select">'+''.join(f'<option value="{x["id"]}">{x["id"]} · {x["structures"]} 结构 / {x["observations"]} 观测</option>' for x in index)+'</select></label><button id="scaffold-next">下一母核</button><span id="scaffold-position"></span></div>'
    block='<section id="scaffold-browser"><h2>按母核浏览SAR</h2><p>母核采用精确 Bemis–Murcko 环系与连接骨架（忽略母核立体标记，保留每个分子的立体结构）。不同环系/连接链会分为不同页；这是可复现的结构分组，不意味着所有分子共享一个药效团。</p>'+nav+''.join(panels)+'</section>'
    path=output/'gspt1_sar_report.html';page=path.read_text(encoding='utf-8')
    start=page.index('<div class="controls"><input id="search"')
    end=page.index('<h2>全部可解析GSPT1 DC50证据</h2>')
    page=page[:start]+block+'<details id="all-sar"><summary>展开原始SAR总表（默认隐藏）</summary>'+page[start:end]+'</details>'+page[end:]
    page=page.replace('</style>','.core-head{display:flex;gap:24px;align-items:center;flex-wrap:wrap}.core-head>div:last-child{flex:1;min-width:240px}.molecule{width:300px;min-width:300px;background:white}.molecule svg{display:block;width:300px;height:190px}.scaffold-page[hidden]{display:none}.path-list{max-height:380px;overflow:auto}.path-list li{padding:10px 0;border-bottom:1px solid #dce3ea}#all-sar{margin-top:30px}#scaffold-browser{margin:25px 0}button:disabled{opacity:.4}</style>')
    page=page.replace('</html>','''<script>const picker=document.getElementById('scaffold-select');const pages=[...document.querySelectorAll('.scaffold-page')];function choose(){pages.forEach(p=>p.hidden=p.id!==picker.value);document.getElementById('scaffold-position').textContent=(picker.selectedIndex+1)+' / '+pages.length;document.getElementById('scaffold-prev').disabled=picker.selectedIndex===0;document.getElementById('scaffold-next').disabled=picker.selectedIndex===pages.length-1;}picker.addEventListener('change',choose);document.getElementById('scaffold-prev').addEventListener('click',()=>{picker.selectedIndex=Math.max(0,picker.selectedIndex-1);choose()});document.getElementById('scaffold-next').addEventListener('click',()=>{picker.selectedIndex=Math.min(pages.length-1,picker.selectedIndex+1);choose()});choose();</script></html>''')
    path.write_text(page,encoding='utf-8')
    from gspt1_sar_display import configure_assessment_display
    configure_assessment_display(output)
    (output/'scaffold_index.json').write_text(json.dumps(index,ensure_ascii=False,indent=2),encoding='utf-8')
    (output/'design_hypotheses.json').write_text(json.dumps(all_designs,ensure_ascii=False,indent=2),encoding='utf-8')
    print('Scaffold pages:',len(index),'structures:',sum(x['structures'] for x in index))

if __name__=='__main__':
    add_scaffold_pages(Path('outputs/gspt1_sar'))
