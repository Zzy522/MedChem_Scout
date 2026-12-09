"""CSV-only, conservative and source-linked GSPT1 SAR report."""
import argparse
import csv
import hashlib
import html
import itertools
import json
import re
from collections import defaultdict, Counter
from pathlib import Path

from rdkit import Chem, DataStructs
from rdkit.Chem import rdFMCS, rdFingerprintGenerator, Draw

NUM = r'\d+(?:\.\d+)?(?:[eE][+-]?\d+)?'
VALUE = re.compile(r'\s*([<>≤≥~≈]?)[ ]*('+NUM+r')(?:\s*±\s*('+NUM+r'))?\s*(pM|nM|[uµμ]M|mM|M)?\s*(.*)$')
FACTORS = {'pM': .001, 'nM': 1, 'uM': 1000, 'mM': 1e6, 'M': 1e9}

def parse(text, unit=''):
    result = []
    for part in text.split(';'):
        m = VALUE.fullmatch(part.strip())
        if not m:
            raise ValueError('无法无歧义解析浓度: '+part)
        qualifier, number, error, u, tail = m.groups()
        u = (u or unit).replace('µ', 'u').replace('μ', 'u').strip()
        if u not in FACTORS or float(number) <= 0:
            raise ValueError('单位缺失/无效或浓度非正')
        if tail.strip() and not re.fullmatch(r'\([^()]*\)', tail.strip()):
            raise ValueError('浓度后存在未解析文本: '+tail)
        time = re.search(r'('+NUM+r')\s*(h|hr|hours|min)\b', tail, re.I)
        assay = next((x for x in ['Lumit', 'WB', 'HiBiT', 'Western blot'] if x.lower() in tail.lower()), '')
        result.append(dict(nm=float(number)*FACTORS[u], error_nm=float(error)*FACTORS[u] if error else None,
                           qualifier=qualifier or '=', time_h=float(time[1])/(60 if time and time[2].lower()=='min' else 1) if time else None,
                           assay=assay, segment=part.strip()))
    return result

def structure(s):
    mol = Chem.MolFromSmiles(s)
    if mol is None:
        return None
    # Do not guess corrections, strip salts or merge different stereochemistry.
    return mol

def delta(a, b):
    mcs = rdFMCS.FindMCS([a,b], timeout=1, ringMatchesRingOnly=True, completeRingsOnly=True,
                        bondCompare=rdFMCS.BondCompare.CompareOrderExact, matchValences=True)
    if mcs.canceled or not mcs.numAtoms:
        return None
    core = Chem.MolFromSmarts(mcs.smartsString)
    ma, mb = a.GetSubstructMatch(core), b.GetSubstructMatch(core)
    changed = [sorted(set(range(m.GetNumAtoms()))-set(match)) for m,match in [(a,ma),(b,mb)]]
    fraction = mcs.numAtoms/max(a.GetNumHeavyAtoms(), b.GetNumHeavyAtoms())
    sites=[]
    for mol,match,removed in [(a,ma,changed[0]),(b,mb,changed[1])]:
        sites.append({match.index(n.GetIdx()) for idx in removed for n in mol.GetAtomWithIdx(idx).GetNeighbors() if n.GetIdx() in match})
    local = fraction >= .8 and max(map(len,changed)) <= 8 and len(sites[0]|sites[1]) <= 1 and bool(changed[0] or changed[1])
    fragments=[Chem.MolFragmentToSmiles(m, atomsToUse=c) if c else '∅（无额外重原子）' for m,c in zip([a,b],changed)]
    # A single reported attachment is insufficient if the unmatched atoms are disconnected
    # or the matched core has additional differing bonds (e.g. ring/branch rearrangement).
    def core_bonds(mol, match):
        indices={idx:i for i,idx in enumerate(match)}
        return {(min(indices[b.GetBeginAtomIdx()],indices[b.GetEndAtomIdx()]), max(indices[b.GetBeginAtomIdx()],indices[b.GetEndAtomIdx()]),str(b.GetBondType())) for b in mol.GetBonds() if b.GetBeginAtomIdx() in indices and b.GetEndAtomIdx() in indices}
    local = local and all('.' not in f for f in fragments) and core_bonds(a,ma)==core_bonds(b,mb)
    return dict(local=local, coverage=round(fraction,3), fragments=fragments, changed=changed,
                note='计算得到的MCS外片段（不含连接位点，位置见红色高亮）；对称性/立体差异需核对，非实验事实。')

def drawing(mol, atoms):
    d=Draw.rdMolDraw2D.MolDraw2DSVG(280,180)
    d.DrawMolecule(mol,highlightAtoms=atoms)
    d.FinishDrawing()
    return d.GetDrawingText().split('?>')[-1]

def build(source, output):
    rows=list(csv.DictReader(source.open(encoding='utf-8-sig',newline='')))
    active=[dict(r, source_row=i) for i,r in enumerate(rows,2) if r.get('extracted_value','').strip() and r.get('metric_name','').lower()!='target_only']
    observations=[]; issues=[]; molecules={}; extra=defaultdict(list)
    for r in active:
        key=(r.get('sample_id') or r.get('article_uid'), r.get('compound_id') or r.get('compound_name'))
        extra[key].append(r)
        if r.get('target','').strip().upper()!='GSPT1' or r.get('metric_name','').lower()!='dc50':
            continue
        try:
            vals=parse(r['extracted_value'],r.get('unit',''))
        except ValueError as e:
            issues.append(dict(row=r,reason=str(e))); continue
        mol=structure(r.get('smiles','') or r.get('effective_gold_smiles',''))
        if mol is None:
            issues.append(dict(row=r,reason='SMILES无效，未进行结构SAR比较')); continue
        smi=Chem.MolToSmiles(mol,isomericSmiles=True)
        molecules[smi]=mol
        for v in vals:
            observations.append(dict(v, article=key[0], name=key[1], smiles=smi, cell=r.get('cell_type','').strip(), row=r))
    groups=defaultdict(list)
    for o in observations:
        groups[o['article']].append(o)
    generator=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
    fps={s:generator.GetFingerprint(m) for s,m in molecules.items()}
    pairs=[]; checked=0; identical=[]; cache={}
    for article, obs in groups.items():
        for a,b in itertools.combinations(obs,2):
            if a['name']==b['name']: continue
            if a['smiles']==b['smiles']:
                identical.append(dict(article=article,a=a['name'],b=b['name'],rows=[a['row']['source_row'],b['row']['source_row']])); continue
            if a['cell']!=b['cell'] or a['time_h']!=b['time_h'] or a['assay']!=b['assay']: continue
            sim=DataStructs.TanimotoSimilarity(fps[a['smiles']],fps[b['smiles']])
            if sim<.65: continue
            key=(a['smiles'],b['smiles'])
            if key not in cache: cache[key]=delta(molecules[key[0]],molecules[key[1]])
            change=cache[key]; checked+=1
            if not change or not change['local']: continue
            missing=[]
            if not a['cell']: missing.append('细胞系')
            if a['time_h'] is None: missing.append('处理时间')
            if not a['assay']: missing.append('检测方法')
            exact=a['qualifier']==b['qualifier']=='='
            fold=a['nm']/b['nm'] if exact else None
            status='条件性结论' if a['cell'] and exact else '证据不足'
            # No automatic high confidence: CSV structures and assay context are not source-verified.
            trend=(f"B的DC50为A的 {b['nm']/a['nm']:.3g} 倍；" + (f'B数值降低 {fold:.3g} 倍' if fold>1 else f'B数值升高 {1/fold:.3g} 倍' if fold<1 else '数值相同')) if exact else '含上下限或近似值，不计算精确倍数；见原始数值'
            limit='缺少'+ '、'.join(missing) if missing else '条件字段相同，但实验与结构均未核对原文'
            if a['error_nm'] is not None or b['error_nm'] is not None: limit+='；±含义和重复数未知，不作显著性判断'
            pairs.append(dict(article=article,a=a,b=b,change=change,similarity=round(sim,3),fold=fold,status=status,trend=trend,limitations=limit))
        print('article',article,'comparisons',len(pairs),flush=True)
    # Detect reversal for the same oriented pair across all included conditions/articles.
    for p in pairs:
        signs=[]; counter=[]
        for q in pairs:
            same=(p['a']['smiles'],p['b']['smiles'])==(q['a']['smiles'],q['b']['smiles'])
            reverse=(p['a']['smiles'],p['b']['smiles'])==(q['b']['smiles'],q['a']['smiles'])
            if (same or reverse) and q['fold']:
                f=q['fold'] if same else 1/q['fold']
                if p['fold'] and (p['fold']-1)*(f-1)<0: counter.extend([q['a']['row']['source_row'],q['b']['row']['source_row']])
        p['counter_rows']=sorted(set(counter))
        if counter: p['status']='条件性结论'; p['limitations']+='；其他记录存在相反数值趋势，禁止推广'
    signatures=defaultdict(set)
    for o in observations:
        signatures[o['article']].add((o['smiles'],o['segment'],o['cell']))
    duplicates=[(a,b) for a,b in itertools.combinations(signatures,2) if len(signatures[a]&signatures[b])>=3 and len(signatures[a]&signatures[b])/min(len(signatures[a]),len(signatures[b]))>=.8]
    pairs.sort(key=lambda p:(p['status']!='条件性结论',-abs(__import__('math').log10(p['fold'] or 1))))
    output.mkdir(parents=True,exist_ok=True)
    meta=dict(source=str(source.resolve()),sha256=hashlib.sha256(source.read_bytes()).hexdigest(),raw_rows=len(rows),activity_rows=len(active),dc50_observations=len(observations),sar_pairs=len(pairs),high_confidence=0,issues=len(issues),method='CSV-only exact-unit parsing; same article/cell/time/assay strata; Morgan>=0.65; MCS>=80%, <=8 changed heavy atoms, <=1 core attachment site; no external LLM API or external literature')
    data=dict(meta=meta,pairs=pairs,observations=observations,issues=issues,identical_structure_aliases=identical,suspected_duplicate_samples=duplicates)
    (output/'sar_evidence.json').write_text(json.dumps(data,ensure_ascii=False,indent=2),encoding='utf-8')
    e=lambda x:html.escape(str(x))
    def evidence(o):
        return f"样本 {e(o['article'])} · CSV记录 {o['row']['source_row']}（含表头） · 页码 {e(o['row'].get('page_index') or '未提供')}"
    rendered=[]
    for i,p in enumerate(pairs,1):
        a,b=p['a'],p['b']; c=p['change']
        supplement=[]
        for o in [a,b]:
            rr=extra[(o['article'],o['name'])]
            supplement.append('<h4>'+e(o['name'])+'：CSV已有补充信息</h4>'+''.join('<p>'+e(f"记录 {r['source_row']} | {r.get('target')} | {r.get('metric_name')} | {r.get('extracted_value')} | {r.get('cell_type')} | 页 {r.get('page_index')}")+'</p>' for r in rr))
        structs=''.join('<div><b>'+e(o['name'])+'</b>'+drawing(molecules[o['smiles']],atoms)+'<code>'+e(o['smiles'])+'</code></div>' for o,atoms in zip([a,b],c['changed']))
        rendered.append(f'''<tr data-status="{p['status']}" data-article="{e(p['article'])}"><td>{i}<br><span class="badge">{p['status']}</span></td><td><b>{e(a['name'])} → {e(b['name'])}</b><br>样本 {e(p['article'])}<p>{e(c['fragments'][0])} → {e(c['fragments'][1])}</p><small>共同结构覆盖率 {c['coverage']:.0%}；局部变化由SMILES计算</small></td><td>A: {e(a['segment'])}<br>B: {e(b['segment'])}<p>归一化：{e(a['qualifier'])}{a['nm']:.6g} → {e(b['qualifier'])}{b['nm']:.6g} nM</p>{e(p['trend'])}</td><td>{e(a['cell'] or '细胞系未知')}<br>时间：{e(a['time_h'] if a['time_h'] is not None else '未知')} h<br>方法：{e(a['assay'] or '未知')}<p>{e(p['limitations'])}</p>反向趋势来源：{e(p['counter_rows'] or '本次候选比较未发现；不等于不存在')}</td><td>{evidence(a)}<br>{evidence(b)}<details><summary>结构、全部支持记录与后续实验建议</summary><div class="structures">{structs}</div><p>{e(c['note'])}</p><p>待验证建议：在统一细胞系、处理时间与检测方法下复测本对化合物；验证高亮局部变化是否保持上述趋势。不预测新化合物活性。</p>{''.join(supplement)}<details><summary>完整原始字段</summary><pre>{e(json.dumps([a['row'],b['row']],ensure_ascii=False,indent=2))}</pre></details></details></td></tr>''')
    obshtml=''.join(f"<tr><td>{e(o['article'])}</td><td>{e(o['name'])}</td><td>{e(o['segment'])}</td><td>{e(o['qualifier'])}{o['nm']:.6g} nM</td><td>{e(o['cell'])} / {e(o['time_h'])} / {e(o['assay'])}</td><td>{evidence(o)}</td></tr>" for o in observations)
    page='''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>GSPT1 · CSV证据限定SAR分析</title><style>
body{font:15px/1.6 system-ui,sans-serif;color:#19293b;background:#f3f6f9;margin:0}main{max-width:1600px;margin:auto;padding:30px}h1{margin-bottom:4px}p{margin:8px 0}.intro{background:white;border-left:4px solid #136c78;padding:20px;margin:20px 0}.controls{display:flex;gap:12px;flex-wrap:wrap;margin:18px 0}input,select,button{font:inherit;padding:8px;border:1px solid #b9c7d4;border-radius:6px;background:white}table{border-collapse:collapse;width:100%;background:white}th{background:#183747;color:white;text-align:left}td,th{padding:14px;vertical-align:top;border-bottom:1px solid #dce3ea}td{min-width:140px}td:last-child{min-width:260px}.scroll{overflow:auto}.badge{display:inline-block;background:#fff0ce;color:#795208;border-radius:5px;padding:3px 6px;white-space:nowrap;font-size:12px}small{color:#51657a}summary{cursor:pointer;color:#006975}pre,code{white-space:pre-wrap;overflow-wrap:anywhere;font-size:12px}.structures{display:flex;flex-wrap:wrap}.structures>div{width:280px}.structures svg{width:280px;height:180px}details p{font-size:13px}tr[hidden]{display:none}@media print{.controls{display:none}main{padding:0}.scroll{overflow:visible}td{min-width:0}}
</style><main><h1>GSPT1 SAR：从局部结构变化到活性证据</h1><p>仅依据所提供CSV · 可审计分子对 · 未使用外部化合物或文献</p>__INTRO__
<div class="controls"><input id="search" placeholder="搜索化合物、样本、细胞系"><select id="status"><option value="">全部证据等级</option><option>条件性结论</option><option>证据不足</option></select><button onclick="window.print()">打印 / 保存PDF</button><span id="count"></span></div>
<div class="scroll"><table id="sar"><thead><tr><th>结论 / 等级</th><th>支持化合物与结构变化 A → B</th><th>DC50观察与数值变化</th><th>条件、局限与相反趋势</th><th>来源与核查</th></tr></thead><tbody>__ROWS__</tbody></table></div>
<h2>全部可解析GSPT1 DC50证据</h2><p>包含未构成局部结构对的化合物；这里的记录不是新增SAR结论。</p><details><summary>展开完整DC50表</summary><div class="scroll"><table><thead><tr><th>样本</th><th>化合物</th><th>原始值</th><th>归一化值</th><th>细胞 / 时间 / 方法</th><th>来源</th></tr></thead><tbody>__OBS__</tbody></table></div></details>
<h2>解析问题与可复现性</h2><details><summary>数据问题</summary><pre>__ISSUES__</pre></details><p>源文件SHA256：<code>__HASH__</code></p><p>行号指csv逻辑记录序号（表头为1）；原论文未复核。样本编号不等于已经确认独立文献，重复样本不能算独立验证。全部活动记录仅按原文展示，未对其他靶点或PK作定量结论。</p></main>
<script>const rows=[...document.querySelectorAll('#sar tbody tr')];function filter(){const q=document.getElementById('search').value.toLowerCase(),s=document.getElementById('status').value;let n=0;rows.forEach(r=>{r.hidden=!!((s&&r.dataset.status!==s)||(q&&!r.textContent.toLowerCase().includes(q)));if(!r.hidden)n++});document.getElementById('count').textContent=n+' / '+rows.length+' 条比较'}document.getElementById('search').addEventListener('input',filter);document.getElementById('status').addEventListener('change',filter);filter();</script></html>'''
    intro=f'''<div class="intro"><b>{len(rows)} 条原始记录 · {len(observations)} 条解析后GSPT1 DC50观测 · {len(pairs)} 条局部结构候选比较 · 0 条较高置信度结论</b><p>主要限制：多数记录未提供处理时间或检测方法。本报告仅把已知条件一致的局部比较标为条件性观察；缺少细胞系或存在删失值等关键限制时标为证据不足。数值倍数不代表统计显著性，也不证明该结构变化产生因果效应。</p><p>筛选：同一样本且细胞、时间、方法字段一致（空值仅归组，不代表已证实相同）；Morgan相似度≥0.65；最大共同结构覆盖≥80%，每侧变化≤8重原子，至多1个共同核心连接位点。所有满足条件的候选均展示，不按活性方向择优；范围是局部分子对，不能推广为整个化学系列规律。</p><p>高亮部分为计算识别的结构差异。不存在足够证据时，保留待验证建议。缺少任何活性信息及仅TARGET_ONLY的词条不参与本报告。</p></div>'''
    highlight=[]; seen=set()
    for p in pairs:
        key=(p['article'],p['a']['name'],p['b']['name'])
        if key in seen or p['status']!='条件性结论' or not p['fold']: continue
        seen.add(key)
        highlight.append('<li><b>'+e(p['a']['name'])+' → '+e(p['b']['name'])+'</b>：'+e(p['a']['segment'])+' → '+e(p['b']['segment'])+'。'+e(p['trend'])+'。局部差异见下表高亮；'+e(p['limitations'])+'。来源：'+evidence(p['a'])+'；'+evidence(p['b'])+'。</li>')
        if len(highlight)==3: break
    intro+='<div class="intro"><b>优先复核的局部SAR线索（条件性结论）</b><ol>'+''.join(highlight)+'</ol><p>疑似重复样本：'+e(duplicates or '按本次规则未检出')+'；依据多个结构/活性/细胞条件记录高度重复检测，不能确认为独立文献支持。实际结构差异见每行展开图，勿仅凭片段字符串命名取代基。</p></div>'
    for key,value in [('__INTRO__',intro),('__ROWS__',''.join(rendered)),('__OBS__',obshtml),('__ISSUES__',e(json.dumps(issues,ensure_ascii=False,indent=2))),('__HASH__',meta['sha256'])]: page=page.replace(key,value)
    page=page.replace('待验证建议：在统一细胞系、处理时间与检测方法下复测本对化合物；验证高亮局部变化是否保持上述趋势。不预测新化合物活性。','具体片段优化方向与同母核设计候选，请见上方对应母核分页。')
    page=page.replace('仅依据所提供CSV · 可审计分子对 · 未使用外部化合物或文献','实验数据仅来自所提供CSV · 可审计分子对 · 新设计候选独立标识')
    (output/'gspt1_sar_report.html').write_text(page,encoding='utf-8')
    from gspt1_sar_scaffolds import add_scaffold_pages
    add_scaffold_pages(output)
    print(json.dumps(meta,ensure_ascii=False,indent=2))

if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('--source',type=Path,default=Path('outputs/gspt1_network/GSPT1_all.csv'));p.add_argument('--output',type=Path,default=Path('outputs/gspt1_sar'));a=p.parse_args();build(a.source,a.output)
