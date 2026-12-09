"""Add descriptive scaffold diagnostics without modifying frozen candidate pools."""
import csv, hashlib, html, json, random, statistics
from functools import lru_cache
from pathlib import Path
from rdkit import Chem, rdBase
from rdkit.Chem.Scaffolds import MurckoScaffold as MS
from common import core_info

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / 'outputs/design_F0_20261016'
OUT = ROOT / 'outputs/scaffold_audit_20261016'
METHODS = ['A', 'B1', 'B2', 'B3', 'C', 'D', 'E', 'F', 'F0']
SEED = 20261016
SOURCES = {}

def read(p):
    SOURCES[str(p.relative_to(ROOT))] = hashlib.sha256(p.read_bytes()).hexdigest()
    return json.loads(p.read_text(encoding='utf-8-sig'))

def write(p, d):
    p.write_text(json.dumps(d, ensure_ascii=False, indent=2), encoding='utf-8')

def csvwrite(p, rows):
    with p.open('w', encoding='utf-8-sig', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

def smi(m):
    return Chem.MolToSmiles(m, isomericSmiles=False)

def generic(m):
    return MS.MakeScaffoldGeneric(m)

@lru_cache(maxsize=25000)
def features(s):
    m = Chem.MolFromSmiles(s)
    assert m is not None
    bm = MS.GetScaffoldForMol(m)
    gm = generic(m)
    # Re-prune after generic conversion: exocyclic carbonyl O becomes a terminal C.
    gbm = MS.GetScaffoldForMol(generic(bm))
    # Ring-bond connected components merge fused/spiro/bridged rings, but not
    # two rings joined through a non-ring bond. No atom types/aromaticity/stereo.
    # Generic conversion removes explicit H atoms and can renumber the graph.
    # Derive fragment indices from that same converted molecule.
    ring_bonds = [b for b in gm.GetBonds() if b.IsInRing()]
    adj = {}
    for b in ring_bonds:
        a, c = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        adj.setdefault(a, set()).add(c); adj.setdefault(c, set()).add(a)
    left = set(adj); systems = set()
    while left:
        stack = [min(left)]; comp = set()
        while stack:
            a = stack.pop()
            if a in comp: continue
            comp.add(a); stack.extend(adj[a] - comp)
        left -= comp
        bonds = [b.GetIdx() for b in ring_bonds if b.GetBeginAtomIdx() in comp]
        systems.add(Chem.MolFragmentToSmiles(gm, atomsToUse=sorted(comp),
                     bondsToUse=bonds, isomericSmiles=False))
    return m, gm, bm, gbm, smi(bm), smi(gbm), frozenset(systems)

def check_examples():
    benz = features('c1ccccc1')
    methyl = features('Cc1ccccc1')
    bi = features('c1ccccc1-c2ccccc2')
    pyr = features('c1ccncc1')
    hept = features('C1CCCCCC1')
    fused = features('c1ccc2ccccc2c1')
    assert benz[4] == methyl[4]
    assert bi[4] != benz[4] and bi[6] == benz[6]
    assert bi[2].HasSubstructMatch(benz[2])
    assert pyr[4] != benz[4] and pyr[5] == benz[5]
    assert hept[5] != benz[5] and hept[6] != benz[6]
    assert fused[6] != bi[6]
    assert features('O=C1CCCCC1')[5] == features('C1CCCCC1')[5]
    assert features('[2H]c1ccccc1')[6] == benz[6]
    return ['苯→甲苯：Murcko不变', '苯→联苯：Murcko改变，原环拓扑保留',
            '苯→吡啶：化学骨架改变，通用拓扑不变', '六元环→七元环：环拓扑改变',
            '稠环与非环键连接双环可区分', '通用化后重新去除羰基末端叶节点']

LABELS = {
 'legacy_murcko': '旧Murcko数（含立体）',
 'typed_murcko': '化学Murcko数（去立体）',
 'generic_framework': '通用框架数',
 'ring_topologies': '环系统拓扑种类数',
 'new_generic_framework_fraction': '库外通用框架比例',
 'new_ring_topology_fraction': '含库外环拓扑比例',
 'typed_design_core_retained_fraction': '原设计核心保留比例',
 'generic_design_core_retained_fraction': '通用设计核心保留比例',
 'parent_core_extension_fraction': '原Murcko保留且扩展比例',
 'changed_core_and_new_ring_fraction': '核心变化且含库外新环比例',
}

def aggregate(rows):
    n = len(rows)
    result = {k: len({r[k] for r in rows if r[k]}) for k in
              ['legacy_murcko', 'typed_murcko', 'generic_framework']}
    result['ring_topologies'] = len(set().union(*(r['ring_topologies'] for r in rows)))
    for key in ['new_generic_framework', 'new_ring_topology', 'typed_design_core_retained',
                'generic_design_core_retained', 'parent_core_extension', 'changed_core_and_new_ring']:
        result[key + '_fraction'] = sum(r[key] for r in rows) / n
    return result

def main():
    OUT.mkdir(parents=True, exist_ok=True)
    checks = check_examples()
    ts = {t['id']: t for t in read(SRC / 'integrated/inputs/tasks.json')}
    expected = {(r['target'], r['method']): r['n'] for r in read(SRC / 'evaluation/metrics.json')['pools']
                if r['stage'] == 'common_eligible'}
    oldp = SRC / 'evaluation/equal_n_summary.csv'
    SOURCES[str(oldp.relative_to(ROOT))] = hashlib.sha256(oldp.read_bytes()).hexdigest()
    with oldp.open(encoding='utf-8-sig', newline='') as f:
        oldeq = {(r['target'], r['method']): float(r['scaffold_count_mean'])
                 for r in csv.DictReader(f) if r['stage'] == 'common_eligible'}
    allrows, summaries, repeats, funnels, refaudit = [], [], [], [], {}
    for target in ['nlrp3', 'gspt1']:
        lib = read(ROOT / f'outputs/curated_design_20261015/{target}/library/curated_knowledge.json')
        refs = []
        for r in lib['compounds']:
            m = Chem.MolFromSmiles(r['smiles'])
            if m is None or len(Chem.GetMolFrags(m)) != 1 or any(a.GetAtomicNum() == 0 or a.GetNumRadicalElectrons() for a in m.GetAtoms()):
                continue
            refs.append(features(r['smiles']))
        known_g = {f[5] for f in refs if f[5]}
        known_rings = set().union(*(f[6] for f in refs))
        refaudit[target] = {'records_used': len(refs), 'generic_frameworks': len(known_g),
                            'ring_topologies': len(known_rings), 'excluded_records': len(lib['compounds']) - len(refs)}
        for method in METHODS:
            raw = read(SRC / f'evaluation/private/sampling_inputs/{target}_{method}_eligible.json')
            pool = {}
            for r in raw:
                m = Chem.MolFromSmiles(r['smiles'])
                for a in m.GetAtoms(): a.SetAtomMapNum(0)
                pool[Chem.MolToSmiles(m, isomericSmiles=True)] = r
            assert len(pool) == expected[target, method]
            rows = []
            for s, r in sorted(pool.items()):
                m, gm, bm, gbm, typed, graph, rings = features(s)
                parent = features(ts[r['parent_id']]['parent_smiles'])
                core, _ = core_info(ts[r['parent_id']]['template'])
                gc = generic(core)
                typed_keep = m.HasSubstructMatch(core, useChirality=False)
                generic_keep = gm.HasSubstructMatch(gc, useChirality=False)
                new_graph = bool(graph) and graph not in known_g
                new_ring = bool(rings - known_rings)
                row = {'target': target, 'method': method, 'id': r['id'], 'smiles': s,
                    'parent_id': r['parent_id'], 'parent_name': ts[r['parent_id']]['name'],
                    'legacy_murcko': MS.MurckoScaffoldSmiles(mol=m, includeChirality=True),
                    'typed_murcko': typed, 'generic_framework': graph, 'ring_topologies': sorted(rings),
                    'new_ring_topologies': sorted(rings - known_rings),
                    'new_generic_framework': new_graph, 'new_ring_topology': new_ring,
                    'typed_design_core_retained': typed_keep, 'generic_design_core_retained': generic_keep,
                    'parent_core_extension': bool(parent[4]) and typed != parent[4] and bm.HasSubstructMatch(parent[2], useChirality=False),
                    'same_parent_generic_framework': graph == parent[5],
                    'changed_core_and_new_ring': new_graph and new_ring and not generic_keep}
                rows.append(row)
            summary = {'target': target, 'method': method, 'n': len(rows), **aggregate(rows)}
            rep = []
            for repeat in range(20):
                idx = random.Random(SEED + repeat).sample(range(len(rows)), 500)
                a = {'target': target, 'method': method, 'repeat': repeat + 1, 'sample_n': 500,
                     **aggregate([rows[i] for i in idx])}
                repeats.append(a); rep.append(a)
            for key in LABELS:
                summary[key + '_equal500_mean'] = statistics.mean(a[key] for a in rep)
                summary[key + '_resampling_sd'] = statistics.stdev(a[key] for a in rep)
            assert abs(summary['legacy_murcko_equal500_mean'] - oldeq[target, method]) < 1e-8
            summaries.append(summary); allrows.extend(rows)
            base = SRC / f'integrated/{target}/{method}'
            calc = read(base / 'calculated.json'); initial = read(base / 'initial_results.json')
            funnels.append({'target': target, 'method': method, 'stored': len(calc),
                'numeric_pass': sum(bool(r['numeric_filter_pass']) for r in calc),
                'common_integrity_eligible': len(rows), 'rule_assessed': initial['assessed'],
                'rule_eligible': initial['eligible'], 'novelty_selected': len(initial['novelty']),
                'activity_selected': len(initial['activity']),
                'branch_overlap': len({r['id'] for r in initial['novelty']} & {r['id'] for r in initial['activity']})})
            print(f'{target}/{method}: {len(rows)}, old500={summary["legacy_murcko_equal500_mean"]:.2f}, graph500={summary["generic_framework_equal500_mean"]:.2f}', flush=True)
    write(OUT / 'molecule_diagnostics.json', allrows)
    csvwrite(OUT / 'molecule_diagnostics.csv', [{k: json.dumps(v) if isinstance(v, list) else v for k, v in r.items()} for r in allrows])
    write(OUT / 'summary.json', summaries); csvwrite(OUT / 'summary.csv', summaries)
    csvwrite(OUT / 'equal500_repeats.csv', repeats); csvwrite(OUT / 'selection_funnel.csv', funnels)
    write(OUT / 'reference_audit.json', refaudit)
    for p in [ROOT/'scripts/design_benchmark/expanded_finish.py', ROOT/'scripts/design_benchmark/direct_review.py',
              ROOT/'scripts/design_benchmark/screen.py', ROOT/'outputs/fullkb_top15_20261016/common/review_instructions.md',
              ROOT/'outputs/independent_selection_20261016/common/review_instructions.md', Path(__file__)]:
        SOURCES[str(p.relative_to(ROOT))] = hashlib.sha256(p.read_bytes()).hexdigest()
    assert all(hashlib.sha256((ROOT / p).read_bytes()).hexdigest() == h for p, h in SOURCES.items())
    write(OUT / 'source_hashes.json', SOURCES)
    write(OUT / 'validation.json', {'status': 'passed', 'rdkit': rdBase.rdkitVersion, 'membership_count': len(allrows),
        'pools': len(summaries), 'chemistry_examples': checks, 'all18_old_equal500_means_reproduced': True,
        'source_files_unchanged': True, 'seed': SEED, 'sample_n': 500, 'repeats': 20,
        'scope': 'common_eligible only; no generation, pool selection, expert forms or ranks changed'})
    build_html(summaries, funnels, refaudit)

def table(headers, values):
    return '<div class="scroll"><table><thead><tr>' + ''.join('<th>'+html.escape(s)+'</th>' for s in headers) + '</tr></thead><tbody>' + ''.join('<tr>'+''.join('<td>'+html.escape(str(x))+'</td>' for x in row)+'</tr>' for row in values) + '</tbody></table></div>'

def build_html(summaries, funnels, refs):
    explanation = '''<h2>1. 50分子池如何产生</h2><p>本页核对当前九路线整合版本的实际代码；“初筛50”是规则评分与动态多样性选择，并非独立LLM逐分子读完整知识库后选择。两个分支独立运行，可重叠。历史Top15同样由规则复筛；最新F/F0三重复才改为独立Agent直接评审。</p>
<p>先做结构有效性、已知结构排除、新增反应性警示与性质上限过滤。性质上限是允许相对父体放宽的规则，非严格五原则：MW≤max(650,父体+100)、cLogP∈[-2,max(6.5,父体+1)]、TPSA≤max(180,父体+45)、HBD≤max(6,父体+2)、HBA≤max(12,父体+3)、可旋转键≤max(14,父体+3)、SA≤6.5、净形式电荷绝对值≤1。随后对全部数值通过者采用固定核心/开放核心对应的规则，剔除不推荐者及risk≥4者。新增不稳定连接、警示、核心/连接变化等影响规则判断。历史数值通过与后来完整性审计口径在少数记录上不同，下表分别列出。</p>
<p>将0–5规则分数归一化为0–1：P=设计合理性/5，N=新颖性评分/5，B=性质平衡/5，R=风险/5；s为最近精品库Morgan相似度，D为性质desirability启发值：</p>
<pre>新颖分支基础分 = 0.35(1−s) + 0.25N + 0.20P + 0.20B − 0.15R
活性假设分支基础分 = 0.55P + 0.25B + 0.20D − 0.20R
每一步选择分 = 基础分 − 0.25×与已选集合最大相似度
                       − 0.025×已选同Murcko数量 − 0.02×已选同父体数量</pre>
<p>逐步取当前最高分，更新惩罚，直到50个。每父体上限=ceil(50/合格父体数)+2；若5个父体均有合格候选，上限为12。保存顺序是动态选择顺序，不是单纯按基础分排序。P/N/B/R来自Agent编写的规则，不是实测效力或校准预测模型。B约等于D，所以活性分支中性质项有重叠加权；固定/开放核心的规则基线也不同。这套启发式值得审计，不能把Top50当成客观活性最优。</p>
<h2>2. “无名额推荐”的实际含义</h2><p>最新R1/R2/R3各用独立新上下文，隐藏生成来源；提供同版本两靶点完整精品库、382个候选结构及8×50条池归属。要求读取全部结构化科学内容，关联原始引文按需读取并记日志。逐分子给理由，再在池内比较；不是每个分子独立开启一次模型调用，也不是已证明每条证据均被正确应用。</p>
<blockquote>对每池输出1–50完整排序，恰好前15个入选；这是固定比较预算，不是认可门槛。另对每一个候选独立判断：如果没有数量配额，根据当前证据，是否真的愿意优先合成或测试该分子以实现该分支目标？缺乏充分理由则为false，并给具体理由，即使被迫进入Top15；可以超过15个，也可以为0。先做该判断，再定相对排名。</blockquote>
<p>这里问的是“是否值得优先投入测试”，比“结构是否可行”严格。全部不满足该评审者的证据门槛就可出现0；不等于该组没有可合成结构、必然无活性或已被专家否定，也可能反映评审对陌生系列更保守。真人表单目前的“可行/无感/拒绝”与此布尔终点不相同。</p>
<p><a href="../fullkb_top15_20261016/common/review_instructions.md">完整最新提示词原文</a> · <a href="../independent_selection_20261016/common/review_instructions.md">旧允许弃选提示词</a></p>
<p>版本区别：历史A～F/F0规则版=局部证据检索与程序规则选择15；旧独立三重复=近邻与起点的有限证据包、最多15且可不足；最新完整库三重复=完整精品库、固定15＋全部50逐一无名额推荐。新旧同时改变证据与任务要求，不能把差值只归于知识库。</p>
<h2>3. 骨架指标为什么拆分</h2><p>旧“等量骨架”是每路线在排序后的合格唯一结构中，无放回抽500个，重复20次（种子20261016+r，r=0…19），数Murcko字符串的种类数后取均值。它衡量等量下骨架多样性，并非新骨架数；没有要求该骨架不在库中，也没有检验中心核心是否改变。20次是同一池重采样，不是20次独立生成。</p>
<p>甲苯与苯的Murcko相同；苯上添加苯基成为联苯则不同，即使原苯核心仍保留。环间连接变化、杂原子/键类型以及旧指标中的立体信息也可能拆分骨架。<a href="https://www.rdkit.org/docs/source/rdkit.Chem.Scaffolds.MurckoScaffold.html">RDKit算法文档</a>。</p>
<ul><li><b>化学Murcko（去立体）</b>：保留元素、键型和环/连接部分，去掉立体标签。降低立体标签造成的重复计数。</li>
<li><b>通用框架</b>：Murcko所有原子改C、所有键改单键，再提取一次Murcko去掉外接末端叶节点；区分整体连通拓扑，合并杂原子和键型变化。通用框架数衡量多样性；“库外通用框架比例”另问是否不在该靶点冻结精品库中。</li>
<li><b>环系统拓扑</b>：将共享原子或环键连通的稠合/螺/桥环合并；非环键连接的两环分开。只保留全C单键的环键图，忽略取代基、元素、芳香性、连接位置。添加一个已有类型的外围苯环不会增加环拓扑种类。环种类数不是分子数。</li>
<li><b>原设计核心保留</b>：删除原五起点模板中的星号，用普通图子结构匹配（忽略手性、允许外接扩展）；分别用化学图和全C单键图检查。它检验原设计核心的保留，而不是新生成路线自定义模板的保留。未匹配可能是删除、连接重排或环改变，不自动等于更好或真正核心跃迁。</li>
<li><b>原Murcko保留且扩展</b>：候选Murcko不同于父体，但完整含父体Murcko子图。提示外围加环/扩展足以制造“新骨架”；子图匹配未锁定药效团或原子对应，结果仍需化学解释。</li>
<li><b>核心变化且含库外新环</b>：同时满足通用框架库外、至少一种环拓扑库外、原通用设计核心未保留。只是优先人工复核标签，较严格，会漏掉有意义的杂原子替换或连接改变；也可能只捕捉外围新环与另一处删减的组合。不是“真正scaffold hopping”的认证。</li></ul>
<p>所有“库外”仅相对于对应靶点的冻结精品库，不代表专利、全球化学空间新颖性。新颖性不是越大越好；仍需靶点机制、化学合理性与专家意见。普通子结构匹配允许偶然匹配，不能判断药效团空间等价。没有把这些诊断指标加入原筛选或改动任何候选名单。</p>'''
    parts = ['<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>筛选流程与骨架审计</title><style>body{font:16px/1.8 system-ui;max-width:1450px;margin:30px auto;padding:0 22px;background:#f4f7f6;color:#213d35}table{border-collapse:collapse;background:white;font-size:14px}th,td{padding:8px;border:1px solid #c9d8d2;white-space:nowrap}th{background:#e0ece5;position:sticky;top:0}.scroll{overflow:auto}pre,blockquote{padding:16px;background:#e7eee9;white-space:pre-wrap}a{color:#126e54}h2{margin-top:35px}</style><p>组织者补充页，包含路线；不要发送给盲评专家。<a href="../project_summary_20261016/index.html">返回总览</a></p><h1>Top50筛选、无名额推荐与骨架审计</h1>', explanation]
    parts.append('<h2>4. 实际筛选漏斗</h2>')
    parts.append(table(['靶点', '路线', '保存', '历史数值通过', '共同完整性合格', '规则评审', '规则推荐', '新颖50', '活性50', '分支重叠'],
        [[r[k] for k in ['target','method','stored','numeric_pass','common_integrity_eligible','rule_assessed','rule_eligible','novelty_selected','activity_selected','branch_overlap']] for r in funnels]))
    parts.append('<h2>5. 新版等量比较</h2><p>相同合格池、相同500个/20次抽样。旧指标18组均复现；下面计数为重采样均值。完整CSV含标准差；它仅描述抽样敏感性，不是独立生成不确定性。</p>')
    parts.append(table(['靶点','路线','合格n'] + [LABELS[k] for k in ['legacy_murcko','typed_murcko','generic_framework','ring_topologies']],
        [[r['target'],r['method'],r['n']] + [f'{r[k+"_equal500_mean"]:.2f}' for k in ['legacy_murcko','typed_murcko','generic_framework','ring_topologies']] for r in summaries]))
    parts.append('<h2>6. 全合格池的变化类型</h2><p>下面比例以各路线全部合格唯一结构为分母；不是同一分区，列之间可重叠，不能相加。逐分子标签和SMILES可下载复核。</p>')
    ks = ['new_generic_framework_fraction','new_ring_topology_fraction','typed_design_core_retained_fraction','generic_design_core_retained_fraction','parent_core_extension_fraction','changed_core_and_new_ring_fraction']
    parts.append(table(['靶点','路线'] + [LABELS[k] for k in ks], [[r['target'],r['method']] + [f'{100*r[k]:.1f}%' for k in ks] for r in summaries]))
    parts.append('<h2>7. 文件</h2><p>' + ' · '.join(f'<a href="{f}">{label}</a>' for f,label in [('summary.csv','汇总CSV'),('equal500_repeats.csv','20次抽样明细'),('molecule_diagnostics.csv','逐分子诊断CSV'),('molecule_diagnostics.json','逐分子JSON'),('selection_funnel.csv','筛选漏斗'),('source_hashes.json','源文件哈希'),('validation.json','校验记录')]) + '</p></html>')
    (OUT / 'index.html').write_text(''.join(parts), encoding='utf-8')

if __name__ == '__main__':
    main()
