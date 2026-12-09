"""Publish organizer-only audit links and reconstruct saved selection-order scores."""
import csv, hashlib, html, json
from collections import Counter
from pathlib import Path
from rdkit import Chem, DataStructs
from common import fp

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'outputs/scaffold_audit_20261016'
PORTAL = ROOT / 'outputs/project_summary_20261016'

def read(p): return json.loads(p.read_text(encoding='utf-8'))
def digest(p): return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    protected = {str(p): digest(p) for p in [
        PORTAL / 'expert_focus/public/review.html', PORTAL / 'expert_full/public/review.html',
        PORTAL / 'expert_focus_public.zip', PORTAL / 'expert_full_public.zip',
        PORTAL / 'expert_protocol.json', PORTAL / 'private/blind_key.json']}
    summaries = read(OUT / 'summary.json'); ranking = []
    for summary in summaries:
        target, method = summary['target'], summary['method']
        p = ROOT / f'outputs/design_F0_20261016/integrated/{target}/{method}/initial_results.json'
        d = read(p)
        for branch in ['novelty','activity']:
            pcs, scs, fps = Counter(), Counter(), []
            for i, r in enumerate(d[branch]):
                f = fp(Chem.MolFromSmiles(r['smiles']))
                mx = max(DataStructs.BulkTanimotoSimilarity(f, fps), default=0.)
                base = r['initial_' + branch + '_score']
                adjusted = base - .25*mx - .025*scs[r['murcko_scaffold']] - .02*pcs[r['parent_id']]
                ranking.append({'target': target, 'method': method, 'branch': branch,
                    'saved_selection_order': i+1, 'id': r['id'], 'smiles': r['smiles'],
                    'parent_name': r['parent_name'], 'branch_base_score': base,
                    'max_similarity_to_previously_selected': mx,
                    'previous_same_murcko_n': scs[r['murcko_scaffold']],
                    'previous_same_parent_n': pcs[r['parent_id']],
                    'reconstructed_selection_score': adjusted,
                    'rule_reason': r['initial_review']['reason']})
                fps.append(f); pcs[r['parent_id']] += 1; scs[r['murcko_scaffold']] += 1
    with (OUT/'top50_selection_order.csv').open('w', encoding='utf-8-sig', newline='') as f:
        w=csv.DictWriter(f, fieldnames=list(ranking[0])); w.writeheader(); w.writerows(ranking)
    assert len(ranking) == 1800
    lookup = {(r['target'], r['method']): r for r in summaries}
    lines = ['# 筛选与骨架指标补充审计（2026-10-16）', '',
        '范围：现有两靶点、九路线的15,725条共同合格结构归属；不重新生成、不重选50或15名单、不改专家盲评样本。', '',
        '## Top50的实际流程', '',
        '数值/结构过滤 → Agent编写的固定/开放核心规则评估 → 按新颖或活性假设分支算基础分 → 逐步加入相似度、同Murcko和同父体惩罚 → 每分支最多50。两个分支独立选择，可重叠。', '',
        '令P/N/B/R为规则设计合理性/新颖性/性质平衡/风险除以5，s为最近精品库Morgan相似度，D为性质desirability：', '',
        '- 新颖基础分：0.35(1−s)+0.25N+0.20P+0.20B−0.15R。',
        '- 活性假设基础分：0.55P+0.25B+0.20D−0.20R。',
        '- 动态选择分：基础分−0.25×对已选集合最大相似度−0.025×已选同Murcko数−0.02×已选同父体数。',
        '- 每父体上限：ceil(50/合格父体数)+2；五父体时12。', '',
        'P等来自规则，不是LLM对每分子独立推理后的打分，也不是活性预测。B约等于D，存在重复加权；固定/开放核心的规则基线不同。top50_selection_order.csv还原每一步已选分子的分数和惩罚，不是全候选的静态排名，也没有重新选分子。', '',
        '## 无名额推荐与历史版本', '',
        '最新提示要求每个独立评审上下文读取同版本完整精品库、逐一评审所有候选，再对每池50个比较排序。不是每分子独立开启一次LLM调用。原始引文按需查阅，有读取日志；完整访问不保证推理或证据迁移正确。', '',
        '核心提示：不受配额限制，根据当前证据是否实际优先合成/测试此候选以实现对应分支目标？理由不足则false，即使被迫入Top15；可超过15也可为0。先作此独立判断再定相对排名。', '',
        '这不是仅判断结构可行。0说明该轮没有候选达到优先投入的主观门槛，不能证明无活性；也可能是对陌生系列更保守。历史A～F/F0 Top15用规则＋有限证据检索；旧独立三重复用有限证据且最多15；最新是完整库＋固定15＋全部50逐一独立推荐标志。', '',
        '## 骨架指标拆分', '',
        '旧等量骨架=从每池合格唯一结构无放回抽500个，20次（seed20261016+r）数含立体Murcko种类后取均值；它是多样性计数，不是新骨架数。18组旧均值全部复现。', '',
        '新增：去立体化学Murcko数、全C单键通用框架数、环系统拓扑数、相对冻结精品库的新框架/新环比例、原设计核心是否保留、原Murcko保留且扩展比例。通用化后再次提取Murcko，去掉外接末端叶节点。环系统按环键连通，融合稠环/螺环/桥环；非环键连接的两个环分别计。', '',
        '普通无环取代通常不改变Murcko；外围加环、连接变化、杂原子和键型变化可能改变旧计数。通用框架合并元素/键型差异，但外围加环仍可改变它。因此必须结合核心保留和环拓扑诊断，不能再用另一个单值替代所有含义。', '',
        '| 靶点/路线 | 旧等量Murcko | 等量通用框架 | 等量环拓扑种类 | 原化学设计核心保留 | 原通用设计核心保留 | 含库外新环 |',
        '|---|---:|---:|---:|---:|---:|---:|']
    for target in ['nlrp3','gspt1']:
        for method in ['A','E','F','F0']:
            r=lookup[target,method]
            lines.append(f'| {target.upper()}/{method} | {r["legacy_murcko_equal500_mean"]:.2f} | {r["generic_framework_equal500_mean"]:.2f} | {r["ring_topologies_equal500_mean"]:.2f} | {r["typed_design_core_retained_fraction"]:.1%} | {r["generic_design_core_retained_fraction"]:.1%} | {r["new_ring_topology_fraction"]:.1%} |')
    conclusions = [
        'A两靶点的原化学/通用设计核心保留率均100%，等量环拓扑种类均为6，但旧Murcko均值为379.60/343.40。A的库外通用框架比例仍达90.5%/92.7%，说明仅将Murcko换成通用框架仍无法排除原核心的外围组合扩展；必须同时报告核心保留。',
        'F的通用框架等量均值在NLRP3为146.15、GSPT1为84.90，高于F0的111.30/64.10；旧Murcko计数则F0更高。这说明路线排序依赖所测变化层次，不能把旧计数当成唯一结论。',
        'F的原化学设计核心保留率为2.5%/4.9%，F0为0.4%/2.6%；改用通用核心，F为43.3%/47.9%，F0为8.9%/10.1%。F有较多元素/键型层面的核心改动且保留相应连通子图；F0更常不匹配原通用核心。但未匹配可能是删减而不是更有价值的新设计。',
        'F的NLRP3有2.5%候选包含精品库未见环拓扑，GSPT1为0%；F0两靶点均为0%。这不否认已知环的创新连接、杂原子替换或有用核心替换。B路线也产生库外环拓扑，仍需查看其是否仅在外围。',
        '以上仅描述当前生成池的结构变化。不能据此证明知识库造成设计优势或预测活性更好；F/F0历史预算和预选差异仍存在。'
    ]
    lines += ['', '## 当前数据的解释', ''] + ['- '+x for x in conclusions]
    lines += ['', '所有库外指标仅相对对应靶点冻结精品库；普通子图匹配不锁定药效团或空间等价。新环可能位于外围，核心未匹配也可能只是删减，均不能自动认定成功scaffold hopping、活性或全球/专利新颖性。20次抽样描述当前池内敏感性，不是独立生成重复。', '',
        '## 文件', '',
        '- [浏览入口与完整公式](index.html)',
        '- [18组汇总](summary.csv)',
        '- [逐分子诊断](molecule_diagnostics.csv)',
        '- [真实筛选漏斗](selection_funnel.csv)',
        '- [1800条Top50归属的动态选择顺序](top50_selection_order.csv)',
        '- [最新完整提示词](../fullkb_top15_20261016/common/review_instructions.md)',
        '- [来源及版本校验](validation.json)']
    (OUT/'report.md').write_text('\n'.join(lines)+'\n', encoding='utf-8')
    p=OUT/'index.html'; s=p.read_text(encoding='utf-8')
    if 'href="top50_selection_order.csv"' not in s:
        s=s.replace('<h2>4. 实际筛选漏斗</h2>', '<p><a href="top50_selection_order.csv">下载1800条Top50动态选择顺序、基础分、惩罚与规则理由</a> · <a href="report.md">简洁审计报告</a>。该表仅还原已保存的选入顺序，不重新排名或改变名单。</p><h2>4. 实际筛选漏斗</h2>')
    if '当前数据说明什么' not in s:
        s=s.replace('<h2>7. 文件</h2>', '<h2>当前数据说明什么</h2>'+''.join('<p>'+html.escape(x)+'</p>' for x in conclusions)+'<h2>7. 文件</h2>')
    p.write_text(s, encoding='utf-8')
    p=PORTAL/'index.html'; s=p.read_text(encoding='utf-8')
    if '../scaffold_audit_20261016/index.html' not in s:
        s=s.replace('</nav>', '<a href="../scaffold_audit_20261016/index.html">新增：Top50流程、提示词与骨架审计</a></nav>', 1)
        s=s.replace('<h2>3. 总体指标：以最新统一评价为准</h2>', '<h2>3. 总体指标：以最新统一评价为准</h2><p class="notice">原“等量骨架”为Murcko多样性计数，不是新核心数。现已新增去立体、通用框架、环拓扑和核心保留诊断；<a href="../scaffold_audit_20261016/index.html">查看新版多层指标及真实筛选流程</a>。原值与历史名单保留。</p>')
    p.write_text(s, encoding='utf-8')
    p=PORTAL/'report.md'; s=p.read_text(encoding='utf-8')
    if '## 2026-10-16 骨架与筛选流程补充' not in s:
        s += '\n\n## 2026-10-16 骨架与筛选流程补充\n\n原等量骨架只是Murcko多样性计数，不能直接称新核心数。已在相同合格池和抽样下完成通用框架、环拓扑、原核心保留等诊断，并逐步还原Top50选择分。历史初筛及Top15为规则辅助筛选，最新F/F0三重复才是直接独立Agent评审。详见[新增审计页面](../scaffold_audit_20261016/index.html)及[补充报告](../scaffold_audit_20261016/report.md)。旧结果、候选名单及专家材料未修改。\n'
    p.write_text(s, encoding='utf-8')
    assert all(digest(Path(p)) == h for p,h in protected.items())
    (OUT/'publication_validation.json').write_text(json.dumps({'protected_files_unchanged':protected,
        'top50_memberships':len(ranking),'selection_changed':False}, ensure_ascii=False, indent=2), encoding='utf-8')
    print('Published organizer audit; preserved expert packages and all frozen molecule selections.')

if __name__=='__main__': main()
