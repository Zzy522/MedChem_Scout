"""Package the new nine-route evaluation; old expert IDs remain untouched."""
import json,csv,hashlib,html,zipfile,shutil
from pathlib import Path
from collections import Counter
import evaluate_current as e
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'outputs/design_F0_20261016';OUT=RUN/'evaluation'
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def write(p,d):p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(d,ensure_ascii=False,indent=2),encoding='utf-8')
def table(head,rows):return '<div class="scroll"><table><tr>'+''.join('<th>'+html.escape(str(x))+'</th>' for x in head)+'</tr>'+''.join('<tr>'+''.join('<td>'+html.escape(str(x))+'</td>' for x in r)+'</tr>' for r in rows)+'</table></div>'
def csvrows(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def package_blind(out,prefix):
    p=out/'public/review.html';old=p.read_text(encoding='utf-8');data=json.loads(old.split('const DATA=',1)[1].split(",KEY='",1)[0])
    key=read(out/'private/blind_key.json');mapping={r['blind_id']:prefix+r['blind_id'] for r in key['key']}
    for r in key['key']:r['blind_id']=mapping[r['blind_id']]
    for r in data['molecules']:r['blind_id']=mapping[r['blind_id']]
    if not data['brief'].startswith('新版本独立评分'):data['brief']='新版本独立评分；请勿混用以前的编号。'+data['brief']
    write(out/'private/blind_key.json',key)
    forms=[{k:(r[k] if k in ['blind_id','target'] else '') for k in e.h.FORM} for r in data['molecules']]
    e.savecsv(out/'public/review_form.csv',forms)
    members=[{'blind_id':r['blind_id'],'target':r['target'],'smiles':r['smiles'],**{k:v for k,v in m.items() if k!='source_ids'},'source_ids':'|'.join(m['source_ids'])} for r in key['key'] for m in r['sampled_memberships']]
    e.savecsv(out/'private/route_mapping.csv',members)
    token=hashlib.sha256(json.dumps(data,sort_keys=True).encode()).hexdigest()[:16]
    tpl=(ROOT/'scripts/design_benchmark/blind_review_template.html').read_text(encoding='utf-8')
    p.write_text(tpl.replace('__DATA__',json.dumps(data,ensure_ascii=False).replace('</','<\\/')).replace('__TOKEN__',token),encoding='utf-8')
    assert all(set(x)=={'blind_id','target','smiles','properties','svg'} for x in data['molecules'])
    assert all('<svg' in x['svg'] for x in data['molecules'])
    (out/'public/README.txt').write_text('仅此文件夹可发给专家。打开 review.html，填写评审者编号，逐项评分并导出 CSV / JSON。评分尚待人工填写。路线映射由组织者另行保管。新版本编号与历史版本不兼容；不要合并不同版本的同一专家评分当作独立意见。\n',encoding='utf-8')
    with zipfile.ZipFile(out/'expert_review_public.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in sorted((out/'public').iterdir()):z.write(p,p.name)
    return {'structures':len(data['molecules']),'memberships':len(members),'by_target':dict(Counter(r['target'] for r in key['key'])),'groups':len(Counter((m['target'],m['method'],m['stage']) for m in members)),'blank_scores':True,'prefix':prefix}
def main():
    blind=package_blind(OUT,'V2')
    # Pair package is a subset of exactly the same frozen samples, not a fresh draw.
    full=read(OUT/'private/blind_key.json');pair=OUT/'pair_review';pair.mkdir(exist_ok=True)
    pdata=json.loads((OUT/'public/review.html').read_text(encoding='utf-8').split('const DATA=',1)[1].split(",TOKEN='",1)[0]);lookup={r['blind_id']:r for r in pdata['molecules']}
    pk={**full,'key':[],'sampling':[s for s in full['sampling'] if s['pool_id'].split('_')[1] in ['F','F0']]}
    for r in full['key']:
        ms=[m for m in r['sampled_memberships'] if m['method'] in ['F','F0']]
        if ms:pk['key'].append({**r,'sampled_memberships':ms})
    write(pair/'private/blind_key.json',pk);(pair/'public').mkdir(exist_ok=True)
    pd={'brief':pdata['brief'],'molecules':[lookup[r['blind_id']] for r in pk['key']]}
    (pair/'public/review.html').write_text('const DATA='+json.dumps(pd,ensure_ascii=False)+",KEY='temporary'",encoding='utf-8')
    pairsummary=package_blind(pair,'P')
    audit=read(OUT/'generation_audit.json');metrics=read(OUT/'metrics.json')['pools'];eq={(r['target'],r['method'],r['stage']):r for r in csvrows(OUT/'equal_n_summary.csv')}
    headers=['靶点','路线','已存生成数','合格数','500个合格分子骨架数','内部多样性','最近精品库相似度','QED均值','SA均值']
    rows=[]
    for r in metrics:
        if r['stage']!='common_eligible':continue
        q=eq[(r['target'],r['method'],r['stage'])]
        rows.append([r['target'].upper(),r['method'],r['stored_output_n'],r['n'],round(float(q['scaffold_count_mean']),1),round(float(q['internal_diversity_mean']),3),round(float(q['nearest_reference_similarity_mean']),3),round(r['properties']['QED']['mean'],3),round(r['properties']['SA']['mean'],2)])
    total=sum(p['stored_rows'] for p in audit['pools']);eligible=sum(p['eligible_unique'] for p in audit['pools'])
    pairrows=[r for r in rows if r[1] in ['F','F0']]
    note='F0 为独立新上下文 Agent 设计假设＋本地组合展开与预选择；只读取靶点、五个匿名起点和通用工具，不读取项目精品库。通用预训练知识仍可使用；文件访问限制是程序约定与记录，不是操作系统隔离。历史 F 保留。'
    limits='每靶点 F0/F 都输出 960 个，但 F0 两靶点各尝试 3,840 个组合，历史 F 分别尝试 13,670 / 10,038 个；F0 每靶点 20 个设计族，历史 F 为 39 / 38 个。分子级原始 LLM 输出有效率、模型 token 与耗时未完整记录。历史 F 生成时排除了已知分子，F0 冻结后才按共同规则排除。因此这是信息隔离得到改善的单次历史对照，不是严格等计算量的因果消融；骨架数也受设计族和片段选择影响。'
    sampling='每组随机抽取 15 个合格候选一次，另纳入两个最终分支各至多 15 个。初筛与全知识复筛沿用 Agent 制定的确定性证据规则；不是三次独立 LLM 逐分子评审。专家评分全部空白；随机分支反映生成池，最终分支反映生成加筛选的组合效果。'
    conclusions=[]
    for t in ['NLRP3','GSPT1']:
        a=next(r for r in pairrows if r[:2]==[t,'F']);b=next(r for r in pairrows if r[:2]==[t,'F0'])
        conclusions.append(f'{t}：F / F0 合格数 {a[3]} / {b[3]}；等量骨架数 {a[4]} / {b[4]}；内部多样性 {a[5]} / {b[5]}；最近精品库相似度 {a[6]} / {b[6]}；SA {a[8]} / {b[8]}。这些指标分别描述覆盖、距离和计算性质，不能统一解释为“更好”。')
    md=['# F0 补充：九路线比较报告','',f'新增 F0：NLRP3、GSPT1 各 960 个，共 1,920 个。现有 18 个靶点×路线库共 {total:,} 条生成记录，{eligible:,} 条通过共同计算过滤。原 F 及其他八路线生成、性质和两阶段入选文件保持不变。','',note,'','| '+' | '.join(headers)+' |','|'+'|'.join(['---']*len(headers))+'|']
    md+=['| '+' | '.join(map(str,r))+' |' for r in pairrows]
    md+=['','等量统计：每个合格池抽 500 个、重复 20 次取均值；这是重采样，不是 20 次独立生成。内部多样性越高表示分散度较高，相似度越低仅表示更远离当前库；QED 越高和 SA 越低也不代表更高靶点活性。','']+conclusions
    md+=['','**可以得出的结论**：本轮能够描述知识指导 F 与不使用额外项目知识 F0 的结构与计算性质差异，提供待专家验证的候选。不能由这些指标单独证明精品知识库提升生物活性、可合成性或真实发现成功率。','',limits,'',sampling,'',f'全路线新版盲评：{blind["groups"]} 个分组，{blind["memberships"]} 条来源记录，合并为 {blind["structures"]} 个结构。F0/F 专用包直接取同一批样本的子集：{pairsummary["memberships"]} 条来源记录、{pairsummary["structures"]} 个结构。两个包是替代评审安排，不能重复计数；原盲评包保留不覆盖。','', '**三次选择的建议**：值得作为 F0/F 的附加稳定性分析，暂不作为完成本轮比较的前提。固定每个初筛分支候选与证据，三次独立新上下文隐藏路线和历史选择，只改变呈现次序，分别选至多 15 个；比较两两 Jaccard、共同入选数和 0/3–3/3 入选频率。预指定第 1 次为主要名单，共识另列；不能挑最好的一次。这回答选择稳定性，不能替代三次生成或真人专家意见。此轮仅获授权委派 F0 生成；三次独立复筛尚未执行。详见 `../selection_repeat_design.md`。','', '**建议你完成**：先安排至少 3 位相关专家独立盲评（可平衡分配子集），重点回收是否值得合成/测试和主要顾虑；回收后分别分析随机样本与两个最终分支，考虑同系列及共享结构关联。最终以合成和实验测定验证。','', '**查看文件**：`metrics.html`（全部指标），`strategy_and_space/chemical_space.html`（九路线叠加及筛选过程），`strategy_and_space/review_by_strategy.html`（按来源查看），`../integrated/library_review.html`（初筛/复筛结构与理由），`expert_review_public.zip`（全路线盲评），`pair_review/expert_review_public.zip`（F0/F 盲评）。映射在各自 `private/`，不可发给盲评专家。','']
    (OUT/'report.md').write_text('\n'.join(md),encoding='utf-8')
    body='<h1>九路线指标比较 · 新增 F0</h1><p>'+note+'</p><p><a href="strategy_and_space/chemical_space.html">九路线化学空间</a> · <a href="strategy_and_space/review_by_strategy.html">按策略查看候选</a> · <a href="../integrated/library_review.html">初筛 / 全知识复筛</a> · <a href="report.md">完整说明</a></p><h2>F0 / F 对照</h2>'+table(headers,pairrows)+''.join('<p>'+x+'</p>' for x in conclusions)+'<p>'+limits+'</p><h2>全部路线等量比较</h2>'+table(headers,rows)+'<p>各池抽500个，20次重采样均值。当前没有实验活性或专家得分。SA越低表示启发式合成难度较低。</p>'
    for stage,label in [('stored_integrity_valid','已存候选中完整、去重结构'),('common_eligible','共同计算过滤后')]:
        rs=[r for r in metrics if r['stage']==stage]
        body+='<h2>'+label+'</h2>'+table(['靶点','路线','N','新结构%','新骨架分子%','骨架数','内部多样性','最近对库相似度','Butina簇数','最大簇%'],[[r['target'],r['method'],r['n'],round(r['reference_exact_novel_fraction']*100,1),round(r['reference_new_scaffold_fraction']*100,1),r['scaffold_count'],round(r['internal_diversity'],3),r['nearest_reference_similarity']['mean'],r['butina_clusters_at_similarity_0_6'],round(r['largest_cluster_fraction']*100,1)] for r in rs])
        body+=table(['靶点','路线','MW','cLogP','TPSA','QED','SA','RO5无违反%','任意警示%','新增警示%','立体未定%'],[[r['target'],r['method'],*[r['properties'][k]['mean'] for k in ['MW','cLogP','TPSA','QED','SA']],*[round(r[k]*100,1) for k in ['ro5_zero_violation_fraction','any_alert_fraction','new_alert_fraction','unspecified_stereocenter_fraction']]] for r in rs])
    body+='<h2>生成审计</h2><p>提案单位不同，不能直接作为生成效率排名；无完整模型成本/时间日志。</p>'+table(['靶点','路线','已存数','记录提案数','提案单位'],[[r['target'],r['method'],r['stored_output_n'],r['logged_proposals'],r['proposal_unit']] for r in audit['efficiency']])
    body+='<h2>评审与口径</h2><p>'+sampling+'</p><p>Morgan半径2、2048位、含手性；Tanimoto；Butina距离阈值0.4；Murcko含手性（空骨架一类）。新颖性仅以当前精品库为参照。性质代理与二维投影不代表真实活性。过滤后无已知重复是规则的结果。</p>'
    (OUT/'metrics.html').write_text('<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>九路线指标比较</title><style>body{font:15px/1.65 system-ui;margin:30px;background:#f4f7f5;color:#233c36}p{max-width:1200px}.scroll{overflow:auto}table{border-collapse:collapse;background:white;white-space:nowrap}th,td{padding:9px;border:1px solid #cfddd5;text-align:right}th{background:#dcebe4}h2{margin-top:35px}a{color:#176f60}</style>'+body+'</html>',encoding='utf-8')
    v=read(OUT/'validation.json');v.update(blind_version=blind,pair_blind_version=pairsummary,stored_records=total,common_eligible_records=eligible,blank_expert_forms=True,public_whitelist_check=True);write(OUT/'validation.json',v)
    protocol=read(OUT/'protocol.json');protocol['causal_knowledge_claim']='Exploratory historically controlled F0/F comparison; generation information isolation documented; unequal search breadth and unknown model budgets remain.';write(OUT/'protocol.json',protocol)
    print(json.dumps(v,ensure_ascii=False))
if __name__=='__main__':main()
