"""Package descriptive results and the physically separated reviewer materials."""
import sys,json,csv,hashlib,html,zipfile,shutil
from pathlib import Path
from collections import Counter
ROOT=Path(__file__).resolve().parents[2];OUT=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else ROOT/'outputs/design_evaluation_20261016'
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def write(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def table(headers,rows):return '<div class="scroll"><table><thead><tr>'+''.join('<th>'+html.escape(str(x))+'</th>' for x in headers)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+html.escape(str(x))+'</td>' for x in r)+'</tr>' for r in rows)+'</tbody></table></div>'
def main():
    p=OUT/'public/review.html';old=p.read_text(encoding='utf-8');data=json.loads(old.split('const DATA=',1)[1].split(",KEY='",1)[0]);token=hashlib.sha256(json.dumps(data,sort_keys=True).encode()).hexdigest()[:16]
    template=(ROOT/'scripts/design_benchmark/blind_review_template.html').read_text(encoding='utf-8');p.write_text(template.replace('__DATA__',json.dumps(data,ensure_ascii=False).replace('</','<\\/')).replace('__TOKEN__',token),encoding='utf-8')
    assert all(set(x)=={'blind_id','target','smiles','properties','svg'} for x in data['molecules'])
    assert set(data)=={'brief','molecules'}
    assert all(len(x['svg'])>100 and '<svg' in x['svg'] for x in data['molecules'])
    forbidden=['sampled_memberships','parent_name','generation_hypothesis','novelty_prescore','activity_prescore','family_id','pool_id','reference_parent','method','final_novelty','random_eligible']
    publicjson=json.dumps(data)
    assert all('"'+k+'"' not in publicjson for k in forbidden)
    with (OUT/'public/review_form.csv').open(encoding='utf-8-sig',newline='') as f:
        forms=list(csv.DictReader(f));assert len(forms)==len(data['molecules']);assert all(all(not v for k,v in r.items() if k not in ['blind_id','target']) for r in forms)
    metrics=read(OUT/'metrics.json')['pools'];audit=read(OUT/'generation_audit.json');key=read(OUT/'private/blind_key.json');valid=read(OUT/'validation.json')
    with (OUT/'equal_n_summary.csv').open(encoding='utf-8-sig',newline='') as f:eq={(r['target'],r['method'],r['stage']):r for r in csv.DictReader(f)}
    memberships=[(r['target'],m['method'],m['stage']) for r in key['key'] for m in r['sampled_memberships']];assert all(n==15 for n in Counter(memberships).values()) and len(Counter(memberships))==48
    total=sum(r['stored_rows'] for r in audit['pools']);passing=sum(r['eligible_unique'] for r in audit['pools']);invalid=sum(len(r['integrity_invalid_ids']) for r in audit['pools'])
    summary={**valid,'stored_records':total,'common_eligible_records':passing,'integrity_invalid_records':invalid,'memberships':720,'blank_expert_forms':True,'public_whitelist_check':True}
    write(OUT/'validation.json',summary)
    headers=['靶点','路线','已存生成数','合格数','500个合格分子的骨架数¹','内部多样性¹','最近知识库相似度¹','SA均值²']
    compact=[]
    for r in metrics:
        if r['stage']!='common_eligible':continue
        e=eq[(r['target'],r['method'],r['stage'])]
        compact.append([r['target'].upper(),r['method'],r['stored_output_n'],r['n'],f"{float(e['scaffold_count_mean']):.1f}",f"{float(e['internal_diversity_mean']):.3f}",f"{float(e['nearest_reference_similarity_mean']):.3f}",f"{r['properties']['SA']['mean']:.2f}"])
    report=['# 分子设计路线比较与专家盲评材料','',f'已分析最新 **16 个库、{total:,} 条生成记录**；共同计算过滤后保留 **{passing:,} 条路线内记录**。已存记录中有 {invalid} 条不满足结构完整性检查，具体 ID 单独记录；后续性质与多样性统计使用完整、路线内去重的结构。','',
      '**结论：这些数据可以比较现有候选的结构与计算性质，但尚不能证明哪条路线具有更高活性，也不能因果证明知识库使 LLM 更优。**','',
      '| '+' | '.join(headers)+' |','|'+'|'.join(['---']*len(headers))+'|']
    report+=['| '+' | '.join(map(str,r))+' |' for r in compact]
    report+=['','¹ 每个靶点、路线从合格池随机抽 500 个，重复 20 次，表中为均值；这些重复不是独立生成实验。内部多样性越高表示结构越分散，最近知识库相似度越低表示离该知识库越远；两者都不直接表示分子更好。² SA 越低表示启发式合成难度较低。',
      '', '**结果解读**','',
      '- F 相比 E 在两个靶点均产生更多骨架、整体更远离现有知识库；这支持扩大设计空间带来了结构变化，尚不支持活性提升。',
      '- F 并非所有新颖性指标的第一名：A 的 Murcko 骨架覆盖也很丰富。新增外围环同样会改变 Murcko 骨架，骨架数不能直接等同于核心骨架跃迁。',
      '- D/E 更接近已有分子并不必然是缺点：利用实例和 SAR 的优化可能牺牲结构距离，以换取更可信的设计。是否值得投入应看专家意见和后续实验。',
      '- C/D/E/F 是 Agent 提出系列、片段或框架假设后由本地程序扩增、预选择的结果；其高过滤通过率不能等同于原始 LLM 生成成功率。完整时间与成本日志不足，未作速度或成本优劣排名。',
      '', '**盲评交付**','',
      f'- 48 个抽样分组各 15 条，共 **720 条来源记录**；跨路线及分支重叠结构合并后，共 **{len(data["molecules"])} 张结构卡片**（NLRP3 {valid["by_target"]["nlrp3"]}，GSPT1 {valid["by_target"]["gspt1"]}）。随机候选、最终新颖分支、最终活性假设分支分别保留私有归属。',
      '- 公开页面只提供匿名结构、靶点和统一描述符；无路线、父分子名称、设计理由或 Agent 评分。随机抽样不使用 Agent 排名，也不刻意排除与最终候选的重叠。',
      '- 主终点预设为专家“愿投入合成/测试”的比例，次终点为新颖性、化学合理性、合成可行性、测试优先级及一致性。评分目前全部为空。',
      '- 建议每个结构由至少 3 位具有相关经验的专家独立评价，允许分配平衡子集和留空。回收后分别分析随机组及两个最终组；共享结构评分只采集一次，分析时保留关联，不能当独立样本。专家认可仍不是实验活性证据。',
      '', '**文件**','',
      '- `metrics.html`：可直接查看全部路线的生成审计、两阶段结构指标、性质指标和等量比较。',
      '- `public/review.html` 与 `expert_review_public.zip`：交给专家；支持分页、评审者独立本地保存、CSV 导出与 JSON 备份。',
      '- `private/blind_key.json`、`private/route_mapping.csv`：仅组织者保留，勿发送给专家。',
      '- `metrics.csv`、`equal_n_summary.csv`、`equal_n_repeats.csv`、`generation_efficiency.csv`、`route_overlap.csv`：可复核统计表；协议、源文件哈希和脚本一并保留。',
      '', '**解释边界**：新颖性仅相对于当前精品知识库；SA、QED、RO5 和警示基团均为计算代理指标。现有 C/D/E 不是严格信息隔离消融，F 还增加了设计自由度，且各路线预选择程度不同。若要证明知识库的贡献，需要独立上下文、匹配预算及多次独立运行；开放设计路线另需无项目知识的 F0 对照。','']
    (OUT/'report.md').write_text('\n'.join(report),encoding='utf-8')
    body='<h1>分子设计路线：总体指标</h1><p>仅评估已存候选的结构、性质与集合特征；无实验活性、安全性或专家得分。</p><p>A：R 基团枚举；B1：LibINVENT；B2：GenMol V2；B3：两者混合；C：通用 Agent 设计；D：加入测定实例；E：加入显式 SAR；F：全知识开放框架设计。C/D/E/F 均含本地扩增及预选择。</p>'
    body+='<h2>等量比较：共同合格池</h2>'+table(headers,compact)+'<p>每组 500 个，20 次抽样均值。等量抽样减少库大小影响，不能消除预选择差异，也不是独立实验重复。内部多样性=1−平均两两 Tanimoto 相似度。</p>'
    for stage,label in [('stored_integrity_valid','全部已存候选中结构完整、去重的集合'),('common_eligible','共同计算过滤后的集合')]:
        rs=[r for r in metrics if r['stage']==stage]
        body+='<h2>'+label+'</h2>'+table(['靶点','路线','数量','对库精确新结构%','对库新骨架分子%','独立骨架数','内部多样性','最近对库相似度均值','Butina簇数','最大簇占比%'],[[r['target'],r['method'],r['n'],round(100*r['reference_exact_novel_fraction'],1),round(100*r['reference_new_scaffold_fraction'],1),r['scaffold_count'],round(r['internal_diversity'],3),r['nearest_reference_similarity']['mean'],r['butina_clusters_at_similarity_0_6'],round(100*r['largest_cluster_fraction'],1)] for r in rs])
        body+='<h3>性质与警示（每个值使用本阶段集合）</h3>'+table(['靶点','路线','MW均值','cLogP均值','TPSA均值','QED均值','SA均值','RO5无违反%','任意警示%','新增警示%','未定立体中心%'],[[r['target'],r['method'],*[r['properties'][k]['mean'] for k in ['MW','cLogP','TPSA','QED','SA']],*[round(100*r[k],1) for k in ['ro5_zero_violation_fraction','any_alert_fraction','new_alert_fraction','unspecified_stereocenter_fraction']]] for r in rs])
    body+='<h2>生成过程审计</h2><p>以下分母有不同含义，不能据此直接排名模型效率。“有效”标签的定义也因历史流水线而异。模型完整耗时、成本及原始统一有效率不可得；不把回放耗时当生成耗时。</p>'+table(['靶点','路线','已存数','记录的提案数','提案单位','已存数/提案数'],[[r['target'],r['method'],r['stored_output_n'],r['logged_proposals'],r['proposal_unit'],f"{100*r['stored_per_logged_proposal']:.2f}%"] for r in audit['efficiency']])
    body+='<h2>口径与局限</h2><p>Morgan 半径2、2048位、含手性；Butina 距离阈值0.4（Tanimoto 0.6），重排序开启。Murcko 包含手性，空骨架按一类计。新骨架比例是分子层面的比例。共同过滤沿用原有 numeric_filter_pass，采用相同的起点相对阈值，未调用 Agent 排名。精确重复与新骨架均以当前精品库为参照，不代表全球或专利新颖性。</p><p>描述符完整分布的均值、中位数、p10、p90、极值及等量重采样标准差见 CSV/JSON。过滤后的零已知重复是过滤规则的结果，不能解释为生成模型自动避免重复。泛化的类药指标和警示基团不足以判断 GSPT1 降解机制或靶点活性。</p>'
    (OUT/'metrics.html').write_text('<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>分子设计路线指标</title><style>body{font:15px/1.6 system-ui;margin:30px;color:#203c35;background:#f6f8f7}h1{font-size:28px}h2{margin-top:38px}.scroll{overflow-x:auto}table{border-collapse:collapse;background:white;width:100%;white-space:nowrap}th,td{padding:9px 12px;border:1px solid #d4dfda;text-align:right}th{background:#dcebe4}td:first-child,td:nth-child(2){text-align:left}p{max-width:1100px}</style>'+body+'</html>',encoding='utf-8')
    (OUT/'public/README.txt').write_text('请用浏览器打开 review.html。填写唯一评审者编号，按熟悉的靶点评价。分次保存时请导出 CSV 和 JSON 备份。review_form.csv 是可选离线空表。不要与其他评审者讨论来源或评分，完成后再统一讨论。公开文件不包含路线映射；所有评分尚待人工填写。\n',encoding='utf-8')
    rep=OUT/'reproducibility';rep.mkdir(exist_ok=True)
    for x in ['evaluate_current.py','finish_evaluation.py','blind_review_template.html']:
        shutil.copyfile(ROOT/'scripts/design_benchmark'/x,rep/x)
    shutil.copyfile(ROOT/'skill_packages/medchem-evaluate-designs/scripts/evaluate.py',rep/'portable_evaluate.py')
    with zipfile.ZipFile(OUT/'expert_review_public.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in sorted((OUT/'public').iterdir()):z.write(p,p.name)
    print(json.dumps(summary,ensure_ascii=False))
if __name__=='__main__':main()
