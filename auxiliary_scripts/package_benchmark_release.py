"""Build readable tables, method notes, provenance and release integrity checks."""
import json
import subprocess
import sys
from collections import Counter
from pathlib import Path
from audit_benchmark_release import ROOT, OUT, GOLD_ROOT, read, write, sha


def choose(rows,**kv):return [r for r in rows if all(r.get(k)==v for k,v in kv.items())]
def pct(s):return 'NA' if s is None or s=='' else f'{100*float(s):.2f}%'
def link(rel,label=None):return f'[{label or rel}]({(OUT/rel).as_posix()})'
def code(rel,label=None):return f'[{label or rel}]({(ROOT/rel).as_posix()})'
def table(rows):
    ans=['| 项目/层面 | Gold数 | 评分预测数 | TP | FP | FN | Precision/ACC | Recall | F1 |',
         '|---|---:|---:|---:|---:|---:|---:|---:|---:|']
    for r in rows:
        ans.append('| '+' | '.join([r.get('label',r.get('task',''))]+[r[k] for k in ['n_gold','n_pred_scored','tp','fp','fn']]+[pct(r[k]) for k in ['precision','recall','f1']])+' |')
    return '\n'.join(ans)


def main():
    s=read(OUT/'structure/summary_metrics.csv');a=read(OUT/'activity/summary_metrics.csv');j=read(OUT/'joint/summary_metrics.csv')
    core=[]
    for task,rows,filters in [
        ('structure_Final',s,{'stage':'Final','alignment':'primary_id','equivalence':'stereo_sensitive','policy':'P1'}),
        ('activity_entry',a,{'task':'activity_entry'}),('activity_compound',a,{'task':'activity_compound'}),
        ('joint_record',j,{'equivalence':'stereo_sensitive'})]:
        core.extend({**r,'task':task} for r in choose(rows,**filters))
    write(OUT/'关键指标汇总.csv',core)
    test=choose(core,split='test',scope_level='overall')
    names={'structure_Final':'结构：最终CSV，严格主编号','activity_entry':'活性词条','activity_compound':'化合物全部活性','joint_record':'结构＋全部活性联合完整记录'}
    for r in test:r['label']=names[r['task']]
    registry=read(OUT/'audit/gold_registry.csv');split=read(OUT/'split_manifest.csv');ac=read(OUT/'activity/article_counts.csv');joint=read(OUT/'joint/entity_audit.csv')
    inv=[]
    for sp in ['test','development','all60']:
        reg=[r for r in registry if sp=='all60' or r['split']==sp]
        aa=[r for r in ac if sp=='all60' or r['split']==sp]
        jj=[r for r in joint if (sp=='all60' or r['split']==sp) and r['equivalence']=='stereo_sensitive' and r['in_activity_gold']=='True']
        inv.append({'split':sp,'papers':sum(sp=='all60' or r['split']==sp for r in split),
                    'structure_gold_raw_rows':len(reg),'structure_gold_eligible':sum(r['status']=='ELIGIBLE' for r in reg),
                    'structure_gold_nonmolecular':sum(r['status']=='NON_MOLECULAR' for r in reg),
                    'structure_gold_unassigned':sum(r['status']=='UNASSIGNED' for r in reg),
                    **{k:sum(int(r[k]) for r in aa) for k in ['raw_predictions','gold_rows','gold_compounds','auxiliary_unscored','target_supported_aux','out_of_scope','missing_compounds','error_compounds','both']},
                    'joint_gold_paired':sum(r['paired']=='True' for r in jj),'activity_gold_without_primary_structure_pair':sum(r['paired']!='True' for r in jj)})
    write(OUT/'benchmark_inventory.csv',inv)
    write(OUT/'joint/unpaired_activity_gold.csv',[r for r in joint if r['equivalence']=='stereo_sensitive' and r['in_activity_gold']=='True' and r['paired']!='True'])
    native=json.loads((OUT/'audit/native_records.json').read_text(encoding='utf-8'))
    cp_source=Counter((k[-1],str(p.get('smiles_source',''))) for k,rr in native['cp'].items() if k[-1] in 'AB' for p in rr if p.get('smiles'))
    write(OUT/'audit/CP_AB_source_counts.csv',[{'stage':k[0],'smiles_source':k[1],'nonempty_raw_records':v} for k,v in sorted(cp_source.items())])
    error_rows=choose(read(OUT/'structure/entity_stage_audit.csv'),stage='Final',alignment='primary_id',equivalence='stereo_sensitive')
    write(OUT/'structure/final_failures.csv',[r for r in error_rows if r['state']!='CORRECT'])
    cp=choose(read(OUT/'cp/contribution_summary.csv'),split='test',scope_level='overall',policy='P1',equivalence='stereo_sensitive')
    h=choose(read(OUT/'harness/summary_metrics.csv'),split='test',scope_level='overall',policy='P1',equivalence='stereo_sensitive',gold_scope='author_gold')
    gate=choose(read(OUT/'harness/all_candidate_gate_summary.csv'),split='test',scope_level='overall')
    lines=['# 12篇开发集／48篇测试集：Benchmark最终离线统计报告','',
        '本版本使用Gold v2、原始预测及已保存CP快照；没有重跑论文提取或调用付费外部API。旧Gold包原样保留，新建v2纠正包并记录逐行差异。历史报告不覆盖。全文数值以本目录CSV为准；CSV比例采用0–1数值，文档显示百分比。','',
        '## 1. 首先阅读的结果','',table(test),'',
        '**重要：结构Precision是有结构且可与主编号Gold对齐的预测正确率，不是全部原始输出的无条件正确率；联合结果仅在两套Gold可对齐的交集中计算。ACC如指“已评分预测正确比例”，与Precision相同，不另外虚构TN或分类Accuracy。**','',
        '**Gold v2修正：EJMC_DEGRADER_06的2、4、6、7、8、9、12使用作者填写的正确SMILES，均判为最终连接结构错误；10、11、13按作者裁决改为D（提取遗漏）并判为FN。旧版把前7个错误结构错误地当作Gold，已经废止。**','',
        '**另有重要化学校验发现：在CSV覆盖前、同时有分子式与m/z判定的保存候选中，两项通过后的手性敏感准确率为944/968=97.52%，而不是最终结构的99.58%。同一候选池有216条Gold正确候选未通过。请重点阅读第11节，不能把最终来源整合的性能等同于化学校验本身的可靠性。**','',
        '核心表：'+link('关键指标汇总.csv')+'；逐篇60行表：'+link('article_scores_60.csv')+'；测试集：'+link('article_scores_test.csv')+'；开发集：'+link('article_scores_development.csv')+'。','',
        '## 2. 划分、样本数量与独立性','',
        '| 六组 | 开发集sample_id | 测试篇数 |','|---|---|---:|',
        '| EJMCAgonist | 2、10 | 8 |','| EJMCDegrader | 2、7 | 8 |','| EJMCInhibitor | 3、7 | 8 |',
        '| JMCAgonist | 2、22 | 8 |','| JMCDegrader | 7、8 | 8 |','| JMCInhibitor | 14、15 | 8 |','',
        '测试集按期刊各24篇、按类型各16篇。开发12篇单列，总60篇仅作补充汇总。划分来自作者对历史提示词开发文章的确认；名单是在逐篇成绩已展示后记录的，当前文件无法独立证实历史开发时间线。因此不能写成“本次测评前已前瞻冻结的盲法测试集”。若有历史运行、提示词修改或笔记记录，应作为时间线证据保存；若没有，应透明说明回顾性确认，并以后续前瞻外部集增强证据。没有按本次成绩重新自动挑选开发文章。','',
        'JMC_INHIBITOR_34按作者确认纳入主分析；其预测为后来补跑、作者核对、声明提示词和规则未改变的版本，不是原先空预测。版本路径及哈希已冻结，不能称同一时间首次运行。EJMC_DEGRADER_05的A/B为合法空集合；该文唯一Gold结构为非分子对象被排除，因此48篇中47篇有可评分结构，活性仍48篇全部评价。','',
        '全部计数见'+link('benchmark_inventory.csv')+'，例如：','',
        '| 集合 | 结构Gold可评分 | 活性Gold词条 | 活性Gold化合物 | 联合Gold | 原始活性预测 |','|---|---:|---:|---:|---:|---:|']
    for r in inv:lines.append('| '+' | '.join(str(r[k]) for k in ['split','structure_gold_eligible','gold_rows','gold_compounds','joint_gold_paired','raw_predictions'])+' |')
    gold_structure_rel=str((GOLD_ROOT/'structure/SMILES_GOLD_FINAL.csv').relative_to(ROOT)).replace('\\','/')
    gold_activity_rel=str((GOLD_ROOT/'activity').relative_to(ROOT)).replace('\\','/')
    lines+=['','结构Gold使用'+code(gold_structure_rel)+'，活性Gold使用`'+gold_activity_rel+'`，而不是再次从未冻结的GOLD_60目录任意读取。结构Gold原始2430行，排除1个NO-SMILES非分子对象与3条无可用身份Gold，剩2426个参考实体。被删除的Danuglipron冲突条目保留在上游排除审计中，不伪造结构裁决。','',
        '## 3. 评分口径与分母','',
        '### 3.1 结构','',
        '- 主表：同篇、Gold主compound_id精确对齐。保留大小写与末尾符号，10和10&不自动合并。没有可用Gold编号时才允许名称对齐；仅应用有依据的已知日期格式正规化。主编号下存在多个不同候选时记CONFLICT，不挑选其中与Gold相同的一个。','- 补充：Gold同篇去重别名映射（gold_alias_aware）及同篇结构集合（structure_set）分别计算。别名/同结构命中不能证明每个原始编号均绑定正确，不能混为一个结果。','- RDKit canonical isomeric SMILES等价为主；去除立体标签后的canonical等价为connectivity-only补充。没有额外进行互变异构体、盐或质子化状态合并。','- P1：所有可评分Gold；P2：排除备注A、B1；P3：仅排除A。C保持“文中IUPAC错误”的独立源问题标签，不自动排除；实际最终结构正确与否另行比较。三个政策是不同的条件性评价人群，不是三种模型性能。','- TP：身份和结构正确；FP：该身份下提供结构但无效/冲突/错误；FN：Gold未被正确恢复，包括缺失和错误替代。结构缺失不进入预测Precision分母，但进入Recall/F1；错误替代同时产生FP与FN。Gold以外预测另列，不把无参考结构擅自判错或判对。','',
        '实现：'+code('auxiliary_scripts/evaluate_benchmark_release.py','evaluate_benchmark_release.py：primary_match、state、canon、metrics、run')+'。证据表：'+link('structure/entity_stage_audit.csv')+'、'+link('audit/prediction_to_gold.csv')+'、'+link('structure/summary_metrics.csv')+'。','',
        '### 3.2 活性词条与化合物','',
        '- 完全独立于SMILES匹配，仅使用同篇化合物编号/名称、专家提示词范围内的端点、靶点、数值、比较符号、单位及现有评分器实际比较的上下文字段。','- 一个CSV词条为一个评价单元；pk与other_targets整段比较，不宣称已拆解为独立原子事实。完全一致文本或明确已记录的语义等价可匹配；整段缺项/错误不完整正确。','- TARGET_ONLY Gold是有效参考关系；仅要求化合物—靶点一致，不能替代定量活性。Gold未覆盖的额外关系作为AUXILIARY_UNSCORED，不奖不罚，也不声称已证明正确。','- 仅省略±SD不扣分；允许严格等价单位换算，不任意设置宽容差；原文页码、位置和证据文本不进入得分。UNASSIGNED活动预测不能凭空获得匹配身份。','- 词条TP为一对一完整正确匹配；FP为已评分的错误/不完整/额外预测；FN为未被完整正确恢复的Gold。','- 化合物TP要求该文该化合物全部范围内Gold词条正确恢复且没有评分范围内的额外错误；任一缺失就不是完整正确，任一错误也不是完整正确。Np为至少有一个实际评分预测词条的化合物数，Ng为Gold化合物数；P=TP/Np，R=TP/Ng，F1=2TP/(Np+Ng)。另列有遗漏率和有错误率，二者可重叠。仅辅助未评分关系不凭空增加Np。','',
        '本次继承并验证哈希后复用历史逐条裁决，重新计算分集/分层分母；不是第二轮源PDF人工或LLM独立审核。现有'+code('auxiliary_scripts/evaluate_activity_gold.py','evaluate_activity_gold.py：values_equal、contexts_compatible、alias_map、run')+'会比较靶点，并在两边均填写时检查cell/recruiter冲突；不系统要求缺失的cell/recruiter或全部assay_context内容一致。因此这些成绩不能包装为“所有实验条件字段均完整正确”。本次没有悄悄扩大旧评分标准。','',
        '154条PK预测与276条other_targets整段匹配的历史结果可复用，不需要为相同文本调用付费LLM；显式语义裁决仍保留来源。上游评分脚本的EXTRA_METRIC_NOT_IN_GOLD表示“相对所给Gold不被支持”，不等于本次已重新逐页证明原文没有该值。','',
        '实现和逐行来源：'+link('activity/prediction_audit.csv')+'、'+link('activity/gold_audit.csv')+'、'+link('activity/compound_audit.csv')+'、'+link('activity/article_counts.csv')+'。','',
        '### 3.3 联合与统计区间','',
        '联合完整记录要求同一篇、同一主编号的结构正确，并且全部评分范围内活性词条完整正确。Gold是结构Gold与活性Gold的可唯一对齐交集；未配对的13个测试活性化合物不凭空加入结构Gold。明细：'+link('joint/unpaired_activity_gold.csv')+'。这13个并不全是提取错误，其中有非分子对象、已移除冲突结构和只在去重别名中出现的编号。联合分母不能与单独活性Gold分母混用。','',
        '主结果用微平均：先汇总TP/FP/FN再计算；逐篇宏平均另列，零分母为NA，不补成100%。95%区间为论文级bootstrap，2000次、seed=20260906。各组独立采样，所有层面保留实际篇数；区间反映这批论文的样本波动，不包括Gold错误、回顾性分集或外部语料差异的不确定性。','',
        '## 4. CP-A–E的贡献与分母变化','',
        '| 阶段 | 正确补全 | 错误改正确 | 正确变错/丢失 | 净正确增加 | Recall增加 |','|---|---:|---:|---:|---:|---:|']
    for r in cp:lines.append('| '+' | '.join([r['transition'],r['correct_fill'],r['corrected_error'],str(int(r['introduced_error'])+int(r['correct_to_missing'])),r['net_correct_gain'],pct(r['recall_gain'])])+' |')
    lines+=['','测试集CP-D共有236个Gold可评分身份发生结构变化：177个缺失补正确，59个错误改正确；在这236个变化身份中正确改错0、改后仍错0。另有8个错误结构在C→D没有发生结构变化，包含EJMC_DEGRADER_06的7个错误及JMC_AGONIST_21的54，不能据变化图误认为CP-D后系统没有错误。六组贡献见'+link('cp/CP_D_changes.csv')+'与'+link('cp/contribution_summary.csv')+'。变化前后canonical结构、Gold结构、状态和编号均可逐条追溯。所有这些结果都以保存快照为依据，并非重新模拟模块开关。','',
        '- CP-A：OPSIN原始转换快照。导出函数能追加PubChem，但本次A/B非空记录的smiles_source实际均为OPSIN_LOCAL；未发现PUBCHEM记录，支持本批次skip-pubchem的预期。','- A→B：手性修正、名称修复及OPSIN重转等组合。测试JMC_DEGRADER_29的28由CORRECT变成同编号多候选CONFLICT；不是证明只由某一条修复规则造成。','- B→C：结构/活性merge_records和智能重匹配等，包含身份并合、重命名、增加仅活性记录；不是一个纯结构转换步骤。','- C→D：apply_csv_smiles_overrides，以作者CSV补全或覆盖。当前测试集收益均来自JMC组，期刊差异同时受CSV可用性影响，不能直接解释为模型偏好JMC。','- D→E：SmilesBackfillAgent的IUPAC补提取/转化、PubChem回填及相关整理。此阶段允许PubChem，不受前置skip-pubchem约束符合你的设计。','- E→Final：额外的数据版本/导出一致性审计，不归入CP-E回填贡献。测试2个补全为EJMC_INHIBITOR_08的HS-276与JMC_DEGRADER_26的MS4322；开发集另有EJMC_DEGRADER_02的DGY-09-192。仅根据前后文件不能把这些变化归因于某次具体调用。','',
        '源码：'+code('scripts/run_staged_structure_resolution.py','run_staged_structure_resolution.py：_snapshot_cp_a_opsin_only、_snapshot_cp_b_opsin_plus_repair')+'；'+code('scripts/run_full_from_parse.py','run_full_from_parse.py：merge_records之后的CP-C、apply_csv_smiles_overrides之后的CP-D、SmilesBackfillAgent之后的CP-E')+'。'+code('auxiliary_scripts/fix_csv_smiles.py')+'还支持同步更新D/E快照，所以“当前保存快照”的链路不能直接称未经后处理的前瞻消融。','',
        '原生记录分母会因合并、追加、过滤及身份可对齐性改变；仅用每阶段当前记录作分母，会把分母变化混入覆盖率变化。本版主CP轨迹以同一批Gold身份固定分母，分别统计正确新增与正确损失。原生分母另存'+link('cp/native_stage_counts.csv')+'，不与固定Gold覆盖率混用。快照能证明状态差异，不能单独证明每条消失记录是删除还是与另一条合并；精确因果归属需要运行事件日志。','',
        '## 5. 结构免人工校核harness','',
        '| 接受集合 | 可评分接受数 | 正确数 | 观察错误数 | 条件准确率 | Gold匹配候选覆盖率 |','|---|---:|---:|---:|---:|---:|']
    for r in h:lines.append('| '+' | '.join([r['acceptance_tier'],r['n_pred_scored'],r['tp'],r['fp'],pct(r['precision']),pct(r['decision_coverage'])])+' |')
    lines+=['','High＋Medium的1641/1641是“Gold主编号可评分候选”中的观察结果，不代表全部输出都经独立核实。实际High＋Medium规则会接受1654个有身份候选：1641个主编号可评分、10个仅Gold去重别名、3个被Benchmark排除的冲突身份；5个无身份且有SMILES候选要求复核，不自动接受。Gold缺失不参与闸门规则，只影响能否评价。详见'+link('harness/all_candidate_gate_summary.csv')+'和'+link('harness/all_candidate_gate_audit.csv')+'。','',
        '图中High→High＋Medium是嵌套接受集合；Medium only、Tentative only是单独集合，不把它们串成单调阈值曲线。Tentative仅用于错误富集/建议复核的诊断，不建议作为自动接受策略。','',
        '除论文级bootstrap外，提供Clopper–Pearson双侧95%区间；实体二项区间隐含实体独立假设，不能消除同论文相关性。零错误时bootstrap可退化到100%—100%，不能据此宣称风险为零。还提供排除3个prediction-derived结构Gold的敏感性表：gold_scope=exclude_prediction_derived。','',
        '结构harness与联合活性完整性完全分开。可报告“在指定Gold覆盖范围内、按置信度接受的结构准确率与接受比例”；不能由此直接换算为节省多少人工小时，也不能宣称所有High/Medium均无需人工检查。后者仍需前瞻接受策略和人工计时验证。','',
        '## 6. C标记及历史差异审计','',
        '17条原始C记录对应14个同篇身份，不是17个独立结构。当前去向为：8个主编号最终无SMILES；1个UNASSIGNED排除；2个JMC_DEGRADER_27编号10xa、10xaa在结构Gold中无对应主编号，且原编号预测为空，列为源标记提取失败但不能捏造结构Gold计入正式结构准确率；另6行对应JMC_INHIBITOR_11的10、11、12三个身份，其结构Gold来源是按作者授权由预测补入，不能当作独立准确性证明。源C标签不能因为去重/补Gold而无声消失。','',
        'EJMC_DEGRADER_06另有独立Gold修正：原标注文件11行B1对应10个唯一身份。2、4、6、7、8、9、12的人工修正SMILES与原SMILES在RDKit connectivity层面均不同，现作为7个错误结构计入FP，并因未恢复正确Gold同时计FN；10、11、13重新标为D且最终缺失，计FN。P2只排除A和B1，所以这3个D仍进入P2分母。逐行变更见Gold v2的audit/structure_gold_corrections_20260907.csv。','',
        'D49aa（JMC_AGONIST_03）和LLC0424（JMC_DEGRADER_10）在CP-E和最终CSV中都没有结构，不存在先前所说的“E→导出丢失”。Gold别名D49、10l的其他预测有正确结构；因此严格主编号是缺失，别名合并口径可能正确。10与10&等仍分开，不凭结构相同把编号问题抹掉。原始C表示源论文IUPAC写错，但若其他渠道独立恢复了正确结构，不强行将最终结构改判错误。','',
        '详见'+link('audit/C_final_disposition.csv')+'、'+link('audit/C_annotation_trace.csv')+'、'+link('audit/E_to_Final_changes.csv')+'。Gold v2测试最终严格结构共有8个连接结构错误：上述EJMC_DEGRADER_06的7个，以及JMC_AGONIST_21的54。其他失败多为缺失/主编号未恢复。','',
        '## 7. 分层结果','']
    for level,label in [('dataset','六组'),('journal','期刊'),('article_type','文章类型')]:
        rr=choose(core,split='test',scope_level=level)
        rr=[{**r,'label':r['scope_key']+' / '+names[r['task']]} for r in rr]
        lines+=['### '+label,'',table(rr),'']
    lines+=['## 8. 论文可以写什么／还缺什么','',
        '当前可支撑：明确专家范围内的活性词条与完整化合物评价；结构转换—修复—整合—CSV覆盖—回填的逐步观察贡献；手性敏感与connectivity-only对照；固定Gold分母的覆盖/正确产率；仅结构的选择性接受准确率；6组、2期刊、3类型的描述性比较。','',
        '暂不能直接主张：一般化的99.6%/100%结构正确保证；无需人工即可全量入库；全部实验条件及证据字段完整正确；所有额外TARGET_ONLY都被核实；CP顺序差分等价于独立消融；期刊/类型差异具有因果性或统计显著性；实际人工工时节约；Gold完全独立于预测且测试划分前瞻冻结。','',
        '| 优先级 | 后续工作 | 谁负责／是否需要新API |','|---|---|---|',
        '| P0 | 保留开发集历史时间线；独立核查3个预测补入的Gold及2个无Gold的C身份；审阅Gold别名与主编号对照 | 作者提供原文裁决；我可整理审计，不需要重跑LLM |',
        '| P0 | 在文中披露Gold来源、JMC34补跑、额外关系排除以及评分器未覆盖的条件字段 | 我可写方法与补充材料；作者确认 |',
        '| P1 | 统一预算/输入的单次通用LLM、专家prompt提取、无化学校验等独立baseline/消融 | 需另行批准模型/API预算和实验输入；本轮未执行 |',
        '| P1 | 新的前瞻冻结外部测试集；处理Gold盲法、双人标注一致性与裁决 | 作者/药化专家主导，我可提供工具与统计 |',
        '| P1 | 人工从零提取与harness辅助复核的配对计时/错误统计 | 需要真实人工实验；我可设计随机化、记录和分析 |',
        '| P2 | GSPT1 SAR/MMP/活性悬崖与证据知识图谱 | 作为下游外部消费案例，勿混入benchmark训练/评价 |','',
        '推荐论文结果顺序：先交代数据与Gold/分组限制 → 独立展示结构及活性层级性能 → CP序列贡献与CSV纠错 → 结构harness的风险和覆盖 → 错误分析 → GSPT1/知识图谱作为应用。不能先用下游故事替代提取准确性证据。','',
        '## 9. 可用于Methods的文字','',
        '作者确认60篇文献中的12篇曾用于提示词与规则开发，余下48篇用于当前测试汇总；每个期刊—文章类型组合含2篇开发与8篇测试文献。开发集身份的历史确认发生在逐篇成绩汇总之后，故划分的时间来源及局限予以披露。以冻结的作者核对Gold为参照，在同篇化合物身份范围内评价结构、活性词条、完整活性化合物及联合记录。结构以RDKit生成的保留立体化学canonical SMILES等价作为主要判据，connectivity-only及Gold去重别名对齐作为补充。活性评价仅覆盖预定义专家提取范围；接受等价单位表达及仅标准差的省略，原文位置不计分。完整活性化合物要求其全部参考词条被正确恢复，且不存在评分范围内的额外错误。Gold未覆盖的额外靶点关系独立报告且不进入主评分。各层级采用Precision、Recall和F1，并报告Gold分母、可评分预测分母、错误及遗漏计数。主结果采用微平均，论文级重采样估计95%区间。CP模块结果使用固定Gold身份比较保存快照的相邻状态，不解释为独立随机化消融。结构选择性接受仅根据提取时的置信度标签，Gold仅用于事后评价；未被Gold覆盖的接受候选另列。','',
        '## 10. 复现与文件导航','',
        '- '+link('split_manifest.csv')+'：60篇划分与预测SHA-256。','- '+link('input_manifest.csv')+'：全部输入路径、哈希、大小。','- '+link('validation_release.json')+'：最终完整性与回归测试结果。','- '+link('artifact_manifest.csv')+'：输出与相关代码的SHA-256（不含自身）。','- '+link('FIGURE_CAPTIONS_中文.md')+'：6张图逐图中文图注和数据定位。','- '+link('figures/Fig6_core_scores.png')+'：四层核心指标。','',
        '复现顺序（本地，不运行API）：medchem-agent环境运行auxiliary_scripts/audit_benchmark_release.py → auxiliary_scripts/evaluate_benchmark_release.py；RDkit环境运行auxiliary_scripts/plot_benchmark_release.py；medchem-agent环境运行auxiliary_scripts/package_benchmark_release.py。最后运行tests/test_benchmark_release.py。本目录PROGRESS只用于任务状态，不纳入冻结数据哈希，避免完成状态更新使清单失效。',
        '']
    chemistry=choose(read(OUT/'chemistry/validation_summary.csv'),split='test',scope_level='overall',population='both_evidence_fixed_pool',equivalence='stereo')
    chemsection=['## 11. 化学证据校验：必须单独报告的边界','',
        '本轮进一步读取与冻结CP-B同一运行目录下的59份staged结构日志，共2134条保存候选，而不是从最终High/Medium标签倒推化学证据。最终JSON共有2459条记录，但mass_check均为空；这表示最终字段没有保留该明细，不能据此断言中间未做校验。全部60篇的中间已选记录中，185条overall_pass=True却既无分子式判定也无m/z判定。','',
        '**重要：以下为CSV覆盖之前的保存候选层面，与最终导出结构成绩是不同阶段、不同单位。两个数字不能相互替代。**','',
        '测试集中同时具有分子式及m/z判定的候选为1247条，其中1200条能按主编号对Gold；下面三种检查共用这1200条参考候选，避免切换证据适用分母造成假提升。','',
        '| 同一候选池的检查 | 通过正确/通过 | 通过准确率 | 错误拦截/已知错误 | 正确未通过/已知正确 |','|---|---:|---:|---:|---:|']
    for r in chemistry:
        if r['check']=='available_formula_or_mz':continue
        chemsection.append('| '+' | '.join([r['check'],r['correct_accepted']+'/'+r['accepted_scorable'],pct(r['pass_precision']),r['wrong_rejected']+'/'+r['known_wrong_tested'],r['correct_rejected']+'/'+r['known_correct_tested']])+' |')
    chemsection+=['','分子式＋m/z同时通过的968条中，944条手性敏感正确（97.52%）；其余24条仍不匹配Gold，其中16条连connectivity也不匹配Gold。该检查挡住40条已知错误中的16条，同时有216条Gold正确候选未通过。这里“未通过/拦截”表示把保存判定作为闸门的离线结果，不代表最终系统实际删除了这些结构；之后CSV等步骤可以补救。','',
        '这组结果不能支持“分子式与m/z一匹配，结构就几乎必然无误”的不加限定主张，也不能用最终CSV覆盖后的高准确率反推化学校验本身的精确率。它支持存在筛错贡献，同时暴露出误拒和漏放。','',
        '实际例子：EJMC_INHIBITOR_01的6m、JMC_AGONIST_01的2dn/2do、JMC_AGONIST_03的D62，分子式和m/z均通过但连接结构仍不匹配Gold；EJMC_AGONIST_01的5a/5b则Gold结构正确、分子式未通过，其日志分子式文本包含C25H29N2O3S437、C27H32ClN2O3S499这样的异常值。这里只描述日志与Gold的差异，原文错、抽取错、编号错还是Gold错，仍需针对性回原文裁决。','',
        '源码'+code('medchem_scout/core/structure_validation.py','structure_validation.py：mz_tolerance_limit、mz_pass')+'的质量阈值为中性质量≤1000时1.5 Da，否则2.0 Da，并要求相对误差≤0.5%；这不是一个独立的ppm级严格HRMS判据。'+code('scripts/run_staged_structure_resolution.py','validate_smiles_against_record')+'把缺失证据当作不冲突，因此overall_pass不等于分子式和HRMS两项均被实测验证。','',
        '新增P0：将NOT_TESTED与PASS显式分开；检查分子式OCR/错位/加合物和质量单位来源；依据真实测量类型与误差建立预先规定的m/z政策，并在开发集确定后锁定，再使用新候选/外部集验证。若改变规则，不应把修订后同一测试集反复调优成绩称为独立验证。本轮只做统计，没有修改这些生产规则。','',
        '数据：'+link('chemistry/validation_summary.csv')+'（开发、测试、总体及各分层；还提供connectivity口径和证据适用覆盖率）、'+link('chemistry/candidate_audit.csv')+'、'+link('chemistry/false_passes.csv')+'、'+link('chemistry/false_rejections.csv')+'、'+link('chemistry/input_manifest.csv')+'。候选可能相关/重复，此处只给观察计数，不伪造独立样本显著性结论。'+link('structure/rdkit_validity_summary.csv')+'另提供所有原生CP/最终非空记录的RDKit可解析率，其分母与Gold正确率不同。','',
        '补充复现：在打包前，用medchem-agent环境执行auxiliary_scripts/audit_chemical_evidence_release.py；该脚本只读取保存日志，不进行结构候选再生成、API调用或新的端到端消融。','']
    (OUT/'README_结果与方法.md').write_text('\n'.join(lines+chemsection),encoding='utf-8')

    affected=[
      {'path':r'D:\Work\YJS\Agent\Test_pdf\All_in_output\boosttable\EJMCDegrader\export\compounds_mergede-ejmcde.csv','status':'RAW_PREDICTION_RETAIN','problem':'sample 6 IDs 2,4,6,7,8,9,12 are wrong predictions and their corrections are in a separate column; IDs 10,11,13 have obsolete B1 notes','action':'Do not overwrite raw prediction values; use Gold v2 adjudication when scoring'},
      {'path':r'D:\Work\YJS\Agent\Test_pdf\All_in_output\boosttable\EJMCDegrader\export\compounds_mergede-ejmcde-SMILES-GOLD.csv','status':'SUPERSEDED_GOLD_SOURCE','problem':'seven author-corrected SMILES were not promoted into the smiles column; three omission notes were B1 instead of D','action':'Do not use directly; use outputs/GOLD_FINAL_60_v2'},
      {'path':str((ROOT/'outputs/cp_gold/deduplicated/groups/EJMCDegrader_SMILES_GOLD_within_paper_dedup.csv').resolve()),'status':'SUPERSEDED','problem':'deduplicated before the seven corrected SMILES had precedence','action':'Do not use for publication'},
      {'path':str((ROOT/'outputs/benchmark_v2_20260905/structure_gold/SMILES_GOLD_v2.csv').resolve()),'status':'SUPERSEDED','problem':'contains the same seven incorrect Gold structures and three obsolete notes','action':'Do not use for publication'},
      {'path':str((ROOT/'outputs/GOLD_FINAL_60').resolve()),'status':'SUPERSEDED','problem':'structure Gold contains seven incorrect structures and three obsolete notes','action':'Retain for provenance only'},
      {'path':str((ROOT/'outputs/cp_gold/evaluation').resolve()),'status':'SUPERSEDED_STRUCTURE_RESULTS','problem':'structure and CP scores depend on the old structure Gold','action':'Use benchmark_release_20260907'},
      {'path':str((ROOT/'outputs/benchmark_v2_20260905/cp_gold_evaluation').resolve()),'status':'SUPERSEDED_STRUCTURE_RESULTS','problem':'structure and CP scores depend on the old structure Gold','action':'Use benchmark_release_20260907'},
      {'path':str((ROOT/'outputs/benchmark_v2_20260905/joint_evaluation').resolve()),'status':'SUPERSEDED_JOINT_RESULTS','problem':'joint correctness depends on the old structure Gold','action':'Use benchmark_release_20260907/joint'},
      {'path':str((ROOT/'outputs/benchmark_final_evaluation_20260906/structure').resolve()),'status':'SUPERSEDED_STRUCTURE_RESULTS','problem':'depends on the old structure Gold','action':'Use benchmark_release_20260907/structure'},
      {'path':str((ROOT/'outputs/benchmark_final_evaluation_20260906/joint').resolve()),'status':'SUPERSEDED_JOINT_RESULTS','problem':'depends on the old structure Gold','action':'Use benchmark_release_20260907/joint'},
      {'path':str((ROOT/'outputs/benchmark_release_20260906').resolve()),'status':'SUPERSEDED_RELEASE','problem':'structure, CP, harness, chemistry-vs-Gold, joint and mixed figures use the old Gold','action':'Use benchmark_release_20260907; activity-only ledgers remain numerically unchanged'},
      {'path':str((ROOT/'outputs/benchmark_final_evaluation_20260906/activity').resolve()),'status':'UNAFFECTED_ACTIVITY','problem':'none from this structure Gold correction','action':'Activity counts remain valid and were copied/reaggregated in the new release'},
      {'path':str((OUT/'structure').resolve()),'status':'CURRENT','problem':'none known after v2 correction and validation','action':'Use for current structure results'},
      {'path':str((OUT/'joint').resolve()),'status':'CURRENT','problem':'none known after v2 correction and validation','action':'Use for current joint results'},
    ]
    write(OUT/'affected_artifacts.csv',affected)

    # Deterministic integrity checks; failed checks abort release packaging.
    inp=read(OUT/'input_manifest.csv');mismatch=[r['path'] for r in inp if sha(r['path'])!=r['sha256']]
    assert not mismatch,mismatch
    corrections=read(GOLD_ROOT/'audit/structure_gold_corrections_20260907.csv') if (GOLD_ROOT/'audit/structure_gold_corrections_20260907.csv').exists() else []
    if GOLD_ROOT.name.endswith('_v2'):
        assert len(corrections)==10
        final_errors=[r for r in read(OUT/'structure/entity_stage_audit.csv') if r['article_uid']=='EJMC_DEGRADER_06' and r['stage']=='Final' and r['alignment']=='primary_id' and r['equivalence']=='stereo_sensitive' and r['state']=='CONNECTIVITY_ERROR']
        assert {r['compound_id'] for r in final_errors}=={'2','4','6','7','8','9','12'}
    cheminputs=[r for r in read(OUT/'chemistry/input_manifest.csv') if r['status']=='AVAILABLE']
    assert all(sha(r['path'])==r['sha256'] for r in cheminputs)
    for r in read(OUT/'chemistry/validation_summary.csv'):
        assert int(r['correct_accepted'])+int(r['known_wrong_tested'])-int(r['wrong_rejected'])==int(r['accepted_scorable'])
        assert int(r['known_correct_tested'])-int(r['correct_rejected'])==int(r['correct_accepted'])
    for task in names:
        rr=choose(core,task=task,scope_level='overall');allr=next(r for r in rr if r['split']=='all60')
        for k in ['tp','fp','fn','n_gold','n_pred_scored']:
            assert int(allr[k])==sum(int(r[k]) for r in rr if r['split']!='all60'),(task,k)
    pa=read(OUT/'activity/prediction_audit.csv');ga=read(OUT/'activity/gold_audit.csv')
    assert sum(r['status']=='TP' for r in pa)==sum(r['status']=='TP' for r in ga)
    assert not any(r['status']=='PENDING_SEMANTIC' for r in pa)
    fig1=read(OUT/'figures/Fig1_CP_trajectories_source.csv')
    assert len(fig1)==30
    for st in 'ABCDE':assert sum(int(r['n_gold']) for r in fig1 if r['stage']==st)==2029
    fig3=read(OUT/'figures/Fig3_CP_D_outcomes_source.csv')
    assert sum(int(r['changed_entities']) for r in fig3)==int(next(r for r in cp if r['transition']=='C->D')['changed'])
    test_result=subprocess.run([sys.executable,'-m','unittest','discover','-s','tests','-p','test_benchmark_release.py','-v'],cwd=ROOT,capture_output=True,text=True)
    assert test_result.returncode==0,test_result.stderr
    (OUT/'validation_tests.txt').write_text(test_result.stdout+test_result.stderr,encoding='utf-8')
    validation={'status':'PASS','input_manifest_entries_checked':len(inp),'chemical_log_hashes_checked':len(cheminputs),'input_hash_mismatches':mismatch,
                'split_papers':Counter(r['split'] for r in split),'unit_tests':7,'metric_sum_invariants':'PASS',
                'TP_one_to_one_ledger_balance':'PASS','pending_semantic':0,'figure1_fixed_denominator':'PASS',
                'figure3_counts':'PASS','figures_png_pdf_svg':18,'scoring_python':sys.executable,
                'plot_python':r'D:\Users\miniconda3\envs\RDkit\python.exe',
                'scope':'Offline scoring and reporting complete; no independent source-paper readjudication or baseline reruns.'}
    assert len(list((OUT/'figures').glob('*.png')))==6
    for ext in ['pdf','svg']:assert len(list((OUT/'figures').glob('*.'+ext)))==6
    (OUT/'validation_release.json').write_text(json.dumps(validation,indent=2,ensure_ascii=False),encoding='utf-8')
    files=[p for p in OUT.rglob('*') if p.is_file() and p.name not in {'artifact_manifest.csv','PROGRESS.md'}]
    files += [ROOT/'scripts'/n for n in ['build_corrected_structure_gold_20260907.py','audit_benchmark_release.py','evaluate_benchmark_release.py','plot_benchmark_release.py','package_benchmark_release.py','audit_chemical_evidence_release.py','evaluate_activity_gold.py','run_staged_structure_resolution.py','run_full_from_parse.py','fix_csv_smiles.py']]
    files += [ROOT/'medchem_scout/core/structure_validation.py']
    files += [p for p in [GOLD_ROOT/'GOLD_VERSION.json',GOLD_ROOT/'GOLD_MANIFEST.csv',GOLD_ROOT/'audit/structure_gold_corrections_20260907.csv'] if p.exists()]
    files += [ROOT/'tests/test_benchmark_release.py']+list((ROOT/'docs/activity_benchmark/v1').rglob('*.md'))
    write(OUT/'artifact_manifest.csv',[{'path':str(p.resolve()),'sha256':sha(p),'bytes':p.stat().st_size} for p in sorted(files)])
    print(json.dumps(validation,ensure_ascii=True))
    print('RELEASE_PACKAGED')


if __name__=='__main__':main()
