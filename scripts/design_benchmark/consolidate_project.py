"""Frozen project summary and new source-blind expert materials. No generation/reranking."""
import json,csv,random,hashlib,html,zipfile,shutil,re
from pathlib import Path
from collections import Counter
from rdkit import Chem
from rdkit.Chem import Descriptors,Crippen,rdMolDescriptors
import evaluate_current as helper
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'outputs/project_summary_20261016'
EVAL=ROOT/'outputs/design_F0_20261016/evaluation';TOP=ROOT/'outputs/fullkb_top15_20261016';STUDY='medchem_consolidated_20261016_v1';SEED=2026101607
METHODS=['A','B1','B2','B3','C','D','E','F','F0'];SOURCES={}
def read(p):
 p=Path(p);SOURCES[str(p)]=hashlib.sha256(p.read_bytes()).hexdigest();return json.loads(p.read_text(encoding='utf-8-sig'))
def write(p,d):p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(d,ensure_ascii=False,indent=2),encoding='utf-8')
def csvwrite(p,rr):
 p.parent.mkdir(parents=True,exist_ok=True)
 with p.open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rr[0]));w.writeheader();w.writerows(rr)
def canon(s):
 m=Chem.MolFromSmiles(s);assert m is not None;return Chem.MolToSmiles(m)
def table(head,rows):return '| '+' | '.join(head)+' |\n|'+'|'.join(['---']*len(head))+'|\n'+'\n'.join('| '+' | '.join(map(str,r))+' |' for r in rows)
def properties(s):
 m=Chem.MolFromSmiles(s)
 return {'MW':round(Descriptors.MolWt(m),2),'cLogP':round(Crippen.MolLogP(m),2),'TPSA':round(rdMolDescriptors.CalcTPSA(m),2),'HBD':rdMolDescriptors.CalcNumHBD(m),'HBA':rdMolDescriptors.CalcNumHBA(m),'rotors':rdMolDescriptors.CalcNumRotatableBonds(m),'charge':Chem.GetFormalCharge(m),'unspecified_stereo':sum(v=='?' for _,v in Chem.FindMolChiralCenters(m,includeUnassigned=True))}
def main():
 assert not (OUT/'build_complete.json').exists(),'Create a new version rather than overwrite expert IDs.'
 OUT.mkdir(exist_ok=True,parents=True);(OUT/'private').mkdir(exist_ok=True)
 old=read(EVAL/'private/blind_key.json');entries={}
 for r in old['key']:
  key=(r['target'],canon(r['smiles']));entries.setdefault(key,{'target':key[0],'smiles':key[1],'memberships':[],'legacy_blind_ids':[]})
  entries[key]['legacy_blind_ids'].append(r['blind_id'])
  for x in r['sampled_memberships']:
   stage=x['stage'] if x['stage']=='random_eligible' else 'historical_rule_'+x['stage']
   entries[key]['memberships'].append({'method':x['method'],'stage':stage,'source_ids':x['source_ids'],'origin':'nine_route_frozen_expert_sample'})
 latest=read(TOP/'all_assessments.json');mp=read(TOP/'private/source_mapping.json')
 for r in latest:
  if r['reviewer']!='R1' or not r['selected']:continue
  key=(r['target'],canon(mp['candidates'][r['candidate_id']]['smiles']));entries.setdefault(key,{'target':key[0],'smiles':key[1],'memberships':[],'legacy_blind_ids':[]})
  entries[key]['memberships'].append({'method':r['method'],'stage':'fullkb_R1_final_'+r['branch'],'source_ids':[r['candidate_id']],'origin':'fullkb_top15_20261016'})
 keys=sorted(entries);random.Random(SEED).shuffle(keys);private=[];mols={}
 for i,k in enumerate(keys,1):
  r=entries[k];bid=f'M{i:04d}';private.append({'blind_id':bid,**r});mols[bid]={'blind_id':bid,'target':r['target'],'smiles':r['smiles'],'properties':properties(r['smiles']),'svg':helper.h.svg(r['smiles'])}
 assert sum(len(x['memberships']) for x in private)==930
 focus={r['blind_id'] for r in private if any(m['method'] in ['F0','F'] and (m['stage']=='random_eligible' or m['stage'].startswith('fullkb_R1')) for m in r['memberships'])}
 counts=Counter((r['target'],m['method'],m['stage']) for r in private for m in r['memberships']);assert len(counts)==62 and set(counts.values())=={15}
 write(OUT/'private/blind_key.json',{'study_token':STUDY,'seed':SEED,'key':private,'warning':'Private only; shared structures/series are correlated. Old IDs are for migration only; prior ratings are not auto-merged.'})
 csvwrite(OUT/'private/route_mapping.csv',[{'blind_id':r['blind_id'],'target':r['target'],'method':m['method'],'stage':m['stage'],'source_ids':'|'.join(m['source_ids']),'smiles':r['smiles']} for r in private for m in r['memberships']])
 tpl=(ROOT/'scripts/design_benchmark/consolidated_expert_template.html').read_text(encoding='utf-8');package_info={};assignments=[]
 for package,ids in [('focus',focus),('full',set(mols))]:
  pub=OUT/f'expert_{package}/public';pub.mkdir(parents=True,exist_ok=True);rr=[]
  for t in ['nlrp3','gspt1']:
   ids_t=sorted(x for x in ids if mols[x]['target']==t);random.Random(SEED+(1 if t=='nlrp3' else 2)).shuffle(ids_t)
   for i,bid in enumerate(ids_t):rr.append({**mols[bid],'batch':('N' if t=='nlrp3' else 'G')+f'{i//40+1:02d}'})
   for b in sorted({x['batch'] for x in rr if x['target']==t}):assignments.append({'package':package,'target':t,'batch':b,'molecules':sum(x['batch']==b for x in rr),'planned_reviewer_slots':'E01|E02|E03','status':'unassigned; same three qualified reviewers per target preferred'})
  data={'molecules':rr};s=tpl.replace('__DATA__',json.dumps(data,ensure_ascii=False,separators=(',',':')).replace('</','<\\/')).replace('__TOKEN__',STUDY)
  (pub/'review.html').write_text(s,encoding='utf-8')
  guide=f'分子独立评审第一轮。共{len(rr)}个匿名结构。打开review.html，输入组织者分配的评审者编号，按指定靶点/批次完成。每批最多40个。主要问题为是否愿意投入合成/测试；不确定与未评分不同。请独立判断，不查看项目知识库、组织者报告或他人评分。完成后导出JSON备份与CSV并通过组织者指定方式交回。本页面不自动发送。若已评过相同匿名编号，导入本研究同版本备份即可，不需重复评分。请保留原备份。\n'
  (pub/'README.txt').write_text(guide,encoding='utf-8')
  csvwrite(pub/'blank_ratings.csv',[{'study_token':STUDY,'phase':'structure_first','blind_id':r['blind_id'],'target':r['target'],'batch':r['batch'],'reviewer_id':'',**{k:'' for k in ['novelty','plausibility','synthesis','priority','decision','confidence','recognition','reason']}} for r in rr])
  package_info[package]={'structures':len(rr),'targets':dict(Counter(x['target'] for x in rr)),'batches':len({x['batch'] for x in rr}),'memberships':180 if package=='focus' else 930,'public_path':str(pub.relative_to(OUT))}
  # Strictly whitelist public schema; generator/selector text and mapping never embedded.
  assert set(data)=={'molecules'} and all(set(r)=={'blind_id','target','smiles','properties','svg','batch'} for r in rr)
  assert all(set(r['properties'])=={'MW','cLogP','TPSA','HBD','HBA','rotors','charge','unspecified_stereo'} for r in rr)
  assert not any(x in s for x in ['sampled_memberships','recommend_unconstrained','historical_rule_selected','generation_hypothesis','D:\\Work','file:///','XYD113'])
  assert not re.search(r'\b(?:F0|R1|Q01)\b',s)  # Do not mistake SVG color #FF0000 for a route label.
  with zipfile.ZipFile(OUT/f'expert_{package}_public.zip','w',zipfile.ZIP_DEFLATED) as z:
   for p in sorted(pub.iterdir()):z.write(p,p.name)
  with zipfile.ZipFile(OUT/f'expert_{package}_public.zip') as z:assert set(z.namelist())=={'review.html','README.txt','blank_ratings.csv'} and z.testzip() is None
 csvwrite(OUT/'private/assignments.csv',assignments);write(OUT/'package_summary.json',package_info)
 protocol={'study_token':STUDY,'status':'frozen_before_human_ratings','phase':'structure_first','primary_contrast':'F vs F0, random_eligible, separate targets','primary_endpoint':'expert willingness yes proportion; no/uncertain/unrated separately','aggregation':'per molecule mean yes fraction across nonmissing reviewers, then mean by sampled pool; shared structures retain memberships but are not independent observations','secondary_contrasts':['F vs F0 fullkb_R1_final_activity','F vs F0 fullkb_R1_final_novelty','nine routes random_eligible','nine routes historical_rule_final branches','fullkb R1 vs historical rule within F/F0; descriptive pipeline comparison'],'no_pooling':['random and final','activity and novelty','targets','old and new expert study versions'],'sample_policy':'reuse previous 15 random samples per target/route and all historical15; add all120 fixed R1 memberships; no cherry-picking by unconstrained recommendation','R2_R3':'not added to primary expert sample; stability outputs preserved','reviewers':'3 qualified independent reviewers per target preferred; >=2 ratings/item minimum; balanced assigned coverage, do not self-select only attractive molecules','agreement':'pairwise quadratic weighted kappa for 1–5 ratings; categorical unweighted kappa plus raw agreement for yes/no/uncertain; undefined cases reported','uncertainty':'descriptive effects; molecule/chemical-family and reviewer dependence retained; single generation run cannot estimate generator-run variation','secondary_novelty_endpoint':'yes recommendation and expert novelty >=4 on same rating; optionally stratify by existing frozen reference-new-Murcko flag; no cutoff tuning after unblinding','missing_policy':'unrated excluded from yes/no/uncertain denominator, coverage and uncertainty rates separately reported; uncertain is not omitted or relabeled no','repeat_policy':'focus/full overlap reuses one rating per reviewer/blind_id/phase; conflicts retained and require explicit resolution; no averaging duplicate exports','second_pass':'optional after immutable first-pass export; common curated reference for all candidates, generator prose hidden; new phase/version and separate ratings','blinding':'fresh random IDs; only anonymous structures/common descriptors; recognition recorded; chemistry may reveal families','human_ratings':'pending; never substituted by Agent decisions','limits':['shared-context CDE','unequal historical generation budgets','F0 has common KB-selected starting structures plus generic pretrained knowledge','no curated-vs-raw control','initial50 already preselected','no experimentally measured new candidate activity']}
 write(OUT/'expert_protocol.json',protocol)
 build_report(package_info)
 write(OUT/'source_hashes.json',SOURCES)
 assert all(hashlib.sha256(Path(p).read_bytes()).hexdigest()==h for p,h in SOURCES.items())
 write(OUT/'build_complete.json',{'status':'built_qa_pending','packages':package_info,'private_memberships':930,'human_ratings':'pending','source_files_unchanged':len(SOURCES),'new_generation_runs':0})
 print(json.dumps(package_info,ensure_ascii=False))

def build_report(pk):
 audit=read(EVAL/'generation_audit.json')['pools'];metric=read(EVAL/'metrics.json')['pools'];rep=read(TOP/'stability_summary.json')
 p=EVAL/'equal_n_summary.csv';SOURCES[str(p)]=hashlib.sha256(p.read_bytes()).hexdigest();eq=list(csv.DictReader(p.open(encoding='utf-8-sig')))
 kb={t:read(ROOT/f'outputs/curated_design_20261015/{t}/library/summary.json') for t in ['nlrp3','gspt1']}
 silver=read(ROOT/'outputs/silver_standard_20261016/deliverables/summary.json')
 rows=[];records=[]
 for t in ['nlrp3','gspt1']:
  for m in METHODS:
   a=next(x for x in audit if x['target']==t and x['method']==m);r=next(x for x in metric if x['target']==t and x['method']==m and x['stage']=='common_eligible');e=next(x for x in eq if x['target']==t and x['method']==m and x['stage']=='common_eligible')
   vals=[t.upper(),m,a['stored_rows'],a['integrity_valid_unique'],a['eligible_unique'],f"{float(e['scaffold_count_mean']):.1f}",f"{float(e['internal_diversity_mean']):.3f}",f"{float(e['nearest_reference_similarity_mean']):.3f}",f"{r['properties']['QED']['mean']:.3f}",f"{r['properties']['SA']['mean']:.2f}"];rows.append(vals)
   records.append(dict(zip(['target','method','stored','integrity_unique','eligible','equal500_scaffolds','equal500_diversity','equal500_nearest_kb','QED_eligible_mean','SA_eligible_mean'],vals)))
 csvwrite(OUT/'route_metrics_summary.csv',records)
 kbtable=table(['靶点','输入化合物文献记录','精品结构','定量记录','设计知识','文章层记录','起点'],[[t.upper(),kb[t]['input_compound_article_records'],kb[t]['unique_curated_molecules'],kb[t]['quantitative_records'],kb[t]['design_knowledge_records'],137 if t=='nlrp3' else 193,'B6、D12、19g、LMT2368、CSC-6' if t=='nlrp3' else 'KMG-1068、SJ6986、TD-522、9q、XYD113'] for t in kb])
 routes=[['A','通用 R 基团枚举','固定起点与连接位点；片段变化可带来大量 Murcko 骨架'],['B1','LibINVENT','历史本地预训练权重实际采样'],['B2','GenMol V2','历史本地预训练权重实际采样'],['B3','LibINVENT＋GenMol V2','独立种子混合采样，重复后实际数量可少于1000'],['C','通用局部设计基线','Agent设计片段＋本地组合展开；历史上下文并非项目知识盲态'],['D','C＋类似物测定实例策略','局部设计；只能作策略系统比较'],['E','D＋显式 SAR 策略','局部设计；同样存在上下文与预选混杂'],['F','完整知识下开放设计','新核心/连接/刚性化/组合动作；Agent假设＋程序展开'],['F0','无额外项目库的开放设计','新上下文，只给共同匿名起点与目标；不是零知识，也非等计算量对照']]
 findings='''当前最稳妥的结论是：已建立可追溯的两靶点设计与评价流程；开放设计拓宽了结构覆盖；完整知识条件下的模型复筛更常推荐 F 的候选。但现有数据没有证明 F 在所有性质上更好，也没有证明精品库使真实活性或成功率提高。

**为何 A 的骨架数量更多：** 在相同500个合格分子下，A 的骨架数为 NLRP3 379.6、GSPT1 343.4，高于 F 的257.1、181.2。Murcko 骨架会随外接环和连接路径变化；枚举覆盖大量这类变化，不等于产生更多有机制依据的新系列。仅比骨架数不能判定设计策略优劣。

**C→D→E：** NLRP3 等量骨架数85.9→41.2→35.1，最近库相似度0.551→0.656→0.665；GSPT1为62.9→45.1→40.1、0.681→0.719→0.725。结果表现为逐步集中到已知空间，可称为与知识策略一致的趋势，不能称为活性提升；C/D/E共享历史上下文，不能作为严格知识消融。

**E→F：** 两靶点骨架覆盖和内部多样性扩大，支持开放设计自由度改变了化学空间。F 与 E 都有项目知识，因此这主要涉及自由度，不是“有库对无库”的比较。

**F→F0：** F0两靶点均更远离精品库、QED更高且SA更低；GSPT1则F的内部多样性更高（0.741 vs 0.711）。不能把“更远”“更小”“更类药”合成一个胜负结论。F0也使用了从库中选出的共同起点，准确名称是“不使用额外项目知识库”，不能声称完全无先验。

**F/F0 完整知识复筛：** 四个靶点×分支的三轮比较中，F的无名额推荐数都高于F0。最清晰的是GSPT1活性分支9/15/14对3/3/4。不过R3对两组均更宽松；这些是同一模型不同上下文的偏好和知识相容性证据，不是专家或实验结果。

**稳定性并非 F 全胜：** GSPT1活性分支平均Jaccard为F 0.541、F0 0.393；NLRP3活性分支却为F 0.337、F0 0.736。F0即使在两轮无人被无名额推荐，也可稳定选出相对靠前的15个。稳定性回答“选得是否一致”，不回答“选得是否正确”。'''
 repeat_rows=[[r['target'].upper(),r['method'],r['branch'],'15/15/15','/'.join(str(r[x+'_unconstrained']) for x in ['R1','R2','R3']),f"{r['mean_top15_jaccard']:.3f}",r['top15_all_three']] for r in sorted(rep,key=lambda r:(r['target'],r['branch'],r['method']))]
 plan=f'''1. **现在交付：** 总报告、已有结果导航、更新后的第一轮专家盲评包、独立来源映射和冻结协议。历史生成、初筛、最终名单及两组三重复文件均不修改；不再次生成分子。
2. **你安排专家：** 优先发重点包（{pk['focus']['structures']}个结构，NLRP3 {pk['focus']['targets']['nlrp3']}、GSPT1 {pk['focus']['targets']['gspt1']}）。建议每靶点3位熟悉相关药物化学的专家，最低每结构2份独立评分。同一专家可覆盖两靶点；不足时按批次平衡分配，不让专家只选喜欢的分子。公开包每批≤40个，组织者分配表在private/assignments.csv；E01–E03只是待分配编号。
3. **专家独立完成第一轮：** 先不提供项目精品库、生成理由或路线结果。主问题是否愿意投入合成/测试；同时评新颖性、化学合理性、合成可行性、优先级、信心、熟悉度。完成后给你JSON备份和CSV；不相互讨论。未评分与“不确定”分开保留。
4. **回收后由 Agent 整理：** 你将评分文件放入工作区；核对版本、匿名ID、专家编号、覆盖率和冲突。相同专家/结构/轮次只保留一份有效评分，冲突需明确解决。重点包与完整版共用ID，重叠不当作重复证据。历史其他版本评分不能直接混入；如已开始旧版评审，先核对暴露和ID后另列版本分析。
5. **冻结后揭盲分析：** 主要对比F/F0随机合格层，按靶点分别报告专家推荐率差；两个最终分支分别分析。每分子先汇总非缺失专家意见，再按来源层汇总；是否/不确定均进入已评决定分母，缺失另报覆盖。给出1–5分分布、理由主题、认可且新颖性≥4的比例和评审一致性。共享结构及化学系列保留相关关系，重采样区间只描述本批数据，不推断独立生成变异。少量样本不预设显著获胜。
6. **可选扩展：** 全路线包共{pk['full']['structures']}个结构，包含原九路线15个随机样本、两个历史规则Top15及F/F0最新R1两个Top15。先导入重点包已评分数据，只补未评项目。A～E与F0/F的新最终名单采用不同选择程序，不能把混合名单直接当作生成器公平排名；全路线比较用共同历史筛选版本，最新R1另列。
7. **可选证据辅助第二轮：** 第一轮评分导出冻结后，再向所有专家提供同版本、同范围、独立组织的精品库参考包，隐藏生成理由，使用新的轮次文件重新评测试优先级和SAR相容性。第二轮材料尚未制作和评分，不提前暴露，以免污染第一轮。比较同专家同分子的变化，且仍不能证明实际活性。
8. **实验与严格消融：** 专家反馈后确定可合成和测试预算、可用体系与选择性要求。用独立轮次、相同模型/工具/计算量/起点/设计自由度重做F/F0，必要时隔离C/D/E；若要证明“精品提炼”的贡献，需另设原始库对精品库且检索/上下文预算匹配。实验团队随后制定匹配的功能、降解、细胞活力、选择性与干扰验证；合成失败、未测与实测无活性分开。此阶段尚未执行，不能把计划写成验证结果。'''
 txt='# NLRP3 / GSPT1 项目总览与下一步评价计划\n\n本报告按2026-10-16现有文件汇总；不重跑生成，不修改旧结果。所有新候选均尚无本项目新取得的实测活性。\n\n## 1. 已有资产与版本\n\n'+kbtable+'''

精品库保留定量层与定性设计层，实验条件缺失不自动删除；SAR沿用上游，未作论文复核。定量记录也包含标注的性质/次级靶点，不等于全部为该靶点同条件活性。NLRP3有479条定量记录缺部分条件，GSPT1为17条；不能统一训练成一个效力标签。五个起点都是已有参考物，新生成分子不是9q、XYD113本身。

实际共有九条路线A、B1、B2、B3、C、D、E、F、F0；两靶点为18个生成库。每库两个50分子初筛分支：共36个初筛分支、1,800条归属；历史统一规则最终各15个：36个分支、540条归属。结构跨路线/分支可重复，不能把归属数当作独立分子数。

版本关系：最早7路线小批设计 → CDEF扩展为每靶点每路960个的8路线 → F0补充成为9路线 → F0/F局部证据、允许弃选三重复 → F0/F完整精品库、固定Top15三重复。后两步只重新评审相同8个50分子池，不是重新生成，也没有重做A～E。

另一条已完成的数据质量工作是银标准核验：现有文件报告107篇正文、补充184个化合物文献记录和440条指标观测，另有762项字段/任务待人工复核。它属于独立数据版本，**本轮设计和复筛使用的仍是之前冻结的精品库**；没有把银标准自动回填或追溯用于生成。银标准没有复核SAR，其字段核验率不能当作新分子活性验证。

## 2. 九路线实际实现

'''+table(['路线','方法','执行说明'],routes)+'''

CDEF/F0属于Agent指导设计＋本地展开和预选择，不能表述为每个分子均由LLM独立端到端生成。CDEF进入960池前经过较大候选池选择；因此保存池计算通过率不等于原始模型生成有效率。没有新增外部LLM API调用。

## 3. 总体指标：以最新统一评价为准

保存17,220条路线归属；路线内结构完整性核验及去重后17,201条，通过共同计算过滤15,725条。差额19条应按完整性审计解释，不能将“SMILES可解析”自动视为全部化学结构有效。以上总数均未做跨路线去重。

骨架、多样性、最近库相似度按每个合格池随机取500个、20次重采样的均值；QED/SA是全部合格池均值。20次子抽样不是20次生成。骨架定义、含手性的指纹及参考库版本沿用最新评价，因此与更早报告的部分骨架统计不可直接混用。

'''+table(['靶点','路线','保存','完整性/唯一','合格','等量骨架','内部多样性','最近库相似度','QED','SA'],rows)+'''

生成效率只能比较已记录的尝试、保存、去重与合格数量；完整模型token、费用和端到端耗时未充分记录，不补造效率结论。F与F0虽各保存960个，但组合尝试分别为NLRP3 13,670/3,840、GSPT1 10,038/3,840；设计族数量也不同。没有严格等计算量的生成对照。

## 4. 基于已有数据的分析

'''+findings+'''

## 5. 最新三重复：固定名单和独立推荐分开看

同一8个50分子池每轮从头评审，可重复选中同一分子，轮间不移除候选。382个不同结构、400条池归属；三轮共1,200条判断，24份Top15名单，共360条入选归属。R1为事先指定主名单，R2/R3做稳定性，不挑最有利轮次。

'''+table(['靶点','路线','分支','固定R1/R2/R3','无名额推荐R1/R2/R3','平均Jaccard','三轮都入选'],repeat_rows)+'''

旧允许弃选版保留：F三轮38/36/35，F0为13/9/5；新版无名额推荐F为20/30/79，F0为5/3/34。新旧同时改变知识范围与选择要求，不能把变化只归因于强制15或完整库。引用存在不等于语义适用；抽查记录提示跨系列SAR、MD结合假设及参考物效力不能直接迁移。

## 6. 接下来发给专家的材料

'''+f"重点包：**{pk['focus']['structures']}个结构 / 180条来源归属**，包括F/F0每靶点随机15个以及最新R1的两个Top15。完整包：**{pk['full']['structures']}个结构 / 930条来源归属**，同时保留九路线共同历史筛选版以便公平描述。两个包是递进或替代安排，不是两次独立重复。\n\n"+'''
公开HTML只有匿名结构、同一组基本描述符、通用目标和空白评分表；不含F/F0或其他路线标签、父体名、模型理由、自评分、排名、旧ID及私有路径。为避免SA/QED锚定专家判断，本版不展示这两个汇总分值。认识结构/系列的情况单独记录，不能承诺化学信息完全不可识别。

不按模型“无名额推荐”预先删除最新Top15中的名额保留者，否则会造成选择偏差。R2/R3与旧允许弃选名单仅作历史稳定性材料，未扩充进入主要专家样本。所有真人评分仍为空。

## 7. 完整执行计划与分工

'''+plan+'''

## 8. 可以与不能支持的主张

- 已支持：不同策略产生不同化学空间；开放设计提高部分覆盖/多样性指标；当前F初筛池在完整知识条件下更常被模型推荐；复筛存在可量化的稳定性与门槛差异。
- 等待专家：这些变化是否有药物化学意义，是否更值得投入测试，是否有更高比例被认可的新系列；模型拒绝是否过度依赖熟悉系列。
- 尚不能支持：实际活性更强、毒性更低、真实合成成功率更高、精品库必然提升发现成功率；也不能隔离“知识可用”与“提炼本身”的效果。

## 9. 文件与追溯

- 总入口：index.html；本报告：report.md；冻结专家协议：expert_protocol.json。
- 给专家：expert_focus_public.zip（建议先用）或expert_full_public.zip；仅这两个公开包可用于本轮盲评。
- 组织者保留：private/blind_key.json、private/route_mapping.csv、private/assignments.csv。不要把整个汇总目录、总报告、模型复筛页发给盲评专家。
- 现有技能：medchem-curate-kb、medchem-select-molecules、medchem-design-screen、medchem-evaluate-designs，项目副本位于skill_packages/。技能支持解耦执行，不代表历史数据自动满足严格因果实验。
- 旧版所有文件保持原样。本次摘要所用输入哈希见source_hashes.json；专家没有被自动联系，候选没有被订购、合成或测试。
'''
 (OUT/'report.md').write_text(txt,encoding='utf-8')
 # Render minimal trusted markdown into a local self-contained organizer page.
 blocks=[];lines=txt.splitlines();i=0
 def inline(s):return re.sub(r'\*\*(.+?)\*\*',r'<strong>\1</strong>',html.escape(s))
 while i<len(lines):
  l=lines[i]
  if l.startswith('|'):
   group=[]
   while i<len(lines) and lines[i].startswith('|'):group.append(lines[i]);i+=1
   blocks.append('<div class="scroll"><table>'+''.join('<tr>'+''.join(('<th>' if j==0 else '<td>')+inline(v.strip())+('</th>' if j==0 else '</td>') for v in ln.strip('|').split('|'))+'</tr>' for j,ln in enumerate(group) if j!=1)+'</table></div>');continue
  if l.startswith('#'):n=len(l)-len(l.lstrip('#'));blocks.append(f'<h{n}>'+inline(l[n:].strip())+f'</h{n}>')
  elif l:blocks.append('<p>'+inline(l)+'</p>')
  i+=1
 nav=[('expert_focus_public.zip',f"给专家：重点包（{pk['focus']['structures']}个）"),('expert_focus/public/review.html','预览重点盲评HTML'),('expert_full_public.zip',f"给专家：完整版（{pk['full']['structures']}个）"),('expert_full/public/review.html','预览完整盲评HTML'),('report.md','下载总报告'),('../design_F0_20261016/evaluation/metrics.html','九路线指标'),('../design_F0_20261016/evaluation/strategy_and_space/chemical_space.html','九路线化学空间'),('../design_F0_20261016/integrated/library_review.html','历史初筛与规则复筛'),('../fullkb_top15_20261016/selection_review.html','最新三重复结构与理由'),('../independent_selection_20261016/index.html','旧允许弃选三重复'),('../silver_standard_20261016/deliverables/index.html','独立银标准核验'),('../curated_design_20261015/nlrp3/selection/selection_report.html','NLRP3五起点'),('../curated_design_20261015/gspt1/selection/selection_report.html','GSPT1五起点')]
 links='<nav>'+''.join('<a href="'+u+'">'+label+'</a>' for u,label in nav)+'</nav>'
 style='body{font:16px/1.8 system-ui;background:#f3f6f5;color:#213e35;max-width:1300px;margin:30px auto;padding:0 22px}h1{font-size:30px}h2{font-size:23px;margin-top:38px}nav{display:flex;flex-wrap:wrap;gap:10px}nav a{padding:9px 14px;background:white;border:1px solid #bdd4c8;border-radius:8px}a{color:#136c55}.scroll{overflow:auto}table{border-collapse:collapse;background:white;font-size:14px}td,th{border:1px solid #ceded5;padding:8px;min-width:65px}th{background:#e1eee7}strong{color:#16523d}.notice{background:#fff0d1;padding:12px;border-left:4px solid #bd8a25}'
 (OUT/'index.html').write_text('<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>药物设计项目总览</title><style>'+style+'</style><p class="notice">组织者总入口：含路线和结果，不要发给盲评专家。专家仅接收下面的公开ZIP。</p>'+links+''.join(blocks)+'</html>',encoding='utf-8')
if __name__=='__main__':main()
