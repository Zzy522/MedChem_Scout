"""Preflight and postflight for explicitly requested obsolete-result deletion.

Deletion itself is performed by a PowerShell script with literal, resolved paths.
This module never deletes files or changes molecule selections.
"""
import argparse, csv, hashlib, html, json, re
from pathlib import Path
from urllib.parse import unquote, urlsplit

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'outputs'
AUDIT=OUT/'project_summary_20261016/maintenance/cleanup_20261016'
REMOVE=[
 ('design_benchmark_20261015','七路线旧结果，由九路线整合版替代'),
 ('design_expansion_20261016','八路线旧结果，已复制至九路线整合版'),
 ('design_evaluation_20261016','八路线旧评价，已由九路线评价替代'),
 ('independent_selection_20261016','有限证据、允许不足15的旧三重复，用户要求删除旧版'),
 ('design_F0_20261016/previous_documents','旧门户与图表备份'),
 ('design_F0_20261016/evaluation/public','旧多维评分专家表单'),
 ('design_F0_20261016/evaluation/expert_review_public.zip','旧全路线专家压缩包'),
 ('design_F0_20261016/evaluation/pair_review','旧F/F0专家包和其专用映射；当前重点包已替代'),
 ('project_summary_20261016/private/previous_expert_form_v1','已被简化三选一表单替代的旧表单与ZIP'),
 ('silver_standard_20261016/draft','已有deliverables正式交付的旧银标准草稿'),
 ('curated_design_20261015/medchem-curate-kb.zip','早期技能ZIP，保留当前skill_packages源文件'),
 ('curated_design_20261015/medchem-select-molecules.zip','早期技能ZIP，保留当前skill_packages源文件'),
 ('curated_design_20261015/medchem_skills_and_results.zip','含旧技能的重复合并包；精品库及起点原文件保留'),
 ('design_F0_20261016/selection_repeat_design.md','复筛实施前的旧计划，已由完整库三重复结果替代'),
]

def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def write(p,d):p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(d,ensure_ascii=False,indent=2),encoding='utf-8')

def protected_files():
 roots=[ROOT/'runs/general_validation/all_papers/deliverables', ROOT/'skill_packages',
   OUT/'fullkb_top15_20261016/common',OUT/'fullkb_top15_20261016/reviewers',
   OUT/'fullkb_top15_20261016/selections',OUT/'fullkb_top15_20261016/private',
   OUT/'project_summary_20261016/expert_focus',OUT/'project_summary_20261016/expert_full',
   OUT/'project_summary_20261016/expert_returns',OUT/'design_F0_20261016/private',
   OUT/'design_F0_20261016/evaluation/private',OUT/'design_F0_20261016/integrated/inputs']
 roots += [OUT/f'curated_design_20261015/{t}' for t in ['nlrp3','gspt1']]
 roots += [OUT/f'design_F0_20261016/integrated/{t}' for t in ['nlrp3','gspt1']]
 fs={p for root in roots for p in root.rglob('*') if p.is_file()}
 for root in ['design_F0_20261016/evaluation','scaffold_audit_20261016','fullkb_top15_20261016']:
  fs.update(p for p in (OUT/root).iterdir() if p.suffix in ['.csv','.json'] and p.is_file())
 fs.update(p for p in (OUT/'design_F0_20261016/evaluation/strategy_and_space').rglob('*') if p.is_file() and p.suffix not in ['.html','.md','.txt'])
 fs.update(p for p in (OUT/'fullkb_top15_20261016/figures').rglob('*') if p.is_file())
 fs.update(p for p in (OUT/'project_summary_20261016/private').iterdir() if p.is_file())
 fs.update(OUT/'project_summary_20261016'/name for name in ['expert_focus_public.zip','expert_full_public.zip','expert_protocol.json','questionnaire_revision.json','package_summary.json'])
 return sorted(fs)

def validate_core():
 totals={'generated':0,'numeric_pass':0,'initial_memberships':0,'historical_final_memberships':0}
 for target in ['nlrp3','gspt1']:
  for method in ['A','B1','B2','B3','C','D','E','F','F0']:
   p=OUT/f'design_F0_20261016/integrated/{target}/{method}'
   g=read(p/'generation.json');calc=read(p/'calculated.json');ini=read(p/'initial_results.json');fin=read(p/'full_results.json')
   assert len(g['rows'])==len(calc)
   totals['generated']+=len(calc);totals['numeric_pass']+=sum(bool(x['numeric_filter_pass']) for x in calc)
   for branch in ['activity','novelty']:
    assert len(ini[branch])==50 and len(fin[branch])==15
    totals['initial_memberships']+=50;totals['historical_final_memberships']+=15
 totals['new_review_assessments']=len(read(OUT/'fullkb_top15_20261016/all_assessments.json'))
 totals['expert_packages']=read(OUT/'project_summary_20261016/package_summary.json')
 assert totals['generated']==17220
 assert totals['new_review_assessments']==1200
 return totals

def prepare():
 AUDIT.mkdir(parents=True,exist_ok=True)
 assert not (AUDIT/'deletion_completed.json').exists(), 'Cleanup already executed'
 totals=validate_core(); copied=0
 for t in ['nlrp3','gspt1']:
  for m in ['A','B1','B2','B3','C','D','E','F']:
   for name in ['generation.json','calculated.json','initial_results.json','full_results.json']:
    assert sha(OUT/f'design_expansion_20261016/{t}/{m}/{name}')==sha(OUT/f'design_F0_20261016/integrated/{t}/{m}/{name}')
    copied+=1
 # Confirm every silver-standard draft filename has a final delivered counterpart.
 for p in (OUT/'silver_standard_20261016/draft').rglob('*'):
  if p.is_file():assert (OUT/'silver_standard_20261016/deliverables'/p.relative_to(OUT/'silver_standard_20261016/draft')).is_file()
 protected={str(p.relative_to(ROOT)):sha(p) for p in protected_files()}
 targets=[];deleted=[]
 for rel,reason in REMOVE:
  p=(OUT/rel).resolve()
  assert p.is_relative_to(OUT.resolve()) and p!=OUT.resolve() and p.exists()
  assert not p.is_symlink()
  fs=[f for f in p.rglob('*') if f.is_file()] if p.is_dir() else [p]
  assert not any(str(f.relative_to(ROOT)) in protected for f in fs)
  for f in fs:
   assert not f.is_symlink()
   deleted.append({'path':f.relative_to(ROOT).as_posix(),'bytes':f.stat().st_size,'sha256':sha(f),'reason':reason})
  targets.append({'path':str(p),'relative_path':p.relative_to(ROOT).as_posix(),'reason':reason,'files':len(fs),'bytes':sum(f.stat().st_size for f in fs)})
 write(AUDIT/'deletion_plan.json',{'workspace_root':str(ROOT.resolve()),'allowed_output_root':str(OUT.resolve()),'targets':targets,
   'file_count':len(deleted),'bytes':sum(x['bytes'] for x in deleted),'no_backup_of_deleted_results':True,
   'retain':'current complete outputs, raw inputs, provenance, scripts, current expert packages, all nine-route final libraries and current full-KB reviews'})
 write(AUDIT/'deleted_file_manifest.json',deleted)
 write(AUDIT/'protected_source_hashes.json',protected)
 write(AUDIT/'preflight.json',{'status':'passed','eight_route_core_files_identical_to_integrated':copied,'core_counts':totals,'protected_files':len(protected)})
 print(json.dumps({'targets':len(targets),'files':len(deleted),'MiB':round(sum(x['bytes'] for x in deleted)/1048576,2),'protected':len(protected),'core':totals},ensure_ascii=False))

def relabel_navigation():
 # Rewrite/remove visible links only; frozen scientific JSON/CSV and reviewer logs stay intact.
 roots=['curated_design_20261015','design_F0_20261016','fullkb_top15_20261016','project_summary_20261016','scaffold_audit_20261016']
 modified=[]
 for root in roots:
  for p in (OUT/root).rglob('*.html'):
   if any(x in p.parts for x in ['expert_focus','expert_full','reproducibility','reproducibility_scripts','private']):continue
   if p.name=='file_guide.html':continue
   s=p.read_text(encoding='utf-8');before=s
   def anchor(match):
    href=html.unescape(match.group(2))
    if href.startswith(('http:','https:','#','data:','javascript:')) or '${' in href:return match.group(0)
    raw=unquote(href.split('#')[0].split('?')[0])
    target=(p.parent/raw).resolve()
    if target.exists():return match.group(0)
    # Retired review links are removed; do not mislabel a different experiment.
    return ''
   s=re.sub(r'<a\b[^>]*?href=([\"\'])(.*?)\1[^>]*>.*?</a>',anchor,s,flags=re.S)
   if p.name in ['index.html','metrics.html','library_review.html'] and root in ['design_F0_20261016','fullkb_top15_20261016']:
    dest=Path(__import__('os').path.relpath(OUT/'project_summary_20261016/index.html',p.parent)).as_posix()
    notice=f'<p data-cleanup-note="20261016" style="padding:12px;background:#fff1d6">旧版结果及旧专家包已按用户要求清理。当前总入口和专家材料：<a href="{dest}">项目总览</a>。九路线规则筛选结果与最新F/F0完整库三重复均保留，含义分别标注。</p>'
    if 'data-cleanup-note="20261016"' not in s:
     at=s.find('<h1');s=s[:at]+notice+s[at:] if at>=0 else s.replace('</body>',notice+'</body>')
   s=s.replace('旧研究完全保留','旧研究已清理').replace('旧允许弃选名单仅作历史稳定性材料','旧允许弃选结果仅保留在现有版本比较的汇总说明中')
   s=s.replace('后两步只重新评审相同8个50分子池，不是重新生成，也没有重做A～E。','完整库三重复重新评审相同8个50分子池，不是重新生成，也没有重做A～E；较早的允许弃选版本文件现已清理。')
   s=s.replace('旧版所有文件保持原样。','旧版结果目录已清理；当前分子数据、图表与专家包保持原样。')
   s=s.replace('历史生成、初筛、最终名单及两组三重复文件均不修改；不再次生成分子。','当前九路线生成、初筛、统一规则最终名单与完整库三重复均保留；被替代的旧版本文件已清理。')
   s=s.replace('旧版评分单独保留','旧版评分表单已清理')
   if s!=before:p.write_text(s,encoding='utf-8');modified.append(p.relative_to(ROOT).as_posix())
 # Replace outdated sharing instructions and old future-work plan pointers.
 notes={
 'design_F0_20261016/README.txt':'当前九路线分子数据在integrated/，指标和图在evaluation/。正式专家包只使用../project_summary_20261016/expert_focus_public.zip或expert_full_public.zip。旧评价表单和七/八路线备份已清理。原始科学数据与生成证据保留。\n',
 'project_summary_20261016/README.txt':'打开index.html或file_guide.html。专家只接收expert_focus_public.zip（176结构）或expert_full_public.zip（843结构）；三选一及备注，重叠ID不重复计数。旧版目录和旧评分表单已清理；当前科学数据、最新完整库三重复与两个专家包保留。清理审计见maintenance/cleanup_20261016/。\n',
 'fullkb_top15_20261016/README.txt':'打开index.html或selection_review.html。每池每轮固定Top15，全部50另有无名额推荐；R1为主名单，R2/R3为稳定性重复。selections/有CSV/JSON/SDF。旧允许不足15的评审文件已清理；已有历史比较汇总仅作执行背景，不是另一份当前结果。输入、原始评审、读取日志及证据映射仍保留。\n',
 }
 for rel,s in notes.items():(OUT/rel).write_text(s,encoding='utf-8');modified.append('outputs/'+rel)
 p=OUT/'project_summary_20261016/report.md';s=p.read_text(encoding='utf-8')
 s=s.replace('旧版所有文件保持原样。','旧版结果目录已按用户要求清理；当前科研结果和专家包保持原样。')
 s=s.replace('历史生成、初筛、最终名单及两组三重复文件均不修改；不再次生成分子。','当前九路线生成、初筛、规则最终名单及完整库三重复文件均保留；被替代版本已清理，不重新生成或重选。')
 s=s.replace('旧允许弃选名单仅作历史稳定性材料','旧允许弃选结果仅保留在版本比较的汇总说明中')
 s += '\n\n## 旧版本清理\n\n按用户要求删除被覆盖的七路线、八路线、旧允许弃选三重复、旧专家表单、备份与草稿。保留当前九路线整合、完整库三重复、两份当前专家包与科研来源记录。完整清单见[清理报告](maintenance/cleanup_20261016/report.md)。历史输入哈希与访问日志保持执行时原文，已删除的旧路径不再作为当前入口。\n'
 p.write_text(s,encoding='utf-8');modified.append(p.relative_to(ROOT).as_posix())
 p=OUT/'design_F0_20261016/evaluation/report.md';s=p.read_text(encoding='utf-8')
 s=re.sub(r'\*\*查看文件\*\*.*?(?=\n|$)','**查看文件**：metrics.html为九路线指标；strategy_and_space/chemical_space.html为化学空间；../integrated/library_review.html为初筛和统一规则最终分子。当前专家包在../../project_summary_20261016/。',s)
 s=re.sub(r'\[独立复筛报告\]\([^)]*independent_selection_20261016[^)]*\)','[完整库固定15三重复报告](../../fullkb_top15_20261016/index.html)',s)
 s += '\n\n旧盲评表单及旧F0/F子包已清理，使用[当前重点包](../../project_summary_20261016/expert_focus_public.zip)或[当前完整包](../../project_summary_20261016/expert_full_public.zip)。\n'
 p.write_text(s,encoding='utf-8');modified.append(p.relative_to(ROOT).as_posix())
 # Explain the read-only historical source paths without rewriting provenance hashes.
 text='''# 当前数据与执行时来源路径

旧版本结果已按用户要求删除。source_hashes、访问日志、旧脚本快照中的旧路径是执行时的来源记录，不是当前导航，也不表示文件仍存在；这些记录保持原样以保留研究来源。

当前入口：project_summary_20261016/index.html。完整九路线数据：design_F0_20261016/integrated/。完整库三重复：fullkb_top15_20261016/。专家材料：project_summary_20261016/expert_focus_public.zip和expert_full_public.zip。

旧生成/制表脚本及reproducibility快照作为方法证据保留。部分历史脚本依赖已删除的旧版输入，不能承诺原路径独立重跑；读取和分析当前数据不依赖这些目录。最新分子、测量、评审、图及专家映射的完整性另经清理后的校验确认。
'''
 (AUDIT/'provenance_note.md').write_text(text,encoding='utf-8')
 write(AUDIT/'navigation_changes.json',modified)

def finish():
 plan=read(AUDIT/'deletion_plan.json');assert all(not Path(t['path']).exists() for t in plan['targets'])
 protected=read(AUDIT/'protected_source_hashes.json');errors=[]
 for p,h in protected.items():
  q=ROOT/p
  if not q.exists() or sha(q)!=h:errors.append(p)
 assert not errors,errors
 core=validate_core()
 report=['# 旧版本清理报告','','已按用户要求删除被替代的旧结果；没有重新生成、筛选或修改专家样本。没有另存被删除旧结果的备份包。','',
  f'删除 {len(plan["targets"])} 个明确文件/目录目标，共 {plan["file_count"]:,} 个文件，释放约 {plan["bytes"]/1048576:.2f} MiB。',
  f'保留并逐文件核验 {len(protected):,} 个科研及专家关键文件，SHA-256与清理前一致。','',
  '## 已删除','', '| 路径（相对outputs） | 原因 | 文件数 |','|---|---|---|']
 report += [f'| {t["relative_path"].removeprefix("outputs/")} | {t["reason"]} | {t["files"]} |' for t in plan['targets']]
 report += ['', '## 当前保留','',
  '- 两靶点原始正式抽取库、设计用精品库与五起点。',
  '- 九路线整合：17,220条保存归属；两个分支共1,800条初筛50归属、540条统一规则Top15归属。',
  '- 最新完整库三重复：1,200条逐分子评审、R1/R2/R3固定Top15及无名额推荐、原始读取日志与来源映射。',
  '- 当前重点包176结构、完整包843结构，三选一评分和备注，匿名ID、样本与现有回收文件未修改。',
  '- 九路线总体指标、化学空间图及坐标、最新骨架审计、稳定性图、正式银标准和相关证据。',
  '- 当前技能源文件、执行脚本、来源哈希；删除清单只有路径/大小/哈希，没有复制旧分子结果。','',
  '九路线整合内的规则Top15仍保留：它是全部路线共同筛选及完整专家包的来源；不能用只覆盖F/F0的最新三重复替换全部九路线。最新报告中已有历史比较汇总可继续作为背景，但旧评审明细不再作为当前结果。','',
  '历史脚本与访问日志保留执行时路径；部分历史重跑入口可能依赖被删除的旧输入，详情见[来源说明](provenance_note.md)。当前数据、图和专家包访问已另行验证。', '',
  '[返回总入口](../../index.html) · [全部文件导航](../../file_guide.html)']
 (AUDIT/'report.md').write_text('\n'.join(report)+'\n',encoding='utf-8')
 write(AUDIT/'validation.json',{'status':'passed','removed_targets_absent':len(plan['targets']),'deleted_files':plan['file_count'],'freed_bytes':plan['bytes'],
  'protected_file_count':len(protected),'protected_hash_mismatches':errors,'core_counts':core})
 print(json.dumps({'removed_files':plan['file_count'],'freed_MiB':round(plan['bytes']/1048576,2),'protected_files_verified':len(protected)},ensure_ascii=False))

def refresh_current_docs():
 # Replace the early F0 landing page, which still described unexecuted reviews.
 links=[('evaluation/metrics.html','九路线总体指标'),('evaluation/strategy_and_space/chemical_space.html','九路线化学空间与筛选阶段'),
  ('integrated/library_review.html','全部初筛50与统一规则Top15'),('../fullkb_top15_20261016/selection_review.html','最新完整库三重复Top15及理由'),
  ('../scaffold_audit_20261016/index.html','新版骨架与筛选审计'),('../project_summary_20261016/expert_focus_public.zip','当前专家重点包：176结构'),
  ('../project_summary_20261016/expert_full_public.zip','当前专家完整包：843结构'),('../project_summary_20261016/file_guide.html','全部文件导航')]
 title='九路线分子设计：当前完整结果'
 page='<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>'+title+'</title><style>body{font:17px/1.8 system-ui;max-width:1150px;margin:35px auto;padding:0 24px;background:#f3f7f5;color:#213e38}.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(280px,1fr));gap:14px}.grid a{padding:20px;background:white;border:1px solid #c6dbd2;border-radius:8px;color:#176f60;text-decoration:none}.note{padding:12px;background:#fff0d3}</style><h1>'+title+'</h1><p class="note">组织者材料，含路线与模型判断；专家只接收当前公开ZIP。旧版本已清理，保留科研数据和来源记录。</p><p>两靶点：NLRP3、GSPT1；九路线：A、B1、B2、B3、C、D、E、F、F0。共17,220条生成归属、15,725条共同合格归属；36个初筛分支各50，36个统一规则最终分支各15。</p><p>F0与F每靶点各保存960个。生成方式、设计族和计算预算有历史差异；该比较仍是探索性研究，不能因果证明知识库提升活性。</p><p>完整精品库下的F/F0三次独立评审已经完成：8个冻结50池，每池每轮固定15个，全部50另标注无名额推荐，共1,200条判断。R1为主名单，R2/R3用于稳定性；它们是选择重复，不是重新生成。</p><p>当前专家重点包为176个去重结构，完整包为843个；三选一可行／无感／拒绝及可选备注。两包共用匿名ID，重叠分子不重复计数。未据此声称已有真人验证或新分子实验活性。</p><div class="grid">'+''.join(f'<a href="{href}">{label}</a>' for href,label in links)+'</div></html>'
 (OUT/'design_F0_20261016/index.html').write_text(page,encoding='utf-8')
 p=OUT/'design_F0_20261016/evaluation/report.md';s=p.read_text(encoding='utf-8')
 s=s.replace('新版盲评重新固定抽样与匿名编号，历史盲评原文件保留；不同版本的编号和评分不能直接混用。','当前专家包位于project_summary_20261016；旧盲评文件已清理，当前匿名编号与样本保持不变。')
 s=re.sub(r'全路线新版盲评：[^\n]+','当前专家完整包：843个结构、930条来源归属；重点包：176个结构、180条来源归属。完整包保留九路线随机与统一规则最终层，并增加F/F0最新完整库R1两个最终分支；重点包只含F/F0随机层与最新R1层。重叠结构共用ID，不重复计数。',s)
 s=re.sub(r'\*\*三次选择的建议\*\*：[^\n]+','**三次选择已完成**：最新完整知识库评审使用独立R1/R2/R3上下文，每个冻结50池固定15个，并逐个给出无名额推荐。详见[完整库三重复结果](../../fullkb_top15_20261016/index.html)。它衡量选择稳定性，不是三次生成；早期有限证据允许弃选版文件已清理。',s)
 s=s.replace('初筛与全知识复筛沿用 Agent 制定的确定性证据规则；不是三次独立 LLM 逐分子评审。','此处九路线初筛与统一规则最终名单沿用Agent制定的确定性证据规则；F/F0另有已完成的完整库独立三重复，不应混同。')
 s += '\n旧等量骨架是Murcko多样性计数，不是新核心数量；最新补充见[骨架与筛选审计](../../scaffold_audit_20261016/index.html)。\n'
 p.write_text(s,encoding='utf-8')
 p=OUT/'fullkb_top15_20261016/report.md';s=p.read_text(encoding='utf-8').replace('旧版允许弃选结果原样保留。','旧版允许弃选明细已按用户要求清理；本文已有版本比较只作为背景。')
 p.write_text(s,encoding='utf-8')
 for rel in ['design_F0_20261016/evaluation/metrics.html','design_F0_20261016/integrated/library_review.html','fullkb_top15_20261016/index.html','fullkb_top15_20261016/selection_review.html','project_summary_20261016/index.html']:
  p=OUT/rel;s=p.read_text(encoding='utf-8')
  s=s.replace('新增：三次独立 Agent 复筛已完成。。本页保留此前规则筛选结果。','完整库三重复已完成；本页展示九路线统一规则筛选及评价。')
  s=s.replace('新版盲评重新固定抽样与匿名编号，历史盲评原文件保留；不同版本的编号和评分不能直接混用。','当前专家包位于project_summary_20261016；旧评分表单已清理，当前匿名编号与样本保持不变。')
  s=s.replace('初筛 / 全知识复筛','初筛 / 统一规则复筛').replace('全部初筛 / 全知识复筛结构与理由','全部初筛 / 统一规则复筛结构与理由')
  s=s.replace('旧版评分单独保留','旧版评分表单已清理')
  s=re.sub(r'旧允许弃选版保留：[^<]+(?=</p>)','旧允许弃选明细已清理。当前完整库三重复全部保留；报告中已有的旧版比较仅为方法背景。',s)
  p.write_text(s,encoding='utf-8')
 # Make the cleanup report reachable from the current main landing page.
 p=OUT/'project_summary_20261016/index.html';s=p.read_text(encoding='utf-8')
 if 'href="maintenance/cleanup_20261016/report.md"' not in s:s=s.replace('</nav>','<a href="maintenance/cleanup_20261016/report.md">旧版清理与完整性核验</a></nav>',1)
 p.write_text(s,encoding='utf-8')

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('phase',choices=['prepare','navigation','finish','docs']);a=ap.parse_args()
 {'prepare':prepare,'navigation':relabel_navigation,'finish':finish,'docs':refresh_current_docs}[a.phase]()
