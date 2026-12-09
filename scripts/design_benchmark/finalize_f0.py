"""Publish versioned local artifacts and append links to previous reports."""
import json,hashlib,csv,shutil,zipfile,html
from pathlib import Path
from collections import Counter
from rdkit import Chem
from rdkit.Chem import Draw
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'outputs/design_F0_20261016';EV=RUN/'evaluation';SRC=RUN/'integrated';OLD=ROOT/'outputs/design_evaluation_20261016'
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def write(p,d):p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(d,ensure_ascii=False,indent=2),encoding='utf-8')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    assert (EV/'strategy_and_space/html_validation.json').exists()
    space=EV/'strategy_and_space';sv=read(space/'validation.json');sv.update(figure_files=len(list((space/'figures').glob('*'))),routes=9,overlay_views=24);write(space/'validation.json',sv)
    checks=[]
    for name in ['historical_source_hashes.json','frozen_F0_generation_hashes.json','isolated_input_manifest.json']:
        manifest=read(RUN/name)
        assert all(sha(Path(p))==h for p,h in manifest.items());checks.append({'manifest':name,'files':len(manifest),'unchanged':True})
    oldblind={str(p):sha(p) for p in [OLD/'public/review.html',OLD/'public/review_form.csv',OLD/'private/blind_key.json',OLD/'expert_review_public.zip']}
    summary=[]
    for target in ['nlrp3','gspt1']:
        for method in ['A','B1','B2','B3','C','D','E','F','F0']:
            rs=read(SRC/target/method/'calculated.json');reason=Counter(x for r in rs for x in r['numeric_exclusion_reasons'])
            summary.append({'target':target,'method':method,'generated':len(rs),'numeric_pass':sum(r['numeric_filter_pass'] for r in rs),'review_candidates':sum(r['numeric_filter_pass'] for r in rs),**reason})
        p=SRC/target/'F0';rs=read(p/'generation.json')['rows']
        with (p/'generated.csv').open('w',encoding='utf-8-sig',newline='') as f:
            keys=['id','target','method','smiles','parent_id','parent_name','anonymous_parent_id','family_id','family_label','design_template'];w=csv.DictWriter(f,fieldnames=keys,extrasaction='ignore');w.writeheader();w.writerows(rs)
        writer=Chem.SDWriter(str(p/'generated.sdf'))
        for r in rs:
            m=Chem.MolFromSmiles(r['smiles']);m.SetProp('_Name',r['id'])
            for k in ['target','method','parent_id','family_id']:m.SetProp(k,r[k])
            writer.write(m)
        writer.close();back=[m for m in Chem.SDMolSupplier(str(p/'generated.sdf')) if m is not None]
        assert len(back)==960 and {Chem.MolToSmiles(m) for m in back}=={r['smiles'] for r in rs}
        fs=read(p/'full_results.json');families={}
        for r in rs:families.setdefault(r['family_id'],r)
        figs=RUN/'structure_checks';figs.mkdir(exist_ok=True)
        for name,rows in [('families',list(families.values())),('final_novelty',fs['novelty']),('final_activity',fs['activity'])]:
            Draw.MolsToGridImage([Chem.MolFromSmiles(r['smiles']) for r in rows],molsPerRow=4,subImgSize=(420,300),legends=[r['family_id']+' / '+r['id'][:8] for r in rows]).save(str(figs/f'{target}_{name}.png'))
    write(SRC/'numeric_summary.json',summary)
    p=SRC/'inputs/screening_policy.json';pol=read(p);pol.update(novelty='Distance to complete curated target library; F/F0 may change frameworks; not global novelty.',source_blinding='Agent-authored evidence-aware deterministic rules. Generator family hypotheses may enter assessment; this is not independent blinded LLM judgment.',diversity='Objective scores with Morgan-Tanimoto diversity and parent/scaffold balancing; final list stays within corresponding initial branch.');write(p,pol)
    p=SRC/'library_review.html';s=p.read_text(encoding='utf-8').replace("const STORE='expanded_20261016_","const STORE='f0_integrated_20261016_");p.write_text(s,encoding='utf-8')
    p=SRC/'report.md';s=p.read_text(encoding='utf-8').replace('# NLRP3 / GSPT1 扩展分子设计报告','# NLRP3 / GSPT1 九路线分子设计报告（补充 F0）').replace('本轮 C、D、E、F 每个靶点各 960 个有效唯一候选；A、B1、B2、B3 复用上轮生成结果，所有路线按本轮规则重新筛选。原始结果目录未覆盖。','本轮仅新增 F0，每靶点 960 个；历史 A、B1、B2、B3、C、D、E、F 的生成、性质及初筛/复筛入选名单原样复用。只对 F0 执行沿用规则的筛选。原始结果目录未覆盖。').replace('16个独立库、64个分支视图','18个独立库、72个分支视图')
    s+='\n## F0 新增与统一评价\n\nF0 每靶点由独立新上下文 Agent 设计 20 个族，各展开 3,840 个组合，冻结后保留 960 个；只提供匿名起点、靶点和通用工具。没有读取精品库或原 F 输出，没有外部 LLM API 调用。该对照仍有设计族数量、实际展开预算和已知结构排除时点差异，不作知识库因果优越性结论。筛选是证据规则辅助，非三次独立 LLM 复筛。\n\n本表沿用历史报表口径；统一完整结构、等量 500 个的九路线比较以 [新版报告](../evaluation/report.md) 和 [指标 HTML](../evaluation/metrics.html) 为准。三次选择的稳定性分析见 [分析方案](../selection_repeat_design.md)，尚未执行。\n'
    p.write_text(s,encoding='utf-8')
    interpretation='本轮结果不支持 F 在所有总体指标上优于 F0：F0 两靶点均有更高 QED、更低 SA，并且距精品库更远；F 在 GSPT1 的内部多样性较高。F 更接近已有化学空间可能体现知识引导，但这本身不是质量优势。知识库能否提高机制合理性与值得测试的比例，仍需匿名专家评审及实验验证。'
    boundary='F0 的信息隔离只适用于生成；冻结后，它和 F 一样接受精品库检索及规则复筛。随机合格样本更适合评估生成池差异，最终分支评价的是生成加筛选的组合。历史 F 没有完整锁定模型快照与提示词日志，本次不能声称严格同模型、同计算量消融。新版盲评重新固定抽样与匿名编号，历史盲评原文件保留；不同版本的编号和评分不能直接混用。'
    p=EV/'report.md';s=p.read_text(encoding='utf-8');s=s.replace('**可以得出的结论**：',interpretation+'\n\n'+boundary+'\n\n**可以得出的结论**：');p.write_text(s,encoding='utf-8')
    p=EV/'metrics.html';s=p.read_text(encoding='utf-8').replace('<h2>全部路线等量比较</h2>','<p><strong>'+interpretation+'</strong></p><p>'+boundary+'</p><h2>全部路线等量比较</h2>');p.write_text(s,encoding='utf-8')
    v=read(EV/'validation.json');brief=[f'新增 F0：NLRP3 960 个、GSPT1 960 个；通过共同计算过滤分别为 960、954 个。各靶点两个初筛分支各 50 个，两个复筛分支各 15 个。',f'合并九路线：{v["stored_records"]:,} 条生成记录、{v["common_eligible_records"]:,} 条合格记录。原 F 与历史八路线名单保留。',f'全路线盲评 {v["blind_version"]["structures"]} 个结构 / {v["blind_version"]["memberships"]} 条来源记录；F0/F 专用子集 {v["pair_blind_version"]["structures"]} 个结构。所有专家分数待填写。',interpretation,'本轮是探索性历史对照；相同输出数量不等于相同搜索预算。不能用计算新颖性或性质单独证明更高生物活性。','三次独立复筛建议用于选择稳定性；随机合格抽样固定一次。本轮完成设计分析，未执行三次独立 LLM 复筛。']
    links=[('evaluation/metrics.html','全部路线指标与 F0/F 对照'),('evaluation/strategy_and_space/chemical_space.html','九路线叠加图、单路线图及逐层筛选'),('integrated/library_review.html','全部初筛 / 全知识复筛结构与理由'),('evaluation/strategy_and_space/review_by_strategy.html','按策略来源查看专家候选'),('evaluation/report.md','简洁报告与比较限制'),('evaluation/pair_review/expert_review_public.zip','发给专家：F0/F 专用盲评包'),('evaluation/expert_review_public.zip','发给专家：全九路线盲评包'),('selection_repeat_design.md','三次独立选择：必要性与设计')]
    body='<h1>F0 补充完成 · 九路线分子设计比较</h1>'+''.join('<p>'+html.escape(x)+'</p>' for x in brief)+'<div class="grid">'+''.join(f'<a href="{url}">{label}</a>' for url,label in links)+'</div><p>专家使用两个盲评包中的一个评审安排；两包共享结构与样本，不应将评分重复计数。含路线和设计理由的页面供组织者查看。各盲评包对应的 private/route_mapping.csv 单独保存，请勿发给盲评专家。</p>'
    (RUN/'index.html').write_text('<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>F0补充报告</title><style>body{font:17px/1.7 system-ui;max-width:1150px;margin:40px auto;padding:0 20px;color:#213e38;background:#f3f7f5}h1{font-size:29px}.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(280px,1fr));gap:15px;margin:28px 0}.grid a{padding:22px;background:white;border:1px solid #c6dbd2;border-radius:9px;color:#176f60;text-decoration:none}</style>'+body+'</html>',encoding='utf-8')
    # Preserve previous versions, then place a conspicuous navigation link, not new data in old blind IDs.
    edits=[]
    for p,rel in [(OLD/'metrics.html','../design_F0_20261016/evaluation/metrics.html'),(OLD/'strategy_and_space/chemical_space.html','../../design_F0_20261016/evaluation/strategy_and_space/chemical_space.html'),(OLD/'strategy_and_space/review_by_strategy.html','../../design_F0_20261016/evaluation/strategy_and_space/review_by_strategy.html'),(ROOT/'outputs/design_expansion_20261016/library_review.html','../design_F0_20261016/integrated/library_review.html'),(ROOT/'outputs/design_benchmark_20261015/library_review.html','../design_F0_20261016/integrated/library_review.html')]:
        if not p.exists():continue
        backup=RUN/'previous_documents'/p.relative_to(ROOT/'outputs');backup.parent.mkdir(parents=True,exist_ok=True)
        if not backup.exists():shutil.copy2(p,backup)
        s=p.read_text(encoding='utf-8')
        if 'id="f0-version-link"' not in s:
            banner=f'<div id="f0-version-link" style="padding:16px;background:#fff1c9;color:#34433d;font:16px system-ui">F0 已完成。本页保留历史结果；<a href="{rel}">查看含 F0 的九路线新版本</a>。</div>'
            at=s.find('</style>');assert at>=0;s=s[:at+8]+banner+s[at+8:];p.write_text(s,encoding='utf-8')
        edits.append(str(p))
    for p in [OLD/'report.md',OLD/'strategy_and_space/interpretation.md',ROOT/'outputs/design_expansion_20261016/report.md']:
        if not p.exists():continue
        backup=RUN/'previous_documents'/p.relative_to(ROOT/'outputs');backup.parent.mkdir(parents=True,exist_ok=True)
        if not backup.exists():shutil.copy2(p,backup)
        s=p.read_text(encoding='utf-8')
        if 'F0 补充已完成（版本链接）' not in s:s+='\n\n## F0 补充已完成（版本链接）\n\n本文以上保留历史八路线结果。新增 F0 两靶点各 960 个；统一九路线指标、新版盲评和化学空间见 [F0 总入口]('+str(RUN/'index.html').replace('\\','/')+')。F0/F 为单次探索性历史对照，实际展开预算未完全匹配，不能因果断言知识库提高活性。原盲评 ID 与评分文件不覆盖。\n';p.write_text(s,encoding='utf-8')
        edits.append(str(p))
    p=OLD/'strategy_and_space/F0_comparison_plan.md';backup=RUN/'previous_documents'/p.relative_to(ROOT/'outputs');backup.parent.mkdir(parents=True,exist_ok=True)
    if not backup.exists():shutil.copy2(p,backup)
    p.write_text('# F0 补充任务：执行完成\n\n'+ '\n\n'.join(brief)+'\n\n完整入口：[F0 报告]('+str(RUN/'index.html').replace('\\','/')+')。\n',encoding='utf-8');edits.append(str(p))
    assert all(sha(Path(p))==h for p,h in oldblind.items());write(RUN/'previous_blind_preservation.json',oldblind)
    write(RUN/'updated_documents.json',edits)
    protocol=read(RUN/'protocol.json');protocol.update(status='completed',generation_actual_attempts={'nlrp3':3840,'gspt1':3840},generation_actual_output={'nlrp3':960,'gspt1':960},selection_repeats_executed=0);write(RUN/'protocol.json',protocol)
    write(RUN/'status.json',{'generation':'completed','screening':'completed','comparison':'completed','visualization':'completed','expert_review_materials':'completed_scores_pending','selection_repeat_analysis':'design_completed_not_executed','external_llm_calls':0,'F0_molecule_count':1920})
    write(RUN/'final_validation.json',{'frozen_inputs':checks,'historical_blind_unchanged':True,'historical_method_data_unchanged':read(RUN/'historical_reuse_validation.json')['unchanged'],'new_F0_SDF_roundtrip':1920,'integrated':read(SRC/'validation.json')['passed'],'html_library':read(SRC/'html_validation.json')['passed'],'html_blind':read(EV/'html_validation.json')['passed'],'html_pair_blind':read(EV/'pair_review/html_validation.json')['passed'],'html_space':read(EV/'strategy_and_space/html_validation.json')['passed'],'expert_ratings':'pending','selection_repetitions_run':0})
    rep=RUN/'reproducibility_scripts';rep.mkdir(exist_ok=True)
    for p in (ROOT/'scripts/design_benchmark').glob('*'):
        if p.suffix in ['.py','.cjs','.html']:shutil.copy2(p,rep/p.name)
    isolated_rep=rep/'f0_isolated';isolated_rep.mkdir(exist_ok=True)
    for p in (ROOT/'.runtime/f0_isolated').iterdir():
        if p.is_file() and p.suffix in ['.py','.json','.md']:shutil.copy2(p,isolated_rep/p.name)
    for t in ['nlrp3','gspt1']:
        dst=RUN/'private/frozen_generation'/t;dst.mkdir(parents=True,exist_ok=True)
        for name in ['generation.json','all_valid_before_preselection.json']:
            p=ROOT/'.runtime/f0_isolated/output'/t/name;shutil.copy2(p,dst/name)
    shutil.copy2(ROOT/'skill_packages/medchem-evaluate-designs/scripts/evaluate.py',rep/'portable_evaluate.py')
    (rep/'README.txt').write_text('复现使用冻结设计清单，不重新调用 Agent。f0_isolated/ 保持原输入、family JSON 和通用脚本文件名，在没有 output/ 的新副本目录中运行 python generate.py nlrp3 与 python generate.py gspt1。原始冻结输出保存在 ../../private/frozen_generation/（相对于 f0_isolated/）。后续 integrate_f0.py、evaluate_with_f0.py、finish_f0_evaluation.py、visualize_with_f0.py、qa_f0.cjs、finalize_f0.py 按此顺序使用，要求原项目依赖/目录结构，并将输出改为新的版本目录；不要重跑覆盖已经发出的盲评 ID。独立 Agent 的自然语言推理不保证可重现，所保存化学模板的程序展开可复核。\n',encoding='utf-8')
    (RUN/'README.txt').write_text('从 index.html 开始。组织者材料包含路线映射及项目证据，勿整体发给盲评专家。专家仅接收 evaluation/expert_review_public.zip 或 evaluation/pair_review/expert_review_public.zip。原始分子和筛选数据位于 integrated/；冻结输入与访问日志在 private/；复现脚本需在原项目目录使用。结构图与投影是计算结果，不是活性证据。\n',encoding='utf-8')
    with zipfile.ZipFile(RUN.parent/'design_F0_20261016_organizer.zip','w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p in sorted(RUN.rglob('*')):
            if p.is_file() and 'previous_documents' not in p.parts:z.write(p,p.relative_to(RUN))
    print(json.dumps(read(RUN/'final_validation.json'),ensure_ascii=False))
if __name__=='__main__':main()
