"""Publish the new study without overwriting previous selections or expert IDs."""
import json,hashlib,zipfile,shutil,os
from pathlib import Path
from html.parser import HTMLParser
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'outputs/independent_selection_20261016';PREV=ROOT/'outputs/design_F0_20261016'
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def write(p,x):p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    validation=read(OUT/'validation.json');assert validation['passed']
    assert read(OUT/'html_validation.json')['passed']>=10 and read(OUT/'expert_package/html_validation.json')['passed']==18
    for name in ['source_hashes.json','packet_hashes.json','review_output_hashes.json']:
        assert all(sha(Path(p))==h for p,h in read(OUT/name).items())
    audit=OUT/'evidence_spotcheck.md'
    assert audit.exists()
    page=OUT/'index.html';s=page.read_text(encoding='utf-8')
    if 'evidence_spotcheck.md' not in s:
        s=s.replace('</html>','<p><a href="evidence_spotcheck.md">证据与结构抽查记录</a>：部分类比仍需专家核验，不将引用存在性视为活性验证。</p></html>');page.write_text(s,encoding='utf-8')
    report=OUT/'report.md';s=report.read_text(encoding='utf-8')
    s=s.replace('显示顺序随机；','候选池及池内评审清单顺序随机，公共检索目录相同；')
    stats=read(OUT/'stability_summary.json')
    totals={m:[sum(r[k] for r in stats if r['method']==m) for k in ['R1','R2','R3']] for m in ['F0','F']}
    insight=f"在本轮冻结候选池和共同证据下，F 三轮分别入选 {totals['F']} 条归属，F0 为 {totals['F0']}。这表明本轮评审更常保留 F 候选，可作为知识一致性与测试优先级的探索性证据。GSPT1/F0 活性分支三轮均选同样3个，Jaccard=1；高一致性并不意味着候选数量或整体质量更高。两分支可能共享结构，上述数值不能当作独立分子总数或统计重复。"
    if '本轮结果解读' not in s:
        s+='\n\n## 本轮结果解读\n\n'+insight+'\n'
    if 'evidence_spotcheck.md' not in s:
        s+='\n证据抽查见 [记录](evidence_spotcheck.md)。部分取代耐受性类比尚需专家核验，保留原始判断。后续专家比较须同时报告入选数量、实际评审覆盖率和认可率；空名单不能算高质量或完美稳定。知识一致性评审可能偏向熟悉的系列，不能单独证明知识库带来真实活性提升。\n'
    report.write_text(s,encoding='utf-8')
    s=page.read_text(encoding='utf-8')
    if 'id="result-interpretation"' not in s:
        s=s.replace('</html>','<p id="result-interpretation">'+insight+'</p></html>');page.write_text(s,encoding='utf-8')
    # Package privacy and navigation assertions.
    with zipfile.ZipFile(OUT/'expert_package/expert_review_public.zip') as z:
        assert set(z.namelist())=={'README.txt','review.html','review_form.csv'}
        text=z.read('review.html').decode('utf-8');data=json.loads(text.split('const DATA=',1)[1].split(",TOKEN='",1)[0]);assert all(set(r)=={'blind_id','target','smiles','properties','svg'} for r in data['molecules'])
    class Links(HTMLParser):
        def handle_starttag(self,t,a):
            for k,v in a:
                if (t,k) in [('a','href'),('img','src')] and not any(x in v for x in [':','${','#']):self.links.append(v)
    navigation=[]
    for name in ['index.html','selection_review.html']:
        p=OUT/name;h=Links();h.links=[];h.feed(p.read_text(encoding='utf-8'));assert all((p.parent/x).exists() for x in h.links);navigation.append({'file':name,'links':len(h.links),'valid':True})
    write(OUT/'navigation_validation.json',navigation)
    # Version links only in organizer documents, never in old public blind files.
    updated=[]
    for p in [PREV/'index.html',PREV/'evaluation/metrics.html',PREV/'integrated/library_review.html']:
        backup=OUT/'previous_documents'/p.relative_to(PREV);backup.parent.mkdir(parents=True,exist_ok=True)
        if not backup.exists():shutil.copy2(p,backup)
        s=p.read_text(encoding='utf-8');url=os.path.relpath(OUT/'index.html',p.parent).replace('\\','/')
        if 'id="independent-review-version"' not in s:
            banner=f'<div id="independent-review-version" style="padding:15px;background:#fff1cf;font:16px system-ui">新增：三次独立 Agent 复筛已完成。<a href="{url}">查看三轮名单、稳定性及新版专家盲评</a>。本页保留此前规则筛选结果。</div>'
            n=s.find('</style>');assert n>=0;s=s[:n+8]+banner+s[n+8:];p.write_text(s,encoding='utf-8')
        updated.append(str(p))
    for p in [PREV/'selection_repeat_design.md',PREV/'evaluation/report.md']:
        backup=OUT/'previous_documents'/p.relative_to(PREV);backup.parent.mkdir(parents=True,exist_ok=True)
        if not backup.exists():shutil.copy2(p,backup)
        s=p.read_text(encoding='utf-8')
        if '独立复筛后续执行记录' not in s:
            s+='\n\n## 独立复筛后续执行记录\n\n上述内容是此前版本记录。用户后续已授权并完成三个独立上下文的逐分子复筛，历史规则名单保留。新结果、局限和专家盲评见 [独立复筛报告]('+str(OUT/'index.html').replace('\\','/')+')。真人专家评分仍待回收。\n';p.write_text(s,encoding='utf-8')
        updated.append(str(p))
    write(OUT/'updated_previous_documents.json',updated)
    rep=OUT/'reproducibility';rep.mkdir(exist_ok=True)
    for name in ['prepare_independent_reviews.py','analyze_independent_reviews.py','plot_selection_stability.py','finalize_independent_reviews.py','independent_review_template.html','qa_independent_selection.cjs','qa_evaluation.cjs','blind_review_template.html','evaluate_current.py','finish_f0_evaluation.py']:
        shutil.copy2(ROOT/'scripts/design_benchmark'/name,rep/name)
    shutil.copy2(ROOT/'skill_packages/medchem-evaluate-designs/scripts/evaluate.py',rep/'portable_evaluate.py')
    (rep/'README.txt').write_text('原始独立评审已冻结在 reviewers/R1-R3/reviews.json。程序只核验/统计，不复现或替代自然语言判断。分析脚本按原项目路径运行；创建新的输出版本再重算，切勿覆盖已经发出的盲评编号。顺序：analyze_independent_reviews.py → plot_selection_stability.py（chem_viz环境）→ qa_independent_selection.cjs → finalize_independent_reviews.py。重新调用Agent会产生新的评审，不能视为旧结果的确定性回放。\n',encoding='utf-8')
    (OUT/'README.txt').write_text('从 index.html 查看结果。selection_review.html 为组织者非盲评结构页。只有 expert_package/expert_review_public.zip 可直接发给专家；路线映射和Agent理由不得随盲评包发出。此轮三重复是选择重复，不是生成重复；R1事先指定为主要名单，R2/R3仅用于稳定性，共识探索性。真人评分仍为空。\n',encoding='utf-8')
    validation.update(html_checks=read(OUT/'html_validation.json')['passed'],expert_html_checks=18,expert_public_zip_whitelisted=True,historical_source_files_unchanged=True,reviewer_outputs_frozen=True,navigation_valid=True)
    write(OUT/'final_validation.json',validation)
    write(OUT/'status.json',{'independent_reviews':'completed_3','analysis':'completed','expert_materials':'ready','human_expert_scores':'pending','new_generation':0,'external_llm_api_calls':0})
    with zipfile.ZipFile(OUT.parent/'independent_selection_20261016_organizer.zip','w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p in sorted(OUT.rglob('*')):
            if not p.is_file() or 'previous_documents' in p.parts:continue
            if 'reviewers' in p.parts and p.name not in ['pools.json','reviews.json','access_log.json']:continue
            z.write(p,p.relative_to(OUT))
    print(json.dumps({'status':'completed','expert':read(OUT/'expert_package/summary.json'),'checks':validation},ensure_ascii=False))
if __name__=='__main__':main()
