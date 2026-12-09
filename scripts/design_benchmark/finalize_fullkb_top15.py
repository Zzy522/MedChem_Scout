"""Finalize new version while verifying every previous-study file is unchanged."""
import json,hashlib,zipfile,shutil
from pathlib import Path
from html.parser import HTMLParser
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'outputs/fullkb_top15_20261016'
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def write(p,d):p.write_text(json.dumps(d,ensure_ascii=False,indent=2),encoding='utf-8')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 v=read(OUT/'validation.json');assert v['passed'] and v['selected_memberships']==360
 qa=read(OUT/'html_validation.json');assert qa['passed']>=14
 for name in ['source_hashes.json','packet_hashes.json','review_output_hashes.json']:
  assert all(sha(Path(p))==h for p,h in read(OUT/name).items()),name
 for t in ['nlrp3','gspt1']:
  assert sha(OUT/f'common/{t}_complete_kb.json')==sha(ROOT/f'outputs/curated_design_20261015/{t}/library/curated_knowledge.json')
 assert (OUT/'reading_coverage_review.json').exists() and (OUT/'evidence_spotcheck.md').exists()
 p=OUT/'index.html';s=p.read_text(encoding='utf-8')
 if 'evidence_spotcheck.md' not in s:s=s.replace('</html>','<p><a href="evidence_spotcheck.md">结构与证据抽查</a> · <a href="reading_coverage_review.json">读取覆盖核查</a></p></html>');p.write_text(s,encoding='utf-8')
 p=OUT/'report.md';s=p.read_text(encoding='utf-8')
 if 'evidence_spotcheck.md' not in s:s+='\n核查记录：[结构与证据抽查](evidence_spotcheck.md)、[读取覆盖](reading_coverage_review.json)。引用ID有效不等于语义适用；抽查不构成全部化学判断认证。\n';p.write_text(s,encoding='utf-8')
 class Parser(HTMLParser):
  def handle_starttag(self,t,a):
   for k,v in a:
    if (t,k) in [('a','href'),('img','src')] and not any(x in v for x in [':','${','#']):self.links.append(v)
 checks=[]
 for n in ['index.html','selection_review.html']:
  p=OUT/n;h=Parser();h.links=[];h.feed(p.read_text(encoding='utf-8'));assert all((p.parent/l).exists() for l in h.links);checks.append({'file':n,'links':len(h.links),'valid':True})
 write(OUT/'navigation_validation.json',checks)
 rep=OUT/'reproducibility';rep.mkdir(exist_ok=True)
 for n in ['prepare_fullkb_top15.py','analyze_fullkb_top15.py','plot_fullkb_top15.py','qa_fullkb_top15.cjs','make_fullkb_audit_samples.py','audit_fullkb_delivery.py','supplement_fullkb_report.py','fullkb_top15_template.html','finalize_fullkb_top15.py','evaluate_current.py']:
  shutil.copy2(ROOT/'scripts/design_benchmark'/n,rep/n)
 shutil.copy2(ROOT/'skill_packages/medchem-evaluate-designs/scripts/evaluate.py',rep/'portable_evaluate.py')
 (rep/'README.txt').write_text('程序只核验和统计已冻结的Agent判断，不能确定性复现自然语言评审。原项目执行顺序：prepare_fullkb_top15.py → 三个全新Agent直接评审 → analyze_fullkb_top15.py → plot_fullkb_top15.py（chem_viz环境）→ qa_fullkb_top15.cjs → 人工核查输出 → finalize_fullkb_top15.py。重新运行评审须创建新版本，不覆盖旧名单。完整KB来自冻结快照；原始引文按需阅读的范围见access_log，不声称每条引文均读过。\n',encoding='utf-8')
 (OUT/'README.txt').write_text('打开index.html查看报告和图；selection_review.html查看结构与理由。每池每轮固定Top15，另外对全部50个标注无名额推荐。R1预设主名单，R2/R3稳定性；selections/有JSON/CSV/SDF。旧研究完全保留，新文件仅链接旧版。当前HTML包含来源和Agent观点，非真人盲评材料。备份包中的旧版链接需原项目相邻目录才能打开。\n',encoding='utf-8')
 v.update(html_checks=qa['passed'],old_study_all_frozen_files_unchanged=True,complete_kb_byte_identical=True,navigation_valid=True,reading_coverage_audit='reading_coverage_review.json',semantic_spotcheck='evidence_spotcheck.md')
 write(OUT/'final_validation.json',v);write(OUT/'analysis_complete.json',{'status':'completed','human_reviews':'not performed','new_generation_runs':0,'external_llm_api_calls':0})
 protocol=read(OUT/'protocol.json');protocol['status']='completed';write(OUT/'protocol.json',protocol)
 with zipfile.ZipFile(OUT.parent/'fullkb_top15_20261016_organizer.zip','w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
  for p in sorted(OUT.rglob('*')):
   if p.is_file() and '__pycache__' not in p.parts:z.write(p,p.relative_to(OUT))
 with zipfile.ZipFile(OUT.parent/'fullkb_top15_20261016_organizer.zip') as z:assert z.testzip() is None
 print(json.dumps({'completed':True,'checks':v},ensure_ascii=False))
if __name__=='__main__':main()
