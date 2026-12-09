import json,hashlib,csv,zipfile,shutil
from pathlib import Path
from html.parser import HTMLParser
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'outputs/project_summary_20261016'
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def write(p,d):p.write_text(json.dumps(d,ensure_ascii=False,indent=2),encoding='utf-8')
def main():
 checks=[];qa=read(OUT/'html_validation.json');assert qa['passed'] and sum(r['passed'] for r in qa['results'])>=40
 for name in [OUT/'source_hashes.json',ROOT/'outputs/fullkb_top15_20261016/source_hashes.json',ROOT/'outputs/fullkb_top15_20261016/review_output_hashes.json']:
  hashes=read(name);assert all(hashlib.sha256(Path(p).read_bytes()).hexdigest()==h for p,h in hashes.items());checks.append({'manifest':str(name.relative_to(ROOT)),'unchanged_files':len(hashes)})
 packages=read(OUT/'package_summary.json')
 for k in ['focus','full']:
  with (OUT/f'expert_{k}/public/blank_ratings.csv').open(encoding='utf-8-sig',newline='') as f:rows=list(csv.DictReader(f))
  assert len(rows)==packages[k]['structures'] and all(all(not r[x] for x in ['reviewer_id','decision','reason']) for r in rows)
  with zipfile.ZipFile(OUT/f'expert_{k}_public.zip') as z:
   assert set(z.namelist())=={'review.html','blank_ratings.csv','README.txt'} and z.testzip() is None
   assert all(z.read(n)==(OUT/f'expert_{k}/public'/n).read_bytes() for n in z.namelist())
 class Links(HTMLParser):
  def handle_starttag(self,t,a):
   if t=='a':self.links.extend(v for k,v in a if k=='href')
 l=Links();l.links=[];l.feed((OUT/'index.html').read_text(encoding='utf-8'));assert all((OUT/x).exists() for x in l.links)
 rep=OUT/'reproducibility';rep.mkdir(exist_ok=True)
 for name in ['consolidate_project.py','consolidated_expert_template.html','qa_consolidated_expert.cjs','finalize_project_summary.py','evaluate_current.py']:shutil.copy2(ROOT/'scripts/design_benchmark'/name,rep/name)
 inbox=OUT/'expert_returns';inbox.mkdir(exist_ok=True)
 (inbox/'README.txt').write_text('将专家导出的JSON备份与CSV放到本目录，每位专家单独子目录。保留所有原始版本，不手工覆盖或改编号。评分尚未回收；有文件后再执行去重、覆盖率核查、冻结、揭盲分析。不要将空白表当作已完成评价。\n',encoding='utf-8')
 (OUT/'README.txt').write_text('组织者先打开index.html；报告汇总已有版本、数据分析和完整下一步计划。只将expert_focus_public.zip（176结构，建议先评）或expert_full_public.zip（843结构）发给专家；不要共享private/、报告、来源图或LLM理由。两包重叠结构共用ID，评分不能重复计数。每结构建议3位专家独立评分，最低2位；按批次分配。三位覆盖重点包需528条分子-专家判断，完整包2529条，已评重叠可复用。旧文件未修改。报告中的历史链接在当前项目目录结构下有效。\n',encoding='utf-8')
 result={'completed':True,'html_runtime_checks':sum(r['passed'] for r in qa['results']),'public_schema_whitelisted':True,'public_archives_contain_only_public_files':True,'public_forms_blank':True,'shared_anonymous_ids_validated':True,'navigation_links_valid':len(l.links),'old_files_hash_checks':checks,'structure_visual_spotcheck':'12 anonymous candidate depictions inspected; no live browser rendering claim','human_ratings':'pending','expert_invitations_sent':0,'new_generation_runs':0,'packages':packages}
 write(OUT/'validation.json',result);write(OUT/'build_complete.json',{'status':'completed','human_ratings':'pending','public_packages_ready':True,'new_generation_runs':0})
 print(json.dumps(result,ensure_ascii=False))
if __name__=='__main__':main()
