"""Simplify the questionnaire while preserving anonymous structures and old forms."""
import json,re,csv,zipfile,shutil,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'outputs/project_summary_20261016'
OLD='medchem_consolidated_20261016_v1';NEW='medchem_consolidated_20261016_v2_simple'
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def write(p,d):p.write_text(json.dumps(d,ensure_ascii=False,indent=2),encoding='utf-8')
def main():
 archive=OUT/'private/previous_expert_form_v1';archive.mkdir(exist_ok=True)
 for rel in ['expert_focus/public/review.html','expert_full/public/review.html','expert_focus_public.zip','expert_full_public.zip','expert_protocol.json','report.md','index.html','html_validation.json','validation.json']:
  p=OUT/rel;q=archive/rel
  if not q.exists():q.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,q)
 template=ROOT/'scripts/design_benchmark/consolidated_expert_template.html';s=template.read_text(encoding='utf-8')
 s=re.sub(r'<details class="guide">.*?</details>', '''<details class="guide"><summary>评价说明与操作方法</summary><p><b>NLRP3：</b>评价值得进一步验证的抑制剂设计。<b>GSPT1：</b>评价值得进一步验证的降解剂设计。请结合结构与个人药物化学经验，每个分子只选择一项：</p><p><b>可行：</b>认为值得进一步考虑或测试。<b>无感：</b>暂未看到明显吸引力，也无明确否定意见。<b>拒绝：</b>不建议进一步推进。这里“可行”不是已经证明活性或合成成功；“无感”不是未评价。</p><p>备注可选，可简要写明理由或顾虑。不需要其他评分。先填写评审者编号，再按指定靶点和批次评阅；同一靶点重复结构只显示一次。请独立判断，不查看组织者结果、项目知识库或他人意见。每次结束备份JSON并导出CSV。</p></details>''',s,flags=re.S)
 s=s.replace("const fields=['novelty','plausibility','synthesis','priority','decision','confidence','recognition','reason'];","const fields=['decision','reason'];")
 start=s.index('function valid(');end=s.index('\nfunction loadReviewer',start)
 s=s[:start]+"function valid(k,v){if(typeof v!=='string')return false;if(k==='decision')return ['', 'feasible','neutral','reject'].includes(v);return k==='reason'&&v.length<=20000}"+s[end:]
 start=s.index('<div class="scores">',s.index('function render'));end=s.index('</div><textarea',start)
 s=s[:start]+'''<div class="scores">${select(r,'decision','您的判断',[['feasible','可行'],['neutral','无感'],['reject','拒绝']])}'''+s[end:]
 s=s.replace("[['','无法判断／未评'],...opts]","[['','请选择（未评价）'],...opts]")
 s=s.replace('placeholder="主要理由、顾虑或所需验证；不要猜来源"','placeholder="备注（可选）：理由或顾虑"')
 s=s.replace('主要决定未填写','未评价').replace('主要决定已填写','已评价').replace('主要决定已填写 ${n} 个','已评价 ${n} 个')
 s=s.replace('.scores{display:grid;grid-template-columns:1fr 1fr;gap:9px}', '.scores{display:grid;grid-template-columns:1fr;gap:9px}')
 s=s.replace('当前候选没有新获得的实测活性；评分不是效力预测。无需猜测来源。','每个分子选择“可行／无感／拒绝”，可补充备注。无需猜测来源。')
 template.write_text(s,encoding='utf-8')
 identity={}
 for kind in ['focus','full']:
  pub=OUT/f'expert_{kind}/public';p=pub/'review.html';old=p.read_text(encoding='utf-8');data=json.loads(re.search(r'const DATA=(.*?),TOKEN=',old,re.S).group(1))
  identity[kind]=hashlib.sha256(json.dumps(data,sort_keys=True,ensure_ascii=False).encode()).hexdigest()
  p.write_text(s.replace('__DATA__',json.dumps(data,ensure_ascii=False,separators=(',',':')).replace('</','<\\/')).replace('__TOKEN__',NEW),encoding='utf-8')
  cols=['study_token','phase','blind_id','target','batch','reviewer_id','decision','reason']
  with (pub/'blank_ratings.csv').open('w',encoding='utf-8-sig',newline='') as f:
   w=csv.DictWriter(f,fieldnames=cols);w.writeheader()
   for r in data['molecules']:w.writerow({'study_token':NEW,'phase':'structure_first',**{k:r[k] for k in ['blind_id','target','batch']},'reviewer_id':'','decision':'','reason':''})
  (pub/'README.txt').write_text(f'分子独立评审：共{len(data["molecules"])}个匿名结构。打开review.html并填写评审者编号。每个分子只选择可行、无感或拒绝，支持可选备注。可行=值得进一步考虑/测试；无感=暂未看到明显吸引力，也无明确否定意见；拒绝=不建议推进。未评价与无感分开。完成后备份JSON并导出CSV，由组织者收回；页面不联网。请使用本版评分，旧多维评分备份不自动转为新三分类，以免改变原意。\n',encoding='utf-8')
  with zipfile.ZipFile(OUT/f'expert_{kind}_public.zip','w',zipfile.ZIP_DEFLATED) as z:
   for p in sorted(pub.iterdir()):z.write(p,p.name)
 protocol=read(OUT/'expert_protocol.json');protocol.update(study_token=NEW,previous_form_token=OLD,form_fields=['decision','reason'],decision_labels={'feasible':'可行','neutral':'无感','reject':'拒绝'},primary_endpoint='feasible fraction among rated decisions; neutral/reject and missing separately reported',aggregation='per molecule feasible fraction across nonmissing reviewers, then mean by sampled pool; shared structures remain correlated',agreement='unweighted categorical kappa and raw agreement for feasible/neutral/reject; undefined cases reported',missing_policy='unrated excluded from three-class denominator; coverage separately reported; neutral is a substantive rating, not missing or uncertainty',blinding='anonymous structures/common descriptors only; no separate recognition rating; chemistry can reveal families',secondary_novelty_endpoint='No expert novelty score collected. Optional descriptive cross-tab of feasible decision with frozen computed scaffold novelty; not expert-rated meaningful novelty.',second_pass='optional after first-pass freeze; same three choices and optional note with common evidence; separate phase/version')
 write(OUT/'expert_protocol.json',protocol)
 key=read(OUT/'private/blind_key.json');key['study_token']=NEW;key['previous_form_token']=OLD;write(OUT/'private/blind_key.json',key)
 for name in ['report.md','index.html']:
  p=OUT/name;t=p.read_text(encoding='utf-8')
  t=t.replace('主要评价是否愿意投入合成/测试','主要评价可行／无感／拒绝')
  t=t.replace('主问题是否愿意投入合成/测试；同时评新颖性、化学合理性、合成可行性、优先级、信心、熟悉度。','每个分子仅选择可行／无感／拒绝，可填写备注；不再收集多维打分、信心或熟悉度。')
  t=t.replace('未评分与“不确定”分开保留。','未评价与“无感”分开保留。')
  t=t.replace('按靶点分别报告专家推荐率差','按靶点分别报告专家“可行”比例差')
  t=t.replace('是否/不确定均进入已评决定分母，缺失另报覆盖。给出1–5分分布、理由主题、认可且新颖性≥4的比例和评审一致性。','可行、无感、拒绝均进入已评价分母，缺失另报覆盖。报告三分类比例、备注主题和分类一致性；不再报告1–5分或专家新颖性分数。')
  t=t.replace('认识结构/系列的情况单独记录，不能承诺化学信息完全不可识别。','不单列结构熟悉度评分；仍不能承诺化学信息完全不可识别。')
  t=t.replace('使用新的轮次文件重新评测试优先级和SAR相容性。','使用新的轮次文件再次选择可行／无感／拒绝，并可在备注中说明证据影响。')
  notice='专家表单已按用户要求简化：仅“可行／无感／拒绝”三选一及可选备注。样本、匿名编号与分组不变；新旧表单版本分开保存，不自动转换旧评分。'
  if notice not in t:t=(t.replace('</html>','<p>'+notice+'</p></html>') if name.endswith('html') else t+'\n\n'+notice+'\n')
  p.write_text(t,encoding='utf-8')
 write(OUT/'questionnaire_revision.json',{'study_token':NEW,'previous_token':OLD,'choices':['可行','无感','拒绝'],'optional_note':True,'candidate_data_hashes':identity,'old_forms_archived':'private/previous_expert_form_v1','old_ratings_conversion':'none; old browser storage untouched','status':'updated_qa_pending'})
 for n in ['simplify_expert_form.py','consolidated_expert_template.html']:shutil.copy2(ROOT/'scripts/design_benchmark'/n,OUT/'reproducibility'/n)
 print('Both forms, blank CSVs, public ZIPs, protocol and report updated; anonymous candidate data preserved.')
if __name__=='__main__':main()
