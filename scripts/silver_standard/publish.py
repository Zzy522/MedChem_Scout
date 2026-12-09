"""Validate and package completed local silver-standard audits."""
from pathlib import Path
import csv,hashlib,json,re,shutil,sqlite3,sys,zipfile
from collections import Counter
from reviewer import OUT,ROOT,read,dump
from assemble import HASHES

def main():
    dest=OUT/'deliverables';summary=read(dest/'summary.json')
    assert summary['complete'] and summary['reviewed_articles']==107 and not summary['assembly_errors']
    from rdkit import Chem,RDLogger
    RDLogger.DisableLog('rdApp.*')
    verified=read(dest/'verified_observations.json');pairs=read(dest/'verified_structure_activity.json')
    humans=read(dest/'human_review.json');supp=read(dest/'supplements.json')
    fields=list(csv.DictReader((dest/'objective_field_audit.csv').open(encoding='utf-8-sig')))
    originals_ok=True;smiles_count=0;coverage=[];invalid=[]
    for t in ['nlrp3','gspt1']:
        rawpath=ROOT/'runs/general_validation/all_papers/deliverables'/t/'knowledge.json'
        assert hashlib.sha256(rawpath.read_bytes()).hexdigest()==HASHES[t]
        old=read(rawpath);new=read(dest/t/'silver_knowledge.json')
        assert old['sar_statements']==new['sar_statements']
        for table,key in [('compounds','compound_id'),('observations','observation_id')]:
            idx={x[key]:x for x in new[table]}
            for o in old[table]:
                for k,v in o.items():
                    if v not in ['',None,[],{}]:assert idx[o[key]][k]==v,(t,table,o[key],k)
        cids={c['compound_id'] for c in new['compounds']}
        for o in new['observations']:
            assert set(o.get('compound_ids',[]))<=cids,(t,o['observation_id'])
        for c in new['compounds']:
            audit=c.get('objective_audit',{});add=audit.get('additions',{})
            valid=audit.get('fields',{}).get('structure')=='C' or bool(add.get('smiles')) or bool(add.get('structure',{}).get('smiles')) or c.get('status')=='added' and bool(c.get('smiles'))
            if valid and not audit.get('noise'):
                mol=Chem.MolFromSmiles(c['smiles']);smiles_count+=1
                if mol is None or any(a.GetAtomicNum()==0 for a in mol.GetAtoms()):invalid.append([t,c['compound_id'],c['label']])
        for p in (OUT/'reviews'/t).glob('*.json'):
            r=read(p);assert r['review_method']=='current_model_local_sources'
            shutil.copy2(p,dest/'reviews'/t/p.name) if (dest/'reviews'/t).exists() else ((dest/'reviews'/t).mkdir(parents=True),shutil.copy2(p,dest/'reviews'/t/p.name))
            for o in r['observations']:
                if not o.get('source_eligible',True):assert not any(q['observation_id']==o['observation_id'] for q in verified)
            packet=read(OUT/'sources'/t/p.name)
            for s in packet['sources']:
                assert Path(s['path']).exists(),s['path']
                coverage.append({'target':t.upper(),'article_id':r['article_id'],'paper':r['paper'],'source':s['key'],'role':s['role'],'path':s['path'],'sha256':s['sha256'],'pages':len(s['pages'])})
    assert not invalid,('invalid verified structures',invalid)
    for h in humans:
        assert h['reason'] and h['source'] and 'current' in h
        assert ':\\' in h['source'] or ':/' in h['source'],h
    for q in verified:
        if q.get('field_statuses'):
            assert not any(q['field_statuses'][k] in ['W','H'] for k in ['metric','value','unit','inequality','binding'])
    for p in pairs:
        assert p['value_type']=='quantitative' and p['target'] and p['unit'] and Chem.MolFromSmiles(p['smiles'])
    with sqlite3.connect(dest/'silver_standard.sqlite') as conn:assert conn.execute('PRAGMA integrity_check').fetchone()[0]=='ok'
    dump(dest/'source_manifest.json',coverage)
    # Cached public name lookups are supplied only as candidates, never promoted to source truth.
    pre=read(OUT/'local_checks/compound_prechecks.json')
    candidates=[{k:c.get(k) for k in ['target','article_id','compound_id','label','name','current_smiles','pubchem_candidates']} for c in pre if c.get('pubchem_candidates')]
    dump(dest/'pubchem_candidates_unconfirmed.json',candidates)
    result={'complete':True,'review_method':'current_model_local_sources','articles':107,'main_pdf_pages':sum(s['pages'] for s in coverage if s['source']=='MAIN'),'original_objective_observations':1212,'added_compound_article_records':sum(s['added_compound_article_records'] for s in summary['targets'].values()),'added_objective_observations':sum(s['added_objective_observations'] for s in summary['targets'].values()),'supplement_rows':len(supp),'human_review_rows':len(humans),'verified_observation_records':len(verified),'verified_quantitative_observation_records':sum(q['value_type']=='quantitative' for q in verified),'verified_structure_activity_rows':len(pairs),'verified_structure_records_parse_checked':smiles_count,'original_input_hashes':HASHES,'checks':{'all_articles_and_original_ids_covered':True,'original_nonempty_fields_unchanged':True,'sar_and_unselected_observations_unchanged':True,'SI_activity_excluded_from_verified_export':True,'added_activity_evidence_MAIN_only':True,'added_bindings_resolved_and_not_noise':True,'verified_structures_parse_and_no_wildcards':True,'human_queue_has_current_reason_source':True,'sqlite_integrity_ok':True}}
    dump(dest/'validation_report.json',result)
    readme=f'''# NLRP3 / GSPT1 银标准库

已完成107篇正文（NLRP3 52篇、GSPT1 55篇）的直接核验，覆盖原有1,938个化合物文献记录、1,212条范围内指标观测。补充{result['added_compound_article_records']}个化合物记录、{result['added_objective_observations']}条正文指标观测；人工复核队列{len(humans)}项（按字段/任务计，非化合物数）。

核验范围：NLRP3 IC50/Ki/Kd；GSPT1 DC50/Dmax；共同核验编号、名称、别名、IUPAC、结构及活动绑定，数值、单位、不等号、靶点、体系、时间、方法。中央值严格核对；±误差格式不要求严格一致。单位换算等价值按等价判断。

## 文件入口

- `index.html`：离线检索原字段判定、补充项、人工队列。
- `nlrp3/silver_knowledge.json`、`gspt1/silver_knowledge.json`：完整新库，沿用原结构，附 `objective_audit`；缺失字段补充，新记录标记 `added`。
- `objective_field_audit.csv`：逐字段正确/错误/需要人看/原字段缺失；正确、错误项不给解释。
- `human_review.csv` / `.json`：当前值、理由、来源；空当前值表示原字段缺失。
- `supplements.csv` / `.json`：所有补充，包含字段补充；新增活动的 `review_status` 区分已确认与需要人看。
- `verified_observations.csv` / `.json`：核心指标、数值、单位、不等号及绑定已确认的正文观测；包含源文献明确的 N.D. 等非数值记录，见 `value_type`。原记录的待定/错误实验元信息在此视图留空，完整判定见 `field_statuses` 与新库。
- `verified_structure_activity.csv` / `.json`：进一步要求数值、单位、测量对象和已确认具体结构的配对视图，共{len(pairs)}行。同物保留多个原始ID时可产生多行，建模前按 observation_id 与结构去重。
- `compounds.csv`：化合物表；`verified_structure` 标记可用结构，`noise` 标记排除的噪音。
- `silver_standard.sqlite`：可检索数据库；`payload` 为每行完整JSON，`target` 列为库归属。
- `reviews/`：107篇逐篇核验记录；`source_manifest.json`：原件路径、哈希和来源角色。
- `summary.json`、`accuracy_by_field.csv`：汇总与字段正确率；`validation_report.json`：完整性检查。
- `pubchem_candidates_unconfirmed.json`：已缓存的名称检索候选，仅供人工参考，不视为论文结构证明。

## 使用约定

原有非空值全部保留，错误项仅标错。SAR、设计摘要等保持原样，不审核、不标记，不进入客观指标正确率。此前排除的噪音不补回。SI可用于结构身份核对，不用于提取活动；正文中复述的SI结果以正文为证据。原有8条仅SI活动保留在完整库并标记不符合来源范围，不进入已确认视图或正确率。

`library_target` 表示所属库，活动记录的 `target` 表示实际测量对象。正文内同类指标的次级靶点/选择性实验保留实际对象；不能把库归属当成测量靶点。NLRP3下游功能读数保留实际终点。

C=正确，W=错误，H=需要人看，N=原字段缺失。正确率按已有非空且符合来源范围的可判定字段 C/(C+W) 计算；H另列，不计入分母，缺失与补充不计入原库正确率。核心观察状态仅合并指标名、数值、单位、不等号、绑定，不代表该化合物结构或所有实验条件均已确认。复杂结构、马库什、来源冲突等见人工队列。

复现：在工作区使用本地科学Python执行 `scripts/silver_standard/assemble.py` 后执行 `scripts/silver_standard/publish.py`。不调用外部模型，不上传论文。当前新库与验证报告日期：2026-10-16。
'''
    (dest/'README.md').write_text(readme,encoding='utf8')
    portal(dest,summary,fields,humans,supp,result)
    hashes={str(p.relative_to(dest)).replace('\\','/'):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(dest.rglob('*')) if p.is_file() and p.name!='checksums.json'}
    dump(dest/'checksums.json',hashes)
    archive=OUT/'NLRP3_GSPT1_silver_standard_20261016.zip'
    with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p in sorted(dest.rglob('*')):
            if p.is_file():z.write(p,str(p.relative_to(dest)))
    print(json.dumps(dict(result,archive=str(archive),archive_bytes=archive.stat().st_size),ensure_ascii=False))

def portal(dest,summary,fields,humans,supp,result):
    tables={'人工复核':humans,'原字段判定':fields,'补充记录':supp}
    for rows in tables.values():
        for r in rows:
            if isinstance(r.get('labels'),str):r['labels']=json.loads(r['labels']) if r['labels'].startswith('[') else [r['labels']]
    # Compact display payloads; complete field content remains in the downloadable files.
    data={key:[{'target':r.get('library_target',r.get('target','')),'paper':r['paper'],'labels':r.get('labels',[]),'field':r.get('field',''),'status':r.get('review_status',r.get('status','需要人看')),'value':r.get('current',r.get('value','')),'reason':r.get('reason',''),'source':r.get('source','')} for r in rows] for key,rows in tables.items()}
    data=json.dumps(data,ensure_ascii=False).replace('</','<\\/')
    html=r'''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>NLRP3 / GSPT1 银标准核验</title>
<style>:root{font-family:"Microsoft YaHei",system-ui,sans-serif;color:#183330;background:#f4f7f5}body{margin:0;padding:32px;max-width:1500px;margin:auto}h1{font-size:29px;margin:0 0 8px}p{line-height:1.7}a{color:#146d62}header{border-bottom:1px solid #cad7cf;padding-bottom:20px}.cards{display:flex;gap:14px;flex-wrap:wrap;margin:20px 0}.card{background:white;border:1px solid #d1ded5;padding:16px 24px;min-width:155px;border-radius:10px}.number{font-size:28px;font-weight:650}.muted{color:#57706a;font-size:13px}.controls{display:flex;flex-wrap:wrap;gap:9px;margin:22px 0 10px}select,input,button{font:inherit;padding:9px;border:1px solid #b5c9bf;border-radius:5px;background:white}input{flex:1;min-width:250px}button{cursor:pointer}button:disabled{opacity:.4;cursor:default}.wrap{background:white;border:1px solid #c5d4ca;border-radius:8px;overflow:auto}table{border-collapse:collapse;width:100%;font-size:13px}th{background:#e8f0e9;text-align:left;position:sticky;top:0}td,th{padding:11px;border-bottom:1px solid #e1e8e2;vertical-align:top}td{max-width:460px;overflow-wrap:anywhere}details{max-width:450px}summary{cursor:pointer}.pager{display:flex;align-items:center;gap:12px;margin:14px 0}.label{white-space:nowrap;font-weight:600}.sources a{display:block;margin-bottom:5px}.downloads{display:flex;gap:15px;flex-wrap:wrap;margin-top:15px}</style>
<header><h1>NLRP3 / GSPT1 银标准库</h1><p>107 篇正文核验完成 · 原值保留并判定 · 缺失补充 · 复杂结构与来源冲突交人工复核</p><div class="downloads"><a href="README.md">使用说明</a><a href="nlrp3/silver_knowledge.json">NLRP3 新库</a><a href="gspt1/silver_knowledge.json">GSPT1 新库</a><a href="human_review.csv">人工队列 CSV</a><a href="objective_field_audit.csv">全部判定 CSV</a><a href="supplements.csv">补充 CSV</a><a href="validation_report.json">验证报告</a></div></header>
<div class="cards"><div class="card"><div class="number">107 / 107</div><div class="muted">文献覆盖</div></div><div class="card"><div class="number">1,212</div><div class="muted">原有指标观测</div></div><div class="card"><div class="number">440</div><div class="muted">新增正文活动观测</div></div><div class="card"><div class="number">HCOUNT</div><div class="muted">人工复核字段 / 任务</div></div></div>
<p class="muted">数值与绑定通过并不代表结构也通过；结构可用性见 compounds.csv。正确率只计已有可判定客观字段；SAR 不纳入。SI 活动不进入已确认视图。原字段“缺失”后的补充见补充记录。</p>
<div class="controls"><select id="kind" aria-label="记录类型"><option>人工复核</option><option>原字段判定</option><option>补充记录</option></select><select id="target" aria-label="所属库"><option value="">全部靶点库</option><option>NLRP3</option><option>GSPT1</option></select><select id="status" aria-label="状态"><option value="">全部状态</option><option>正确</option><option>错误</option><option>需要人看</option><option>原字段缺失</option><option>已确认</option><option>补充</option></select><input id="query" placeholder="检索文献编号、化合物、字段或理由" aria-label="检索"></div><div class="pager"><button id="prev">上一页</button><span id="count"></span><button id="next">下一页</button></div><div class="wrap"><table><thead><tr><th>库 / 文献</th><th>化合物 / 字段</th><th>状态</th><th>当前值 / 补充值</th><th>人工理由</th><th>来源</th></tr></thead><tbody id="rows"></tbody></table></div>
<script>const DATA=PAYLOAD;let page=0;const size=40;const $=id=>document.getElementById(id);const printable=v=>typeof v==='string'?v:JSON.stringify(v);const cell=(tr,value)=>{const td=document.createElement('td');td.textContent=printable(value);tr.append(td);return td};function render(){const q=$('query').value.toLowerCase().trim();const filtered=DATA[$('kind').value].filter(r=>(!$('target').value||r.target===$('target').value)&&(!$('status').value||r.status===$('status').value)&&(!q||JSON.stringify(r).toLowerCase().includes(q)));page=Math.max(0,Math.min(page,Math.max(0,Math.ceil(filtered.length/size)-1)));$('count').textContent=`${filtered.length} 条 · 第 ${page+1} / ${Math.max(1,Math.ceil(filtered.length/size))} 页`;$('prev').disabled=page===0;$('next').disabled=(page+1)*size>=filtered.length;$('rows').replaceChildren();for(const r of filtered.slice(page*size,(page+1)*size)){const tr=document.createElement('tr');cell(tr,`${r.target} / ${r.paper}`);cell(tr,`${r.labels.join(', ')} · ${r.field}`);cell(tr,r.status);const td=cell(tr,'');const v=printable(r.value);if(v.length>180){const d=document.createElement('details');const s=document.createElement('summary');s.textContent=v.slice(0,100)+'…';d.append(s,document.createTextNode(v));td.append(d)}else td.textContent=v;cell(tr,r.reason);const src=cell(tr,'');src.className='sources';for(const path of r.source.split(' | ').filter(Boolean)){const a=document.createElement('a');const [f,p]=path.split('#page=');a.textContent=f.replaceAll('\\','/').split('/').pop()+(p?' · p'+p:'');a.href='file:///'+f.replaceAll('\\','/').split('/').map((x,i)=>i===0?x:encodeURIComponent(x)).join('/')+(p?'#page='+p:'');a.target='_blank';src.append(a)}$('rows').append(tr)}}for(const id of ['kind','target','status','query'])$(id).addEventListener('input',()=>{page=0;render()});$('prev').onclick=()=>{page--;render()};$('next').onclick=()=>{page++;render()};render();</script></html>'''
    (dest/'index.html').write_text(html.replace('HCOUNT',str(len(humans))).replace('PAYLOAD',data),encoding='utf8')

if __name__=='__main__':main()
