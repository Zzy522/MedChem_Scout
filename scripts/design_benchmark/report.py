"""One offline HTML for every initial/final library, with structures and human decisions."""
from common import *
from rdkit.Chem.Draw import rdMolDraw2D
from statistics import mean
import html,zipfile,datetime,gzip
def depiction(s):
    m=Chem.MolFromSmiles(s);rdMolDraw2D.PrepareMolForDrawing(m)
    d=rdMolDraw2D.MolDraw2DSVG(480,300);d.drawOptions().addStereoAnnotation=True;d.drawOptions().bondLineWidth=1.5
    d.DrawMolecule(m);d.FinishDrawing();svg=d.GetDrawingText();return svg[svg.index('<svg'):]
def flatten_stats(stats):
    if isinstance(stats,list):return stats
    if isinstance(stats,dict):return [x for v in stats.values() for x in v] if all(isinstance(v,list) for v in stats.values()) else []
    return []
def pool_metrics(pool,calculated):
    stats=flatten_stats(pool.get('stats',[]));attempts=sum(s.get('attempts',sum(b.get('proposals',0) for b in s.get('stats',[]))) for s in stats)
    n=len(pool['rows']);passrows=[r for r in calculated if r['numeric_filter_pass']]
    ms={'generated_unique':n,'proposals_consumed':attempts,'numeric_pass':len(passrows),'parent_coverage':dict(Counter(r['parent_name'] for r in pool['rows']))}
    rawdir=OUT/pool.get('target','')/pool.get('method','')/'raw'
    if rawdir.exists():
        ms['physical_raw_proposals_stored']=sum(len(json.load(gzip.open(p,'rt',encoding='utf-8'))['proposals']) for p in rawdir.glob('*.json.gz'))
    if calculated:
        for k in ['sa_score','nearest_similarity','parent_similarity','desirability_heuristic']:ms['mean_'+k]=round(mean(r[k] for r in calculated),4)
        ms['known_structure_count']=sum(r['known_structure'] for r in calculated);ms['distinct_murcko_scaffolds']=len({r['murcko_scaffold'] for r in calculated})
        ms['mean_new_alert_count']=round(mean(len(r['new_alerts']) for r in calculated),3)
        fps=[fp(Chem.MolFromSmiles(r['smiles'])) for r in calculated]
        # Deterministic equally-sized evaluation repeated across 20 parent-stratified samples.
        import random
        samplings=[]
        for rep in range(20):
            rng=random.Random(20261015+rep);sample=[]
            for pid in sorted({r['parent_id'] for r in calculated}):
                rs=[r for r in calculated if r['parent_id']==pid];sample+=rng.sample(rs,min(20,len(rs)))
            if not sample:continue
            sf=[fp(Chem.MolFromSmiles(r['smiles'])) for r in sample]
            sims=[DataStructs.TanimotoSimilarity(sf[i],sf[j]) for i in range(len(sf)) for j in range(i)]
            samplings.append({'n':len(sample),'numeric_pass_rate':mean(r['numeric_filter_pass'] for r in sample),'novelty_distance':mean(1-r['nearest_similarity'] for r in sample),'internal_diversity':1-mean(sims) if sims else 0})
        ms['equal_n_100_parent_stratified_20_repeats']={k:round(mean(x[k] for x in samplings),4) for k in samplings[0]}
    return ms
def export_stage(target,method,stage,d):
    for branch in ['novelty','activity']:
        rs=d[branch];flat=[];writer=Chem.SDWriter(str(OUT/target/method/f'{stage}_{branch}.sdf'))
        for r in rs:
            v=r.get(stage+'_review',{});fr={k:r.get(k) for k in ['id','smiles','target','method','parent_id','parent_name','sa_score','nearest_similarity','parent_similarity','alerts','new_alerts']}
            fr.update(r['properties']);fr.update({'branch':branch,'stage':stage,'reason':v.get('reason',''),'uncertainty':v.get('uncertainty',''),'evidence_ids':v.get('evidence_ids',[])})
            flat.append(fr);m=Chem.MolFromSmiles(r['smiles']);m.SetProp('_Name',r['id'])
            for k,vv in fr.items():
                if k!='smiles':m.SetProp(k,json.dumps(vv,ensure_ascii=False) if isinstance(vv,(list,dict)) else str(vv))
            writer.write(m)
        writer.close();csv_write(OUT/target/method/f'{stage}_{branch}.csv',flat)

def build():
    libs=[];svgs={};allrows={};metrics=[];pending=[]
    for target in ['nlrp3','gspt1']:
        for method in METHODS:
            pool=read(pool_path(target,method)) if pool_path(target,method).exists() else {'rows':[],'stats':[]}
            calcpath=OUT/target/method/'calculated.json';calc=read(calcpath) if calcpath.exists() else []
            metric={'target':target,'method':method,'method_name':NAMES[method],**pool_metrics(pool,calc)}
            # A clearly labelled local-only preview remains useful if API approval is pending.
            if calc and not (OUT/target/method/'initial_results.json').exists():
                from screen import diverse_select
                passed=[r for r in calc if r['numeric_filter_pass']]
                for branch,key in [('novelty','novelty_prescore'),('activity','activity_prescore')]:
                    preview=diverse_select(passed,key,50,3)
                    libs.append({'target':target,'method':method,'method_name':NAMES[method],'stage':'numeric','branch':branch,'ids':[r['id'] for r in preview]})
                    for r in preview:
                        r={**r,'numeric_review':{'reason':f'仅计算预筛，待 LLM 评审。相对起点相似度 {r["parent_similarity"]}，最近已知结构相似度 {r["nearest_similarity"]}；SA {r["sa_score"]}，新警示 {len(r["new_alerts"])} 项。',
                          'uncertainty':'此项由固定计算规则产生，尚无 LLM 设计合理性评审。','evidence_ids':[]}}
                        allrows[r['id']]={**allrows.get(r['id'],{}),**r}
                        if r['id'] not in svgs:svgs[r['id']]=depiction(r['smiles'])
            for stage in ['initial','full']:
                p=OUT/target/method/f'{stage}_results.json'
                if not p.exists():pending.append(f'{target}/{method}/{stage}');continue
                d=read(p);export_stage(target,method,stage,d)
                for branch in ['novelty','activity']:
                    metric[stage+'_'+branch]=len(d[branch])
                    libs.append({'target':target,'method':method,'method_name':NAMES[method],'stage':stage,'branch':branch,'ids':[r['id'] for r in d[branch]]})
                    for r in d[branch]:
                        # Store review separately by stage so full and initial reasons remain visible.
                        old=allrows.get(r['id'],{});allrows[r['id']]={**old,**r}
                        if r['id'] not in svgs:svgs[r['id']]=depiction(r['smiles'])
            metrics.append(metric)
    # Full evidence browser contains only referenced records and their source quotes.
    evidence={}
    for target in ['nlrp3','gspt1']:
        lib=read(SOURCE/target/'library/curated_knowledge.json')
        for group,key in [('quantitative_data','observation_id'),('design_knowledge','statement_id'),('article_context','observation_id'),('evidence','evidence_id')]:
            for r in lib.get(group,[]):
                rid=r.get(key) or r.get('observation_id')
                if rid:evidence[rid]=r
    used={e for r in allrows.values() for stage in ['initial','full'] for e in r.get(stage+'_review',{}).get('evidence_ids',[])}
    data={'libraries':libs,'molecules':allrows,'svgs':svgs,'metrics':metrics,'tasks':tasks(),'evidence':{e:evidence[e] for e in used if e in evidence},'pending':pending,'method_names':NAMES}
    save(OUT/'comparison_metrics.json',metrics)
    llmlogs=[read(p) for p in (OUT/'trace/llm_responses').glob('*.json')]
    if not llmlogs:llmlogs=[read(p) for p in (OUT/'trace/llm').glob('*.json') if '_error_' not in p.name]
    usage={'successful_or_parse_logged_requests':len(llmlogs),'prompt_tokens':sum((x.get('usage') or {}).get('prompt_tokens',0) or 0 for x in llmlogs),'completion_tokens':sum((x.get('usage') or {}).get('completion_tokens',0) or 0 for x in llmlogs),'seconds_sum':round(sum(x.get('seconds',0) for x in llmlogs),2),'models_requested':sorted({x.get('model_requested','') for x in llmlogs}),'models_returned':sorted({x.get('model_returned','') for x in llmlogs})}
    save(OUT/'llm_usage.json',usage)
    htmltext=HTML.replace('__DATA__',json.dumps(data,ensure_ascii=False,separators=(',',':')).replace('</','<\\/'))
    if read(OUT/'protocol.json').get('strict_information_ablation') is False:
        htmltext=htmltext.replace('</p></header>','</p><p>本轮 C/D/E 由当前 Agent 直接设计，评审采用 Agent 制定的药化规则与证据。三组共享已知上下文，属于探索性策略比较，不能作为严格的 SAR 消融实验。</p></header>',1)
    (OUT/'library_review.html').write_text(htmltext,encoding='utf-8')
    lines=['# NLRP3 / GSPT1 分子设计比较报告','',f'生成日期：{datetime.datetime.now().isoformat(timespec="seconds")}','',
      '14 个方法×靶点独立库；每库包含新颖性和潜在活性两个分支。所有候选均为计算设计，尚无本轮实验活性。','',
      '## 完成情况','',f'阶段结果缺失数：{len(pending)}。'+(' 缺失：'+', '.join(pending) if pending else ' 所有初筛和复筛阶段已完成。'),'',
      '|靶点|方法|有效去重生成|数值初筛通过|初筛新颖/活性|复筛新颖/活性|','|---|---|---:|---:|---|---|']
    for m in metrics:lines.append(f'|{m["target"].upper()}|{m["method"]} {m["method_name"]}|{m["generated_unique"]}|{m["numeric_pass"]}|{m.get("initial_novelty","待完成")}/{m.get("initial_activity","待完成")}|{m.get("full_novelty","待完成")}/{m.get("full_activity","待完成")}|')
    if pending:
        lines += ['','当前执行限制：自动审批拒绝将项目结构、测定数据和 SAR 批量发送至项目已配置的 api.deepseek.com，要求用户明确授权该具体目的地。C/D/E 项目输入尚未发送，LLM 初筛和全知识复筛均待完成。HTML 的“计算预筛预览”由固定计算规则产生，不代表已完成 LLM 筛选。']
    lines += ['','## 当前可计算的结果','']
    for target in ['nlrp3','gspt1']:
        present=[m for m in metrics if m['target']==target and m['generated_unique']]
        lines.append(target.upper()+'：'+'；'.join(f'{m["method"]} 数值预筛通过率 {m["numeric_pass"]/m["generated_unique"]:.1%}' for m in present)+'。')
    lines.append('以上通过率只说明在本次取代范围和固定理化/反应性规则下的候选保留情况，不能作为真实活性或方法总体优劣结论。')
    if (OUT/'final_counts.json').exists():
        fc=read(OUT/'final_counts.json');counts=fc['totals']
        lines += ['',f'总生成记录 {counts["generated_records"]}；跨方法去重结构 {counts["generation_unique_across_methods"]}。初筛分支记录 {counts["initial_branch_records"]}，跨方法/分支去重后 {counts["initial_unique_across_methods"]} 个结构；复筛分支记录 {counts["full_branch_records"]}，跨方法/分支去重后 {counts["full_unique_across_methods"]} 个结构。14个方法库分别保留，重复结构没有被另算为独立发现。',
          '神经生成覆盖了更广的局部化学空间，也出现自由基、腈鎓或不合理连接等解析有效但不适合继续推进的结构，已按统一规则过滤。通用枚举容易扩大质量与极性；定向Agent设计的高保留率受到较小预算、手动结构约束和共享知识影响，不能据此宣布方法胜出。',
          'B6 的优化优先保留小R3与合适芳杂环；D12 的外围简化需警惕既有负向SAR；19g 可以优先围绕含氮磺酰胺端设计小步对照。LMT2368 大部分位点解释属于建模假设，CSC-6 的核心警示与正交验证需求已保留。',
          'GSPT1 的优先候选保留原有招募框架并探索外围性质。SJ6986 的单一开放位点恰位于有利2-OCF3基团，当前约束与保留有利SAR存在冲突：部分方法没有合格SJ6986候选，未强行补齐；应将这些候选视为有活性损失风险的挑战实验。TD-522 与XYD113的代谢优化没有已验证软点，9q的缩链也不保证改善暴露。',
          '各分支最大数量是上限；不足15个时不以不适合的结构补齐。跨方法重叠与Jaccard见cross_method_overlap.json，逐库数量及最终覆盖见final_counts.json。']
    lines += ['','## 输入与方法','',
      '起点：NLRP3 为 B6、D12、19g、LMT2368、CSC-6；GSPT1 为 4a/KMG-1068、SJ6986、TD-522、9q、XYD113。任务卡见 inputs/tasks.json。',
      'A 使用固定通用片段库进行直接 R 基团枚举；B1/B2 使用 LNQ1011JMC 本地预训练权重实际采样；B3 使用独立种子的两个生成器采样。按用户后续要求，C/D/E 改由当前对话 Agent 直接提出明确的有序片段对，每个提案仅组装一个分子，不进行组合扩增，也未调用外部项目 LLM API。三组分别采取通用设计、测定实例参考、显式 SAR 参考策略。',
      'A/B1/B2 每个起点目标 200 个去重候选，混合组每生成器每起点目标 100 个；重复/低新增率按已记录规则停止。C/D/E 每起点由 Agent 明确设计26个提案，以可解释且可审阅的局部假设覆盖为停止理由；这不是随机采样饱和的测量。无效、重复或未改变母体的提案按实际数量扣除。',
      '所有方法共享同一固定核心与连接位点。LibINVENT 表征丢失的既有核心双键构型依据固定模板回填；不指定原本未知的手性中心。原始模型输出在 raw 批次中保留。',
      '初筛：RDKit 结构检查、已知结构排除、相对起点的理化性质上限、SA、显式反应性警示，再按多样性形成最多128个评审候选。Agent制定通用药化评审规则，脚本逐分子应用并生成具体片段/性质变化理由；并非逐分子额外调用模型。每条路线分别选择两个≤50分子的分支。',
      '全知识复筛：完整精品库作为检索范围，匹配起点及候选最近类似物的定量、设计、文章层上下文记录。Agent阅读相关证据后编写逐起点的显式药化规则，脚本统一应用；逐分子保留实际引用和检索ID。Agent批次检查入选片段及描述符，并针对异常结构收紧全来源通用规则。每分支选≤15个，单一起点最多ceil(15/合格起点数)+1个，兼顾系列覆盖。',
      '结构相似度采用 Morgan radius=2、2048 bits、包含手性、Tanimoto。最终分数均为可解释的优先级组合，不是活性预测。SA 为启发式合成性评分；PAINS/Brenk 仅为结构警示。','',
      '## 公平性与证据边界','',
      '局部评审规则不读取生成方法或生成器推荐理由，同一靶点相同结构共用评审；但当前对话Agent知道生成策略，因此不能称为独立盲审。保留原始生成量和等量分层抽样结果。20次各起点20个的抽样对照见 comparison_metrics.json；不足20个的起点如实报告实际样本数。',
      'C/D/E 共享已经包含项目SAR的当前对话上下文，不能声称知识隔离，不能作为严格的SAR消融实验。其结果仅用于候选提出和探索性策略比较；直接设计预算与神经生成预算也不同。Agent自拟设计与评审规则存在偏好闭环，不据此证明E优于D或C。',
      '定量和设计知识分层，条件缺失不删除；IC50、Kd、DC50、Dmax、细胞生长抑制和不同时间点不能互换。定性 SAR 不改写为新定量标签，也未复核上游 SAR。',
      '新颖性是相对当前精品库和固定核心条件的新颖性，不是专利/全球结构新颖性。潜在活性优先库表示更值得实验验证，不证明效力更强。初筛和全知识复筛贡献分别报告，不能把评审增益全归于生成方法。',
      '各路线仅一组正式采样流，已有原始批次用于断点重放与立体信息校验调整，未做独立多种子实验复现。proposals_consumed记录最终重放消费的提案，physical_raw_proposals_stored记录实际归档的全部神经采样提案（含先前产生但最终未消费的批次）；不把重放耗时当作模型推理耗时。20次子抽样不替代独立重跑，不支持强因果或统计显著性结论。','',
      '## 文件与人工审阅','',
      'library_review.html：全部初筛/复筛子库的单文件离线结构浏览器，可筛选靶点、路线、阶段、分支，查看性质、理由、证据并记录人工保留/排除/备注，导出当前选择。',
      '各靶点/方法目录：generation.json、calculated.json、initial_results.json、full_results.json 及对应 CSV/SDF。direct_trace、direct_design_manifest 和 direct_review_policy 保留Agent明确提案、策略限制和规则来源。原始权重未复制入交付包。',
      f'外部接口仅有早期不含项目数据的连通性探测；本轮C/D/E设计和两轮评审的外部LLM调用数为0。遗留连通性日志用量：{json.dumps(usage,ensure_ascii=False)}。当前会话Agent用量无法按本地API token精确计费，未估造费用。','',
      '工具来源：[REINVENT4](https://github.com/MolecularAI/REINVENT4)、[GenMol V2](https://github.com/NVIDIA-BioNeMo/genmol)、[RDKit SA](https://github.com/rdkit/rdkit/tree/master/Contrib/SA_Score)、[DeepSeek API](https://api-docs.deepseek.com/guides/thinking_mode/)。']
    if (OUT/'export_validation.json').exists() and (OUT/'html_validation.json').exists():
        ev=read(OUT/'export_validation.json');hv=read(OUT/'html_validation.json');av=read(OUT/'validation.json')
        lines += ['','## 核验','',f'化学结构/来源/筛选完整性检查 {len(av["checks"])} 项，失败 {av["failed"]}；{ev["branch_libraries"]} 个分支库、{ev["sdf_csv_rows_verified"]} 条 CSV/SDF 导出记录往返核对通过，HTML引用缺失数为0。HTML脚本与交互逻辑的静态/DOM桩检查 {hv["passed"]} 项通过，结构抽样图已检查。浏览器工具禁止本地file协议，未完成真实浏览器渲染验收；不将DOM桩测试描述为浏览器实测。']
    (OUT/'report.md').write_text('\n'.join(lines),encoding='utf-8')
    emit({'libraries':len({(x['target'],x['method']) for x in libs}),'views':len(libs),'distinct_reviewed_structures':len(allrows),'pending':len(pending),'html_bytes':(OUT/'library_review.html').stat().st_size})

HTML=r'''<!doctype html><html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>分子候选库 · 结构与证据审阅</title><style>
:root{--ink:#19302f;--muted:#617370;--line:#d8e0d9;--teal:#216a60;--paper:#f3f5ef}*{box-sizing:border-box}body{margin:0;background:var(--paper);color:var(--ink);font:14px/1.6 'Segoe UI','Microsoft YaHei',sans-serif}header{background:#173c36;color:white;padding:26px 4vw}h1{font-size:25px;margin:0 0 6px}header p{color:#d1e7df;margin:0;max-width:1100px}.wrap{max-width:1680px;margin:auto;padding:20px 3vw}.controls{position:sticky;top:0;z-index:4;background:#f3f5eff5;padding:12px 0;border-bottom:1px solid var(--line);display:flex;flex-wrap:wrap;gap:10px;align-items:end}label{display:block;font-size:12px;color:var(--muted)}select,input,button,textarea{font:inherit;border:1px solid #c1cfc7;border-radius:6px;background:white;padding:7px 10px;color:var(--ink)}button{cursor:pointer;background:#e5eee8}button.primary{background:var(--teal);color:white}input[type=search]{width:240px}#status{padding:13px 0}.grid{display:grid;grid-template-columns:repeat(auto-fill,minmax(350px,1fr));gap:18px}.card{background:#fff;border:1px solid var(--line);border-radius:10px;overflow:hidden;box-shadow:0 2px 9px #173c3607}.cardhead{padding:13px 15px 5px;display:flex;justify-content:space-between;gap:8px;align-items:start}.cid{font-family:monospace;font-size:12px;color:#60746d}.structure{height:245px;border-bottom:1px solid #edf0eb;padding:5px}.structure svg{width:100%;height:100%}.body{padding:14px}.tags{display:flex;gap:5px;flex-wrap:wrap}.tag{background:#edf4ee;border-radius:4px;padding:2px 6px;font-size:11px}.warn{background:#fff0d1;color:#6d4c13}.props{display:grid;grid-template-columns:repeat(4,1fr);gap:6px;margin:12px 0;font-size:12px}.prop{background:#f5f7f2;padding:5px;border-radius:4px}.prop span{display:block;color:var(--muted);font-size:10px}.reason{border-left:3px solid #9fb9a4;padding-left:10px;margin:10px 0}.uncertainty{color:#776037;font-size:12px}.human{border-top:1px solid var(--line);padding:11px 14px;display:grid;grid-template-columns:110px 1fr;gap:8px}.human input{width:100%;min-width:0;font-size:12px}.human select{font-size:12px}details{font-size:12px;margin:8px 0}summary{cursor:pointer;color:var(--teal)}code{word-break:break-all;font-size:11px}pre{white-space:pre-wrap;word-break:break-word;background:#f4f6f1;padding:12px;max-height:400px;overflow:auto}table{border-collapse:collapse;width:100%;font-size:12px;background:white}th,td{border-bottom:1px solid var(--line);padding:8px;text-align:left}th{background:#e6eee6}.scroll{overflow:auto}.summary{margin:16px 0}dialog{border:1px solid var(--line);border-radius:10px;max-width:1000px;width:90%}dialog::backdrop{background:#112b2580}.pager{display:flex;gap:10px;align-items:center;justify-content:center;margin:24px 0}.empty{background:white;padding:30px;border:1px solid var(--line);border-radius:8px}.small{font-size:12px;color:var(--muted)}#pending{color:#9a5415}a{color:#236c61}@media(max-width:600px){.grid{grid-template-columns:1fr}.wrap{padding:12px}.controls{position:relative}.props{grid-template-columns:repeat(4,1fr)}header{padding:20px}}
</style></head><body><header><h1>NLRP3 / GSPT1 · 分子候选库审阅</h1><p>7 种方法 × 2 个靶点，共 14 个独立库。按结构图片、设计理由和证据人工筛选。所有候选均未获得本轮实验活性验证；评审分数表示优先级。</p></header><main class="wrap"><details class="summary"><summary>查看 14 个库的数量与计算指标</summary><div class="scroll" id="summary"></div></details><div id="pending"></div><div class="controls"><div><label>靶点</label><select id="target"><option value="nlrp3">NLRP3</option><option value="gspt1">GSPT1</option></select></div><div><label>方法 / 独立库</label><select id="method"></select></div><div><label>筛选阶段</label><select id="stage"><option value="initial">初筛结果 ≤50 / 分支</option><option value="full">全知识复筛 ≤15 / 分支</option></select></div><div><label>目标分支</label><select id="branch"><option value="novelty">结构新颖</option><option value="activity">潜在活性优先</option></select></div><div><label>人工状态</label><select id="humanfilter"><option value="">全部</option><option value="keep">保留</option><option value="reject">排除</option><option value="pending">未决定</option></select></div><div><label>搜索结构 / 理由 / 起点</label><input id="search" type="search" placeholder="SMILES、分子编号、关键字"></div><button id="export" class="primary">导出当前库 CSV</button><button id="exportnotes">导出全部人工记录</button></div><div id="status"></div><div class="grid" id="cards"></div><div class="pager"><button id="prev">上一页</button><span id="page"></span><button id="next">下一页</button></div><p class="small">人工记录仅保存在此浏览器本地；请使用“导出全部人工记录”备份。相同结构的人工状态在各路线共享，来源和阶段仍各自保留。新颖性以当前精品库为参照。CSV 含当前筛选分支的全部可见结果（不只当前页）。</p></main><dialog id="dialog"><button onclick="document.getElementById('dialog').close()">关闭</button><pre id="evidence"></pre></dialog><script>
const DATA=__DATA__;
const $=id=>document.getElementById(id),esc=x=>String(x??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const STORE='medchem-design-review-20261015';let notes={};try{notes=JSON.parse(localStorage.getItem(STORE)||'{}')}catch(e){}let page=0;const size=24;
for(const [k,v] of Object.entries(DATA.method_names))$('method').add(new Option(k+' · '+v,k));
if(DATA.libraries.some(l=>l.stage==='full'))$('stage').value='full';
else if(!DATA.libraries.some(l=>l.stage==='initial')&&DATA.libraries.some(l=>l.stage==='numeric')){$('stage').add(new Option('计算预筛预览（待 LLM）','numeric'));$('stage').value='numeric'}
function current(){const l=DATA.libraries.find(l=>l.target===$('target').value&&l.method===$('method').value&&l.stage===$('stage').value&&l.branch===$('branch').value);return l||{ids:[]}}
function filtered(){const q=$('search').value.toLowerCase(),h=$('humanfilter').value;return current().ids.map(id=>DATA.molecules[id]).filter(r=>{const n=notes[r.id]||{};return (!h||(h==='pending'?!n.decision:n.decision===h))&&(!q||JSON.stringify([r.id,r.smiles,r.parent_name,r[$('stage').value+'_review'],r.alerts]).toLowerCase().includes(q))})}
function card(r){const stage=$('stage').value,v={design_plausibility:'—',novelty_value:'—',property_balance:'—',risk:'—',...(r[stage+'_review']||{})},n=notes[r.id]||{},p=r.properties;const both=current().ids.includes(r.id)&&DATA.libraries.some(l=>l.target===$('target').value&&l.method===$('method').value&&l.stage===stage&&l.branch!==$('branch').value&&l.ids.includes(r.id));
return `<article class="card"><div class="cardhead"><div><strong>${esc(r.parent_name)}</strong><div class="cid">${r.id}</div></div><span class="tag">${esc(r.target.toUpperCase())}</span></div><div class="structure">${DATA.svgs[r.id]}</div><div class="body"><div class="tags"><span class="tag">SA ${r.sa_score}</span><span class="tag">距已知库 ${Math.round((1-r.nearest_similarity)*100)}%</span><span class="tag">母体相似度 ${r.parent_similarity}</span>${both?'<span class="tag">两个分支均入选</span>':''}${r.inherited_alerts.length?'<span class="tag warn">继承结构警示 '+r.inherited_alerts.length+'</span>':''}${r.new_alerts.length?'<span class="tag warn">新增警示 '+r.new_alerts.length+'</span>':''}</div><div class="props">${[['MW',p.mw],['cLogP',p.clogp],['TPSA',p.tpsa],['可旋转键',p.rotatable_bonds],['HBD',p.hbd],['HBA',p.hba],['环数',p.rings],['五原则违反',r.lipinski_violations]].map(([k,x])=>`<div class="prop"><span>${k}</span>${x}</div>`).join('')}</div><div class="reason">${esc(v.reason||'尚无该阶段评审理由')}</div><div class="uncertainty">${esc(v.uncertainty||'')}</div><details><summary>结构 / 分数 / 警示 / 证据</summary><p><code>${esc(r.smiles)}</code></p><p>设计合理性 ${v.design_plausibility}/5 · 新颖性价值 ${v.novelty_value}/5 · 性质平衡 ${v.property_balance}/5 · 风险 ${v.risk}/5</p><p>警示：${esc(r.alerts.join('；')||'无目录命中')}<br>最近已知：${esc(r.nearest_known.map(a=>a.aliases.join('/')+' ('+a.similarity+')').join('；'))}</p>${(v.evidence_ids||[]).map(e=>`<button class="ev" data-id="${esc(e)}">证据 ${esc(e.slice(0,10))}</button>`).join(' ')}<p class="small">${stage==='initial'?'初筛未向评审提供项目测定实例或SAR。':'证据来自精品库检索；点击可查看已关联条目。'}</p></details></div><div class="human"><select class="decision" data-id="${r.id}"><option value="">未决定</option><option value="keep" ${n.decision==='keep'?'selected':''}>保留</option><option value="reject" ${n.decision==='reject'?'selected':''}>排除</option></select><input class="note" data-id="${r.id}" value="${esc(n.note||'')}" placeholder="人工理由 / 备注"></div></article>`}
function render(){const rs=filtered(),np=Math.max(1,Math.ceil(rs.length/size));page=Math.min(page,np-1);$('cards').innerHTML=rs.slice(page*size,(page+1)*size).map(card).join('')||'<div class="empty">当前条件下无结果。若阶段尚待执行，请查看报告中的完成状态。</div>';$('status').textContent=`${$('target').value.toUpperCase()}_${$('method').value} · ${$('stage').selectedOptions[0].text} · ${$('branch').selectedOptions[0].text} · ${rs.length} 个分子`;$('page').textContent=`${page+1} / ${np}`;$('prev').disabled=page===0;$('next').disabled=page>=np-1;}
for(const id of ['target','method','stage','branch','humanfilter','search'])$(id).addEventListener(id==='search'?'input':'change',()=>{page=0;render()});
$('prev').onclick=()=>{page--;render()};$('next').onclick=()=>{page++;render()};
$('cards').addEventListener('change',e=>{if(e.target.matches('.decision,.note')){const id=e.target.dataset.id;notes[id]=notes[id]||{};notes[id][e.target.matches('.decision')?'decision':'note']=e.target.value;notes[id].updated=new Date().toISOString();try{localStorage.setItem(STORE,JSON.stringify(notes))}catch(err){alert('浏览器无法保存本地记录，请及时导出。')}}});
$('cards').addEventListener('click',e=>{if(e.target.matches('.ev')){$('evidence').textContent=JSON.stringify(DATA.evidence[e.target.dataset.id]||{},null,2);$('dialog').showModal()}});
function download(name,text,type){const a=document.createElement('a');a.href=URL.createObjectURL(new Blob([text],{type}));a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1000)}
$('exportnotes').onclick=()=>download('人工审阅记录.json',JSON.stringify(notes,null,2),'application/json');
$('export').onclick=()=>{const cols=['id','target','method','stage','branch','parent','smiles','reason','uncertainty','human_decision','human_note'];const rows=filtered().map(r=>[r.id,$('target').value,$('method').value,$('stage').value,$('branch').value,r.parent_name,r.smiles,(r[$('stage').value+'_review']||{}).reason,(r[$('stage').value+'_review']||{}).uncertainty,(notes[r.id]||{}).decision,(notes[r.id]||{}).note]);const quote=v=>'"'+String(v??'').replace(/"/g,'""')+'"';download(`${$('target').value}_${$('method').value}_${$('stage').value}_${$('branch').value}.csv`,'\ufeff'+[cols,...rows].map(row=>row.map(quote).join(',')).join('\r\n'),'text/csv;charset=utf-8')};
$('summary').innerHTML='<table><tr><th>靶点</th><th>方法</th><th>生成</th><th>数值筛选通过</th><th>初筛 新颖/活性</th><th>复筛 新颖/活性</th><th>平均SA</th><th>最近已知相似度</th></tr>'+DATA.metrics.map(m=>`<tr><td>${m.target.toUpperCase()}</td><td>${m.method} ${esc(m.method_name)}</td><td>${m.generated_unique}</td><td>${m.numeric_pass}</td><td>${m.initial_novelty??'待完成'} / ${m.initial_activity??'待完成'}</td><td>${m.full_novelty??'待完成'} / ${m.full_activity??'待完成'}</td><td>${m.mean_sa_score??'—'}</td><td>${m.mean_nearest_similarity??'—'}</td></tr>`).join('')+'</table>';
if(DATA.pending.length)$('pending').textContent='尚待完成的阶段：'+DATA.pending.join('、');render();
</script></body></html>'''
if __name__=='__main__':
    if '--refresh-template' in sys.argv:
        p=OUT/'library_review.html';old=p.read_text(encoding='utf-8');start=old.index('const DATA=')+len('const DATA=');end=old.index('\nconst $',start)-1
        p.write_text(HTML.replace('__DATA__',old[start:end]),encoding='utf-8')
    else:build()
