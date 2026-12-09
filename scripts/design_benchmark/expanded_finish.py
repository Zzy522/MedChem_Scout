"""Screen, review, export and verify the expanded local design experiment."""
from expanded_design import *
from rdkit.Chem import Draw
import zipfile, datetime, re

BASE_VALIDATE=validate
LIBS={t:read(SOURCE/t/'library/curated_knowledge.json') for t in TARGETS}
TS={t['id']:t for t in tasks()}

def calculate():
    flookup={r['smiles']:r for target in TARGETS for r in read(pool_path(target,'F'))['rows']}
    def validate_candidate(s,t):
        if s in flookup:
            r=flookup[s];ft={**t,'template':r['design_template'],'parent_smiles':t['parent_smiles']}
            return BASE_VALIDATE(s,ft)
        return BASE_VALIDATE(s,t)
    screen.validate=validate_candidate
    screen.POLICY.update(novelty='Distance from entire curated target library; open framework changes permitted; not patent novelty.',
        initial_shortlist_cap='all numeric-pass candidates',source_blinding='Local rules do not use method scores; informed Agent and family hypothesis review are not blinded.')
    screen.calculate_all(reuse_existing=True)
    for target in TARGETS:
        for method in METHODS:
            if not (OUT/target/method/'calculated.json').exists():continue
            rs=read(OUT/target/method/'calculated.json')
            for r in rs:
                # All routes have the same chemistry-only prescore; no parent-similarity bonus.
                r['activity_prescore']=r['desirability_heuristic']
            save(OUT/target/method/'calculated.json',rs)
            save(OUT/target/method/'initial_review_candidates.json',[r for r in rs if r['numeric_filter_pass']])
    summary=read(OUT/'numeric_summary.json')
    for s in summary:s['review_candidates']=len(read(OUT/s['target']/s['method']/'initial_review_candidates.json'))
    save(OUT/'numeric_summary.json',summary)

def knowledge_index():
    """Complete indexed input retained; each candidate lists the actual retrieved subset."""
    summaries={}
    for target,lib in LIBS.items():
        summary={'structures':len(lib['compounds']),'quantitative':len(lib['quantitative_data']),
          'design':len(lib['design_knowledge']),'source_sha256':digest(SOURCE/target/'library/curated_knowledge.json'),
          'endpoint_counts':dict(Counter(str(q.get('field')) for q in lib['quantitative_data'])),
          'interpretation':'Whole library searchable; candidate retrieval is parent plus nearest neighbours, not a claim every record was read individually by an independent LLM.'}
        summaries[target]=summary
    save(OUT/'knowledge_coverage.json',summaries)

def open_review(r,t,stage,lib):
    m=Chem.MolFromSmiles(r['smiles']);pm=Chem.MolFromSmiles(t['parent_smiles']);p=r['properties'];pp=t['parent_properties']
    problems=[k for k,q in direct_review.LQ.items() if m.HasSubstructMatch(q) and not pm.HasSubstructMatch(q)]
    risk=1.3+.4*len(r['new_alerts'])+.15*max(0,r['sa_score']-3.5)
    if problems:risk+=3
    # A novel framework is not rejected for failing the former attachment mask.
    plaus=3.0-.2*len(r['new_alerts'])
    notes=[r.get('family_label','核心/拓扑改变')+'；改变后的作用模式未验证']
    citations=[];retrieval={};uncertainty='母核和连接变化可能改变结合构象；无新实验效力，SA不等于合成成功。'
    if stage=='full':
        packet=screen.evidence_packet(r,lib,TS)
        retrieval={'nearest_known':r['nearest_known'],'quantitative_ids':[q['observation_id'] for a in packet['analogues'] for q in a['measurements']],
          'design_ids':[d.get('statement_id') or d.get('observation_id') for d in packet['design_statements']]}
        citations=list(direct_review.POLICIES[t['id']]['evidence'])
        if t['target']=='gspt1':
            glutar=Chem.MolFromSmarts('O=C1CCC(*)C(=O)N1')
            pyrim=Chem.MolFromSmiles('Cn1cnc(C)c(C)c1=O')
            if m.HasSubstructMatch(glutar):notes.append('保留戊二酰亚胺识别单元；其余变化仍可能破坏CRBN结合或GSPT1募集')
            elif m.HasSubstructMatch(pyrim):notes.append('保留二甲基嘧啶酮局部特征；更换连接环系需重新验证募集能力')
            else:plaus-=.6;notes.append('未检出原系列主要识别单元，机制外推证据更弱')
            uncertainty+=' CRBN结合不能替代三元复合物形成与GSPT1降解验证。'
            if t['ordinal']==2:
                if 'OC(F)(F)F' in r['smiles']:notes.append('保留原系列有利OCF3特征，改变其他骨架/出口；有利性不能跨骨架直接继承')
                if '单羰基' in r.get('family_label',''):plaus-=.25;risk+=.3;notes.append('招募核心羰基变化列为高不确定性探索')
        else:
            if t['ordinal']==1:notes.append('疏水区与脲/酰胺框架重构；B6系列负向SAR不能保证新骨架保留效力')
            elif t['ordinal']==2:notes.append('已有R1/R2变动偏不利；核心和连接改变比局部优化更具风险');plaus-=.2
            elif t['ordinal']==3:notes.append('19g接触特征部分来自建模；环系替换是独立实验假设')
            elif t['ordinal']==4:notes.append('借鉴二芳基脲功能及结合证据；核心替代和三维重排无实测支持')
            else:notes.append('尝试改变共轭或含硫核心；警示减少不代表靶点活性或安全性得到改善')
        if r['nearest_similarity']<.35:plaus-=.2;uncertainty+='与精品库距离较远，SAR可迁移性较低。'
        notes.append('最近已知：'+ '/'.join(r['nearest_known'][0]['aliases'][:2])+f'（Morgan相似度{r["nearest_similarity"]}），不转移其活性数值')
    notes.append(f"ΔMW {p['mw']-pp['mw']:+.1f}，ΔcLogP {p['clogp']-pp['clogp']:+.2f}，可旋转键 {pp['rotatable_bonds']}→{p['rotatable_bonds']}")
    if r['new_alerts']:notes.append('新增警示：'+'、'.join(r['new_alerts']))
    if p['unspecified_stereocenters']:uncertainty+=f" 未指定手性中心{p['unspecified_stereocenters']}个，尚未拆分立体异构体。"
    return {'id':r['id'],'design_plausibility':round(max(0,plaus),2),'novelty_value':round(min(5,5*(1-r['nearest_similarity'])+.4*not_known(r)),2),
      'property_balance':round(5*r['desirability_heuristic'],2),'risk':round(min(5,risk),2),
      'recommend':not problems and plaus>=2.5 and risk<4,'reason':'；'.join(notes)+'。','uncertainty':uncertainty,
      'evidence_ids':citations,'decorations':r.get('decorations',[]),'rule_rejections':problems,'unrecognized_citations':[],
      'assessment_mode':'Agent-authored evidence-aware rules; not independent blinded LLM judgment','retrieval':retrieval}

def not_known(r):return int(not r['scaffold_known'])

def select(rows,key,cap):
    if not rows:return []
    # Generic scaffold-aware diversity: identical policy across all sources.
    selected=[];remaining={r['id']:r for r in rows};parentcounts=Counter();scount=Counter();fps={r['id']:fp(Chem.MolFromSmiles(r['smiles'])) for r in rows};mx={r['id']:0 for r in rows}
    maxparent=math.ceil(cap/max(1,len({r['parent_id'] for r in rows})))+2
    while remaining and len(selected)<cap:
        opts=[r for r in remaining.values() if parentcounts[r['parent_id']]<maxparent]
        if not opts:break
        best=max(opts,key=lambda r:r[key]-.25*mx[r['id']]-.025*scount[r['murcko_scaffold']]-.02*parentcounts[r['parent_id']])
        selected.append(best);remaining.pop(best['id']);parentcounts[best['parent_id']]+=1;scount[best['murcko_scaffold']]+=1
        keys=list(remaining);vals=DataStructs.BulkTanimotoSimilarity(fps[best['id']],[fps[k] for k in keys])
        for k,v in zip(keys,vals):mx[k]=max(mx[k],v)
    return selected

def reviews():
    summary=read(OUT/'numeric_summary.json')
    for s in summary:s['review_candidates']=len(read(OUT/s['target']/s['method']/'initial_review_candidates.json'))
    save(OUT/'numeric_summary.json',summary)
    knowledge_index();fmap={r['smiles']:r for target in TARGETS for r in read(pool_path(target,'F'))['rows']}
    for stage in ['initial','full']:
        for target in TARGETS:
            lib=LIBS[target];cache={}
            for method in METHODS:
                data=read(OUT/target/method/('initial_review_candidates.json' if stage=='initial' else 'initial_results.json'))
                rows=data if stage=='initial' else list({r['id']:r for r in data['novelty']+data['activity']}.values())
                eligible=[]
                for r in rows:
                    t=TS[r['parent_id']];key=(r['id'],r['parent_id'])
                    if key not in cache:
                        fixed,_=BASE_VALIDATE(r['smiles'],t)
                        if fixed:cache[key]=direct_review.review(r,t,stage,lib)
                        else:cache[key]=open_review({**r,**{k:v for k,v in fmap.get(r['smiles'],{}).items() if k in ['family_label','decorations']}},t,stage,lib)
                    v=cache[key];r={**r,stage+'_review':v}
                    if not v['recommend'] or v['risk']>=4:continue
                    r[stage+'_novelty_score']=round(.35*(1-r['nearest_similarity'])+.25*v['novelty_value']/5+.2*v['design_plausibility']/5+.2*v['property_balance']/5-.15*v['risk']/5,4)
                    r[stage+'_activity_score']=round(.55*v['design_plausibility']/5+.25*v['property_balance']/5+.2*r['desirability_heuristic']-.2*v['risk']/5,4)
                    eligible.append(r)
                result={'target':target,'method':method,'stage':stage,'assessed':len(rows),'eligible':len(eligible)}
                for branch in ['novelty','activity']:
                    ids=None if stage=='initial' else {r['id'] for r in data[branch]}
                    result[branch]=select([r for r in eligible if ids is None or r['id'] in ids],stage+'_'+branch+'_score',50 if stage=='initial' else 15)
                save(OUT/target/method/f'{stage}_results.json',result)
                emit({'stage':stage,'library':target+'/'+method,'assessed':len(rows),'eligible':len(eligible),'novelty':len(result['novelty']),'activity':len(result['activity'])})
            save(OUT/'reviews'/f'{target}_{stage}.json',list(cache.values()))
    save(OUT/'review_policy.json',{'fixed_core_rules':direct_review.POLICIES,'open_core_rules_source':str(Path(__file__)),
       'all_initial_pass_candidates_reviewed':True,'assessment':'Local rule-assisted review, same structural tests for every route; Agent knows strategy, not blind.',
       'limitations':'Rules written by designing Agent; no experimental or causal superiority claim; candidate-specific reasons are rule-assisted, not independent LLM judgments.'})

def package_report():
    metrics=[];libraries=[];molecules={};svgs={};checks=[];branch_records=0;allgen=[];finalids=set();initialids=set();evidence={};all_citations=set()
    def check(name,okay):
        checks.append({'check':name,'passed':bool(okay)})
        if not okay:raise AssertionError(name)
    for target in TARGETS:
        lib=LIBS[target]
        for group,key in [('quantitative_data','observation_id'),('design_knowledge','statement_id'),('article_context','observation_id'),('evidence','evidence_id')]:
            for x in lib.get(group,[]):
                rid=x.get(key) or x.get('observation_id')
                if rid:evidence[rid]=x
        for method in METHODS:
            pool=read(pool_path(target,method));rs=read(OUT/target/method/'calculated.json');n=len(rs);allgen.extend(rs)
            check(f'{target}/{method} canonical IDs unique',len({r['id'] for r in rs})==n)
            check(f'{target}/{method} structure ID hash',all(r['id']==hashlib.sha256((target+'|'+r['smiles']).encode()).hexdigest()[:16] for r in rs))
            check(f'{target}/{method} valid molecules',all(canonical(r['smiles'])==r['smiles'] for r in rs))
            if method in 'CDEF':
                check(f'{target}/{method} 900-1000',900<=n<=1000)
                check(f'{target}/{method} not an exact curated structure',not any(r['known_structure'] for r in rs))
                check(f'{target}/{method} no radicals',not any(a.GetNumRadicalElectrons() for r in rs for a in Chem.MolFromSmiles(r['smiles']).GetAtoms()))
                if method!='F':check(f'{target}/{method} parent core/attachment retained',all(BASE_VALIDATE(r['smiles'],TS[r['parent_id']])[0] for r in rs))
                else:check(f'{target}/{method} declared new template retained',all(BASE_VALIDATE(r['smiles'],{**TS[r['parent_id']],'template':r['design_template']})[0] for r in rs))
            if method in METHODS[:4]:check(f'{target}/{method} reused generation checksum',digest(pool_path(target,method))==digest(OLD/target/method/'generation.json'))
            metric={'target':target,'method':method,'method_name':NAMES[method],'generated_unique':n,'numeric_pass':sum(r['numeric_filter_pass'] for r in rs),
              'mean_sa_score':round(mean(r['sa_score'] for r in rs),3),'mean_nearest_similarity':round(mean(r['nearest_similarity'] for r in rs),3),
              'distinct_murcko_scaffolds':len({r['murcko_scaffold'] for r in rs}),'novel_scaffold_fraction':round(mean(not r['scaffold_known'] for r in rs),4),
              'known_structure_count':sum(r['known_structure'] for r in rs),'parent_coverage':dict(Counter(r['parent_name'] for r in rs))}
            if method in 'CDEF':
                metric['rule_expansion_attempts']=sum(len(read(p)['proposals']) for p in (OUT/target/method/'design_trace').glob('*.json'))
            if method=='F':
                metric['design_families']=len({r['family_id'] for r in rs})
                metric['outside_original_mask']=sum(BASE_VALIDATE(r['smiles'],TS[r['parent_id']])[0] is None for r in rs)
                check(f'{target}/F genuine core or topology changes',metric['outside_original_mask']==n)
            eq=[]
            for rep in range(20):
                sample=random.Random(SEED+rep).sample(rs,100)
                eq.append({'numeric_pass_rate':mean(r['numeric_filter_pass'] for r in sample),'novel_scaffold_fraction':mean(not r['scaffold_known'] for r in sample),'novelty_distance':mean(1-r['nearest_similarity'] for r in sample)})
            metric['equal_n100_20_subsamples']={k:round(mean(x[k] for x in eq),4) for k in eq[0]}
            for stage in ['initial','full']:
                d=read(OUT/target/method/f'{stage}_results.json');report.export_stage(target,method,stage,d)
                for branch in ['novelty','activity']:
                    arr=d[branch];metric[stage+'_'+branch]=len(arr);branch_records+=len(arr)
                    metric[stage+'_'+branch+'_scaffolds']=len({r['murcko_scaffold'] for r in arr})
                    metric[stage+'_'+branch+'_design_families']=len({r.get('family_id',r['parent_id']) for r in arr})
                    check(f'{target}/{method}/{stage}/{branch} cap',len(arr)<=(50 if stage=='initial' else 15))
                    check(f'{target}/{method}/{stage}/{branch} numeric pass',all(r['numeric_filter_pass'] for r in arr))
                    if stage=='full':
                        init=read(OUT/target/method/'initial_results.json');check(f'{target}/{method}/{branch} nested',{r['id'] for r in arr}<={r['id'] for r in init[branch]})
                    libraries.append({'target':target,'method':method,'method_name':NAMES[method],'stage':stage,'branch':branch,'ids':[r['id'] for r in arr]})
                    sdf=list(Chem.SDMolSupplier(str(OUT/target/method/f'{stage}_{branch}.sdf'),removeHs=False))
                    check(f'{target}/{method}/{stage}/{branch} SDF roundtrip',len(sdf)==len(arr) and all(m is not None and canonical(Chem.MolToSmiles(m))==r['smiles'] for m,r in zip(sdf,arr)))
                    for r in arr:
                        all_citations.update(r[stage+'_review'].get('evidence_ids',[]))
                        (finalids if stage=='full' else initialids).add(r['id'])
                        molecules[r['id']]={**molecules.get(r['id'],{}),**r}
                        if r['id'] not in svgs:svgs[r['id']]=report.depiction(r['smiles'])
            metrics.append(metric)
    used=all_citations
    check('Every cited evidence ID exists',used<=set(evidence))
    for source in read(OLD/'protocol.json')['source_inputs']:
        check('Source input unchanged: '+source['path'],digest(source['path'])==source['sha256'])
    parent_svgs={t['id']:report.depiction(t['parent_smiles']) for t in tasks()}
    # Reviews shared by structure can differ only in reference provenance; preserve
    # complete per-view rows instead of silently overwriting cross-method metadata.
    viewrows={}
    for l in libraries:
        d=read(OUT/l['target']/l['method']/f'{l["stage"]}_results.json')
        viewrows['|'.join(l[k] for k in ['target','method','stage','branch'])]={r['id']:r for r in d[l['branch']]}
    data={'libraries':libraries,'molecules':molecules,'svgs':svgs,'metrics':metrics,'tasks':tasks(),
      'evidence':{e:evidence[e] for e in used},'pending':[],'method_names':NAMES,'parent_svgs':parent_svgs,'viewrows':viewrows}
    template=report.HTML
    template=template.replace('14 个','16 个').replace('潜在活性优先','活性假设优先').replace('潜在活性','活性假设')
    template=template.replace('<strong>${esc(r.parent_name)}</strong><div class="cid">${r.id}</div>',
       '<strong>候选 ${r.id.slice(0,10)}</strong><div class="cid">参考：${esc(r.parent_name)}</div>')
    template=template.replace('<div class="structure">${DATA.svgs[r.id]}</div>',
       '<div class="structure">${DATA.svgs[r.id]}</div><details style="padding:0 14px"><summary>参考起点结构（不是候选名称）</summary><div class="structure">${DATA.parent_svgs[r.parent_id]}</div></details>')
    template=template.replace("const stage=$('stage').value", "const stage=$('stage').value")
    # Read exact row of the current route/stage, preserving its provenance.
    template=template.replace('DATA.molecules[id]',"(DATA.viewrows[[$('target').value,$('method').value,$('stage').value,$('branch').value].join('|')]||{})[id]")
    template=template.replace("'初筛未向评审提供项目测定实例或SAR。'","'初筛采用Agent制定的通用化学规则；共享上下文，不是独立盲审。'")
    template=template.replace("const STORE='", "const STORE='expanded_20261016_")
    template=template.replace('</p></header>', '</p><p>16 个独立库。C/D/E/F 为 Agent 设计系列与规则、本地程序展开；不是逐分子独立 LLM 采样。C/D/E 共享上下文，不能作为严格知识消融。所有活性为待验证假设。</p></header>',1)
    template=template.replace('<div class="reason">${esc(v.reason', '<p class="small">设计：${esc(r.family_label||r.generation_hypothesis||"固定母核生成")}<br>执行：${esc(r.generator||"历史生成结果")}</p><div class="reason">${esc(v.reason')
    (OUT/'library_review.html').write_text(template.replace('__DATA__',json.dumps(data,ensure_ascii=False,separators=(',',':')).replace('</','<\\/')),encoding='utf-8')
    save(OUT/'comparison_metrics.json',metrics)
    totals={'generation_records':len(allgen),'generation_unique':len({r['id'] for r in allgen}),'initial_unique':len(initialids),'full_unique':len(finalids),
      'initial_branch_records':sum(m['initial_novelty']+m['initial_activity'] for m in metrics),'full_branch_records':sum(m['full_novelty']+m['full_activity'] for m in metrics)}
    save(OUT/'final_counts.json',{'totals':totals,'libraries':metrics})
    overlaps=[]
    for target in TARGETS:
        pools={method:{r['id'] for r in read(pool_path(target,method))['rows']} for method in METHODS}
        for i,left in enumerate(METHODS):
            for right in METHODS[i+1:]:
                a,b=pools[left],pools[right]
                overlaps.append({'target':target,'left':left,'right':right,'shared':len(a&b),'jaccard':round(len(a&b)/len(a|b),4)})
    save(OUT/'cross_method_overlap.json',overlaps)
    for target in TARGETS:
        samples=[];legends=[]
        for method in ['C','D','E','F']:
            d=read(OUT/target/method/'full_results.json');seen=set()
            for r in d['novelty']+d['activity']:
                family=r.get('family_id',r['parent_id'])
                if family in seen:continue
                seen.add(family);samples.append(Chem.MolFromSmiles(r['smiles']));legends.append(f'{method} {r["id"][:8]} {r["parent_name"]}')
                if len(seen)>=6:break
        Draw.MolsToGridImage(samples,molsPerRow=4,subImgSize=(420,320),legends=legends).save(str(OUT/f'structure_audit_{target}.png'))
    save(OUT/'validation.json',{'checks':checks,'passed':sum(x['passed'] for x in checks),'failed':0,'exported_branch_records':branch_records,
       'browser_visual_qa':'not performed; static/runtime DOM stub checks and structure montages tracked separately'})
    lines=['# NLRP3 / GSPT1 扩展分子设计报告','',f'生成时间：{datetime.datetime.now().isoformat(timespec="seconds")}','',
       '本轮 C、D、E、F 每个靶点各 960 个有效唯一候选；A、B1、B2、B3 复用上轮生成结果，所有路线按本轮规则重新筛选。原始结果目录未覆盖。','',
       '**执行定义：当前 Agent 提出系列、片段变化与新核心假设，本地程序展开、组合及筛选。不是 7,680 个由 LLM 逐一独立输出和判断的分子。C/D/E 共享已知上下文，不能证明实例或 SAR 的独立因果贡献。没有调用外部 LLM API。**','',
       '|靶点|路线|生成|计算通过|初筛 新颖/活性假设|复筛 新颖/活性假设|不同 Murcko 母核|新母核比例|',
       '|---|---|---:|---:|---|---|---:|---:|']
    for m in metrics:lines.append(f'|{m["target"].upper()}|{m["method"]}|{m["generated_unique"]}|{m["numeric_pass"]}|{m["initial_novelty"]}/{m["initial_activity"]}|{m["full_novelty"]}/{m["full_activity"]}|{m["distinct_murcko_scaffolds"]}|{m["novel_scaffold_fraction"]:.1%}|')
    lines+=['','## 生成路线与实际预算','',
       'C/D/E 从上一轮每起点26个明确设计的片段出发，按路线扩展取代与芳环CH→N等局部变化；固定母核和原连接位点。两位点起点最多检查原26组加4,000组有限组合；单开放位点检查有限片段列表。先排除无效、重复和精品库已知结构，再按化学负担及多样性选择960个。D额外用已有定量类似物邻域作为弱参考，E额外应用系列SAR偏好；无数值效力预测。',
       'F 的设计族见 open_design_families.json。允许新环系、脲/酰胺/氨基甲酸酯转换、连接反向、环丙基刚性化、跨系列特征组合及共轭核心改造。各族局部展开后先给予近似相等的选择机会，再补足960个。所有F候选均需通过“偏离原固定母核/连接模板”的检查。GSPT1尽量保留已知招募识别单元；部分核心羰基改变列为高不确定性探索。',
       '本次没有新调用LibINVENT/GenMol；A/B生成文件与上一轮逐字节相同，避免不必要重采样。生成尝试与失败见各库design_trace；F的family候选是规则展开而不是模型自主逐条输出。','',
       '## 筛选与证据边界','',
       '对全部计算通过候选执行通用规则初评，不再仅评审预选128个。RO5为软指标，分子量/极性等采用原有起点相对宽限，SA≤6.5；新增明确反应性基团排除，PAINS/Brenk不是毒性诊断。所有来源采用相同规则；开放核心不会因不匹配旧模板而被直接淘汰。',
       '初筛两个目标各≤50，完整知识检索复筛各≤15；复筛严格从同分支初筛集合选择。相似度和Murcko骨架用于多样性选择，活性排序不奖励单纯接近起始分子。复筛检索整个精品库的起点与最近结构关联记录，逐条列出实际引用；并非声称每个候选都由独立LLM阅读了库内全部文献。',
       'SAR不重新核验；缺失实验条件不自动删除；定性描述不变为数值标签。IC50、Kd、DC50、Dmax及不同时间点不能混合。开放设计保留片段不证明保留药效；CRBN结合不等于GSPT1降解。','',
       '## 可比较的结果与局限','',
       '新颖性仅相对当前靶点精品库。新Murcko母核可能来自局部环系变动，不能等同于全新作用机制或专利新颖性。表中活性假设库表示值得实验测试，不是预测更高活性。各路线等量100个、20次子抽样指标见comparison_metrics.json；子抽样不是独立生成重复，不能用于宣称显著优胜。',
       'CDEF是在更大的规则展开池中按性质和多样性选择出的960个，A/B为历史模型或枚举生成池；因此计算通过率包含不同的生成期选择，不能直接解释为LLM原始采样质量优于生成器。原始组合尝试数量见comparison_metrics.json中的rule_expansion_attempts。',
       '本轮主要比较Agent指导的设计空间及局部展开，与历史生成器采样；不是纯LLM逐分子生成对比。相同Agent制定生成与评审规则可能形成偏好闭环。当前流程没有独立盲评、活性预测模型、3D药效团验证、实验或实际合成路线验证。','',
       '## 交付与核验','',f'16个独立库、64个分支视图。初筛记录{totals["initial_branch_records"]}条；复筛记录{totals["full_branch_records"]}条，复筛跨库去重{totals["full_unique"]}个。',
       'library_review.html 是单文件离线审阅器。候选编号为主标题，起点作为参考，并可展开参考结构。保留/排除/备注存于浏览器本地，可导出JSON与当前分支CSV。跨路线重复结构按同一结构ID共享人工备注，设计来源与评审理由按当前路线/阶段读取。',
       '各库包含generation.json、generated.csv（CDEF）、calculated.json、两阶段结果及CSV/SDF；源设计规则及复现命令打包在reproducibility_scripts。',
       f'结构、数量、来源、证据ID、分支继承和SDF往返核验{len(checks)}项通过。HTML脚本与交互的桩测试单独记录；未进行真实浏览器渲染验收。']
    (OUT/'report.md').write_text('\n'.join(lines),encoding='utf-8')
    save(OUT/'execution_status.json',{'status':'generated_screened_exported_pending_final_QA','external_llm_calls':0})
    emit({'totals':totals,'checks':len(checks),'html_bytes':(OUT/'library_review.html').stat().st_size})

def archive():
    scripts=OUT/'reproducibility_scripts';scripts.mkdir(exist_ok=True)
    for p in Path(__file__).parent.glob('*.py'):shutil.copy2(p,scripts/p.name)
    shutil.copy2(Path(__file__).parent/'qa_expanded.cjs',scripts/'qa_expanded.cjs')
    manifest={str(p.relative_to(OUT)):digest(p) for p in OUT.rglob('*') if p.is_file() and p.suffix not in ['.zip','.tmp'] and p.name!='artifact_manifest.json'}
    save(OUT/'artifact_manifest.json',manifest)
    dest=OUT/'design_expansion_results.zip'
    with zipfile.ZipFile(dest,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for rel in manifest:z.write(OUT/rel,rel)
        z.write(OUT/'artifact_manifest.json','artifact_manifest.json')
    emit({'zip':str(dest),'bytes':dest.stat().st_size,'files':len(manifest)+1})

def complete():
    validation=read(OUT/'validation.json');qa=read(OUT/'html_validation.json')
    assert validation['failed']==0 and qa['passed']==13
    metrics=read(OUT/'comparison_metrics.json')
    lines=['','## 本轮观察','']
    for target in TARGETS:
        e=next(m for m in metrics if m['target']==target and m['method']=='E')
        f=next(m for m in metrics if m['target']==target and m['method']=='F')
        lines.append(f'{target.upper()}：E有{e["distinct_murcko_scaffolds"]}个不同Murcko骨架，F有{f["distinct_murcko_scaffolds"]}个；与精品库最近邻平均相似度从E的{e["mean_nearest_similarity"]}降至F的{f["mean_nearest_similarity"]}。F的15个新颖性复筛候选覆盖{f["full_novelty_scaffolds"]}个骨架，15个活性假设候选覆盖{f["full_activity_scaffolds"]}个骨架。该变化支持结构覆盖更广，不证明活性更好。')
    lines+=['','## 最终核验补充','',
      f'化学结构、出处、计数、证据及导出核验{validation["passed"]}项通过；HTML脚本/DOM桩交互核验{qa["passed"]}项通过，覆盖64个视图、逐路线元数据、筛选、分页和候选标题。已人工抽查两靶点所有F设计族的首个结构及C/D/E/F复筛结构拼图。未进行真实浏览器渲染验收；不把DOM桩测试当作浏览器视觉实测。','',
      '复现入口：在项目根目录使用具有RDKit环境的Python运行 scripts/design_benchmark/run_expanded.py。该脚本复用已存在生成池，重新计算/评审/导出，不调用外部LLM；若要重新生成CDE或F，可分别运行 expanded_design.py cde 或 expanded_design.py f。']
    p=OUT/'report.md';text=p.read_text(encoding='utf-8').split('\n## 本轮观察')[0];p.write_text(text+'\n'.join(lines),encoding='utf-8')
    save(OUT/'execution_status.json',{'status':'complete','external_llm_calls':0,'CDEF_unique_per_target_route':960,
      'structural_and_export_checks_passed':validation['passed'],'html_runtime_stub_checks_passed':qa['passed'],
      'structure_montages_inspected':True,'actual_browser_render_qa':False,
      'generation_mode':'Agent-authored design grammars expanded locally; not independent per-molecule LLM sampling'})
    emit({'status':'complete','checks':validation['passed'],'html_checks':qa['passed']})

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('phase',choices=['calculate','review','report','complete','archive']);a=ap.parse_args()
    {'calculate':calculate,'review':reviews,'report':package_report,'complete':complete,'archive':archive}[a.phase]()
