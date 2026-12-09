"""Layered transparent chemistry filters, source-blind LLM review, and two objectives."""
from common import *
from llm_io import ask
from prepare import qbrief,dbrief
import argparse,random,math
from concurrent.futures import ThreadPoolExecutor,as_completed
from rdkit.Chem import FilterCatalog
from rdkit.Contrib.SA_Score import sascorer

POLICY={
 'hard_limits':{'mw':'max(650,parent+100)','clogp':'[-2,max(6.5,parent+1)]','tpsa':'max(180,parent+45)','hbd':'max(6,parent+2)','hba':'max(12,parent+3)','rotatable_bonds':'max(14,parent+3)','SA':6.5,'absolute_formal_charge':1},
 'reactive_alerts_excluded_if_new':['acyl_halide','peroxide','azide','isocyanate','sulfonyl_halide'],
 'soft_alerts':'PAINS/Brenk alerts are not toxicity diagnoses. Inherited alerts are retained and shown.',
 'novelty':'Distance from all curated target structures; not patent/global novelty. Fixed cores remain fixed.',
 'activity_priority':'Evidence-supported design plausibility; no potency prediction or invented numerical activity.',
 'initial_shortlist_cap':128,'initial_branch_cap':50,'final_branch_cap':15,
 'diversity':'Greedy objective balance with Morgan radius2/2048/chirality Tanimoto; parent-stratified coverage; avoid similarity >0.92 where alternatives exist.',
 'source_blinding':'Only structure hash IDs supplied to assessors; generator identity/hypotheses hidden; identical structures share reviews.',
 'final_evidence':'Candidate nearest 4 analogues and parent-linked evidence retrieved across complete curated library; never pool assay endpoints.'}
PATTERNS={'acyl_halide':'[CX3](=[OX1])[F,Cl,Br,I]','peroxide':'[OX2][OX2]','azide':'[N-]=[N+]=N','isocyanate':'N=C=O','sulfonyl_halide':'S(=O)(=O)[F,Cl,Br,I]'}
QUERIES={k:Chem.MolFromSmarts(v) for k,v in PATTERNS.items()}
CATPARAM=FilterCatalog.FilterCatalogParams()
CATPARAM.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
CATPARAM.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
CAT=FilterCatalog.FilterCatalog(CATPARAM)
@lru_cache(maxsize=30000)
def cached_alerts(s):return sorted(set(e.GetDescription() for e in CAT.GetMatches(Chem.MolFromSmiles(s))))
def alerts(m):return cached_alerts(Chem.MolToSmiles(m))
def basic_score(p,parent,sa,newalerts):
    # Explicit desirability heuristics, not activity predictors. Values only prioritize review.
    penalty=max(0,p['mw']-500)/180+max(0,p['clogp']-4.5)/2+max(0,1-p['clogp'])/4+max(0,p['tpsa']-140)/80+max(0,p['rotatable_bonds']-9)/7
    return round(max(0,1-.13*penalty-.08*max(0,sa-3)-.025*len(newalerts)),4)
def diverse_select(rows,key,count,minimum_per_parent=0,max_per_parent=None):
    if not rows:return []
    selected=[];remaining={r['id']:r for r in rows};fps={r['id']:fp(Chem.MolFromSmiles(r['smiles'])) for r in rows}
    maxsim={k:0. for k in remaining};parent_counts=Counter()
    def take(best):
        selected.append(best);remaining.pop(best['id']);parent_counts[best['parent_id']]+=1
        ids=list(remaining)
        vals=DataStructs.BulkTanimotoSimilarity(fps[best['id']],[fps[k] for k in ids])
        for k,v in zip(ids,vals):maxsim[k]=max(maxsim[k],v)
    parents=sorted(set(r['parent_id'] for r in rows))
    if minimum_per_parent:
        for _ in range(minimum_per_parent):
            for pid in parents:
                opts=[r for r in remaining.values() if r['parent_id']==pid]
                if not opts or len(selected)>=count:continue
                best=max(opts,key=lambda r:r[key]-.25*maxsim[r['id']])
                take(best)
    while remaining and len(selected)<count:
        candidates=[r for r in remaining.values() if max_per_parent is None or parent_counts[r['parent_id']]<max_per_parent]
        if not candidates:break
        def adjusted(r):
            mx=maxsim[r['id']]
            parent_n=parent_counts[r['parent_id']]
            return r[key]-.22*mx-.025*parent_n-(.35 if mx>.92 else 0)
        best=max(candidates,key=adjusted);take(best)
    return selected

def calculate_all(reuse_existing=False):
    save(OUT/'inputs/screening_policy.json',POLICY)
    ts={t['id']:t for t in tasks()};summary=[]
    for target in ['nlrp3','gspt1']:
        lib=read(SOURCE/target/'library/curated_knowledge.json');known=lib['compounds'];knownfps=[fp(Chem.MolFromSmiles(c['smiles'])) for c in known];knownset={canonical(c['smiles']) for c in known};knownscaff={c['scaffold_smiles'] for c in known}
        cache={}
        for method in METHODS:
            pp=pool_path(target,method)
            if not pp.exists():continue
            pool=read(pp);enriched=[];stages=Counter()
            cp=OUT/target/method/'calculated.json'
            if reuse_existing and cp.exists():
                prior=read(cp)
                if {(r['id'],r['smiles']) for r in prior}=={(r['id'],r['smiles']) for r in pool['rows']}:
                    stages['generated']=len(prior);stages['numeric_pass']=sum(r['numeric_filter_pass'] for r in prior)
                    for r in prior:
                        for reason in r['numeric_exclusion_reasons']:stages[reason]+=1
                    summary.append({'target':target,'method':method,**dict(stages),'review_candidates':len(read(OUT/target/method/'initial_review_candidates.json'))})
                    continue
            for r in pool['rows']:
                task=ts[r['parent_id']];s,reason=validate(r['smiles'],task)
                if not s:raise ValueError(f'Invalid accepted row {r["id"]}: {reason}')
                m=Chem.MolFromSmiles(s);pm=Chem.MolFromSmiles(task['parent_smiles']);p=properties(s);parent=task['parent_properties'];f=fp(m);pa=alerts(pm);a=alerts(m);new=sorted(set(a)-set(pa));sa=round(sascorer.calculateScore(m),3)
                nearest=DataStructs.BulkTanimotoSimilarity(f,knownfps);ix=sorted(range(len(nearest)),key=lambda i:nearest[i],reverse=True)[:4]
                sc=MurckoScaffold.MurckoScaffoldSmiles(mol=m,includeChirality=True)
                inherited_reactive={k for k,q in QUERIES.items() if pm.HasSubstructMatch(q)}
                reactive=[k for k,q in QUERIES.items() if m.HasSubstructMatch(q) and k not in inherited_reactive]
                reasons=[]
                if any(a.GetNumRadicalElectrons() for a in m.GetAtoms()):reasons.append('radical_species')
                if s in knownset:reasons.append('already_in_curated_library')
                for k,limit in [('mw',max(650,parent['mw']+100)),('tpsa',max(180,parent['tpsa']+45)),('hbd',max(6,parent['hbd']+2)),('hba',max(12,parent['hba']+3)),('rotatable_bonds',max(14,parent['rotatable_bonds']+3))]:
                    if p[k]>limit:reasons.append(k+'_ceiling')
                if p['clogp'] < -2 or p['clogp']>max(6.5,parent['clogp']+1):reasons.append('clogp_window')
                if sa>6.5:reasons.append('SA_ceiling')
                if abs(Chem.GetFormalCharge(m))>1:reasons.append('formal_charge')
                if reactive:reasons.append('new_reactive_alert')
                desirability=basic_score(p,parent,sa,new);parent_sim=DataStructs.TanimotoSimilarity(f,fp(pm));novelty=1-max(nearest)
                r={**r,'smiles':s,'properties':p,'sa_score':sa,'alerts':a,'inherited_alerts':sorted(set(a)&set(pa)),'new_alerts':new,'new_reactive_alerts':reactive,
                  'parent_similarity':round(parent_sim,4),'nearest_similarity':round(max(nearest),4),
                  'nearest_known':[{'molecule_id':known[i]['molecule_id'],'aliases':known[i]['aliases'],'similarity':round(nearest[i],4)} for i in ix],
                  'murcko_scaffold':sc,'scaffold_known':sc in knownscaff,'known_structure':s in knownset,
                  'lipinski_violations':sum([p['mw']>500,p['clogp']>5,p['hbd']>5,p['hba']>10]),
                  'numeric_filter_pass':not reasons,'numeric_exclusion_reasons':reasons,'desirability_heuristic':desirability,
                  'novelty_prescore':round(.6*novelty+.4*desirability,4),
                  'activity_prescore':round(.55*desirability+.30*parent_sim+.15*(1-len(new)/max(1,len(new)+2)),4)}
                enriched.append(r);stages['generated']+=1
                if not reasons:stages['numeric_pass']+=1
                for reason in reasons:stages[reason]+=1
            save(OUT/target/method/'calculated.json',enriched)
            passed=[r for r in enriched if r['numeric_filter_pass']]
            shortlist={r['id']:r for r in diverse_select(passed,'novelty_prescore',64,3)+diverse_select(passed,'activity_prescore',64,3)}
            save(OUT/target/method/'initial_review_candidates.json',list(shortlist.values()))
            summary.append({'target':target,'method':method,**dict(stages),'review_candidates':len(shortlist)})
    save(OUT/'numeric_summary.json',summary);emit(summary)

REVIEW_SYSTEM='''你是药物化学评审员。仅返回严格 JSON。候选为生成结构，均无新实验活性。来源已隐藏，公平评价；不能因熟悉某种生成风格偏好它。所有分数是人工评审优先级，不是预测活性。不要编造效力、选择性、毒性、溶解度、可合成性或ADMET数值。SA是启发式，结构警示不是毒性证明，既有警示必须保留说明。比较结构、计算性质和提供的证据。不得把不同测定条件、IC50、Kd、DC50、Dmax、细胞毒性合并。不得把缺失条件当作排除理由。定性SAR不转定量标签。证据陈述是上游资料，解读其适用范围，不复核文献。输出中文短理由，明确推断与事实边界。'''

def candidate_brief(r):
    return {k:r[k] for k in ['id','smiles','parent_id','properties','sa_score','alerts','inherited_alerts','new_alerts','parent_similarity','nearest_similarity','lipinski_violations']}
def task_public(t):return {k:t[k] for k in ['id','target','name','parent_smiles','goal','parent_properties','template']}
def evidence_packet(r,lib,ts):
    pid=r['parent_id'];ids={pid}|{a['molecule_id'] for a in r['nearest_known']};comp={c['molecule_id']:c for c in lib['compounds']}
    analogues=[]
    for mid in sorted(ids):
        c=comp[mid];qs=[qbrief(q) for q in lib['quantitative_data'] if mid in q.get('molecule_ids',[])]
        analogues.append({'molecule_id':mid,'aliases':c['aliases'],'smiles':c['smiles'],'measurements':qs[:8]})
    # All parent-linked statements plus nearest-neighbor statements. Full KB is retrieval index.
    ds=[dbrief(d) for d in lib['design_knowledge'] if ids.intersection(d.get('molecule_ids',[]))]
    aids={comp[mid]['article_ids'][0] for mid in ids if comp[mid].get('article_ids')}
    article_context=[dbrief(d) for d in lib.get('article_context',[]) if d.get('article_id') in aids]
    evidence_ids={e for d in ds+article_context for e in d.get('evidence_ids',[])}
    quotes=[{k:e.get(k) for k in ['evidence_id','article_id','file','page','locator','quote']} for e in lib.get('evidence',[]) if e.get('evidence_id') in evidence_ids]
    return {'candidate_id':r['id'],'analogues':analogues,'design_statements':ds,'article_context':article_context,
      'evidence_quotes':[dict(e,quote=str(e.get('quote',''))[:1200]) for e in quotes[:30]],
      'retrieval_scope':'All curated structures/quantitative/design/article-context/evidence indexed; parent plus nearest structures retrieved. Not every library record fits in one prompt.'}
def review_batch(target,stage,rows,lib,ts):
    identifiers=sorted(r['id'] for r in rows);h=hashlib.sha256(('|'.join(identifiers)).encode()).hexdigest()[:14];key=f'review_{stage}_{target}_{h}'
    rng=random.Random(20261015);rr=list(rows);rng.shuffle(rr)
    payload={'stage':stage,'target':target,'policy':POLICY,'parents':[task_public(ts[pid]) for pid in sorted({r['parent_id'] for r in rr})],
      'candidates':[candidate_brief(r) for r in rr],
      'citation_rule':'evidence_ids仅填写输入中明确给出的statement_id、observation_id或evidence_id。不得填写化合物名、molecule_id或article_id；没有适用证据时填空数组。逐分子指出具体修改，避免只重复总体目标。',
      'score_rubric':{'design_plausibility':'0-5 structural rationale and changes relative parent; no predicted potency','novelty_value':'0-5 useful peripheral novelty balanced with plausible design','property_balance':'0-5 parent-relative physicochemical balance','risk':'0-5 concern, larger worse'},
      'response_schema':{'reviews':[{'id':'exact candidate id','design_plausibility':3,'novelty_value':3,'property_balance':3,'risk':2,'recommend':True,'reason':'针对具体结构修改的中文理由，50-100字','uncertainty':'简短限制','evidence_ids':[]} ]}}
    if stage=='full':payload['retrieved_full_curated_knowledge']=[evidence_packet(r,lib,ts) for r in rr]
    else:payload['knowledge_boundary']='Only public task inputs and calculated descriptors; no project measurement examples or project SAR. Assess chemical plausibility only.'
    response=ask(key,REVIEW_SYSTEM,payload,temperature=0,max_tokens=14000)
    lookup={x.get('id'):x for x in response.get('reviews',[]) if isinstance(x,dict)}
    if set(identifiers)-set(lookup):raise RuntimeError(f'Missing review IDs in {key}')
    result=[]
    for r in rows:
        v=lookup[r['id']]
        for k in ['design_plausibility','novelty_value','property_balance','risk']:
            v[k]=max(0,min(5,float(v.get(k,0))))
        allowed=set()
        if stage=='full':
            packet=evidence_packet(r,lib,ts)
            for a in packet['analogues']:
                for q in a['measurements']:allowed.add(q.get('observation_id'));allowed.update(q.get('evidence_ids',[]))
            for d in packet['design_statements']+packet['article_context']:
                allowed.add(d.get('statement_id'));allowed.add(d.get('observation_id'));allowed.update(d.get('evidence_ids',[]))
            for e in packet['evidence_quotes']:allowed.add(e.get('evidence_id'))
        v['unrecognized_citations']=[e for e in v.get('evidence_ids',[]) if e not in allowed]
        v['evidence_ids']=[e for e in v.get('evidence_ids',[]) if e in allowed]
        v['trace']=key;result.append(v)
    save(OUT/'reviews'/stage/target/(h+'.json'),result)
    return result

def run_reviews(stage,workers):
    ts={t['id']:t for t in tasks()};libs={t:read(SOURCE/t/'library/curated_knowledge.json') for t in ['nlrp3','gspt1']};jobs=[]
    for target in libs:
        seen={}
        for method in METHODS:
            p=OUT/target/method/('initial_review_candidates.json' if stage=='initial' else 'initial_results.json')
            if not p.exists():continue
            d=read(p);rs=d if stage=='initial' else d['novelty']+d['activity']
            for r in rs:seen.setdefault(r['id'],r)
        # Group parent before deterministic shuffle, so each prompt stays chemically interpretable.
        rows=sorted(seen.values(),key=lambda r:(r['parent_id'],r['id']))
        for i in range(0,len(rows),8):jobs.append((target,rows[i:i+8]))
    errors=[]
    with ThreadPoolExecutor(max_workers=workers) as ex:
        fs={ex.submit(review_batch,target,stage,rs,libs[target],ts):(target,[r['id'] for r in rs]) for target,rs in jobs}
        completed=0
        for f in as_completed(fs):
            try:f.result();completed+=1
            except Exception as e:errors.append({'batch':fs[f],'error':str(e)[:240]})
            if completed%10==0 or errors:emit({'stage':stage,'complete':completed,'total':len(jobs),'errors':len(errors)})
    save(OUT/'trace'/f'{stage}_review_errors.json',errors)
    if errors:raise RuntimeError(f'{len(errors)} review batches failed')
    finalize(stage)

def finalize(stage):
    for target in ['nlrp3','gspt1']:
        reviews={r['id']:r for p in (OUT/'reviews'/stage/target).glob('*.json') for r in read(p)}
        for method in METHODS:
            p=OUT/target/method/('initial_review_candidates.json' if stage=='initial' else 'initial_results.json')
            if not p.exists():continue
            d=read(p);rs=d if stage=='initial' else list({r['id']:r for r in d['novelty']+d['activity']}.values());eligible=[]
            for r in rs:
                if r['id'] not in reviews:raise ValueError('Missing assessment '+r['id'])
                v=reviews[r['id']];r={**r,stage+'_review':v}
                # An explicit minimum review bar; caps do not require filling.
                if not v.get('recommend',False) or v['design_plausibility']<2 or v['risk']>=4:continue
                r[stage+'_novelty_score']=round(.35*(1-r['nearest_similarity'])+.25*v['novelty_value']/5+.2*v['design_plausibility']/5+.2*v['property_balance']/5-.15*v['risk']/5,4)
                r[stage+'_activity_score']=round(.55*v['design_plausibility']/5+.25*v['property_balance']/5+.2*r['desirability_heuristic']-.2*v['risk']/5,4)
                eligible.append(r)
            cap=50 if stage=='initial' else 15;minp=3 if stage=='initial' else 1
            nparents=max(1,len({r['parent_id'] for r in eligible}));parentcap=math.ceil(cap/nparents)+(3 if stage=='initial' else 1)
            if stage=='initial':nov=diverse_select(eligible,stage+'_novelty_score',cap,minp,parentcap);act=diverse_select(eligible,stage+'_activity_score',cap,minp,parentcap)
            else:
                # Preserve the meaning of the two branches across review stages.
                novids={r['id'] for r in d['novelty']};actids={r['id'] for r in d['activity']}
                nov=diverse_select([r for r in eligible if r['id'] in novids],stage+'_novelty_score',cap,minp,parentcap)
                act=diverse_select([r for r in eligible if r['id'] in actids],stage+'_activity_score',cap,minp,parentcap)
            result={'target':target,'method':method,'stage':stage,'novelty':nov,'activity':act,'assessed':len(rs),'eligible':len(eligible),'branch_overlap':len({r['id'] for r in nov}&{r['id'] for r in act})}
            save(OUT/target/method/f'{stage}_results.json',result)
            emit({'target':target,'method':method,'stage':stage,'novelty':len(nov),'activity':len(act),'overlap':result['branch_overlap']})

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('mode',choices=['calculate','initial','full','finalize_initial','finalize_full','policy']);ap.add_argument('--workers',type=int,default=6);ap.add_argument('--reuse-existing',action='store_true');a=ap.parse_args()
    if a.mode=='calculate':calculate_all(a.reuse_existing)
    elif a.mode.startswith('finalize_'):finalize(a.mode.split('_',1)[1])
    elif a.mode=='policy':
        approved=ask('screening_policy','Return JSON. Act as medicinal chemistry workflow planner. Review proposed rules once, explain their purpose and limitations; do not change rules per generation source.',{'policy':POLICY,'parents':[task_public(t) for t in tasks()],'response_schema':{'accepted':True,'rationale':'中文说明','limitations':['限制']}},max_tokens=4000)
        save(OUT/'inputs/llm_screening_policy_review.json',approved);emit(approved)
    else:run_reviews(a.mode,a.workers)
