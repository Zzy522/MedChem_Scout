"""Freeze source-blinded candidate/evidence packets; no selection or review scores."""
import json,hashlib,random
from pathlib import Path
from collections import Counter
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'outputs/independent_selection_20261016';SRC=ROOT/'outputs/design_F0_20261016/integrated'
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def write(p,x):p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    assert not (OUT/'protocol.json').exists(),'Use a new output version.'
    tasks=read(SRC/'inputs/tasks.json');sources={};maps={};rows={};groups=[];reference_sets={};rawlibs={}
    for target in ['nlrp3','gspt1']:
        lp=ROOT/f'outputs/curated_design_20261015/{target}/library/curated_knowledge.json';lib=read(lp);rawlibs[target]=lib;sources[str(lp)]=sha(lp)
        reference_sets[target]={t['id'] for t in tasks if t['target']==target}
        for method in ['F0','F']:
            for name in ['initial_results.json','full_results.json','generation.json','calculated.json']:
                p=SRC/target/method/name;sources[str(p)]=sha(p)
            initial=read(SRC/target/method/'initial_results.json')
            for branch in ['novelty','activity']:
                rr=initial[branch];assert len(rr)==50
                groups.append({'target':target,'method':method,'branch':branch,'ids':[(target,r['smiles']) for r in rr]})
                for r in rr:
                    rows[(target,r['smiles'])]=r
                    reference_sets[target].update(n['molecule_id'] for n in r['nearest_known'][:4])
    order=sorted(rows);random.Random(961016).shuffle(order)
    for i,key in enumerate(order,1):maps[key]='M'+str(i).zfill(4)
    random.Random(961017).shuffle(groups)
    for i,g in enumerate(groups,1):g['pool_id']='P'+str(i).zfill(2)
    private={'candidates':{maps[k]:{'target':k[0],'smiles':k[1],'source_id':rows[k]['id']} for k in order},'pools':[{**g,'ids':[maps[k] for k in g['ids']]} for g in groups]}
    write(OUT/'private/source_mapping.json',private)
    counts={};common=OUT/'common';common.mkdir(parents=True,exist_ok=True)
    for target,lib in rawlibs.items():
        refs={c['molecule_id']:c for c in lib['compounds']};wanted=sorted(reference_sets[target]);rmap={k:f'K{target[0].upper()}{i:03d}' for i,k in enumerate(wanted,1)}
        evidence={};reference_records=[]
        for mid in wanted:
            c=refs[mid];q=[x for x in lib['quantitative_data'] if mid in x.get('molecule_ids',[])];d=[x for x in lib['design_knowledge'] if mid in x.get('molecule_ids',[])]
            # Frozen, source-neutral retrieval cap. Keep endpoint/system/scope and record IDs.
            chosen=sorted(q,key=lambda x:x['observation_id'])[:4]+sorted(d,key=lambda x:x.get('statement_id',x['observation_id']))[:3]
            ids=[]
            for x in chosen:
                eid=x.get('statement_id') or x['observation_id'];ids.append(eid)
                evidence[eid]={k:x.get(k,'') for k in ['field','value','unit','system','time','method','scope','series','derivation','article_id','missing_conditions']}
                evidence[eid]['text']=x.get('design_summary') or x.get('statement') or str(x.get('value',''))
                evidence[eid]['source_evidence_ids']=x.get('evidence_ids',[])
                evidence[eid]['reference_ids']=[rmap[m] for m in x.get('molecule_ids',[]) if m in rmap]
            reference_records.append({'reference_id':rmap[mid],'smiles':c['smiles'],'evidence_ids':ids,'available_quantitative':len(q),'available_design':len(d)})
        candidates=[]
        for k in sorted(rows):
            if k[0]!=target:continue
            r=rows[k]
            candidates.append({'candidate_id':maps[k],'smiles':r['smiles'],'properties':r['properties'],'SA':r['sa_score'],'alerts':r['alerts'],'nearest_references':[{'reference_id':rmap[n['molecule_id']],'similarity':n['similarity']} for n in r['nearest_known'][:4]],'reference_new_scaffold':not r['scaffold_known']})
        packet={'target':target,'common_start_references':[rmap[t['id']] for t in tasks if t['target']==target],'references':reference_records,'evidence':evidence,'retrieval_policy':'Same structure = same evidence. Candidate nearest four references plus five shared starts; each reference at most four quantitative and three design records, lexicographic record ID order. Not a claim all KB evidence was supplied. No original generator-parent assignment supplied.','boundary':'Existing curated statements accepted without source re-verification. Assay endpoints/conditions stay separate; no transfer of numerical potency to new molecules. Reference distance is not activity or patent novelty.'}
        write(common/f'{target}_evidence.json',packet)
        # Compact one-row-per-candidate permits exhaustive reading without huge JSON nesting.
        (common/f'{target}_candidates.jsonl').write_text('\n'.join(json.dumps(c,ensure_ascii=False,separators=(',',':')) for c in candidates)+'\n',encoding='utf-8')
        counts[target]={'unique_candidates':len(candidates),'reference_structures':len(reference_records),'evidence_records':len(evidence)}
    instructions='''# Independent molecular selection task
You are a medicinal-chemistry reviewer, not the generator. Assess the frozen candidates directly using chemical reasoning and the common supplied evidence. Source and previous decisions are deliberately hidden. Do not guess source groups.

Read BOTH target candidate JSONL files, BOTH evidence JSON files, and your assigned pools.json completely. These are the only allowed project inputs. You may use generic Python/RDKit for viewing structures, checking identities and writing your own explicit judgments. Do not inspect other project files, parent chat, source mappings, historical decisions or other reviewers. No web, external LLM/API, or additional agents.

Assess all 50 candidates in each of eight pools, including unselected candidates. Target and branch goals are given. Select AT MOST 15 per pool. A cap is not a quota: leave shortage if chemistry/target rationale is inadequate. Novelty: prioritize meaningful structural change with a plausible testable mechanism, not distance alone. Activity hypothesis: prioritize target-relevant evidence consistency and justified structural retention; no numerical potency prediction. Generic desirability and SA are weak proxies. CRBN binding is insufficient for GSPT1 degradation; missing/changed recruitment features and ternary interface remain uncertainty. NLRP3 phenotypic evidence does not automatically establish direct binding.

Selection must be your direct per-candidate judgment and comparative medicinal-chemistry reasoning. DO NOT write a scoring function, SMARTS ranking, property threshold sorting, or automated diversity optimizer to choose molecules. DO NOT merely reuse a reason template for every molecule. You can reuse an assessment of the exact same structure across pools, while explaining branch-specific preference. Do not force equal starting-series quotas. Aim for useful structural coverage among credible candidates by your judgment.

For every candidate in every pool record a concise structure-specific reason (Chinese preferred), major concern, confidence, and evidence IDs from the supplied dictionary. A citation must support the statement, not just be nearby. Empty evidence IDs are allowed if no record transfers; say so. Distinguish experimental facts about references from hypotheses about candidates. Record sufficient details to audit every non-selection. Preserve unspecified stereochemistry.

Output reviews.json with schema {"reviewer":"R#","pools":[{"pool_id":"P##","target":"...","branch":"novelty|activity","pool_summary":"...","assessments":[{"candidate_id":"M####","selected":true|false,"rank":1|null,"reason":"...","concern":"...","confidence":"low|medium|high","evidence_ids":["..."]}]}],"method":"direct independent Agent judgment; no algorithmic selection"}. Exactly one assessment per listed pool member. Selected ranks contiguous from 1. No experimental or human-expert claims. Also write access_log.json listing files explicitly read, tools, actions, and isolation limitations. Write only to your assigned directory. Keep summaries to parent concise; do not send private decisions to other reviewers.
'''
    (common/'review_instructions.md').write_text(instructions,encoding='utf-8')
    for n in [1,2,3]:
        rng=random.Random(700+n);pg=[]
        for g in groups:
            ids=[maps[k] for k in g['ids']];rng.shuffle(ids);pg.append({'pool_id':g['pool_id'],'target':g['target'],'branch':g['branch'],'candidate_ids':ids,'cap':15})
        rng.shuffle(pg);write(OUT/f'reviewers/R{n}/pools.json',{'reviewer':f'R{n}','pools':pg})
    write(OUT/'source_hashes.json',sources)
    write(OUT/'packet_hashes.json',{str(p):sha(p) for p in list(common.glob('*'))+list((OUT/'reviewers').glob('*/pools.json'))})
    protocol={'status':'frozen_before_review','primary_selection':'R1 prespecified; R2/R3 stability only','models':'same parent model inherited by all fresh-context agents; no explicit snapshot controls available; actual provider snapshot unknown','repeats':3,'candidate_pools':8,'memberships':400,'per_pool_cap':15,'information':'same frozen structure/evidence packets; source and prior decisions hidden; order randomized only','isolation':'fresh context plus file access allowlist; not OS-enforced','compute':'same task/instructions; actual reasoning/time may differ and are not tightly matched','counts':counts,'generation_runs_added':0,'human_scores':'pending','endpoints':['pairwise Jaccard and intersection','0/3..3/3 selection frequencies','scaffold/property coverage','overlap with historical rule selection'],'consensus':'at least two of three; exploratory, not capped or substituted for primary','expert_primary':'human synthesis/test recommendation fraction; random and final strata separate','expert_samples':'reuse frozen F0/F random15 and historical final15; add R1 final <=15 per branch; deduplicate exact target/structure; do not include R2/R3 consensus in primary expert package','limitations':['selection stability is not correctness','not independent generation replication','historical F/F0 generation confounds remain','initial50 rule preselection constrains conclusions']}
    write(OUT/'protocol.json',protocol);print(json.dumps(counts,ensure_ascii=False))
if __name__=='__main__':main()
