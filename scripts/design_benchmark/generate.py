from common import *
from llm_io import ask
import argparse,random,itertools
from concurrent.futures import ThreadPoolExecutor,as_completed

def fragments():
    base=['*C','*CC','*CCC','*C(C)C','*C(C)(C)C','*C1CC1','*C1CCC1','*C1CCCC1','*C1CCCCC1','*C1CCOCC1','*C1COC1','*C1CNCC1',
      '*N','*NC','*N(C)C','*N1CCC1','*N1CCCC1','*N1CCCCC1','*N1CCOCC1','*O','*OC','*OCC','*OC(C)C','*F','*Cl','*Br',
      '*C#N','*C(F)(F)F','*C(F)F','*CCO','*CCN','*COC','*C(=O)N','*C(=O)NC','*C(=O)N(C)C','*C(=O)OC','*S(=O)(=O)C',
      '*c1ccccc1','*c1ccncc1','*c1cccnc1','*c1ccccn1','*c1ncccn1','*c1nccs1','*c1ccoc1','*c1ccsc1','*c1cn[nH]c1']
    # A fixed, target-independent substituent grammar. No project analogues/SAR used.
    rings=['c1ccccc1','c1ccncc1','c1cccnc1','C1CC1','C1CCC1','C1CCCC1','C1CCCCC1','C1CCOCC1','C1COC1']
    for ring in rings:
        for link in ['','C','CC','O','OC','N','NC','C(=O)','C(=O)N','S(=O)(=O)']:base.append('*'+link+ring)
    aromatic=['*c1ccccc1','*c1ccncc1','*c1cccnc1']
    for s in aromatic:
        m=Chem.MolFromSmiles(s)
        for a in m.GetAtoms():
            if a.GetAtomicNum()!=6 or not a.GetIsAromatic() or a.GetTotalNumHs()<1:continue
            for sub in ['C','CC','O','OC','F','Cl','C#N','C(F)(F)F','C(=O)N','N','N(C)C','S(=O)(=O)C']:
                f=Chem.MolFromSmiles(sub);rw=Chem.RWMol(Chem.CombineMols(m,f));rw.AddBond(a.GetIdx(),m.GetNumAtoms(),Chem.BondType.SINGLE)
                try:mm=rw.GetMol();Chem.SanitizeMol(mm);base.append(Chem.MolToSmiles(mm))
                except Exception:pass
    result=[]
    for s in base:
        m=Chem.MolFromSmiles(s)
        if m and len([a for a in m.GetAtoms() if a.GetAtomicNum()==0])==1:result.append(Chem.MolToSmiles(m))
    return sorted(set(result))

def enumerate_all():
    frags=fragments();save(OUT/'inputs/enumeration_fragments.json',frags)
    for target in ['nlrp3','gspt1']:
        rows=[];stats=[];seen=set()
        for task in [t for t in tasks() if t['target']==target]:
            rng=random.Random(20261015+task['ordinal']);indices=list(itertools.product(range(len(frags)),repeat=task['site_count']));rng.shuffle(indices)
            counts=Counter();n=0
            for ix in indices:
                ds=[frags[i] for i in ix];s=assemble(task['template'],ds)
                s,reason=validate(s,task) if s else (None,'invalid_assembly');counts[reason]+=1
                if not s:continue
                if s in seen:counts['duplicate_valid']+=1;continue
                seen.add(s);rows.append(row(s,task,'A',generator='fixed_R_group_enumeration',decorations=ds));n+=1
                if n>=200:break
            stats.append({'parent':task['name'],'accepted':n,'attempts':sum(v for k,v in counts.items() if k!='duplicate_valid'),'counts':dict(counts),'stop':'target_reached' if n>=200 else 'enumeration_exhausted'})
        save(pool_path(target,'A'),{'target':target,'method':'A','rows':rows,'stats':stats,'fragment_count':len(frags)})
        emit({'method':'A','target':target,'unique':len(rows)})

GEN_SYSTEM='''You are a medicinal chemist generating concrete fragment-constrained analogues. Use only the provided project context. Return strict JSON, no markdown. Do not claim predicted activity, docking, toxicity or measured properties. Never invent measurements. A fragment must be a connected valid SMILES with exactly one terminal * attachment and its bond must be SINGLE. The ordered list r replaces stars in template in SMILES atom traversal order. Produce one proposed molecule per ordered fragment tuple; no combinatorial expansion. Do not assign unreported stereochemistry. Hypotheses are proposals, not facts. All output text explanations should be concise Chinese.'''
def generate_task(task,method):
    unique={};tuples=set();low=0;stats=[]
    context=None
    if method=='D':context={'measured_instances':read(OUT/'inputs'/f'{task["id"]}_D.json')}
    if method=='E':context=read(OUT/'inputs'/f'{task["id"]}_E.json')
    styles=['small polar/aliphatic substitutions','heterocyclic substitutions','compact aromatic and heteroaromatic substitutions','lower mass and reduced flexibility','balanced polarity without excessive donors','diverse but synthetically simple peripheral substituents']
    for b in range(1,17):
        remaining=200-len(unique)
        if remaining<=0:break
        payload={'task':{k:task[k] for k in ['id','target','name','parent_smiles','template','site_count','goal','parent_properties','constraints']},
          'request':f'Propose {min(30,max(10,remaining))} distinct ordered fragment tuples, with a single short design hypothesis each.',
          'batch_exploration_focus':styles[(b-1)%len(styles)],'batch':b,
          'already_proposed_do_not_repeat':[list(x) for x in sorted(tuples)[-160:]],
          'response_schema':{'proposals':[{'r':['*CC','*c1ccncc1'] if task['site_count']==2 else ['*CC'],'hypothesis':'简短的结构修改假设'}]}}
        if context is not None:payload['provided_project_knowledge']=context
        response=ask(f'generate_{method}_{task["id"]}_{b:02d}',GEN_SYSTEM,payload,temperature=.8,max_tokens=9000)
        proposals=response.get('proposals',[]);counts=Counter();before=len(unique);nf=0
        for p in proposals:
            ds=p.get('r',[])
            if not isinstance(ds,list) or any(not isinstance(s,str) for s in ds):counts['malformed']+=1;continue
            tp=tuple(ds)
            if tp not in tuples:nf+=1;tuples.add(tp)
            s=assemble(task['template'],ds)
            s,reason=validate(s,task) if s else (None,'invalid_fragment_or_assembly');counts[reason]+=1
            if s:
                if s in unique:counts['duplicate_valid']+=1
                elif len(unique)<200:unique[s]=row(s,task,method,generator='LLM',batch=b,decorations=ds,generation_hypothesis=str(p.get('hypothesis',''))[:500],llm_trace=f'generate_{method}_{task["id"]}_{b:02d}')
        gain=len(unique)-before;rate=gain/max(1,len(proposals));fr=nf/max(1,len(proposals));low=low+1 if rate<.1 and fr<.1 else 0
        stats.append({'batch':b,'proposals':len(proposals),'new_unique':gain,'new_fragment_tuples':nf,'counts':dict(counts)})
        save(OUT/task['target']/method/'parts'/f'{task["id"]}.json',{'rows':list(unique.values()),'stats':stats,'parent':task['name'],'stop':'target_reached' if len(unique)>=200 else 'saturation' if low>=3 else 'running'})
        emit({'method':method,'target':task['target'],'parent':task['name'],'unique':len(unique),'batch':b})
        if len(unique)>=20 and low>=3:break
    part={'rows':list(unique.values()),'stats':stats,'parent':task['name'],'stop':'target_reached' if len(unique)>=200 else 'saturation' if low>=3 else 'batch_ceiling'}
    save(OUT/task['target']/method/'parts'/f'{task["id"]}.json',part)
    return task['target'],method,part

def llm_all(workers):
    errors=[]
    with ThreadPoolExecutor(max_workers=workers) as ex:
        fs={ex.submit(generate_task,t,m):(t['id'],m) for m in ['C','D','E'] for t in tasks()}
        for f in as_completed(fs):
            try:f.result()
            except Exception as e:errors.append({'task':fs[f],'error':str(e)[:200]});emit(errors[-1])
    for target in ['nlrp3','gspt1']:
        for method in ['C','D','E']:
            parts=[read(p) for p in sorted((OUT/target/method/'parts').glob('*.json'))];seen={}
            for p in parts:
                for r in p['rows']:seen.setdefault(r['smiles'],r)
            save(pool_path(target,method),{'target':target,'method':method,'rows':list(seen.values())[:1000],'stats':[{k:v for k,v in p.items() if k!='rows'} for p in parts]})
    save(OUT/'trace/llm_generation_errors.json',errors)
    if errors:raise RuntimeError(f'{len(errors)} LLM tasks failed; see trace')

def merge_hybrid():
    for target in ['nlrp3','gspt1']:
        ps=[read(OUT/target/'B3'/f'{x}_part.json') for x in ['libinvent','genmol']];seen={};duplicates=0
        for p in ps:
            for r in p['rows']:
                if r['smiles'] in seen:duplicates+=1;seen[r['smiles']].setdefault('also_generated_by',[]).append(r['generator'])
                else:seen[r['smiles']]=r
        save(pool_path(target,'B3'),{'target':target,'method':'B3','rows':list(seen.values()),'stats':{p['generator']:p['stats'] for p in ps},'cross_generator_duplicates':duplicates})
        emit({'method':'B3','target':target,'unique':len(seen),'overlap':duplicates})

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('mode',choices=['enumerate','llm','merge','test']);ap.add_argument('--workers',type=int,default=6);a=ap.parse_args()
    if a.mode=='enumerate':enumerate_all()
    elif a.mode=='llm':llm_all(a.workers)
    elif a.mode=='merge':merge_hybrid()
    else:emit(ask('connectivity_v2','Return strict JSON.',{'respond':{'ready':True}},max_tokens=100))
