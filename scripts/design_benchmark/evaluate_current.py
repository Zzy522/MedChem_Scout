"""Frozen, descriptive evaluation of the existing 20261016 libraries; no generation."""
import sys,json,csv,hashlib,random,statistics,importlib.util,zipfile,html
from pathlib import Path
from collections import Counter
import numpy as np
from rdkit import Chem,DataStructs
from rdkit.ML.Cluster import Butina
from rdkit.Chem.Scaffolds import MurckoScaffold

ROOT=Path(__file__).resolve().parents[2]
SRC=ROOT/'outputs/design_expansion_20261016'
OUT=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else ROOT/'outputs/design_evaluation_20261016'
HELPER=ROOT/'skill_packages/medchem-evaluate-designs/scripts/evaluate.py'
spec=importlib.util.spec_from_file_location('portable',HELPER);h=importlib.util.module_from_spec(spec);spec.loader.exec_module(h)
METHODS=['A','B1','B2','B3','C','D','E','F'];TARGETS=['nlrp3','gspt1'];SEED=20261016
read=h.read;write=h.write
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def savecsv(p,rows):
    fields=list(dict.fromkeys(k for r in rows for k in r));h.csvwrite(p,rows,fields)
def flatten(d,prefix=''):
    out={}
    for k,v in d.items():
        if isinstance(v,dict):out.update(flatten(v,prefix+k+'_'))
        elif not isinstance(v,list):out[prefix+k]=v
    return out

def efficiency(target,method,g):
    traces=sorted((SRC/target/method/'design_trace').glob('*.json'))
    r={'target':target,'method':method,'stored_output_n':len(g['rows']),'complete_wall_seconds':None,'api_cost':None,'llm_call_count':None}
    if method in ['C','D','E','F','F0']:
        counts=Counter()
        for p in traces:counts.update(x['status'] for x in read(p)['proposals'])
        r.update(proposal_unit='local combination proposal',logged_proposals=sum(counts.values()),status_counts=dict(counts),raw_model_validity=None)
    else:
        ss=g['stats'];ss=sum(ss.values(),[]) if isinstance(ss,dict) else ss
        counts=Counter()
        for x in ss:counts.update(x.get('counts',{}))
        r.update(proposal_unit='enumeration proposal' if method=='A' else 'logged consumed model proposal',logged_proposals=sum(x['attempts'] for x in ss),status_counts=dict(counts),raw_model_validity=None)
        r['note']='B valid includes duplicate_valid; not disjoint statuses. Replay timing is excluded.' if method!='A' else 'Recorded enumeration attempts.'
    r['stored_per_logged_proposal']=len(g['rows'])/r['logged_proposals'] if r['logged_proposals'] else None
    return r

def main():
    if (OUT/'private/blind_key.json').exists():raise RuntimeError('Frozen blind IDs already exist; use a new evaluation directory.')
    OUT.mkdir(parents=True,exist_ok=True)
    sources={};metrics=[];equal=[];eff=[];membership=[];allsets={};checks=[];audit=[];reference_audit={}
    manifest={'study_id':'medchem_20261016_observed_outputs','brief':'分别评价 NLRP3 抑制剂与 GSPT1 降解剂设计。请基于结构、个人药物化学经验及统一计算描述符判断有意义的新颖性、化学合理性、合成可行性和投入合成/测试的优先级。没有实验活性或安全性验证；GSPT1 的降解机制也不能仅凭结构确认。请勿将分数解释为预测活性。','pools':[]}
    for target in TARGETS:
        rp=ROOT/f'outputs/curated_design_20261015/{target}/library/curated_knowledge.json';sources[str(rp)]=digest(rp)
        refs=read(rp)['compounds'];refss={h.canon(r['smiles']) for r in refs};refss.discard(None)
        reffps=[h.FP.GetFingerprint(Chem.MolFromSmiles(s)) for s in sorted(refss)]
        refsc={MurckoScaffold.MurckoScaffoldSmiles(smiles=s,includeChirality=True) for s in refss}
        reference_audit[target]={'input_records':len(refs),'unique_integrity_valid':len(refss),'path':str(rp),'sha256':digest(rp)}
        cache={}
        for method in METHODS:
            base=SRC/target/method
            for name in ['generation.json','calculated.json','full_results.json']:
                p=base/name;sources[str(p)]=digest(p)
            rows=read(base/'calculated.json');g=read(base/'generation.json');final=read(base/'full_results.json')
            for p in (base/'design_trace').glob('*.json'):sources[str(p)]=digest(p)
            assert len(rows)==len(g['rows'])
            eff.append(efficiency(target,method,g));unique={};eligible={};invalid=[];parse_n=0
            for r in rows:
                m=Chem.MolFromSmiles(r['smiles']);parse_n+=int(m is not None);s=h.canon(r['smiles'])
                if s is None:invalid.append(r['id']);continue
                unique[s]=r
                if r['numeric_filter_pass']:eligible[s]=r
                if s not in cache:
                    m=Chem.MolFromSmiles(s);fp=h.FP.GetFingerprint(m);sc=MurckoScaffold.MurckoScaffoldSmiles(mol=m,includeChirality=True)
                    cache[s]={'fp':fp,'sc':sc,'near':max(DataStructs.BulkTanimotoSimilarity(fp,reffps)),
                        'exact_novel':s not in refss,'sc_new':sc not in refsc,'desc':h.desc(s)}
            assert len(eligible)==sum(bool(r['numeric_filter_pass']) for r in rows)
            audit.append({'target':target,'method':method,'stored_rows':len(rows),'parseable_rows':parse_n,'integrity_valid_unique':len(unique),'integrity_invalid_ids':invalid,'eligible_unique':len(eligible)})
            allsets[(target,method)]=set(unique)
            for stage,pool in [('stored_integrity_valid',unique),('common_eligible',eligible)]:
                ss=sorted(pool);cs=[cache[s] for s in ss];n=len(ss);fps=[x['fp'] for x in cs]
                sim=np.eye(n,dtype=np.float32);dist=[]
                for i in range(1,n):
                    vals=np.array(DataStructs.BulkTanimotoSimilarity(fps[i],fps[:i]),dtype=np.float32);sim[i,:i]=vals;sim[:i,i]=vals;dist.extend((1-vals).tolist())
                sc=[c['sc'] for c in cs];clusters=Butina.ClusterData(dist,n,.4,isDistData=True,reordering=True)
                r={'target':target,'method':method,'stage':stage,'n':n,'stored_output_n':len(rows),
                   'common_pass_fraction':len(eligible)/len(rows),'scaffold_count':len(set(sc)),
                   'acyclic_n':sum(not s for s in sc),'reference_exact_novel_fraction':statistics.mean(c['exact_novel'] for c in cs),
                   'reference_new_scaffold_fraction':statistics.mean(c['sc_new'] for c in cs),'nearest_reference_similarity':h.stats([c['near'] for c in cs]),
                   'internal_diversity':float(1-(sim.sum(dtype=np.float64)-n)/(n*(n-1))),
                   'butina_clusters_at_similarity_0_6':len(clusters),'largest_cluster_fraction':max(map(len,clusters))/n,
                   'ro5_zero_violation_fraction':sum(pool[s]['lipinski_violations']==0 for s in ss)/n,
                   'any_alert_fraction':sum(bool(pool[s]['alerts']) for s in ss)/n,
                   'new_alert_fraction':sum(bool(pool[s]['new_alerts']) for s in ss)/n,
                   'unspecified_stereocenter_fraction':sum(pool[s]['properties']['unspecified_stereocenters']>0 for s in ss)/n,
                   'properties':{k:h.stats([c['desc'][k] for c in cs]) for k in cs[0]['desc']}}
                metrics.append(r)
                for repeat in range(20):
                    ix=random.Random(SEED+repeat).sample(range(n),500);sub=sim[np.ix_(ix,ix)]
                    equal.append({'target':target,'method':method,'stage':stage,'repeat':repeat+1,'n':500,
                        'scaffold_count':len({sc[i] for i in ix}),
                        'internal_diversity':float(1-(sub.sum(dtype=np.float64)-500)/(500*499)),
                        'reference_new_scaffold_fraction':statistics.mean(cs[i]['sc_new'] for i in ix),
                        'nearest_reference_similarity':statistics.mean(cs[i]['near'] for i in ix)})
            pp=OUT/f'private/sampling_inputs/{target}_{method}_eligible.json';write(pp,list(eligible.values()))
            for stage,path,key in [('random_eligible',pp,''),('final_novelty',base/'full_results.json','novelty'),('final_activity',base/'full_results.json','activity')]:
                if key:assert len(final[key])<=15 and all(h.canon(x['smiles']) in eligible for x in final[key])
                manifest['pools'].append({'pool_id':f'{target}_{method}_{stage}','target':target,'method':method,'replicate':'run1','stage':stage,'path':str(path),'rows_key':key})
            print(f'{target}/{method}: {len(rows)} stored, {len(eligible)} eligible',flush=True)
    write(OUT/'metrics.json',{'pools':metrics,'references':reference_audit});savecsv(OUT/'metrics.csv',[flatten(r) for r in metrics]);savecsv(OUT/'equal_n_repeats.csv',equal)
    eqsummary=[]
    for t in TARGETS:
        for m in METHODS:
            for stage in ['stored_integrity_valid','common_eligible']:
                rs=[r for r in equal if (r['target'],r['method'],r['stage'])==(t,m,stage)]
                v={'target':t,'method':m,'stage':stage,'sample_n':500,'repeats':20}
                for k in ['scaffold_count','internal_diversity','reference_new_scaffold_fraction','nearest_reference_similarity']:
                    xs=[r[k] for r in rs];v[k+'_mean']=statistics.mean(xs);v[k+'_resampling_sd']=statistics.stdev(xs)
                eqsummary.append(v)
    savecsv(OUT/'equal_n_summary.csv',eqsummary);write(OUT/'generation_audit.json',{'pools':audit,'efficiency':eff});savecsv(OUT/'generation_efficiency.csv',[flatten(r) for r in eff])
    overlaps=[]
    for t in TARGETS:
        for a in METHODS:
            for b in METHODS:
                aa,bb=allsets[(t,a)],allsets[(t,b)];overlaps.append({'target':t,'method_a':a,'method_b':b,'shared':len(aa&bb),'jaccard':len(aa&bb)/len(aa|bb)})
    savecsv(OUT/'route_overlap.csv',overlaps);write(OUT/'private/sampling_manifest.json',manifest)
    cfg,pools,_=h.load(OUT/'private/sampling_manifest.json');blind_summary=h.blind(cfg,pools,OUT,15,SEED)
    key=read(OUT/'private/blind_key.json')
    for r in key['key']:
        for member in r['sampled_memberships']:
            membership.append({'blind_id':r['blind_id'],'target':r['target'],'smiles':r['smiles'],**{k:v for k,v in member.items() if k!='source_ids'},'source_ids':'|'.join(member['source_ids'])})
    savecsv(OUT/'private/route_mapping.csv',membership)
    expected_memberships=sum(min(15,len(p['unique'])) for p in pools)
    assert len(membership)==expected_memberships
    assert len({(r['target'],r['smiles']) for r in key['key']})==len(key['key'])
    for pool in pools:
        if pool['spec']['stage']=='random_eligible':assert len(pool['unique'])>=15
    rng=random.Random(SEED)
    for pool in pools:
        expected=set(rng.sample(sorted(pool['unique']),min(15,len(pool['unique']))));actual={r['smiles'] for r in membership if r['pool_id']==pool['spec']['pool_id']};assert expected==actual
    assert all(digest(Path(p))==v for p,v in sources.items())
    write(OUT/'source_hashes.json',sources)
    protocol={'seed':SEED,'source':str(SRC),'targets':TARGETS,'methods':METHODS,'random_eligible_per_library':15,'final_per_branch':15,
      'common_eligibility':'Existing numeric_filter_pass only. Same parent-relative descriptor thresholds, integrity rules, new reactive-alert exclusions and curated exact-match exclusion across routes; no Agent ranking.',
      'fingerprint':'Morgan radius=2, bits=2048, chirality=True; Tanimoto','scaffold':'RDKit Murcko including chirality; empty scaffold counted as one class',
      'equal_n':500,'resampling_repeats':20,'independent_generation_runs':1,'metrics_denominator':'Unique chemically intact structures within target/route/stage. Stored invalid structures reported separately.',
      'review_primary_endpoint':'Expert willingness to invest in synthesis/testing: yes fraction, uncertain and no reported separately; random and each final branch analyzed separately.',
      'review_secondary_endpoints':['test priority','meaningful novelty','chemical plausibility','synthesis feasibility','confidence','reviewer agreement'],
      'expert_scores':'pending','causal_knowledge_claim':'not supported by current non-isolated, preselected single-run outputs',
      'validation':[f'{expected_memberships} memberships',f'{len(pools)} pools each up to 15','all final candidates eligible','random sampling replay matches','one blind card per target/structure','all source hashes unchanged']}
    write(OUT/'protocol.json',protocol);write(OUT/'validation.json',{'checks':protocol['validation'],'passed':True,'blind_items':blind_summary['blind_items'],'by_target':dict(Counter(r['target'] for r in key['key']))})
    print(json.dumps(blind_summary),flush=True)

if __name__=='__main__':main()
