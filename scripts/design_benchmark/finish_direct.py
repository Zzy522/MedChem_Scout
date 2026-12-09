"""Local end-to-end validation, figures, counts and comparison summaries."""
from common import *
from rdkit.Chem import Draw
from statistics import mean
import itertools
def main():
    totals=Counter();poolrows=[];overlap=[];ts={t['id']:t for t in tasks()}
    for target in ['nlrp3','gspt1']:
        pics=[];labels=[];sets={stage:{} for stage in ['generation','initial','full']}
        for method in METHODS:
            g=read(pool_path(target,method));totals['generated_records']+=len(g['rows']);sets['generation'][method]={r['id'] for r in g['rows']}
            pool={'target':target,'method':method,'generated':len(g['rows'])}
            for stage,cap in [('initial',50),('full',15)]:
                data=read(OUT/target/method/f'{stage}_results.json');rs=list({r['id']:r for r in data['novelty']+data['activity']}.values())
                sets[stage][method]={r['id'] for r in rs};pool[stage+'_union']=len(rs);pool[stage+'_branch_overlap']=data['branch_overlap']
                for branch in ['novelty','activity']:
                    pool[stage+'_'+branch]=len(data[branch]);totals[stage+'_branch_records']+=len(data[branch])
                    assert len(data[branch])<=cap
                assert all(r['numeric_filter_pass'] for r in rs)
                assert all(not any(a.GetNumRadicalElectrons() for a in Chem.MolFromSmiles(r['smiles']).GetAtoms()) for r in rs)
                if stage=='full':
                    pool['full_mean_activity_parent_similarity']=round(mean(r['parent_similarity'] for r in data['activity']),4)
                    pool['full_mean_novelty_distance']=round(mean(1-r['nearest_similarity'] for r in data['novelty']),4)
                    for t in [t for t in tasks() if t['target']==target]:
                        r=next((r for r in data['activity'] if r['parent_id']==t['id']),None)
                        if r:pics.append(Chem.MolFromSmiles(r['smiles']));labels.append(f'{method} / {t["name"]}\n{r["id"][:10]}')
            poolrows.append(pool)
        for stage in sets:
            totals[stage+'_unique_across_methods']+=len(set().union(*sets[stage].values()))
            for a,b in itertools.combinations(METHODS,2):
                sa,sb=sets[stage][a],sets[stage][b];overlap.append({'target':target,'stage':stage,'a':a,'b':b,'intersection':len(sa&sb),'jaccard':round(len(sa&sb)/len(sa|sb),4)})
        if pics:Draw.MolsToGridImage(pics,molsPerRow=5,subImgSize=(450,300),legends=labels).save(str(OUT/f'final_structure_audit_{target}.png'))
    save(OUT/'final_counts.json',{'totals':dict(totals),'libraries':poolrows})
    save(OUT/'cross_method_overlap.json',overlap)
    save(OUT/'execution_status.json',{'status':'complete','independent_libraries':14,'initial_branch_libraries':28,'full_branch_libraries':28,
      'external_project_llm_calls':0,'mode':'current_conversation_agent_direct_design_and_local_rule_assisted_review','strict_ablation':False,'counts':dict(totals)})
    protocol=read(OUT/'protocol.json');protocol['methods']=NAMES;protocol['external_llm_enabled']=False;protocol['post_inspection_refinements']=[
      'Exclude radicals, introduced nitrilium and labile heteroatom links uniformly across all sources.',
      'Bound per-parent representation; full branch cap ceil(15/eligible-parent-count)+1.',
      'Do not reward B6 large R3 substitutions or equate polar acyl groups with small hydrophobic groups.',
      'Penalize 9q N-acylation for altered protonatable group; do not assume PK improvement.',
      'Assess existing 2-OCF3 SJ6986 evidence conservatively; current one-site mask necessarily changes that group.']
    protocol['initial_evaluation']='Agent-authored generic chemical rules applied locally; selected structures inspected by the conversation Agent. No independent blind LLM call.'
    protocol['final_evaluation']='Complete curated-library retrieval plus Agent-authored evidence-specific rules, candidate inspection and source-linked reasons. Same policy for every method.'
    protocol['hybrid']='Independent seeds; up to100 unique per generator per parent. Deduplicate union without replacement; source saturation may produce fewer than1000.'
    protocol['direct_proposals_per_parent']=26
    for k in ['max_llm_batches_per_parent','llm_batch_size']:
        if k in protocol:protocol.setdefault('superseded_external_plan',{})[k]=protocol.pop(k)
    save(OUT/'protocol.json',protocol);emit({'counts':dict(totals),'libraries':len(poolrows)})
if __name__=='__main__':main()
