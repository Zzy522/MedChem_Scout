from common import *
SPECS={
'nlrp3':[
('*NC(=O)N(CC(=O)Nc1c2c(cc3c1CCC3)CCC2)C*','在保持起点主要连接框架下探索活性维持、极性与构象平衡。'),
('*S(=O)(=O)Nc1ccc2oc(N(Cc3cc(Cl)ccc3O*)C(=O)Cc3ccc(F)cc3)nc2c1','探索降低分子量和柔性、控制脂溶性的外围取代变化。'),
('*OC(=O)c1coc(-c2ccc3[nH]cc(S(=O)(=O)*)c3c2)c1','探索活性改善及极性平衡，避免过度增加分子量。'),
('O=C(Nc1ccc(*)cc1)Nc1cc(F)cc(*)c1','在保留二芳基脲框架下探索降低脂溶性及活性维持。'),
('*Oc1ccc(N2C(=O)/C(=C\\c3ccccc3*)SC2=S)cc1','探索外围取代对性质与活性维持的影响，关注继承核心的结构警示。')],
'gspt1':[
('*OC(=O)c1nc(NC(=O)Cn2cnc(C)c(C)c2=O)sc1CC*','保持非IMiD主要框架，探索降解能力与性质平衡。'),
('O=C1CCC(N2C(=O)c3ccc(NS(=O)(=O)c4ccccc4O*)cc3C2=O)C(=O)N1','保持主要框架，探索外围取代的极性与降解能力平衡。'),
('*C(NC(=O)Nc1ccc(*)c(Cl)c1)c1ccc2nnn(C3CCC(=O)NC3=O)c(=O)c2c1','探索外围修饰以改善代谢稳定性和暴露，同时保持降解相关结构。'),
('*N(C)Cc1cc(NC(=O)CCc2ccc3c(c2)C(=O)N(C2CCC(=O)NC2=O)C3)cc(Cl)c1*','探索降低侧链柔性和改善暴露的机会，同时保持降解相关框架。'),
('*c1ccc(NC(=O)NCc2cccc(C(=O)NC3CCC(=O)NC3=O)c2)cc1*','探索外围取代以改善性质和代谢稳定性，同时保持降解相关框架。')]
}
DISPLAY_NAMES={'nlrp3':['B6','D12','19g (indole series)','LMT2368','CSC-6'],
 'gspt1':['4a / KMG-1068','SJ6986 (6)','TD-522 (34f)','9q','XYD113']}
def qbrief(q):
    return {k:q.get(k) for k in ['observation_id','molecule_ids','field','value','unit','target','system','time','method','missing_conditions','evidence_ids','article_id']}
def dbrief(d):
    return {k:d.get(k) for k in ['statement_id','observation_id','molecule_ids','labels','statement','design_summary','evidence_ids','article_id']}
def main():
    ts=[]; manifests=[]
    for target in SPECS:
        lib=read(SOURCE/target/'library/curated_knowledge.json');sel=read(SOURCE/target/'selection/selected_molecules.json')['selections']
        cm={c['molecule_id']:c for c in lib['compounds']};q=lib['quantitative_data'];ds=lib['design_knowledge'];fps=[fp(Chem.MolFromSmiles(c['smiles'])) for c in lib['compounds']]
        for n,(c,(template,goal)) in enumerate(zip(sel,SPECS[target]),1):
            core,anchors=core_info(template);parent=canonical(c['smiles']);assert Chem.MolFromSmiles(parent).HasSubstructMatch(core,useChirality=True)
            task={'id':c['molecule_id'],'target':target,'name':DISPLAY_NAMES[target][n-1],'parent_smiles':parent,'template':template,
              'site_count':len(anchors),'goal':goal,'parent_properties':properties(parent),'ordinal':n,
              'constraints':'仅在星号连接位点用单连接片段修饰；保留其余原子、键及既有立体信息；原来未指定的立体中心保持未指定。'}
            sims=DataStructs.BulkTanimotoSimilarity(fp(Chem.MolFromSmiles(parent)),fps)
            ranked=sorted(zip(sims,lib['compounds']),key=lambda x:(x[1]['molecule_id']==c['molecule_id'],x[0]),reverse=True)
            # Same retrieval for D and E: instances are numeric fields only, without SAR prose.
            analogues=[]
            for sim,a in ranked:
                aq=[qbrief(x) for x in q if a['molecule_id'] in x.get('molecule_ids',[])]
                if aq:analogues.append({'molecule_id':a['molecule_id'],'aliases':a['aliases'],'smiles':a['smiles'],'similarity':round(sim,4),'measurements':aq[:6]})
                if len(analogues)>=18:break
            mids={c['molecule_id']}|{a['molecule_id'] for a in analogues[:10]}
            design=[dbrief(x) for x in ds if mids.intersection(x.get('molecule_ids',[]))]
            design.sort(key=lambda x:c['molecule_id'] not in x.get('molecule_ids',[]))
            save(OUT/'inputs'/f'{task["id"]}_D.json',analogues)
            save(OUT/'inputs'/f'{task["id"]}_E.json',{'instances':analogues,'sar':design[:25]})
            # Original selected evidence preserved for final full-knowledge review.
            save(OUT/'inputs'/f'{task["id"]}_full.json',{'selection':c,'related_design':design})
            ts.append(task)
        for p in [SOURCE/target/'library/curated_knowledge.json',SOURCE/target/'selection/selected_molecules.json']:
            manifests.append({'path':str(p),'sha256':digest(p)})
    save(OUT/'inputs/tasks.json',ts)
    save(OUT/'protocol.json',{'schema':'medchem-design-benchmark/1.0','targets':['nlrp3','gspt1'],'methods':NAMES,
      'max_unique_pool':1000,'minimum_pool':100,'max_raw_attempts_neural_per_parent':4000,'max_llm_batches_per_parent':16,
      'llm_batch_size':30,'initial_branch_cap':50,'final_branch_cap':15,'seed':20261015,
      'hybrid':'independent seeds; 100 unique per generator per parent; overflow replacements remain recorded',
      'early_stop':'After >=20 valid unique per parent, 3 consecutive batches with <10% new-valid yield and <10% new decoration-fragment yield; or raw attempt ceiling. Record shortfalls.',
      'initial_evaluation':'common numeric chemistry rules plus blinded LLM assessment without project instances/SAR',
      'final_evaluation':'blinded LLM with retrieval over complete target curated library; per-parent full linked design evidence and candidate nearest measured analogues',
      'knowledge_policy':'No SAR literature re-review; incomplete assay conditions retained; no inferred numeric labels; no learned activity/ADMET screening models',
      'source_inputs':manifests})
    emit({'tasks':len(ts),'templates':[{'parent':t['name'],'sites':t['site_count']} for t in ts]})
if __name__=='__main__':main()
