"""Unblinded review and shared-coordinate chemical-space figures; existing molecules only."""
import os
os.environ.setdefault('MPLBACKEND','Agg')
import sys,json,csv,hashlib,random,shutil,zipfile
from pathlib import Path
from collections import Counter,defaultdict
import numpy as np
from rdkit import Chem,DataStructs
from rdkit.Chem import Draw,rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.decomposition import PCA
from sklearn.manifold import TSNE
from sklearn.neighbors import NearestNeighbors
from threadpoolctl import threadpool_limits
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import common
ROOT=Path(__file__).resolve().parents[2];SRC=ROOT/'outputs/design_expansion_20261016';EV=ROOT/'outputs/design_evaluation_20261016';OUT=EV/'strategy_and_space'
METHODS=['A','B1','B2','B3','C','D','E','F'];TARGETS=['nlrp3','gspt1'];SEED=20261016
STAGES=['generated','eligible','initial_novelty','initial_activity','final_novelty','final_activity']
LABELS=['Generated (intact)','Common filter','Initial novelty','Initial activity hypothesis','Final novelty','Final activity hypothesis']
COLORS=['#64748b','#2563eb','#0891b2','#9333ea','#e5a000','#c64232','#21844f','#d14488']
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def write(p,d):p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(d,ensure_ascii=False,indent=2),encoding='utf-8')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def canon(s):
    m=Chem.MolFromSmiles(s)
    if m is None or len(Chem.GetMolFrags(m))!=1 or any(a.GetAtomicNum()==0 or a.GetNumRadicalElectrons() for a in m.GetAtoms()):return None
    for a in m.GetAtoms():a.SetAtomMapNum(0)
    return Chem.MolToSmiles(m,isomericSmiles=True)
def csvwrite(p,rs):
    with p.open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.DictWriter(f,fieldnames=list(rs[0]));w.writeheader();w.writerows(rs)

def route_review():
    text=(EV/'public/review.html').read_text(encoding='utf-8');data=json.loads(text.split('const DATA=',1)[1].split(",TOKEN='",1)[0]);key=read(EV/'private/blind_key.json');maps={r['blind_id']:r['sampled_memberships'] for r in key['key']}
    for r in data['molecules']:r['memberships']=maps[r['blind_id']]
    data['brief']=f"非盲评：与本版本专家盲评页相同的 {len(data['molecules'])} 个结构、{sum(len(r['memberships']) for r in data['molecules'])} 条抽样归属。可按路线与抽样分组查看；同一分子评分按结构保存。正式盲评请使用同版本公开包。"
    template=(ROOT/'scripts/design_benchmark/blind_review_template.html').read_text(encoding='utf-8')
    template=template.replace('分子专家盲评','分策略专家评审（非盲评）').replace('本页仅包含匿名结构、统一描述符与空白评审表。','本页包含路线和抽样归属，属于非盲评材料；与盲评评分分开保存。')
    options=''.join(f'<option value="{m}">{m}</option>' for m in METHODS)
    template=template.replace('<label>显示 <select id="filter">','<label>路线 <select id="method"><option value="">全部路线</option>'+options+'</select></label><label>抽样分组 <select id="stratum"><option value="">全部</option><option value="random_eligible">随机合格候选</option><option value="final_novelty">最终新颖分支</option><option value="final_activity">最终活性假设分支</option></select></label><label>显示 <select id="filter">')
    template=template.replace("KEY='medchem_expert_'+TOKEN","KEY='medchem_unblinded_'+TOKEN")
    template=template.replace("'confidence','reason'];","'confidence','reason','source_methods','sample_strata'];")
    template=template.replace("(!q||r.blind_id.toLowerCase().includes(q))", "(!q||r.blind_id.toLowerCase().includes(q))&&r.memberships.some(m=>(!$('method').value||m.method===$('method').value)&&(!$('stratum').value||m.stage===$('stratum').value))")
    template=template.replace('<div class="structure">${r.svg}</div>','<p class="muted">${r.memberships.map(m=>esc(m.method)+" · "+({random_eligible:"随机合格候选",final_novelty:"最终新颖分支",final_activity:"最终活性假设分支"}[m.stage]||esc(m.stage))).join("；")}</p><div class="structure">${r.svg}</div>')
    template=template.replace("['target','filter']","['target','filter','method','stratum']")
    template=template.replace("k==='reviewer_id'?safe(who)","k==='source_methods'?[...new Set(r.memberships.map(m=>m.method))].join('|'):k==='sample_strata'?r.memberships.map(m=>m.method+':'+m.stage).join('|'):k==='reviewer_id'?safe(who)")
    template=template.replace('评分由', '评分由').replace('loadReviewer();\n</script>',"loadReviewer();const requested=new URLSearchParams(location.search).get('blind_id');if(requested){$('search').value=requested;render()}\n</script>")
    token=hashlib.sha256(json.dumps(data,sort_keys=True).encode()).hexdigest()[:16]
    (OUT/'review_by_strategy.html').write_text(template.replace('__DATA__',json.dumps(data,ensure_ascii=False).replace('</','<\\/')).replace('__TOKEN__',token),encoding='utf-8')
    return {(r['target'],r['smiles']):r['blind_id'] for r in data['molecules']}

def core_audit(tasks):
    audit=[];examples=[]
    for target in TARGETS:
        for method in METHODS:
            rows=read(SRC/target/method/'calculated.json');ss={canon(r['smiles']):r for r in rows};ss.pop(None,None)
            for stage in ['generated','eligible']:
                rs=[r for r in ss.values() if stage=='generated' or r['numeric_filter_pass']]
                sc=set();generic=set();fixed=0;statuses=Counter()
                for r in rs:
                    m=Chem.MolFromSmiles(r['smiles']);sm=MurckoScaffold.GetScaffoldForMol(m);sc.add(Chem.MolToSmiles(sm,isomericSmiles=True))
                    generic.add(Chem.MolToSmiles(MurckoScaffold.MakeScaffoldGeneric(sm),isomericSmiles=False))
                    _,status=common.validate(r['smiles'],tasks[r['parent_id']]);fixed+=int(status=='valid');statuses[status]+=1
                audit.append({'target':target,'method':method,'stage':stage,'n':len(rs),'murcko_scaffolds':len(sc),'generic_topologies':len(generic),'fixed_template_conforming':fixed,'fixed_template_nonconforming':len(rs)-fixed,'designed_template_count':len({r.get('design_template') or tasks[r['parent_id']]['template'] for r in rs}),'status_counts':dict(statuses)})
            if target=='nlrp3' and method=='A':
                rs=[r for r in ss.values() if r['numeric_filter_pass'] and r['parent_name']=='B6'];seen=set()
                for r in sorted(rs,key=lambda r:(r['properties']['rings'],r['smiles'])):
                    n=r['properties']['rings']
                    if n in seen:continue
                    seen.add(n);examples.append(r)
                    if len(examples)==3:break
    write(OUT/'scaffold_audit.json',audit);csvwrite(OUT/'scaffold_audit.csv',[{k:v for k,v in r.items() if k!='status_counts'} for r in audit])
    mols=[];leg=[];high=[];core,_=common.core_info(tasks[examples[0]['parent_id']]['template'])
    for r in examples:
        m=Chem.MolFromSmiles(r['smiles']);sc=MurckoScaffold.GetScaffoldForMol(m);mols.extend([m,sc]);leg.extend([f"A / B6 / {r['id'][:8]} / {r['properties']['rings']} rings",'Corresponding Murcko scaffold']);high.extend([list(m.GetSubstructMatch(core)),[]])
    Draw.MolsToGridImage(mols,molsPerRow=2,subImgSize=(650,300),legends=leg,highlightAtomLists=high).save(str(OUT/'A_same_core_different_scaffolds.png'))
    write(OUT/'scaffold_examples.json',examples)
    return audit

def main():
    OUT.mkdir(parents=True,exist_ok=True);(OUT/'figures').mkdir(exist_ok=True)
    before={str(p):sha(p) for p in [EV/'public/review.html',EV/'public/review_form.csv',EV/'expert_review_public.zip',EV/'private/blind_key.json']}
    tasks={t['id']:t for t in read(SRC/'inputs/tasks.json')};blind=route_review();audit=core_audit(tasks);print('Route review and scaffold audit complete',flush=True)
    fpgen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048,includeChirality=True)
    payload={'methods':METHODS,'stages':STAGES,'colors':COLORS,'targets':{}};provenance={};stagecounts=[];sourcehashes={}
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    for target in TARGETS:
        points={}
        def point(s):return points.setdefault(s,{'id':hashlib.sha256((target+'|'+s).encode()).hexdigest()[:16],'smiles':s,'reference':False,'start':[],'entries':[],'blind_id':blind.get((target,s))})
        for method in METHODS:
            base=SRC/target/method
            for name in ['calculated.json','initial_results.json','full_results.json']:sourcehashes[str(base/name)]=sha(base/name)
            raw=read(base/'calculated.json');initial=read(base/'initial_results.json');final=read(base/'full_results.json')
            pools={f'{stage}_{b}':{canon(r['smiles']) for r in src[b]} for stage,src in [('initial',initial),('final',final)] for b in ['novelty','activity']}
            allss={canon(r['smiles']) for r in raw};allss.discard(None)
            eligible={canon(r['smiles']) for r in raw if r['numeric_filter_pass']};eligible.discard(None)
            assert all(s in allss for ss in pools.values() for s in ss)
            assert all(ss<=eligible for ss in pools.values())
            # The full-knowledge branch can be reallocated from the union of both initial branches.
            assert (pools['final_novelty']|pools['final_activity']) <= (pools['initial_novelty']|pools['initial_activity'])
            for r in raw:
                s=canon(r['smiles'])
                if s is None:continue
                stages=['generated']+(['eligible'] if r['numeric_filter_pass'] else [])+[k for k,v in pools.items() if s in v]
                point(s)['entries'].append({'method':method,'source_id':r['id'],'parent':r['parent_name'],'stages':stages})
            for stage in STAGES:
                n=len(allss) if stage=='generated' else len(eligible) if stage=='eligible' else len(pools[stage])
                stagecounts.append({'target':target,'method':method,'stage':stage,'n':n,'stored_n':len(raw),'excluded_integrity_n':len(raw)-len(allss)})
        rp=ROOT/f'outputs/curated_design_20261015/{target}/library/curated_knowledge.json';sourcehashes[str(rp)]=sha(rp)
        for r in read(rp)['compounds']:
            s=canon(r['smiles'])
            if s:point(s)['reference']=True
        for task in tasks.values():
            if task['target']==target:point(canon(task['parent_smiles']))['start'].append(task['name'])
        ss=sorted(points);ps=[points[s] for s in ss];fps=[fpgen.GetFingerprint(Chem.MolFromSmiles(s)) for s in ss];n=len(ps)
        x=np.empty((n,2048),dtype=np.float32)
        for i,f in enumerate(fps):DataStructs.ConvertToNumpyArray(f,x[i])
        print(f'{target}: fitting PCA and Tanimoto t-SNE on {n} unique structures',flush=True)
        with threadpool_limits(limits=4):
            pca=PCA(n_components=2,svd_solver='randomized',iterated_power=7,random_state=SEED);pc=pca.fit_transform(x)
            distance=np.zeros((n,n),dtype=np.float32)
            for i in range(1,n):
                d=1-np.array(DataStructs.BulkTanimotoSimilarity(fps[i],fps[:i]),dtype=np.float32);distance[i,:i]=d;distance[:i,i]=d
            tsne=TSNE(n_components=2,metric='precomputed',init='random',perplexity=40,learning_rate='auto',max_iter=1000,random_state=SEED,method='barnes_hut',n_jobs=4)
            ts=tsne.fit_transform(distance)
        distself=distance.copy();np.fill_diagonal(distself,np.inf);trueknn=np.argpartition(distself,15,axis=1)[:,:15]
        recalls={}
        for name,xy in [('PCA',pc),('tSNE',ts)]:
            ids=NearestNeighbors(n_neighbors=16).fit(xy).kneighbors(xy,return_distance=False)
            recalls[name]=float(np.mean([len(set(trueknn[i])&set(j for j in ids[i] if j!=i))/15 for i in range(n)]))
        del distance,distself
        for i,p in enumerate(ps):p['pca']=[round(float(v),6) for v in pc[i]];p['tsne']=[round(float(v),6) for v in ts[i]]
        bounds={name:bounds_xy(xy) for name,xy in [('pca',pc),('tsne',ts)]}
        provenance[target]={'joint_unique_n':n,'reference_n':sum(p['reference'] for p in ps),'generated_unique_n':sum(bool(p['entries']) for p in ps),'pca_explained_variance_ratio':pca.explained_variance_ratio_.tolist(),'tsne_perplexity':40,'tsne_seed':SEED,'tsne_iterations':int(tsne.n_iter_),'tsne_kl_divergence':float(tsne.kl_divergence_),'knn15_recall_vs_Tanimoto':recalls,'bounds':bounds}
        payload['targets'][target]={'points':ps,'bounds':bounds,'meta':provenance[target]}
        np.savez_compressed(OUT/f'{target}_coordinates.npz',smiles=np.array(ss),pca=pc,tsne=ts,pca_components=pca.components_,pca_mean=pca.mean_)
        csvwrite(OUT/f'{target}_coordinates.csv',[{'id':p['id'],'smiles':p['smiles'],'pca_x':p['pca'][0],'pca_y':p['pca'][1],'tsne_x':p['tsne'][0],'tsne_y':p['tsne'][1],'reference':p['reference'],'starting_point':'|'.join(p['start']),'methods':'|'.join(e['method'] for e in p['entries'])} for p in ps])
        for name,xy in [('pca',pc),('tsne',ts)]:
            for stage in ['generated','eligible','final_novelty','final_activity']:
                cols=3 if len(METHODS)==9 else 4
                fig,axes=plt.subplots((len(METHODS)+cols-1)//cols,cols,figsize=(16,12 if len(METHODS)==9 else 8),sharex=True,sharey=True)
                for ax,method,color in zip(axes.flat,METHODS,COLORS):panel(ax,ps,xy,method,stage,color,bounds[name])
                extra=f'PC1 {100*pca.explained_variance_ratio_[0]:.1f}%, PC2 {100*pca.explained_variance_ratio_[1]:.1f}%' if name=='pca' else 'Tanimoto distance; perplexity 40'
                fig.suptitle(f'{target.upper()} | {name.upper()} | {stage} | {extra}',fontsize=16)
                fig.text(.5,.015,'Grey: all generated structures; black x: curated knowledge; black triangles: starting points. Shared coordinates and limits within target.',ha='center',fontsize=9)
                fig.tight_layout(rect=(0,.04,1,.95));savefig(fig,f'{target}_{name}_{stage}_routes')
            fig,axes=plt.subplots(len(METHODS),6,figsize=(22,3*len(METHODS)),sharex=True,sharey=True)
            for row,(method,color) in enumerate(zip(METHODS,COLORS)):
                for col,(stage,label) in enumerate(zip(STAGES,LABELS)):
                    panel(axes[row,col],ps,xy,method,stage,color,bounds[name],background_route=True,refs=False)
                    axes[row,col].set_title(f'{method} | {label}\nn={count(ps,method,stage)}',fontsize=10)
            fig.suptitle(f'{target.upper()} | {name.upper()} | Screening stages in fixed coordinates',fontsize=18)
            fig.text(.5,.012,'Grey: original route pool. Novelty and activity are parallel branches. Final selections stay within the corresponding initial branch.',ha='center',fontsize=11)
            fig.tight_layout(rect=(0,.03,1,.97));savefig(fig,f'{target}_{name}_screening_grid')
        print(f'{target}: figures complete; PCA variance={sum(pca.explained_variance_ratio_):.3f}',flush=True)
    write(OUT/'space_data.json',payload);write(OUT/'embedding_protocol.json',{'representation':'Morgan radius2, 2048 bits, chirality=True','pca':'centered binary fingerprints; not property PCA','tsne':'precomputed 1-Tanimoto; 1000 max iterations; seed=20261016; perplexity=40','fit_scope':'Per target: union of all chemically intact generated structures, curated structures and five starting points. Exact structures deduplicated once across routes. All stage panels reuse coordinates and axes. Targets are fitted independently.','excluded':'19 radical/integrity-invalid source records omitted; no replacement','interpretation':'2D distances, cluster areas and empty areas do not establish chemical novelty, density, potency or superiority. Use original-fingerprint metrics. PCA variance and kNN recall quantify projection loss.','targets':provenance})
    csvwrite(OUT/'stage_counts.csv',stagecounts)
    csvwrite(OUT/'space_memberships.csv',[{'target':t,'id':p['id'],'method':e['method'],'source_id':e['source_id'],'parent':e['parent'],'stages':'|'.join(e['stages'])} for t,d in payload['targets'].items() for p in d['points'] for e in p['entries']])
    template=(ROOT/'scripts/design_benchmark/chemical_space_template.html').read_text(encoding='utf-8')
    (OUT/'chemical_space.html').write_text(template.replace('__DATA__',json.dumps(payload,ensure_ascii=False,separators=(',',':')).replace('</','<\\/')),encoding='utf-8')
    for p,h in before.items():assert sha(Path(p))==h
    for p,h in sourcehashes.items():assert sha(Path(p))==h
    write(OUT/'source_hashes.json',{**sourcehashes,**before})
    reviewkey=read(EV/'private/blind_key.json')['key']
    write(OUT/'validation.json',{'original_blind_files_unchanged':True,'all_stage_members_present':True,'final_is_subset_of_initial_union':True,'finite_coordinates':all(np.isfinite(p['pca']+p['tsne']).all() for d in payload['targets'].values() for p in d['points']),'review_items':len(reviewkey),'review_memberships':sum(len(x['sampled_memberships']) for x in reviewkey),'stage_views':len(TARGETS)*len(METHODS)*len(STAGES),'figure_files':len(list((OUT/'figures').glob('*')))})
    print('All artifacts complete',flush=True)

def bounds_xy(xy):
    lo=xy.min(axis=0);hi=xy.max(axis=0);pad=(hi-lo)*.06
    return [float(lo[0]-pad[0]),float(hi[0]+pad[0]),float(lo[1]-pad[1]),float(hi[1]+pad[1])]
def selected(p,method,stage):return any(e['method']==method and stage in e['stages'] for e in p['entries'])
def count(ps,method,stage):return sum(selected(p,method,stage) for p in ps)
def panel(ax,ps,xy,method,stage,color,bounds,background_route=False,refs=True):
    bg=np.array([selected(p,method,'generated') if background_route else bool(p['entries']) for p in ps]);fg=np.array([selected(p,method,stage) for p in ps]);ref=np.array([p['reference'] for p in ps]);start=np.array([bool(p['start']) for p in ps])
    ax.scatter(xy[bg,0],xy[bg,1],s=3,c='#c9ced4',alpha=.4,rasterized=True,linewidths=0)
    ax.scatter(xy[fg,0],xy[fg,1],s=20 if stage.startswith('final') else 8,c=color,alpha=.85 if stage.startswith('final') else .65,linewidths=0,rasterized=True)
    if refs:ax.scatter(xy[ref,0],xy[ref,1],s=8,c='#27313b',marker='x',alpha=.38,linewidths=.45,rasterized=True);ax.scatter(xy[start,0],xy[start,1],s=35,c='black',marker='^',linewidths=.4)
    ax.set_xlim(bounds[:2]);ax.set_ylim(bounds[2:]);ax.set_title(f'{method} | n={fg.sum()}');ax.set_xticks([]);ax.set_yticks([])
def savefig(fig,name):
    fig.savefig(OUT/'figures'/f'{name}.png',dpi=150,facecolor='white');fig.savefig(OUT/'figures'/f'{name}.pdf',facecolor='white');plt.close(fig)
if __name__=='__main__':main()
