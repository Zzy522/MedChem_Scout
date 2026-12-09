"""Validate direct Agent reviews and describe stability; never choose candidates."""
import json,hashlib,csv,statistics,itertools,zipfile,shutil,html,random
from pathlib import Path
from collections import Counter
from rdkit import Chem,DataStructs
from rdkit.Chem.Scaffolds import MurckoScaffold
import evaluate_current as helper
from finish_f0_evaluation import package_blind
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'outputs/independent_selection_20261016';SRC=ROOT/'outputs/design_F0_20261016/integrated'
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def write(p,x):p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def savecsv(p,rows):p.parent.mkdir(parents=True,exist_ok=True);helper.savecsv(p,rows)
def jac(a,b):return len(a&b)/len(a|b) if a|b else None
def summary(ids,lookup):
    rr=[lookup[i] for i in ids];ms=[Chem.MolFromSmiles(r['smiles']) for r in rr];fps=[helper.h.FP.GetFingerprint(m) for m in ms]
    sims=[s for i in range(1,len(fps)) for s in DataStructs.BulkTanimotoSimilarity(fps[i],fps[:i])]
    return {'n':len(rr),'murcko_scaffolds':len({MurckoScaffold.MurckoScaffoldSmiles(mol=m,includeChirality=True) for m in ms}),'internal_diversity':1-statistics.mean(sims) if sims else None,**{k+'_mean':statistics.mean(r['properties'][k] for r in rr) if rr else None for k in ['mw','clogp','tpsa','rotatable_bonds']},'SA_mean':statistics.mean(r['SA'] for r in rr) if rr else None}
def main():
    for name in ['source_hashes.json','packet_hashes.json']:
        assert all(sha(Path(p))==h for p,h in read(OUT/name).items()),name+' changed'
    mapping=read(OUT/'private/source_mapping.json');poolmap={g['pool_id']:g for g in mapping['pools']};lookup={};ev={}
    for t in ['nlrp3','gspt1']:
        for line in (OUT/'common'/f'{t}_candidates.jsonl').read_text(encoding='utf-8').splitlines():
            r=json.loads(line);lookup[r['candidate_id']]={**r,'target':t}
        ev[t]=read(OUT/'common'/f'{t}_evidence.json')['evidence']
    histories={};selected={};reviews=[];counts=[];reviewhashes={};audit=[]
    idmap={(r['target'],r['source_id']):cid for cid,r in mapping['candidates'].items()}
    for pid,g in poolmap.items():
        old=read(SRC/g['target']/g['method']/'full_results.json')[g['branch']];histories[pid]={idmap[(g['target'],r['id'])] for r in old};assert histories[pid]<=set(g['ids'])
    for rid in ['R1','R2','R3']:
        p=OUT/'reviewers'/rid/'reviews.json';obj=read(p);reviewhashes[str(p)]=sha(p);assert obj['reviewer']==rid
        assert {g['pool_id'] for g in obj['pools']}==set(poolmap) and len(obj['pools'])==8
        access=read(p.parent/'access_log.json');reviewhashes[str(p.parent/'access_log.json')]=sha(p.parent/'access_log.json')
        for g in obj['pools']:
            pid=g['pool_id'];meta=poolmap[pid];aa=g['assessments'];assert len(aa)==50 and len({r['candidate_id'] for r in aa})==50
            assert {r['candidate_id'] for r in aa}==set(meta['ids']);assert g['target']==meta['target'] and g['branch']==meta['branch']
            chosen=[r for r in aa if r['selected']];assert len(chosen)<=15
            assert sorted(r['rank'] for r in chosen)==list(range(1,len(chosen)+1))
            for r in aa:
                assert type(r['selected']) is bool
                assert r['reason'].strip() and r['concern'].strip() and r['confidence'] in ['low','medium','high']
                assert set(r['evidence_ids'])<=set(ev[meta['target']]),(rid,pid,r['candidate_id'],'unknown citation')
                if not r['selected']:assert r.get('rank') is None
                reviews.append({**r,'reviewer':rid,'pool_id':pid,'target':meta['target'],'method':meta['method'],'branch':meta['branch'],'historical_selected':r['candidate_id'] in histories[pid]})
            selected[(pid,rid)]={r['candidate_id'] for r in chosen}
            counts.append({'reviewer':rid,'pool_id':pid,'target':meta['target'],'method':meta['method'],'branch':meta['branch'],'assessed':50,'selected':len(chosen),'unfilled_slots':15-len(chosen),'pool_summary':g.get('pool_summary','')})
        audit.append({'reviewer':rid,'pool_memberships_assessed':400,'unique_candidates':len({r['candidate_id'] for g in obj['pools'] for r in g['assessments']}),'access_log':str(p.parent/'access_log.json')})
    pairs=[];frequency=[];coverage=[];historical=[];stats=[];consensus=[]
    for pid,g in poolmap.items():
        meta={k:g[k] for k in ['pool_id','target','method','branch']};sets=[selected[(pid,r)] for r in ['R1','R2','R3']]
        for i,j in itertools.combinations(range(3),2):
            a,b=sets[i],sets[j];pairs.append({**meta,'reviewer_a':f'R{i+1}','reviewer_b':f'R{j+1}','n_a':len(a),'n_b':len(b),'intersection':len(a&b),'union':len(a|b),'jaccard':jac(a,b)})
        freq=Counter(x for s in sets for x in s)
        for cid in g['ids']:
            frequency.append({**meta,'candidate_id':cid,'selected_count':freq[cid],'selected_by':'|'.join(r for r in ['R1','R2','R3'] if cid in selected[(pid,r)]),'historical_selected':cid in histories[pid],'smiles':lookup[cid]['smiles']})
        cc={cid for cid,n in freq.items() if n>=2};consensus.append({**meta,'candidate_ids':sorted(cc),'definition':'at least two of three; exploratory, uncapped'})
        for rid,s in zip(['R1','R2','R3'],sets):
            coverage.append({**meta,'selection':rid,**summary(s,lookup)})
            historical.append({**meta,'reviewer':rid,'new_n':len(s),'historical_n':len(histories[pid]),'shared':len(s&histories[pid]),'jaccard':jac(s,histories[pid])})
        coverage.append({**meta,'selection':'historical_rules',**summary(histories[pid],lookup)})
        coverage.append({**meta,'selection':'consensus_2of3',**summary(cc,lookup)})
        js=[jac(a,b) for a,b in itertools.combinations(sets,2)];js=[x for x in js if x is not None]
        stats.append({**meta,'R1':len(sets[0]),'R2':len(sets[1]),'R3':len(sets[2]),'mean_pairwise_jaccard':statistics.mean(js) if js else None,'all_three':len(set.intersection(*sets)),'at_least_two':len(cc),'any_run':len(set.union(*sets)),'R1_shared_historical':len(sets[0]&histories[pid]),**{'frequency_'+str(n):sum(freq[c]==n for c in g['ids']) for n in range(4)}})
    for name,rows in [('all_assessments',reviews),('selection_counts',counts),('pairwise_stability',pairs),('selection_frequency',frequency),('selection_coverage',coverage),('historical_overlap',historical),('stability_summary',stats)]:
        write(OUT/f'{name}.json',rows);savecsv(OUT/f'{name}.csv',[{k:('|'.join(v) if isinstance(v,list) else v) for k,v in r.items()} for r in rows])
    write(OUT/'consensus.json',consensus);write(OUT/'review_output_hashes.json',reviewhashes)
    # Export all three selections, without replacing historical lists.
    for rid in ['R1','R2','R3']:
        for pid,g in poolmap.items():
            rr=sorted([r for r in reviews if r['reviewer']==rid and r['pool_id']==pid and r['selected']],key=lambda r:r['rank'])
            rr=[{**r,**mapping['candidates'][r['candidate_id']],'properties':lookup[r['candidate_id']]['properties'],'SA':lookup[r['candidate_id']]['SA']} for r in rr]
            base=OUT/'selections'/rid/g['target']/g['method'];write(base/f'{g["branch"]}.json',rr)
            savecsv(base/f'{g["branch"]}.csv',[{k:(json.dumps(v,ensure_ascii=False) if isinstance(v,(dict,list)) else v) for k,v in r.items()} for r in rr]) if rr else (base/f'{g["branch"]}.csv').write_text('candidate_id,smiles,reason\n',encoding='utf-8-sig')
            w=Chem.SDWriter(str(base/f'{g["branch"]}.sdf'))
            for r in rr:
                m=Chem.MolFromSmiles(r['smiles']);m.SetProp('_Name',r['candidate_id'])
                for k in ['reviewer','target','method','branch','reason','concern']:m.SetProp(k,r[k])
                w.write(m)
            w.close()
            if rr:assert len([m for m in Chem.SDMolSupplier(str(base/f'{g["branch"]}.sdf')) if m])==len(rr)
    # Freeze reviewer outputs before source-aware interpretation. Old source files remain unchanged.
    validation={'passed':True,'reviewers':audit,'assessments':len(reviews),'selected_memberships':sum(r['selected'] for r in reviews),'all_8_pools_assessed_each_run':True,'all_selected_within_corresponding_initial50':True,'caps_and_ranks_valid':True,'citation_ids_exist_in_supplied_target_evidence':True,'citation_semantic_correctness':'not established by ID checks; inspect transfer limitations','all_source_and_packet_hashes_unchanged':True,'independent_generation_runs_added':0,'human_scores':'pending','zero_pools_handling':'empty-empty Jaccard is undefined, not perfect agreement'}
    write(OUT/'validation.json',validation)
    build_expert(mapping,poolmap,lookup,reviews)
    build_organizer(mapping,lookup,ev,reviews,stats,frequency)
    report(stats,counts)
    protocol=read(OUT/'protocol.json');protocol['status']='reviews_completed_analysis_materials_ready';write(OUT/'protocol.json',protocol)
    print(json.dumps({'validation':validation,'expert':read(OUT/'expert_package/summary.json')},ensure_ascii=False))

def build_expert(mapping,poolmap,lookup,reviews):
    dest=OUT/'expert_package';assert not (dest/'private/blind_key.json').exists(),'Do not replace issued blind IDs.'
    previous=read(ROOT/'outputs/design_F0_20261016/evaluation/pair_review/private/blind_key.json')
    cfg={'study_id':'independent_selection_20261016_primary','brief':'分别评价 NLRP3 抑制剂和 GSPT1 降解剂候选。结构与计算描述符之外没有新候选实验活性。请独立评价是否值得投入合成/测试、化学合理性、有意义的新颖性、机制合理性和合成可行性；CRBN 结合不等于 GSPT1 降解。未知项可留空。如认出结构或系列，请在理由中说明。','pools':[]}
    for target in ['nlrp3','gspt1']:
        for method in ['F0','F']:
            rr=[{'id':r['blind_id'],'smiles':r['smiles']} for r in previous['key'] if r['target']==target and any(m['method']==method and m['stage']=='random_eligible' for m in r['sampled_memberships'])];assert len(rr)==15
            add_pool(cfg,dest,target,method,'frozen_random_eligible',rr)
            old=read(SRC/target/method/'full_results.json')
            for branch in ['novelty','activity']:
                add_pool(cfg,dest,target,method,'historical_'+branch,old[branch])
                rs=[{**r,'smiles':lookup[r['candidate_id']]['smiles'],'id':r['candidate_id']} for r in reviews if r['reviewer']=='R1' and r['target']==target and r['method']==method and r['branch']==branch and r['selected']]
                add_pool(cfg,dest,target,method,'LLM_R1_'+branch,rs)
    write(dest/'private/sampling_manifest.json',cfg)
    c,p,_=helper.h.load(dest/'private/sampling_manifest.json');helper.h.blind(c,p,dest,15,202610163)
    meta=package_blind(dest,'S3');meta['strata']='frozen random15; historical final15 each branch; primary R1 final<=15 each branch';meta['human_ratings']='pending';meta['R2_R3_not_in_primary_expert_package']=True;write(dest/'summary.json',meta)
    # Add the prespecified optional mechanism assessment without exposing Agent judgments.
    pp=dest/'public/review.html';text=pp.read_text(encoding='utf-8').replace("'plausibility','synthesis'","'plausibility','mechanism','synthesis'").replace("['plausibility','化学合理性'],","['plausibility','化学合理性'],['mechanism','靶点/降解机制合理性（可留空）'],").replace('四个维度均为','五个维度均为');pp.write_text(text,encoding='utf-8')
    with (dest/'public/review_form.csv').open(encoding='utf-8-sig',newline='') as f:forms=list(csv.DictReader(f))
    for r in forms:r['mechanism']=''
    savecsv(dest/'public/review_form.csv',forms)
    with zipfile.ZipFile(dest/'expert_review_public.zip','w',zipfile.ZIP_DEFLATED) as z:
        for p in sorted((dest/'public').iterdir()):z.write(p,p.name)
    # Verify the random sample exactly reuses the previously frozen structures.
    key=read(dest/'private/blind_key.json')
    for t in ['nlrp3','gspt1']:
        for m in ['F0','F']:
            old={r['smiles'] for r in previous['key'] if r['target']==t and any(x['method']==m and x['stage']=='random_eligible' for x in r['sampled_memberships'])}
            new={r['smiles'] for r in key['key'] if r['target']==t and any(x['method']==m and x['stage']=='frozen_random_eligible' for x in r['sampled_memberships'])};assert old==new
def add_pool(cfg,dest,t,m,stage,rows):
    p=dest/'private/sampling_inputs'/f'{t}_{m}_{stage}.json';write(p,[{'id':r.get('id',r.get('candidate_id')),'smiles':r['smiles']} for r in rows]);cfg['pools'].append({'pool_id':f'{t}_{m}_{stage}','target':t,'method':m,'stage':stage,'replicate':'R1' if stage.startswith('LLM') else 'historical','path':str(p),'rows_key':''})
def build_organizer(mapping,lookup,ev,reviews,stats,frequency):
    freqs={(r['pool_id'],r['candidate_id']):r['selected_count'] for r in frequency}
    mols={cid:{**r,'svg':helper.h.svg(r['smiles'])} for cid,r in lookup.items()}
    data={'molecules':mols,'assessments':[{**r,'frequency':freqs[(r['pool_id'],r['candidate_id'])]} for r in reviews],'summary':stats,'evidence':ev}
    tpl=(ROOT/'scripts/design_benchmark/independent_review_template.html').read_text(encoding='utf-8')
    (OUT/'selection_review.html').write_text(tpl.replace('__DATA__',json.dumps(data,ensure_ascii=False,separators=(',',':')).replace('</','<\\/')),encoding='utf-8')
def report(stats,counts):
    meta=read(OUT/'expert_package/summary.json');headers=['靶点','生成组','分支','R1','R2','R3','平均Jaccard','3/3入选','≥2/3入选','R1与原规则共同入选']
    rows=[[r['target'].upper(),r['method'],r['branch'],r['R1'],r['R2'],r['R3'],round(r['mean_pairwise_jaccard'],3) if r['mean_pairwise_jaccard'] is not None else '未定义',r['all_three'],r['at_least_two'],r['R1_shared_historical']] for r in stats]
    text=['# 三次独立分子复筛：执行报告','','已完成三个不继承聊天历史的 Agent 评审。每轮审阅相同的八个初筛池：400 条候选归属、382 个不同结构。每池最多选 15 个，不强制补齐；每条归属均保留入选或未入选理由、顾虑、信心和证据引用。未重新生成分子，历史规则名单保留。','','| '+' | '.join(headers)+' |','|'+'|'.join(['---']*len(headers))+'|']
    text+=['| '+' | '.join(map(str,r))+' |' for r in rows]
    text+=['','Jaccard = 共同入选数 / 两名单并集数。空名单与空名单记为未定义，不能算完美一致。名单大小可能不同，须同时看数量与重合；没有预设“合格稳定性”阈值。','',f'三轮共入选 {sum(r["selected"] for r in counts)} 条归属。R1 是事先指定的主要新名单；R2/R3 用于稳定性分析，≥2/3 的共识名单仅探索性展示，不替换主要名单。','', '**本轮能回答**：同一候选池和证据条件下，独立 Agent 的选择是否一致、哪些分子持续被认可、哪些方向存在分歧，以及新判断与原规则的差异。稳定不等于正确；入选多、重合高或引用多都不证明生物活性更强。','', '**比较边界**：三个上下文互不共享意见，并非三个独立训练模型或三位真人专家。相同继承模型、相同核心要求与证据，显示顺序随机；不能固定底层模型快照及实际推理量。文件隔离是访问约定和留痕，不是操作系统强制隔离。初筛50来自历史规则，结论受该预选择限制。F0/F历史生成预算等差异继续存在，不能因此因果证明知识库提升设计质量。','', '**知识使用**：两组复筛都使用相同检索政策。证据范围为候选最近四个已知结构及五个共同起点；每个参考结构最多四条定量、三条设计记录（按记录ID排序），不是读取全部精品库。保留实验条件和证据范围，不重核SAR，不将参考活性转移给新分子。引用ID检查只证明来源存在，不证明语义适用。','',f'**新专家盲评包**：{meta["memberships"]} 条来源归属、去重 {meta["structures"]} 个结构。包含原冻结随机样本、历史规则最终名单和 R1 新名单；R2/R3 与共识不进入主要评审包。所有真人评分为空。重复结构只显示一次，不同来源归属单独保存。','', '**下一步由专家完成**：至少三位相关专家独立评审，主终点为是否愿意投入合成/测试。分别比较随机候选、历史规则最终候选、R1新最终候选；不要混成一个总分。共享结构/类似系列具有相关性，不当成独立样本。之后用合成与匹配实验验证。','', '**文件**：`selection_review.html` 查看所有三轮判断、结构、证据和0/3–3/3频次；`expert_package/expert_review_public.zip` 发给专家；`expert_package/private/route_mapping.csv` 仅组织者保存；`selections/` 为三轮逐路线JSON/CSV/SDF；`pairwise_stability.csv`、`historical_overlap.csv` 和 `selection_coverage.csv` 为统计。','']
    (OUT/'report.md').write_text('\n'.join(text),encoding='utf-8')
    def tab():return '<table><tr>'+''.join('<th>'+html.escape(x)+'</th>' for x in headers)+'</tr>'+''.join('<tr>'+''.join('<td>'+html.escape(str(x))+'</td>' for x in r)+'</tr>' for r in rows)+'</table>'
    body='<h1>三次独立分子复筛</h1><p>三个独立上下文 · 八个冻结候选池 · 每轮400条判断 · 每池最多15个。R1为预设主要名单；R2/R3检验稳定性。真人专家尚未评分。</p><p><a href="selection_review.html">查看全部结构与逐分子判断</a> · <a href="expert_package/expert_review_public.zip">下载专家盲评包</a> · <a href="report.md">完整简报</a></p><div class="scroll">'+tab()+'</div><p>名单一致性不等于选择正确；本轮不能证明实际活性或知识库的因果贡献。初筛规则预选择、历史生成预算及模型快照限制仍然存在。</p><p>共识名单≥2/3入选仅供探索，数量不强行限制为15；不挑最好的一次。</p>'
    (OUT/'index.html').write_text('<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>三次独立复筛报告</title><style>body{font:16px/1.65 system-ui;max-width:1250px;margin:36px auto;padding:0 20px;background:#f3f7f5;color:#203d35}table{border-collapse:collapse;background:white;white-space:nowrap}td,th{padding:10px;border:1px solid #c6d6ce;text-align:right}th{background:#deebe5}.scroll{overflow:auto}a{color:#176f60}</style>'+body+'</html>',encoding='utf-8')
if __name__=='__main__':main()
