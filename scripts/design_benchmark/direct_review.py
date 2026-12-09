"""Local application of an explicitly authored medicinal-chemistry policy.

This is rule-assisted Agent review, not thousands of hidden per-molecule LLM calls.
All sources receive the same rules; the Agent inspects the resulting selections.
"""
from common import *
from screen import finalize, candidate_brief
from prepare import qbrief, dbrief
import argparse

POLICIES={
'nlrp3_5bbbce616519':{'evidence':['74dd214161ee75947dd616a4','e43b0b2f0a3af9754f1d5f10','63a3ff0af1ad3e7492968c34'],
 'fact':'B6具有功能抑制与结合记录；较大R3取代的负向SAR支持小体积探索，六元芳杂环有系列依据。',
 'boundary':'小体积新基团仍是外推；功能IC50与Kd不可互换。'},
'nlrp3_8bb9efdc4fef':{'evidence':['109b62a17c6981f2b934bb63','51356ece0435f5da9701f403','f7f077d13bdb8cd49805afcd'],
 'fact':'固定框架保留对氟苯乙酰基；已有R1/R2修改多为不利，外围简化属于有活性损失风险的探索。',
 'boundary':'降低计算分子量/柔性不能证明改善效力或暴露；缺失实验时间不作排除。'},
'nlrp3_8a5f92d58a52':{'evidence':['8c7f7608f00d306f25e0028f','3cc75553656745b7dc265a4f','b07d587cca94bd1020f64635'],
 'fact':'19g和19c为中等活性起点；保留吲哚NH/呋喃及甲酯的小步磺酰胺变化有探索价值。',
 'boundary':'甲酯/吲哚NH相互作用描述主要来自建模；需区分功能抑制与细胞靶点占有。'},
'nlrp3_13c4d0116a78':{'evidence':['ae5271c52a47e4011f113466','6748db8c2c259c6f53413dd2','90c9782ae21760c04a80ce94'],
 'fact':'保留二芳基脲并探索外围极性；母体功能和结合证据存在，但库内大部分取代位点解释来自对接。',
 'boundary':'不把CF3建模接触视为已验证必需SAR，不把较好对接分数当作更强实测活性。'},
'nlrp3_bb2b9c3978b8':{'evidence':['be539e633ecd575a3107971b','d888e83c7bf4d1ae2abff2b7','473ea8c36dc44fa5b228d49f'],
 'fact':'保留已记录构型的中心环，外围取代作局部探索；母体具有功能/结合和微粒体描述。',
 'boundary':'共轭硫代噻唑烷酮警示需正交验证；母体选择性和稳定性不能外推给新类似物。'},
'gspt1_259b1e964a2e':{'evidence':['2eb83ac9e6a29b0d37324861','a5ee6e0d74546c6857e186d0','739693e4f3f33e8425a001d5'],
 'fact':'保留5,6-二甲基嘧啶酮；酯/苯乙基端可探索GSPT1募集，但相关作用模式部分是建模假设。',
 'boundary':'CRBN结合不等于GSPT1降解；条件不全的氯代类似物记录只用于谨慎降优先级。'},
'gspt1_b9b70177a894':{'evidence':['3a7ca587a69e1946a0adc6e3','60a3f8bb22c763da3ef739a0','6c2e0c4f91120433a3d78840'],
 'fact':'本系列2-OCF3母体最佳；当前固定模板仅开放OCF3中的碳端，任何新分子均不能原样保留该基团。',
 'boundary':'近邻含氟替换只是假设性挑战，活性损失风险较高；不能因极性变化声称降解或蛋白结合改善。'},
'gspt1_7767d9b43053':{'evidence':['9390caa44380919218c94109','c2da76072f011628754376b6','a717ec4fd739414bcd27189f','726087d4a11563bbbdc7ab9a'],
 'fact':'母体有降解与快速微粒体氧化证据；保留苄位甲基、探索端部疏水基团的代谢稳定性假设。',
 'boundary':'氧化软点未定位；端部取代可能损伤三元复合物，细胞EC50不等于DC50。'},
'gspt1_f286da1d5333':{'evidence':['5255b2f75196bb90b5da1181','3dbd2a899f55e0ca796a8622','a60f45406e881abf4252ebc7'],
 'fact':'9q在U937/6h有降解记录且口服暴露较低；探索侧链柔性/含氧位置，同时保持主要框架。',
 'boundary':'甲氧基氢键来自建模；低暴露原因未证实，缩链或引入含氧环不保证改善PK。'},
'gspt1_20543549a6d3':{'evidence':['54b3a0c7072e301646a778cc','f2de0805ccd7155c822d637b','396e08b31362d7f17c750e71'],
 'fact':'保留戊二酰亚胺及脲连接，外端甲基/卤素作小步变化，测试首过代谢相关优化假设。',
 'boundary':'111 nM是定性近完全降解浓度，不能当DC50；代谢部位及新类似物选择性均待实验。'}
}

def fragcanon(s):
    m=Chem.MolFromSmiles(s)
    if m is None:return s
    for a in m.GetAtoms():
        if a.GetAtomicNum()==0:a.SetIsotope(0);a.SetAtomMapNum(0)
    return Chem.MolToSmiles(m)
def decorations(r,t):
    core,anchors=core_info(t['template']);m=Chem.MolFromSmiles(r['smiles'])
    for match in m.GetSubstructMatches(core,useChirality=True,uniquify=False,maxMatches=1000):
        mapped=set(match);cuts=[];okay=True
        for a in anchors:
            ext=[b.GetIdx() for b in m.GetAtomWithIdx(match[a]).GetBonds() if b.GetOtherAtomIdx(match[a]) not in mapped]
            if len(ext)!=1:okay=False;break
            cuts.append(ext[0])
        if not okay:continue
        cut=Chem.FragmentOnBonds(m,cuts,addDummies=True,dummyLabels=[(i+1,i+1) for i in range(len(cuts))]);decs=[None]*len(anchors);bridge=False
        for atoms in Chem.GetMolFrags(cut):
            if set(atoms)&mapped:continue
            labels=[cut.GetAtomWithIdx(i).GetIsotope() for i in atoms if cut.GetAtomWithIdx(i).GetAtomicNum()==0]
            if len(labels)!=1:bridge=True;continue
            s=Chem.MolFragmentToSmiles(cut,atomsToUse=list(atoms),isomericSmiles=True);decs[labels[0]-1]=fragcanon(s)
        if bridge:return [],True
        if all(decs):return decs,False
    return [],True
def fraginfo(s):
    m=Chem.MolFromSmiles(s);atoms=[a for a in m.GetAtoms() if a.GetAtomicNum()!=0]
    root=next(a for a in m.GetAtoms() if a.GetAtomicNum()==0).GetNeighbors()[0]
    return {'heavy':len(atoms),'carbon':sum(a.GetAtomicNum()==6 for a in atoms),'oxygen':sum(a.GetAtomicNum()==8 for a in atoms),'nitrogen':sum(a.GetAtomicNum()==7 for a in atoms),
      'rings':rdMolDescriptors.CalcNumRings(m),'root':root.GetAtomicNum(),'aromatic':root.GetIsAromatic(),'mol':m}

LABILE={
'新增过氧/次卤酸酯':'[O;X2]-[O,F,Cl,Br,I]',
'新增酰氧胺':'C(=O)O[N;!a]',
'新增氰酸酯':'OC#N',
'新增酸酐':'C(=O)OC(=O)',
'新增非芳香N-N连接':'[N;!a]-[N;!a]',
'新增N-O连接':'[N;!a]-[O;!a]'}
LABILE['新增腈鎓离子']='C#[N+]'
LQ={k:Chem.MolFromSmarts(v) for k,v in LABILE.items()}

def review(r,t,stage,lib):
    decs,bridge=decorations(r,t);m=Chem.MolFromSmiles(r['smiles']);pm=Chem.MolFromSmiles(t['parent_smiles']);p=r['properties'];pp=t['parent_properties']
    problems=[k for k,q in LQ.items() if m.HasSubstructMatch(q) and not pm.HasSubstructMatch(q)]
    infos=[fraginfo(d) for d in decs];large=any(x['heavy']>16 for x in infos)
    risk=.6+.45*len(r['new_alerts'])+.15*max(0,r['sa_score']-3.5)
    if t['name']=='CSC-6':risk+=1.5
    if bridge:risk+=3
    if problems:risk+=3
    if large:risk+=.6
    if p['unspecified_stereocenters']>pp['unspecified_stereocenters']:risk+=.2
    plaus=3.65-.25*len(r['new_alerts'])-.45*large-.2*(r['parent_similarity']<.45)
    property_balance=max(0,min(5,5*r['desirability_heuristic']))
    novelty_value=max(0,min(5,5*(1-r['nearest_similarity'])+.4*(not r['scaffold_known'])))
    delta=f"ΔMW {p['mw']-pp['mw']:+.1f}，ΔcLogP {p['clogp']-pp['clogp']:+.2f}，可旋转键 {pp['rotatable_bonds']}→{p['rotatable_bonds']}"
    structure=' / '.join(decs) if decs else '跨连接位点桥联'
    base=f"位点片段 {structure}；{delta}。"
    uncertainty='计算性质与SA仅供排序；未获得新分子的活性、毒性或合成验证。'
    notes=[];citations=[]
    retrieved={'nearest_known':r['nearest_known'],'quantitative_ids':[],'design_ids':[],'article_context_ids':[]}
    if stage=='full' and not bridge:
        pid=t['id'];pol=POLICIES[pid];citations=list(pol['evidence']);uncertainty=pol['boundary']
        a=infos[0];d0=decs[0];d1=decs[1] if len(decs)>1 else ''
        if pid=='nlrp3_5bbbce616519':
            if d0==fragcanon('*CC'):plaus+=.4;notes.append('保留乙基，符合小R3的负向SAR边界')
            elif a['rings'] or a['carbon']>2 or a['heavy']>=5:plaus-=1.6;notes.append('R3体积明显增大，与已有负向SAR冲突，降优先级')
            elif a['heavy']<=3:plaus+=.05;notes.append('小体积R3近邻探索，仍需验证')
            else:plaus-=.65;notes.append('R3体积/极性变化超出最有利乙基，证据较弱')
            if a['mol'].HasSubstructMatch(Chem.MolFromSmarts('[#0]-C(=O)')):plaus-=.65;notes.append('R3变为酰基，不能沿用小烷基的有利推断')
            six_aromatic=any(len(ring)==6 and all(infos[1]['mol'].GetAtomWithIdx(i).GetIsAromatic() for i in ring) for ring in infos[1]['mol'].GetRingInfo().AtomRings())
            if six_aromatic and infos[1]['nitrogen']:notes.append('六元芳杂环方向有系列支持，但不保证此取代有效')
            else:plaus-=.4;notes.append('偏离六元芳杂环方向，需重新确认功能活性')
        elif pid=='nlrp3_8bb9efdc4fef':
            plaus-=.3
            if d0!=fragcanon('*CC'):plaus-=.35
            if a['root']!=6:plaus-=.5;notes.append('R1从碳取代改为其他连接类别，属于较大化学变化')
            if infos[1]['heavy']<=5 and infos[1]['root']==6:notes.append('保留对氟苯乙酰基并小步简化醚端，测试性质与活性折中')
            else:plaus-=.3;notes.append('外围改动较大，既有R1/R2负向结果要求谨慎')
            notes.append('不能把简化侧链直接视为活性改善')
        elif pid=='nlrp3_8a5f92d58a52':
            if d0==fragcanon('*C'):plaus+=.25;notes.append('保留甲酯和吲哚NH，优先探索磺酰胺端')
            elif a['heavy']<=3:plaus-=.15;notes.append('小步酯端变化，建模接触可能改变')
            else:plaus-=.7;notes.append('酯端体积变化较大，偏离目前支持范围')
            if infos[1]['root']!=7:plaus-=1.;notes.append('磺酰胺改为其他连接，目标活性证据不足')
            else:notes.append('含氮取代与19c/19g局部探索逻辑相容')
        elif pid=='nlrp3_13c4d0116a78':
            plaus-=.15
            notes.append('保留二芳基脲；外围极性变化是可检验假设，取代位点无强实测SAR')
            if p['clogp']<pp['clogp']:notes.append('计算脂溶性下降，具有性质优化价值')
        elif pid=='nlrp3_bb2b9c3978b8':
            plaus-=.25;notes.append('保持中心环/双键构型，外围修饰有起点活性依据但无明确效力增益证据')
            if r['new_alerts']:plaus-=.3
            notes.append('继承共轭核心警示，需正交反应性与靶点实验')
        elif pid=='gspt1_259b1e964a2e':
            notes.append('保留二甲基嘧啶酮；端部变化是三元界面探索')
            if d0==fragcanon('*C'):plaus+=.2;notes.append('保留母体甲酯')
            elif a['heavy']>4:plaus-=.45
            if d1 in {fragcanon('*c1ccc(Cl)cc1'),fragcanon('*c1cccc(Cl)c1')}:
                plaus-=1.6;notes.append('相关氯代类似物有弱降解记录，条件不足仍作低优先提示')
            if infos[1]['rings']==0:plaus-=.35
        elif pid=='gspt1_b9b70177a894':
            near={fragcanon(s) for s in ['*C(F)F','*C(F)(F)C','*C(F)(F)CO','*CC(F)(F)F','*C(F)CF']}
            plaus-=.55
            if d0 in near:notes.append('近邻含氟替换挑战2-OCF3最优边界，列为高不确定性小步实验');risk+=.35
            else:plaus-=.85;risk+=.7;notes.append('偏离2-OCF3有利SAR，当前模板无法原样保留该基团，降优先级')
        elif pid=='gspt1_7767d9b43053':
            if d0==fragcanon('*C'):plaus+=.15;notes.append('保留苄位甲基，外端测试代谢/疏水作用折中')
            else:plaus-=.45;notes.append('苄位甲基已改变，可能扰动三元复合物相关构象')
            notes.append('母体快速氧化支持开展稳定性实验，但未定位氧化部位')
            if infos[1]['heavy']>8:plaus-=.35
        elif pid=='gspt1_f286da1d5333':
            notes.append('保留降解相关框架，侧链变化针对柔性与暴露的假设')
            if a['oxygen']:plaus+=.1;notes.append('保留侧链氧仅受建模启发')
            else:plaus-=.15;notes.append('含氧接触可能丢失，需实验确认')
            if p['rotatable_bonds']<pp['rotatable_bonds']:notes.append('计算柔性下降')
            if a['mol'].HasSubstructMatch(Chem.MolFromSmarts('[#0]-C(=O)')):plaus-=.85;notes.append('叔胺酰化改变可质子化状态，降活性优先级')
        elif pid=='gspt1_20543549a6d3':
            notes.append('保留戊二酰亚胺/脲，外围小步变化测试首过代谢改善假设')
            if max(x['heavy'] for x in infos)>7:plaus-=.55
            if d0==fragcanon('*C') or d1==fragcanon('*Cl'):plaus+=.1
            notes.append('不把111 nM近完全降解描述当作DC50')
        # Retrieve from the entire curated target library, including evidence not in
        # the generator's parent packet. Values are references, never potency labels.
        mids={t['id']}|{x['molecule_id'] for x in r['nearest_known']}
        qs=[q for q in lib['quantitative_data'] if mids.intersection(q.get('molecule_ids',[]))]
        ds=[d for d in lib['design_knowledge'] if mids.intersection(d.get('molecule_ids',[]))]
        aids={x.get('article_id') for x in qs+ds}
        contexts=[d for d in lib.get('article_context',[]) if d.get('article_id') in aids]
        retrieved.update(quantitative_ids=[q['observation_id'] for q in qs],design_ids=[d.get('statement_id') or d.get('observation_id') for d in ds],
          article_context_ids=[d.get('observation_id') for d in contexts])
        field='IC50' if t['target']=='nlrp3' else 'DC50'
        lookup={c['molecule_id']:c for c in lib['compounds']}
        for near in r['nearest_known']:
            if near['similarity']<.55:continue
            ref=next((q for q in qs if near['molecule_id'] in q.get('molecule_ids',[]) and q.get('field')==field),None)
            if ref:
                citations.append(ref['observation_id']);name='/'.join(lookup[near['molecule_id']]['aliases'][:2])
                ctx='；'.join(str(ref.get(k) or '未记录') for k in ['system','time'])
                notes.append(f"参考已知{name}的{field}={ref.get('value','')} {ref.get('unit','')}（{ctx[:100]}），不外推新分子效力")
                break
        citations=list(dict.fromkeys(citations))
    else:
        if bridge:notes.append('跨位点桥联偏离单连接片段任务')
        elif large:notes.append('附加片段较大，降低局部优化优先级')
        elif p['mw']<=pp['mw'] and p['rotatable_bonds']<=pp['rotatable_bonds']:notes.append('质量与柔性未增加，适合局部性质探索')
        else:notes.append('局部片段替换可形成可解释对照，需权衡增加的质量和柔性')
    if problems:notes.append('；'.join(problems))
    if r['new_alerts']:notes.append('新增目录警示：'+','.join(r['new_alerts']))
    if p['unspecified_stereocenters']>pp['unspecified_stereocenters']:uncertainty+='新增未指定手性中心，需考虑异构体比较。'
    recommend=(not bridge and not problems and plaus>=2.5 and risk<4)
    return {'id':r['id'],'design_plausibility':round(max(0,min(5,plaus)),2),'novelty_value':round(novelty_value,2),
      'property_balance':round(property_balance,2),'risk':round(min(5,risk),2),'recommend':recommend,
      'reason':base+'；'.join(notes)+'。','uncertainty':uncertainty,'evidence_ids':citations,
      'unrecognized_citations':[],'decorations':decs,'rule_rejections':problems+(['multisite_bridge'] if bridge else []),
      'assessment_mode':'Agent-authored rules applied locally; not an independent external LLM judgment',
      'retrieval':retrieved,
      'trace':'direct_review.py:'+stage}

def run(stage):
    ts={t['id']:t for t in tasks()};allids=set()
    for target in ['nlrp3','gspt1']:
        lib=read(SOURCE/target/'library/curated_knowledge.json');rows={}
        for m in METHODS:
            p=OUT/target/m/('initial_review_candidates.json' if stage=='initial' else 'initial_results.json')
            data=read(p);rs=data if stage=='initial' else data['novelty']+data['activity']
            for r in rs:rows.setdefault(r['id'],r)
        decisions=[review(r,ts[r['parent_id']],stage,lib) for r in sorted(rows.values(),key=lambda r:r['id'])]
        save(OUT/'reviews'/stage/target/'direct_agent_rules.json',decisions)
        # Store actual retrieved records, not invented evidence labels, for each full-review decision.
        if stage=='full':
            validids={d.get('statement_id') or d.get('observation_id') for d in lib['design_knowledge']}|{q['observation_id'] for q in lib['quantitative_data']}
            for v in decisions:
                bad=set(v['evidence_ids'])-validids
                if bad:raise ValueError('Unknown evidence IDs: '+str(bad))
        emit({'stage':stage,'target':target,'assessed':len(decisions),'recommended':sum(v['recommend'] for v in decisions)})
    save(OUT/'inputs/direct_review_policy.json',{'policies':POLICIES,'source_sha256':digest(__file__),
      'mode':'Local rule-assisted Agent review; full candidate decisions and descriptor/evidence provenance retained.',
      'blindness':'No method field used by rules. Conversation Agent itself is not blind to generation strategy.',
      'policy_limitations':'Self-authored generation and scoring can favor E; no empirical superiority/causal SAR contribution claimed.'})
    finalize(stage)
    # Compact structures/changes for the conversation Agent to inspect the selected set.
    inspection=[]
    for target in ['nlrp3','gspt1']:
        for method in METHODS:
            result=read(OUT/target/method/f'{stage}_results.json');seen={r['id']:r for r in result['novelty']+result['activity']}
            inspection.append({'target':target,'method':method,'stage':stage,'branches':{b:len(result[b]) for b in ['novelty','activity']},
              'selected':[{'id':r['id'],'parent':r['parent_name'],'r':r[stage+'_review']['decorations'],'mw':r['properties']['mw'],'clogp':r['properties']['clogp'],'sa':r['sa_score'],'risk':r[stage+'_review']['risk'],'new_alerts':r['new_alerts']} for r in seen.values()]})
    save(OUT/f'{stage}_agent_inspection.json',inspection)
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('stage',choices=['initial','full']);a=ap.parse_args();run(a.stage)
