"""2026-10-16 Agent-directed design grammars, locally expanded and fully traced.

These are NOT 7,680 independent language-model emissions. No external LLM calls.
Old outputs are immutable inputs; A/B generation is reused, C/D/E expanded, F new.
"""
from common import *
import itertools, random, math, shutil, argparse
from statistics import mean
from direct_proposals import PROPOSALS, STRATEGIES
import common, screen, direct_review, report
OLD=OUT
OUT=ROOT/'outputs/design_expansion_20261016'
METHODS=['A','B1','B2','B3','C','D','E','F']
NAMES={**NAMES,'C':'C 通用设计＋本地展开','D':'D 实例参考＋本地展开','E':'E 显式 SAR＋本地展开','F':'F 全知识开放设计＋本地展开'}
for module in [common,screen,direct_review,report]:
    module.OUT=OUT;module.METHODS=METHODS;module.NAMES=NAMES
TARGETS=['nlrp3','gspt1']
SEED=20261016

# Explicit fragment palette and permitted medicinal-chemistry graph operations.
# Existing C/D/E ordered proposals seed the palette; no A/B candidates are copied.
ALKYL='*C *CC *CCC *C(C)C *C1CC1 *C1CCC1 *C1COC1 *C1CCOCC1 *CCO *CCF *CC(F)F *C(F)F *CCOC *CCCO *CC(C)O *CC1CC1 *CC1COC1 *C(C)CO *CCOC(F)F *CCOC(F)(F)F'.split()
ARYL='*c1ccccc1 *c1ccncc1 *c1cccnc1 *c1ccccn1 *c1ncccn1 *c1cnccn1 *c1ccoc1 *c1ccsc1 *c1cncnc1 *c1ccc(F)cc1 *c1ccc(C#N)cc1 *c1ccc(CO)cc1 *c1ccc(OC)cc1 *c1ccc(C)cc1 *c1cc(F)cnc1'.split()
AMINE='*N1CCC1 *N1CCCC1 *N1CCCCC1 *N1CCOCC1 *N1CCOC1 *N1CCN(C)CC1 *NCCO *NCCOC *NCCF *NCC(F)F *NC1CC1 *NC1COC1 *N(C)CCO *NCCC *NCC1CC1 *N1CCC(O)CC1'.split()
AR_SUB='*F *Cl *C *CC *C1CC1 *C1COC1 *C(F)F *C(F)(F)F *OC *OCC *O *CO *CCO *C#N *C(=O)N *C(=O)NC *S(=O)(=O)C *OC(F)F *N(C)C'.split()

def fragment_canon(s):
    m=Chem.MolFromSmiles(s)
    return Chem.MolToSmiles(m) if m else None

def modify_fragment(s):
    """One decoration-local graph edit, with its atom and action recorded."""
    m=Chem.MolFromSmiles(s)
    if not m:return
    for a in m.GetAtoms():
        if a.GetAtomicNum()!=6 or a.GetTotalNumHs()<1:continue
        i=a.GetIdx()
        if a.GetIsAromatic():
            rw=Chem.RWMol(m);rw.GetAtomWithIdx(i).SetAtomicNum(7)
            try:Chem.SanitizeMol(rw);yield Chem.MolToSmiles(rw),f'decoration_aryl_CH_to_N@{i}'
            except Exception:pass
        # Do not make new stereoisomer-specific claims; centers remain unspecified.
        for group in ['F','C','CO','OC','C#N']:
            if not a.GetIsAromatic() and group not in ['F','C','CO']:continue
            g=Chem.MolFromSmiles(group);rw=Chem.RWMol(Chem.CombineMols(m,g));rw.AddBond(i,m.GetNumAtoms(),Chem.BondType.SINGLE)
            try:
                Chem.SanitizeMol(rw)
                if rw.GetNumHeavyAtoms()<=15:yield Chem.MolToSmiles(rw),f'decoration_H_to_{group}@{i}'
            except Exception:pass

def setup():
    OUT.mkdir(parents=True,exist_ok=True)
    if not (OUT/'inputs').exists():shutil.copytree(OLD/'inputs',OUT/'inputs')
    for target in TARGETS:
        for method in METHODS[:4]:
            folder=OUT/target/method;folder.mkdir(parents=True,exist_ok=True)
            for name in ['generation.json']:
                shutil.copy2(OLD/target/method/name,folder/name)
    save(OUT/'protocol.json',{'methods':NAMES,'target_unique_per_CDEF':960,'allowed_range':[900,1000],
        'external_llm_enabled':False,'external_project_llm_calls':0,'strict_information_ablation':False,
        'execution_mode':'Agent-authored design grammars + deterministic local expansion, not independent LLM samples',
        'CDE':'Fixed parent attachment sites; original explicit designs seed route-specific fragment palettes; one-edit decoration expansion and selected combinations.',
        'F':'Agent-authored alternative core/linker/topology families with local analogue expansion; whole-parent scaffold is not required.',
        'knowledge':'C/D/E share informed context; no causal knowledge-ablation claim. Full KB is indexed for reference retrieval; SAR is not re-reviewed.',
        'A_B':'Historical generation reused byte-for-byte; all sources re-screened under the current policy.',
        'screening':'All numeric-pass candidates receive local rule-assisted initial assessment, then two <=50 branches, then source-linked full review into two <=15 branches.',
        'novelty':'Relative to current target curated library only; not global/patent novelty.',
        'generation_count':'Canonical valid unique per target-route, exact curated matches excluded; same molecule may occur in different routes.',
        'seed':SEED})

def generate_cde():
    manifest=[]
    for target in TARGETS:
        lib=read(SOURCE/target/'library/curated_knowledge.json');known={canonical(x['smiles']) for x in lib['compounds']}
        for method in ['C','D','E']:
            rows=[];seen=set();traces=[]
            for t in [t for t in tasks() if t['target']==target]:
                seeds=[x.split('~') for x in PROPOSALS[target][t['ordinal']][method].split()]
                palettes=[];origins={}
                for site in range(t['site_count']):
                    original=list(dict.fromkeys(x[site] for x in seeds));expanded=[]
                    for s in original:
                        origins[fragment_canon(s)]='Agent explicit first-round fragment'
                        for x,op in modify_fragment(s):expanded.append(x);origins.setdefault(x,op+' from '+s)
                    palette=list(dict.fromkeys(fragment_canon(x) for x in original+expanded))
                    palettes.append([x for x in palette if x])
                rng=random.Random(SEED+ord(method)+t['ordinal'])
                combos=list(seeds)
                # Fixed finite proposal budget, not a saturation claim.
                if t['site_count']==1:combos += [[x] for x in palettes[0]]
                else:
                    choices=list(itertools.product(*palettes));rng.shuffle(choices);combos+=choices[:4000]
                candidate={};trace=[];counts=Counter()
                for number,ds in enumerate(combos,1):
                    raw=assemble(t['template'],ds);s,status=validate(raw,t) if raw else (None,'assembly_invalid')
                    if s in known:status='already_curated'
                    if s in candidate or s in seen:status='duplicate'
                    counts[status]+=1
                    trace.append({'n':number,'decorations':ds,'smiles':s,'status':status,'operations':[origins.get(fragment_canon(x),'explicit') for x in ds]})
                    if status!='valid':continue
                    p=properties(s)
                    # Generic burden balance only; not activity prediction.
                    balance=1-.001*max(0,p['mw']-500)-.05*max(0,p['clogp']-4.5)-.02*max(0,p['rotatable_bonds']-8)
                    priority=balance
                    if method in ['D','E']:
                        refs=read(OUT/'inputs'/f'{t["id"]}_D.json')
                        rf=[fp(Chem.MolFromSmiles(x['smiles'])) for x in refs[:12]]
                        if rf:priority+=.25*max(DataStructs.BulkTanimotoSimilarity(fp(Chem.MolFromSmiles(s)),rf))
                    if method=='E':
                        d0=fragment_canon(ds[0])
                        preferred={'nlrp3_5bbbce616519':'*CC','nlrp3_8bb9efdc4fef':'*CC','nlrp3_8a5f92d58a52':'*C','gspt1_259b1e964a2e':'*C','gspt1_7767d9b43053':'*C'}
                        if t['id'] in preferred:priority+=.65*(d0==fragment_canon(preferred[t['id']]))
                        if t['name'].startswith('SJ'):priority+=.35*('F' in ds[0])
                        if t['name']=='9q':priority+=.15*('O' in ds[0])
                    candidate[s]=row(s,t,method,generator='Agent-directed local analogue expansion',decorations=list(ds),
                        generation_hypothesis=STRATEGIES[method],design_operations=[origins.get(fragment_canon(x),'explicit') for x in ds],
                        provenance='Agent authored series and fragment grammar; program expanded and selected analogues, not an independent LLM emission.',
                        proposal_number=number,selection_priority=priority,family_id=f'{method}_{t["id"]}')
                quota=192 if target=='nlrp3' else (80 if t['ordinal']==2 else 220)
                selected=screen.diverse_select(list(candidate.values()),'selection_priority',quota)
                # The one-site SJ6986 search is narrower; redistribute only after all parents.
                rows+=selected;seen.update(r['smiles'] for r in selected)
                selectedids={r['id'] for r in selected}
                reserves=[r for r in candidate.values() if r['id'] not in selectedids]
                traces.append({'parent':t['name'],'quota':quota,'selected':len(selected),'attempts':len(trace),'counts':dict(counts),'reserve':reserves})
                save(OUT/target/method/'design_trace'/f'{t["id"]}.json',{'palettes':palettes,'proposals':trace,'selected_ids':list(selectedids)})
                emit({'generation':target+'/'+method,'parent':t['name'],'selected':len(selected),'valid_candidates':len(candidate)})
            if len(rows)<960:
                reserve=[r for x in traces for r in x['reserve'] if r['smiles'] not in seen]
                rows+=screen.diverse_select(reserve,'selection_priority',960-len(rows))
            for x in traces:x.pop('reserve')
            assert 900<=len(rows)<=1000,(target,method,len(rows))
            save(pool_path(target,method),{'target':target,'method':method,'rows':rows,'stats':traces,'execution_mode':'Agent-directed local expansion'})
            csv_write(OUT/target/method/'generated.csv',rows)
            manifest.append({'target':target,'method':method,'generated':len(rows)})
    save(OUT/'generation_CDE_summary.json',manifest)

# Each line is an independently authored alternative framework hypothesis.
# Fields: parent ordinal | action label | attachment template. No template is
# described as an experimentally established new pharmacophore.
FAMILIES={
'nlrp3':r'''
1|稠环简化为茚满|*NC(=O)N(CC(=O)Nc1ccc2c(c1)CCC2)C*
1|稠环扩环为四氢萘|*NC(=O)N(CC(=O)Nc1ccc2c(c1)CCCC2)C*
1|饱和疏水区替换稠环|*NC(=O)N(CC(=O)Nc1ccc(C2CCCCC2)cc1)C*
1|疏水骨架转为苯并二氢呋喃|*NC(=O)N(CC(=O)Nc1ccc2c(c1)CCO2)C*
1|酰胺连接链延长|*NC(=O)N(CCC(=O)Nc1ccc2c(c1)CCC2)C*
1|连接脲改为氨基甲酸酯|*OC(=O)N(CC(=O)Nc1ccc2c(c1)CCC2)C*
1|去除苄位间隔并换疏水骨架|*NC(=O)N(CC(=O)Nc1ccc2c(c1)CCCC2)*
1|酰胺链刚性化为环丙烷|*NC(=O)N(C1CC1C(=O)Nc1ccc2c(c1)CCC2)C*
2|苯并噁唑换苯并噻唑|*S(=O)(=O)Nc1ccc2sc(N(Cc3cc(Cl)ccc3O*)C(=O)Cc3ccc(F)cc3)nc2c1
2|苯并噁唑换苯并咪唑|*S(=O)(=O)Nc1ccc2[nH]c(N(Cc3cc(Cl)ccc3O*)C(=O)Cc3ccc(F)cc3)nc2c1
2|双芳基链简化及环系替换|*S(=O)(=O)Nc1ccc2sc(N(Cc3ccc(O*)cc3)C(=O)c3ccc(F)cc3)nc2c1
2|稠环拆为氨基吡啶|*S(=O)(=O)Nc1ccc(N(Cc2ccc(O*)cc2)C(=O)Cc2ccc(F)cc2)nc1
2|双取代氮改为单酰胺|*S(=O)(=O)Nc1ccc2oc(NC(=O)Cc3ccc(*)cc3)nc2c1
2|连接酰胺反向并删除苄基|*S(=O)(=O)Nc1ccc2oc(C(=O)NCc3ccc(*)cc3)nc2c1
2|杂环缩为噻唑|*S(=O)(=O)Nc1nc(N(Cc2ccc(O*)cc2)C(=O)Cc2ccc(F)cc2)cs1
3|呋喃换噻吩|*OC(=O)c1csc(-c2ccc3[nH]cc(S(=O)(=O)*)c3c2)c1
3|呋喃换吡啶|*OC(=O)c1ccnc(-c2ccc3[nH]cc(S(=O)(=O)*)c3c2)c1
3|吲哚换苯并咪唑|*OC(=O)c1coc(-c2ccc3[nH]c(S(=O)(=O)*)nc3c2)c1
3|吲哚换吡咯并吡啶|*OC(=O)c1coc(-c2cnc3[nH]cc(S(=O)(=O)*)c3c2)c1
3|甲酯改酰胺且异芳环替换|*NC(=O)c1csc(-c2ccc3[nH]cc(S(=O)(=O)*)c3c2)c1
3|磺酰胺换羧酰胺|*OC(=O)c1coc(-c2ccc3[nH]cc(C(=O)*)c3c2)c1
3|双杂环用亚甲基隔开|*OC(=O)c1coc(Cc2ccc3[nH]cc(S(=O)(=O)*)c3c2)c1
4|单芳环转吡啶|O=C(Nc1ncc(*)cc1)Nc1cc(F)cc(*)c1
4|双芳环转双吡啶|O=C(Nc1ncc(*)cc1)Nc1cncc(*)c1
4|芳环转饱和哌啶|O=C(NC1CCN(*)CC1)Nc1cc(F)cc(*)c1
4|芳环转环己烷|O=C(NC1CCC(*)CC1)Nc1cc(F)cc(*)c1
4|脲换氨基甲酸酯|O=C(Oc1ccc(*)cc1)Nc1cc(F)cc(*)c1
4|脲换酰胺并缩短连接|O=C(c1ccc(*)cc1)Nc1cc(F)cc(*)c1
4|脲转苄基间隔|O=C(NCc1ccc(*)cc1)Nc1cc(F)cc(*)c1
4|脲换噁二唑核心|*c1ccc(-c2nnc(-c3cc(F)cc(*)c3)o2)cc1
4|跨系列吲哚与脲重组|O=C(Nc1ccc2[nH]cc(*)c2c1)Nc1cc(F)cc(*)c1
4|双芳基转螺环酰胺|O=C(Nc1ccc(*)cc1)C1CC2(CC1)CC(*)C2
5|硫羰基换羰基|*Oc1ccc(N2C(=O)/C(=C\c3ccccc3*)SC2=O)cc1
5|噻唑烷酮换噁唑烷二酮|*Oc1ccc(N2C(=O)/C(=C\c3ccccc3*)OC2=O)cc1
5|共轭键饱和且换双羰基|*Oc1ccc(N2C(=O)C(Cc3ccccc3*)SC2=O)cc1
5|去硫并饱和为琥珀酰亚胺|*Oc1ccc(N2C(=O)C(Cc3ccccc3*)CC2=O)cc1
5|环状核心开放为二酰胺|*Oc1ccc(NC(=O)CC(=O)Nc2ccccc2*)cc1
5|去共轭并转芳基酰胺|*Oc1ccc(NC(=O)Cc2ccccc2*)cc1
5|保留双芳区换海因核心|*Oc1ccc(N2C(=O)NC(Cc3ccccc3*)C2=O)cc1
''',
'gspt1':r'''
1|噻唑换噁唑保留嘧啶酮|*OC(=O)c1nc(NC(=O)Cn2cnc(C)c(C)c2=O)oc1CC*
1|噻唑换咪唑保留嘧啶酮|*OC(=O)c1nc(NC(=O)Cn2cnc(C)c(C)c2=O)[nH]c1CC*
1|噻唑转氨基吡啶|*OC(=O)c1cc(CC*)cnc1NC(=O)Cn1cnc(C)c(C)c1=O
1|酯改酰胺并缩短苯乙基|*NC(=O)c1nc(NC(=O)Cn2cnc(C)c(C)c2=O)sc1C*
1|嘧啶酮连接链延长|*OC(=O)c1nc(NC(=O)CCn2cnc(C)c(C)c2=O)sc1C*
1|酰胺反转连接|*OC(=O)c1nc(C(=O)NCn2cnc(C)c(C)c2=O)sc1CC*
1|噻唑端由苯乙基转直接芳基|*OC(=O)c1nc(NC(=O)Cn2cnc(C)c(C)c2=O)sc1*
1|酰胺连接环丙基刚性化|*OC(=O)c1nc(NC(=O)C2CC2n2cnc(C)c(C)c2=O)sc1C*
2|保留OCF3改磺酰胺为苯甲酰胺|O=C1CCC(N2C(=O)c3cc(*)c(NC(=O)c4ccccc4OC(F)(F)F)cc3C2=O)C(=O)N1
2|保留OCF3反向磺酰胺|O=C1CCC(N2C(=O)c3cc(*)c(S(=O)(=O)Nc4ccccc4OC(F)(F)F)cc3C2=O)C(=O)N1
2|保留OCF3换脲连接|O=C1CCC(N2C(=O)c3cc(*)c(NC(=O)Nc4ccccc4OC(F)(F)F)cc3C2=O)C(=O)N1
2|保留OCF3并改变磺酰胺出口位置|O=C1CCC(N2C(=O)c3c(NS(=O)(=O)c4ccccc4OC(F)(F)F)cc(*)cc3C2=O)C(=O)N1
2|CRBN端单羰基异吲哚啉探索|O=C1CCC(N2Cc3cc(*)c(NS(=O)(=O)c4ccccc4OC(F)(F)F)cc3C2=O)C(=O)N1
2|保留OCF3并插入苄基间隔|O=C1CCC(N2C(=O)c3cc(*)c(NS(=O)(=O)Cc4ccccc4OC(F)(F)F)cc3C2=O)C(=O)N1
2|芳磺酰胺末端转含氮芳环|O=C1CCC(N2C(=O)c3cc(*)c(NS(=O)(=O)c4ncccc4OC(F)(F)F)cc3C2=O)C(=O)N1
3|外端芳环转吡啶|*C(NC(=O)Nc1ncc(*)c(Cl)c1)c1ccc2nnn(C3CCC(=O)NC3=O)c(=O)c2c1
3|苄位转环丙烷固定构象|O=C(NC1(c2ccc3nnn(C4CCC(=O)NC4=O)c(=O)c3c2)CC1)Nc1ccc(*)c(Cl)c1
3|外端脲转酰胺|*C(NC(=O)c1ccc(*)c(Cl)c1)c1ccc2nnn(C3CCC(=O)NC3=O)c(=O)c2c1
3|外端脲转氨基甲酸酯|*C(NC(=O)Oc1ccc(*)c(Cl)c1)c1ccc2nnn(C3CCC(=O)NC3=O)c(=O)c2c1
3|外端芳环转环己烷|*C(NC(=O)NC1CCC(*)CC1)c1ccc2nnn(C3CCC(=O)NC3=O)c(=O)c2c1
3|苄基间隔增长|*C(CNC(=O)Nc1ccc(*)c(Cl)c1)c1ccc2nnn(C3CCC(=O)NC3=O)c(=O)c2c1
3|外端环系由单环转稠环|*C(NC(=O)Nc1ccc2cc(*)ccc2c1)c1ccc2nnn(C3CCC(=O)NC3=O)c(=O)c2c1
4|外端苯环转吡啶|*N(C)Cc1nc(NC(=O)CCc2ccc3c(c2)C(=O)N(C2CCC(=O)NC2=O)C3)cc(Cl)c1*
4|募集侧连接链缩短|*N(C)Cc1cc(NC(=O)Cc2ccc3c(c2)C(=O)N(C2CCC(=O)NC2=O)C3)cc(Cl)c1*
4|募集侧酰胺反转|*N(C)Cc1cc(C(=O)NCCc2ccc3c(c2)C(=O)N(C2CCC(=O)NC2=O)C3)cc(Cl)c1*
4|募集链环丙基刚性化|*N(C)Cc1cc(NC(=O)C2CC2c2ccc3c(c2)C(=O)N(C2CCC(=O)NC2=O)C3)cc(Cl)c1*
4|侧链叔胺环化成哌啶|CN1CCC(c2cc(NC(=O)CCc3ccc4c(c3)C(=O)N(C3CCC(=O)NC3=O)C4)cc(Cl)c2*)CC1
4|募集侧柔性链换芳醚|*N(C)Cc1cc(NC(=O)COc2ccc3c(c2)C(=O)N(C2CCC(=O)NC2=O)C3)cc(Cl)c1*
4|连接酰胺换脲|*N(C)Cc1cc(NC(=O)NCc2ccc3c(c2)C(=O)N(C2CCC(=O)NC2=O)C3)cc(Cl)c1*
5|中央芳环转吡啶|*c1ccc(NC(=O)NCc2cncc(C(=O)NC3CCC(=O)NC3=O)c2)cc1*
5|外端芳环转吡啶|*c1ncc(NC(=O)NCc2cccc(C(=O)NC3CCC(=O)NC3=O)c2)cc1*
5|苄基脲转直接芳基脲|*c1ccc(NC(=O)Nc2cccc(C(=O)NC3CCC(=O)NC3=O)c2)cc1*
5|脲换酰胺|*c1ccc(C(=O)NCc2cccc(C(=O)NC3CCC(=O)NC3=O)c2)cc1*
5|脲换氨基甲酸酯|*c1ccc(OC(=O)NCc2cccc(C(=O)NC3CCC(=O)NC3=O)c2)cc1*
5|外端苯环转环己烷|*C1CCC(NC(=O)NCc2cccc(C(=O)NC3CCC(=O)NC3=O)c2)CC1*
5|中央连接由间位改对位|*c1ccc(NC(=O)NCc2ccc(C(=O)NC3CCC(=O)NC3=O)cc2)cc1*
5|募集端换吲哚片段|*c1ccc2[nH]cc(NC(=O)NCc3cccc(C(=O)NC4CCC(=O)NC4=O)c3)c2c1
5|跨系列磺酰胺与苄酰胺重组|*c1ccc(S(=O)(=O)NCc2cccc(C(=O)NC3CCC(=O)NC3=O)c2)cc1*
'''}

def f_palette(target,ordinal,template):
    n=template.count('*')
    if target=='nlrp3':
        sets={1:[ALKYL,ARYL],2:[ALKYL,ALKYL if 'O*' in template else AR_SUB],3:[ALKYL,AMINE],4:[AR_SUB,AR_SUB],5:[ALKYL,AR_SUB]}
    else:
        sets={1:[ALKYL,ARYL],2:[AR_SUB],3:[ALKYL,AR_SUB] if n==2 else [AR_SUB],4:[ALKYL,AR_SUB] if n==2 else [AR_SUB],5:[AR_SUB,AR_SUB] if n==2 else [AR_SUB]}
    return sets[ordinal][:n]

def generate_f():
    allfam=[]
    for target in TARGETS:
        ts={t['ordinal']:t for t in tasks() if t['target']==target}
        known={canonical(c['smiles']) for c in read(SOURCE/target/'library/curated_knowledge.json')['compounds']}
        families=[];global_seen=set();rows=[]
        for idx,line in enumerate(FAMILIES[target].strip().splitlines(),1):
            ordinal,label,template=line.split('|');ordinal=int(ordinal);t=ts[ordinal]
            tm=Chem.MolFromSmiles(template)
            assert tm is not None,(target,idx,template)
            family_id=f'{target}_F{idx:02d}';palettes=f_palette(target,ordinal,template)
            choices=list(itertools.product(*palettes));random.Random(SEED+idx).shuffle(choices)
            candidate=[];trace=[];seen=set()
            for n,ds in enumerate(choices,1):
                raw=assemble(template,ds);s=canonical(raw) if raw else None
                status='valid' if s else 'invalid'
                if s in known:status='already_curated'
                if s in seen or s in global_seen:status='duplicate'
                if s and any(a.GetNumRadicalElectrons() for a in Chem.MolFromSmiles(s).GetAtoms()):status='radical'
                trace.append({'n':n,'decorations':ds,'smiles':s,'status':status})
                if status!='valid':continue
                seen.add(s);p=properties(s)
                priority=1-.001*max(0,p['mw']-500)-.05*max(0,p['clogp']-4.5)-.02*max(0,p['rotatable_bonds']-8)
                hypothesis=f'{label}；保留部分已知识别特征，核心/连接变化后的活性是待验证假设。'
                candidate.append(row(s,t,'F',generator='Agent-authored alternative framework with local analogue expansion',
                    family_id=family_id,family_label=label,design_template=template,decorations=list(ds),
                    design_operations=[label,'外围取代组合'],generation_hypothesis=hypothesis,selection_priority=priority,
                    provenance='Agent designed alternative framework; local program expands its stated decoration palette. Not 1 independent LLM call per molecule.'))
            assert candidate,(target,idx,label)
            families.append((family_id,candidate));allfam.append({'target':target,'family_id':family_id,'label':label,'template':template,'parent_id':t['id'],'valid':len(candidate)})
            save(OUT/target/'F'/'design_trace'/f'{family_id}.json',{'family_id':family_id,'label':label,'reference_parent':t['name'],'template':template,'proposals':trace})
        # Equal family opportunity first; no mandatory equal parent quota for open designs.
        quota=math.ceil(960/len(families))
        selected_by_family={fid:screen.diverse_select(rs,'selection_priority',quota) for fid,rs in families}
        for offset in range(quota):
            for fid,_ in families:
                rs=selected_by_family[fid]
                if offset<len(rs) and rs[offset]['smiles'] not in global_seen and len(rows)<960:
                    rows.append(rs[offset]);global_seen.add(rs[offset]['smiles'])
        if len(rows)<960:
            reserve=[r for _,rs in families for r in rs if r['smiles'] not in global_seen]
            for r in screen.diverse_select(reserve,'selection_priority',960-len(rows)):
                if r['smiles'] not in global_seen:rows.append(r);global_seen.add(r['smiles'])
        assert 900<=len(rows)<=1000,(target,len(rows))
        save(pool_path(target,'F'),{'target':target,'method':'F','rows':rows,'stats':[{'attempts':sum(len(x[1]) for x in families),'note':'valid preselection candidates; raw attempts retained in design_trace'}],
            'execution_mode':'Agent-designed alternative frameworks + local expansion'})
        csv_write(OUT/target/'F'/'generated.csv',rows)
        emit({'generation':target+'/F','selected':len(rows),'families':len(families)})
    save(OUT/'open_design_families.json',allfam)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('phase',choices=['setup','cde','f']);a=ap.parse_args()
    if a.phase=='setup':setup()
    elif a.phase=='cde':generate_cde()
    else:generate_f()
if __name__=='__main__':main()
