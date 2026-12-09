"""Curated 60-member design hypothesis report; experimental evidence remains CSV-only."""
import csv
import hashlib
import html
import json
import re
from collections import Counter
from pathlib import Path
from rdkit import Chem, DataStructs, RDLogger, rdBase
from rdkit.Chem import Descriptors, Crippen, rdMolDescriptors, rdFingerprintGenerator, rdFMCS, Draw
from rdkit.Chem.Scaffolds import MurckoScaffold

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'outputs/gspt1_seed_designs'
SOURCE=ROOT/'outputs/gspt1_network/GSPT1_all.csv'
SEED='O=C1CCC(N2Cc3cc(CNC(=O)Nc4ccccc4)ccc3C2=O)C(=O)N1'
BASE=Chem.MolFromSmiles(SEED)
GEN=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
E=html.escape
RDLogger.DisableLog('rdApp.error')

# Terminal aromatic numbering: carbon attached to urea N is position 1.
FRAGMENTS=[
('3-F / 4-Me','c4cc(F)c(C)cc4','用较小F替代已有3-Cl/4-Me组合中的Cl，保留对位甲基的疏水体积，探索间位是否可缩小。','F可能不足以替代Cl的接触面积。','E2','先行'),
('3-Cl / 4-Et','c4cc(Cl)c(CC)cc4','从3-Cl/4-Me沿对位延长一个碳，探查甲基外侧是否还有可利用空间。','更大疏水基可能碰撞并增加脂溶性。','E2','先行'),
('3-F / 4-Et','c4cc(F)c(CC)cc4','将间位缩小与对位小幅延伸组合，尝试重分配末端占据体积。','两个变量同时改变，不能把结果归因于单一位点。','E2','扩展'),
('4-CHF2','c4ccc(C(F)F)cc4','以紧凑二氟甲基在对位探查介于卤素和较大碳基之间的体积与极性。','不是CN的等价改善；电子效应可能不利。','E1,E3','扩展'),
('3-F / 4-Cl','c4cc(F)c(Cl)cc4','保留已有对位Cl锚点，在间位用F作最小增量探针。','额外F也可能破坏合适构象。','E1,E2','先行'),
('3-Cl / 4-F','c4cc(Cl)c(F)cc4','结合已分别出现较低DC50的间位Cl与对位F，检验其兼容性而非假定效应相加。','两取代基的作用不一定可加。','E1,E2','先行'),
('3,4-diF','c4cc(F)c(F)cc4','以双F替代较大双Cl模式，保持取代方向但减少体积负担。','双Cl数据不能直接外推至双F。','E1,E2','先行'),
('2-F / 4-Cl','c4c(F)cc(Cl)cc4','对位Cl保留，邻位小F轻微改变芳基—脲扭转偏好。','邻位取代可能使脲偏离所需方向。','E1,E2','扩展'),
('2-F / 4-Me','c4c(F)cc(C)cc4','对位甲基提供体积，邻位F作为较小构象扰动；与间位F系列配对比较。','没有直接证明邻位F有益。','E2','扩展'),
('3,5-diF / 4-Me','c4cc(F)c(C)c(F)c4','围绕已有有利对位甲基用两个小F对称调节末端表面。','更多取代不代表更好，双侧F可能引起不利电子变化。','E2','扩展'),
('3-Cl / 4-OMe','c4cc(Cl)c(OC)cc4','保留间位Cl，以甲氧基代替甲基，引入一个受体并改变对位伸出方向。','醚氧的脱溶剂化和额外转动可能抵消接触收益。','E2','扩展'),
('3-F / 4-OMe','c4cc(F)c(OC)cc4','用较小间位F为对位甲氧基留出空间，探查极性与体积组合。','是否有受体配对位点未知。','E1,E2','扩展'),
('4-OCHF2','c4ccc(OC(F)F)cc4','以二氟甲氧基改变对位的极性方向，同时保留紧凑疏水外表面。','相较F/Cl更大，且不能推断代谢稳定性。','E1,E3','扩展'),
('3-Cl / 4-CHF2','c4cc(Cl)c(C(F)F)cc4','将3-Cl/4-Me中的甲基替换为二氟甲基，保留碳连接并调节电子分布。','可能增加体积及不利极性，非已知活性增益。','E2','先行'),
('3-F / 4-CHF2','c4cc(F)c(C(F)F)cc4','以较小间位F补偿对位二氟甲基的增大，作体积分配探针。','复合改动的解释性弱于单点替换。','E2','扩展'),
('3-Cl / 4-cyclopropyl','c4cc(Cl)c(C5CC5)cc4','对位用紧凑环丙基提供不同于乙基的三维疏水表面，控制柔性增长。','刚性体积可能超出可容忍范围。','E2,E3','扩展'),
('4-CH2OH','c4ccc(CO)cc4','保留对位碳连接并将末端改为羟基，探查该方向能否容忍极性。','增加供体可能降低细胞通透性；不保证溶解度改善。','E1,E3','扩展'),
('3-Cl / 4-CH2OH','c4cc(Cl)c(CO)cc4','保留间位Cl的疏水部分，将对位甲基氧化为羟甲基，形成极性配对探针。','对位可能处于疏水接触区，羟基会不利。','E2','扩展'),
('3-F / 4-CH2OH','c4cc(F)c(CO)cc4','用小F与羟甲基组合，降低大卤素负担并探查对位极性容忍。','可能同时失去Cl接触并增加脱溶剂化代价。','E1,E2','扩展'),
('3-Cl / 4-OCF3','c4cc(Cl)c(OC(F)(F)F)cc4','作为对位体积上界探针，以三氟甲氧基检验更宽疏水末端是否可用。','体积和脂溶性增幅较大，不列为首批。','E2,E3','探索'),
]
HOPS=[
('2-thienyl','c4cccs4','苯环改为较小五元含硫芳环，保留芳香面并重置末端轮廓。','环缩小会改变接触面积；含硫环存在代谢风险。'),
('3-thienyl','c4ccsc4','与2-thienyl构成连接方向对照，改变硫相对于脲的方位。','连接矢量变化可能削弱识别。'),
('5-Me-2-thienyl','c4ccc(C)s4','较小噻吩上补回一个甲基，尝试兼顾缩环与疏水体积。','不能假设甲基补偿能恢复苯环接触。'),
('5-Cl-2-thienyl','c4ccc(Cl)s4','将末端卤素线索迁移到五元芳环，保留一侧疏水伸出。','跨骨架的卤素效应无法从原系列直接外推。'),
('2-furyl','c4ccco4','以氧替代硫形成更小极性五元环，保留平面但减少疏水表面。','呋喃代谢与极性代价需关注。'),
('5-Me-2-furyl','c4ccc(C)o4','在呋喃缩环后补入甲基，探索极性与末端体积的平衡。','环氧原子的受体方向与原苯环不同，可能失活。'),
('2-thiazolyl','c4nccs4','五元N/S杂环提供新的受体方向，保留脲NH与芳香连接。','互变异构及电子变化可能影响脲构象。'),
('4-Me-2-thiazolyl','c4nc(C)cs4','在噻唑骨架上加入单甲基，补偿体积并探查局部疏水区。','甲基位置未有直接实验支持。'),
('2-oxazolyl','c4ncco4','较轻N/O五元环替换苯环，重排末端氢键受体。','受体未必有配对对象；脱溶剂化可能更高。'),
('3-isoxazolyl','c4nocc4','异噁唑改变N/O相邻排布，作为与噁唑不同的偶极方向探针。','不能从相似分子式推断相同活性。'),
('1-Me-pyrazol-4-yl','c4cnn(C)c4','N-甲基吡唑保留芳香性并避免新增NH供体，改变环尺寸和偶极。','增加受体仍可能不利于细胞活性。'),
('1-Me-imidazol-4-yl','c4cn(C)cn4','在五元环中重排两个N，探查不同极性和电离倾向。','电离状态未计算，暴露和结合方向不确定。'),
('cyclobutyl','C4CCC4','用小饱和环替代芳环，保留紧凑疏水体积并显著增加三维性。','失去芳香面，属于高风险跃迁。'),
('cyclopentyl','C4CCCC4','用五元饱和环提供中等体积三维末端，与四/六元环形成尺寸梯度。','构象自由度和接触模式会明显改变。'),
('cyclohexyl','C4CCCCC4','以六元饱和环测试芳香性是否必需，同时维持大致环原子数。','椅式构象不等价于苯环平面。'),
('oxetan-3-yl','C4COC4','小型含氧饱和环使末端更紧凑、更极性，探查不同三维识别面。','体积缩小且失去芳香性，失活风险较高。'),
('tetrahydropyran-4-yl','C4CCOCC4','保留六元体积并加入一个醚氧，作为cyclohexyl的极性配对。','受体可能埋入疏水区域。'),
('bicyclo[1.1.1]pentan-1-yl','C45CC(C4)C5','以刚性笼状骨架替代平面苯环，减少末端构象选择并拓展结构空间。','桥头连接方向与芳基不同，合成与活性风险均较高。'),
('benzofuran-5-yl','c4ccc5occc5c4','融合五元含氧环扩展芳香面，作为比自由联苯更刚性的尺寸上界探针。','CSV联苯记录变弱，扩环不应优先于小环方案。'),
('benzothiophen-5-yl','c4ccc5sccc5c4','融合含硫环改变极化性与芳香外形，与benzofuran组成元素配对。','融合增大和含硫代谢风险；仅探索。'),
]

def terminal(tail): return SEED.replace('c4ccccc4',tail)

def core_designs():
    rows=[]
    # Internal zero-based RDKit indexes in the user-supplied seed; displayed 1-based.
    for idx in (8,21,22):
        for tail,label in [('c4ccccc4','Ph'),('c4ccc(F)cc4','4-F-Ph'),('c4ccc(Cl)cc4','4-Cl-Ph')]:
            m=Chem.RWMol(Chem.MolFromSmiles(terminal(tail)))
            # Terminal additions occur before the final core atoms in the SMILES; use seed graph mapping.
            query=Chem.MolFromSmiles(SEED)
            mapping=m.GetSubstructMatch(query)
            target=mapping[idx]
            m.GetAtomWithIdx(target).SetAtomicNum(7)
            rows.append((f'母核 A{idx+1}：CH→N；末端 {label}',m.GetMol(),
                         '在保持稠合环大小与两个连接方向的前提下，引入单个芳环N改变核心表面的受体与电子分布。'+('末端沿已有F/Cl线索配置，但属于双区域改造。' if label!='Ph' else '末端保持原样，隔离母核变量。'),
                         '母核N可能产生不利脱溶剂化或改变局部构象；无直接同位点CSV证据。','E1,E5','探索'))
    for replacement,label,why,risk in [
        ('N2C(F)c3','母核苄位 CH2→CHF','小F在不扩环的情况下改变局部构象与电子环境。','新增未指定立体中心；可能改变母核取向。'),
        ('N2C(F)(F)c3','母核苄位 CH2→CF2','保持环大小并增加局部偶极，测试核心苄位是否容忍双F。','双F可能显著改变构象和稳定性。'),
        ('N2C(C)c3','母核苄位 CH2→CHMe','用单甲基作核心立体体积探针，而非直接增添羰基。','新增未指定立体中心及核心位阻。'),
        ('N2C5(CC5)c3','母核苄位螺环丙基','在核心苄位引入紧凑刚性三维体积，约束该局部形状。','螺环明显增大体积；合成可行性未验证。'),
    ]:
        rows.append((label,Chem.MolFromSmiles(SEED.replace('N2Cc3',replacement)),why,risk,'E5','探索'))
    for idx in (8,21,22):
        rw=Chem.RWMol(BASE); a=rw.AddAtom(Chem.Atom(9));rw.AddBond(idx,a,Chem.BondType.SINGLE)
        rows.append((f'母核 A{idx+1}：芳环 H→F',rw.GetMol(),'在保留母核全部骨架原子的情况下，用F逐位点探查核心环表面，避免直接改动脲与二酰亚胺。','末端F的有利记录不能证明母核F同样有利。','E1,E5','扩展'))
    for idx,nums,label in [(2,[9],'二酰亚胺 A3：CH2→CHF'),(3,[9],'二酰亚胺 A4：CH2→CHF'),(3,[9,9],'二酰亚胺 A4：CH2→CF2')]:
        rw=Chem.RWMol(BASE)
        for z in nums:
            a=rw.AddAtom(Chem.Atom(z));rw.AddBond(idx,a,Chem.BondType.SINGLE)
        rows.append((label,rw.GetMol(),'保留六元二酰亚胺NH及两个羰基，仅改变环上碳的氟取代，探索受体锚定区的细微几何与电子容忍。','直接扰动锚定环，可能完全丢失招募能力；单F新增立体问题。','E5','探索'))
    rw=Chem.RWMol(BASE);rw.GetAtomWithIdx(25).SetAtomicNum(16)
    rows.append(('母核内酰胺 C=O→C=S',rw.GetMol(),'保持连接拓扑，以硫代内酰胺测试核心羰基的尺寸与极化性需求；保留外部二酰亚胺。','C=S不等价于C=O，结合、氧化稳定性及安全性风险增加。','E5','探索'))
    return rows

EVIDENCE=[
('E1','末端对位小卤素的局部线索',[1099,1135,1153,1123,1111],
 '样本5：7（H）12 nM；13（4-Cl）3 nM；16（4-F）3 nM；11（3-Cl）6 nM；9（2-Cl）10 nM。小卤素的位置效应值得延伸，但不能推出所有吸电子基都有利。'),
('E2','组合取代并非简单叠加',[1189,1159,1165,1171,1177,1183],
 '样本5：3（3-Cl/4-Me）1 nM；18（2,4-diCl）7；19（2,6-diCl）10；20（2,4,6-triCl）7；22（3,5-diCl）8；23（3,4-diCl）4 nM。优先精细调整取代方向，而非堆叠卤素。'),
('E3','强吸电子及增大芳香面积的反向线索',[1099,1147,1061],
 '样本5：7为12 nM；15（4-CN）50 nM；21（邻位联苯）33 nM。不能将电子吸引、芳香面积或脂溶性增加直接当成活性提升。'),
('E4','脲NH及构象变化的风险',[1189,1067,1073,1088,1093],
 '样本5：3为1 nM；24（芳基侧脲N-Me）44 nM；25（苄基侧脲N-Me）10 nM；28（环脲）41 nM。29为15 nM但还改变末端，不是纯环化匹配对。本轮因此不优先封闭脲NH。'),
('E5','核心氧化状态不能随意互换',[1099,1105,1111,1117,1123,1129,1135,1141],
 '样本5：单内酰胺/相应双羰基核心：7/8为12/22 nM，9/10为10/18，11/12为6/12，13/14为3/13。核心羰基与几何变化可能敏感；此证据不支持任意核心改造会更好。'),
('E6','跨系列连接基的补充背景',[1053,726,728,705,432,455,281,225,227,228],
 'CSV亦含CC-90009型连接基记录，跨细胞和样本差异很大，仅说明数据中存在不同连接架构；不用于计算相对本母体的提升倍数。本轮保留脲以减少同时改动的变量。'),
]

def draw(mol,highlight=True,numbered=False):
    m=Chem.Mol(mol); atoms=[]; bonds=[]
    if highlight:
        result=rdFMCS.FindMCS([BASE,m],timeout=2,ringMatchesRingOnly=True,
                             atomCompare=rdFMCS.AtomCompare.CompareElements,bondCompare=rdFMCS.BondCompare.CompareOrderExact)
        q=Chem.MolFromSmarts(result.smartsString)
        match=m.GetSubstructMatch(q) if q else ()
        atoms=[a.GetIdx() for a in m.GetAtoms() if a.GetIdx() not in match]
        bonds=[b.GetIdx() for b in m.GetBonds() if b.GetBeginAtomIdx() in atoms or b.GetEndAtomIdx() in atoms]
    if numbered:
        for a in m.GetAtoms(): a.SetProp('atomNote','A'+str(a.GetIdx()+1))
    drawer=Draw.rdMolDraw2D.MolDraw2DSVG(390,240)
    drawer.drawOptions().minFontSize=12
    drawer.DrawMolecule(m,highlightAtoms=atoms,highlightBonds=bonds,
                        highlightAtomColors={i:(1,.78,.42) for i in atoms},highlightBondColors={i:(1,.78,.42) for i in bonds})
    drawer.FinishDrawing()
    return drawer.GetDrawingText().split('?>')[-1]

def build():
    OUT.mkdir(parents=True,exist_ok=True)
    source_hash=hashlib.sha256(SOURCE.read_bytes()).hexdigest()
    data=json.loads((ROOT/'outputs/gspt1_sar/sar_evidence.json').read_text(encoding='utf-8'))
    assert data['meta']['sha256']==source_hash,'CSV changed; regenerate audited evidence first'
    raw=list(csv.DictReader(SOURCE.open(encoding='utf-8-sig')))
    existing=set(); invalid=[]
    for rownum,row in enumerate(raw,2):
        mol=Chem.MolFromSmiles(row['smiles'])
        if mol:
            existing.add(Chem.MolToSmiles(mol,isomericSmiles=False))
        else: invalid.append(rownum)
    obs={o['row']['source_row']:o for o in data['observations']}
    assert Chem.MolToSmiles(BASE)==obs[1099]['smiles']
    for _,_,refs,_ in EVIDENCE:
        for r in refs:
            assert r in obs
            assert raw[r-2]['extracted_value']==obs[r]['row']['extracted_value']
    spec=[]
    for name,tail,why,risk,refs,priority in FRAGMENTS:
        spec.append(('F','外围片段优化',name,Chem.MolFromSmiles(terminal(tail)),why,risk,refs,priority))
    for name,tail,why,risk in HOPS:
        spec.append(('H','骨架跃迁',name,Chem.MolFromSmiles(terminal(tail)),why,risk,'E1,E3,E4','探索'))
    for name,mol,why,risk,refs,priority in core_designs():
        spec.append(('C','母核优化',name,mol,why,risk,refs,priority))
    assert Counter(s[0] for s in spec)=={'F':20,'H':20,'C':20}
    records=[];seen=set();counts=Counter(); seedfp=GEN.GetFingerprint(BASE)
    for code,category,name,mol,why,risk,refs,priority in spec:
        assert mol is not None,name
        Chem.SanitizeMol(mol)
        assert not any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()),name
        assert len(Chem.GetMolFrags(mol))==1,name
        smi=Chem.MolToSmiles(mol); topo=Chem.MolToSmiles(mol,isomericSmiles=False)
        assert topo not in seen,('duplicate',name)
        assert topo not in existing,('already in CSV',name,smi)
        seen.add(topo);counts[code]+=1
        centers=Chem.FindMolChiralCenters(mol,includeUnassigned=True)
        d=dict(id=f'{code}{counts[code]:02d}',category=category,code=code,name=name,smiles=smi,
               rationale=why,risk=risk,evidence_ids=refs.split(','),priority=priority,
               activity=None,predicted_activity=None,stereo_unassigned=sum(v=='?' for i,v in centers),
               mw=round(Descriptors.MolWt(mol),1),clogp=round(Crippen.MolLogP(mol),2),
               tpsa=round(rdMolDescriptors.CalcTPSA(mol),1),hbd=rdMolDescriptors.CalcNumHBD(mol),
               hba=rdMolDescriptors.CalcNumHBA(mol),rotb=rdMolDescriptors.CalcNumRotatableBonds(mol),
               similarity=round(DataStructs.TanimotoSimilarity(seedfp,GEN.GetFingerprint(mol)),3),
               scaffold=Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(mol)))
        d['svg']=draw(mol)
        records.append(d)
    write_report(records,data,obs,source_hash,invalid)
    export=[{k:v for k,v in d.items() if k!='svg'} for d in records]
    (OUT/'designs.json').write_text(json.dumps(dict(seed=SEED,source_sha256=source_hash,designs=export),ensure_ascii=False,indent=2),encoding='utf-8')
    writer=Chem.SDWriter(str(OUT/'designs.sdf'))
    for d in records:
        mol=Chem.MolFromSmiles(d['smiles']);mol.SetProp('_Name',d['id'])
        for k in ['category','name','rationale','risk','priority','stereo_unassigned']:
            mol.SetProp(k,str(d[k]))
        mol.SetProp('activity_status','Hypothesis only; no measured or predicted DC50')
        writer.write(mol)
    writer.close()
    # Representative structure contact sheet, not a biological validation.
    selected=[records[i] for i in [0,4,13,19,20,26,33,37,40,46,52,59]]
    Draw.MolsToGridImage([Chem.MolFromSmiles(d['smiles']) for d in selected],molsPerRow=3,
                        subImgSize=(450,270),legends=[d['id']+' '+d['code'] for d in selected]).save(str(OUT/'structure_check.png'))
    print(json.dumps(dict(counts=dict(counts),unique=len(seen),csv_invalid_rows=len(invalid),rdkit=rdBase.rdkitVersion,output=str(OUT/'design_report.html')),ensure_ascii=False))

def write_report(records,data,obs,source_hash,invalid):
    evhtml=[]
    for eid,title,refs,text in EVIDENCE:
        rows=[]
        for r in refs:
            o=obs[r]
            rows.append(f'<tr><td>{E(o["name"])}</td><td><b>{E(o["segment"])}</b></td><td>{E(o["cell"] or "未记录")} / {E(str(o["time_h"]) if o["time_h"] is not None else "未记录")} / {E(o["assay"] or "未记录")}</td><td>样本{o["article"]} · CSV记录{r} · 页{E(o["row"].get("page_index", ""))}</td></tr>')
        evhtml.append(f'<details id="{eid}" class="evidence"><summary>{eid}　{title}</summary><p>{text}</p><p class="muted">条件性设计线索：原始条件并不充分，不作为因果或统计显著性结论。</p><div class="scroll"><table><thead><tr><th>原文编号/名称</th><th>原始DC50</th><th>细胞 / 时间(h) / 方法</th><th>来源</th></tr></thead><tbody>{"".join(rows)}</tbody></table></div></details>')
    tabs=[]
    for code,title in [('F','外围片段优化'),('H','骨架跃迁'),('C','母核优化')]:
        rows=[]
        for d in [x for x in records if x['code']==code]:
            refs=' '.join(f'<a href="#{r}" class="ref">{r}</a>' for r in d['evidence_ids'])
            props=f'MW {d["mw"]} · cLogP {d["clogp"]} · TPSA {d["tpsa"]} Å²<br>HBD/HBA {d["hbd"]}/{d["hba"]} · RB {d["rotb"]} · 相似度 {d["similarity"]}'
            rows.append(f'<tr class="candidate" data-id="{d["id"]}" data-priority="{d["priority"]}"><td class="structure">{d["svg"]}<details><summary>SMILES / 复制</summary><code>{E(d["smiles"])}</code><button class="copy" data-id="{d["id"]}">复制SMILES</button></details></td><td><span class="id">{d["id"]}</span><h3>{E(d["name"])}</h3><p class="badge">{d["priority"]}设计</p><p>{props}</p><small>{d["stereo_unassigned"]} 个未指定立体中心；不代表单一异构体。</small></td><td><p>{E(d["rationale"])}</p><p>数据线索：{refs}</p><p class="muted">引用仅支持已有分子的观察；该候选及其改动效果没有实验支持。</p></td><td><p>{E(d["risk"])}</p><strong>DC50：无实验数据</strong><p class="muted">未做活性数值预测。</p></td></tr>')
        tabs.append(f'<section class="design-section" data-category="{code}"><h2>{title} <span>20 个</span></h2><div class="scroll"><table class="design-table"><thead><tr><th>结构与变化高亮</th><th>改造 / 计算性质</th><th>潜在理由与数据线索</th><th>可能失败的原因</th></tr></thead><tbody>{"".join(rows)}</tbody></table></div></section>')
    seed_properties=f'MW {Descriptors.MolWt(BASE):.1f} · cLogP {Crippen.MolLogP(BASE):.2f} · TPSA {rdMolDescriptors.CalcTPSA(BASE):.1f} Å²'
    payload=json.dumps([{k:v for k,v in d.items() if k!='svg'} for d in records],ensure_ascii=False).replace('</','<\\/')
    page='''<!doctype html><html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>GSPT1 母体衍生设计 · 60 个假设</title><style>
:root{--ink:#203045;--blue:#264e78;--line:#dce3eb;--muted:#63758a}*{box-sizing:border-box}body{margin:0;background:#f4f6f9;color:var(--ink);font:15px/1.65 'Segoe UI','Microsoft YaHei',sans-serif}main{max-width:1660px;margin:auto;padding:30px}h1{font-size:30px;line-height:1.35;margin:6px 0 14px}h2{font-size:23px}h2 span{font-size:15px;color:var(--muted);font-weight:400}h3{font-size:16px;margin:12px 0}p{margin:10px 0}a{color:#1b5795}header{border-bottom:2px solid var(--blue);padding-bottom:20px}.eyebrow{color:var(--blue);font-size:12px;letter-spacing:2px}.muted,small{color:var(--muted)}.lead{max-width:1100px}.seed{display:grid;grid-template-columns:410px 1fr;gap:28px;align-items:center;background:white;padding:20px;margin:24px 0;border:1px solid var(--line);border-radius:12px}.seed svg{width:100%;height:auto}.notice{border-left:3px solid #d48d22;padding:10px 16px;background:#fff7e9}.routes{display:grid;grid-template-columns:repeat(3,1fr);gap:18px}.routes>div{background:white;padding:16px;border:1px solid var(--line);border-radius:8px}.toolbar{position:sticky;top:0;background:#f4f6f9f5;padding:14px 0;z-index:10;display:flex;gap:10px;flex-wrap:wrap;align-items:center;border-bottom:1px solid var(--line)}button,select,input{font:inherit;border:1px solid #bac9d8;border-radius:6px;padding:8px 12px;background:white;color:var(--ink)}button{cursor:pointer}button.active{background:var(--blue);color:white}input{min-width:220px}.scroll{overflow:auto}table{width:100%;border-collapse:collapse;background:white}th{background:#27435f;color:white;text-align:left;padding:14px}td{vertical-align:top;padding:16px;border-bottom:1px solid var(--line)}.design-table{table-layout:fixed;min-width:1120px}.design-table th:nth-child(1){width:31%}.design-table th:nth-child(2){width:22%}.design-table th:nth-child(3){width:27%}.design-table th:nth-child(4){width:20%}.structure svg{display:block;width:100%;height:auto;min-height:215px;background:white}.id{font-size:19px;font-weight:700;color:var(--blue)}.badge{display:inline-block;background:#edf2f8;border-radius:4px;padding:2px 8px;font-size:12px}code{font:12px/1.6 Consolas,monospace;overflow-wrap:anywhere;white-space:pre-wrap}details{margin:12px 0}summary{cursor:pointer;color:var(--blue);font-weight:600}.evidence{background:white;border:1px solid var(--line);padding:14px 20px;border-radius:8px;scroll-margin-top:100px}.ref{padding:2px 5px;display:inline-block;background:#eaf0f8;margin-right:4px;border-radius:3px}.copy{font-size:12px;margin-top:8px}[hidden]{display:none!important}footer{margin-top:24px;font-size:12px;color:var(--muted)}@media(max-width:850px){main{padding:16px}.seed,.routes{grid-template-columns:1fr}.seed>div:first-child{max-width:430px}.toolbar{position:static}h1{font-size:25px}}@media print{.toolbar,button{display:none}main{padding:0}.design-section[hidden],.candidate[hidden]{display:revert!important}.scroll{overflow:visible}.design-table{min-width:0}tr{break-inside:avoid}.design-table td{padding:8px;font-size:11px}.structure svg{min-height:0}.seed{break-inside:avoid}}
</style></head><body><main><header><div class="eyebrow">GSPT1 / MEDICINAL CHEMISTRY DESIGN</div><h1>从一个母体出发的 60 个结构设计假设</h1><p class="lead">外围片段优化 20 个，骨架跃迁 20 个，母核优化 20 个。设计目标是提出可区分结构变量的候选，不是宣称候选已经具有高活性。</p><p class="notice">候选均无实验 DC50，也未使用活性预测模型。结构“新”仅指与当前CSV可解析结构去重后不同，未做文献、专利或商业数据库新颖性检索。</p></header>
<section class="seed"><div>__SEED_SVG__</div><div><h2>起点：CSV 样本 5，化合物 7</h2><p><b>已报告 GSPT1 DC50：12 nM</b>　来源：CSV记录1099，原文页4。</p><code>__SEED__</code><p>__SEED_PROPS__（RDKit计算值）</p><p>该输入是完整母体结构，不只是抽象母核。保留其立体未指定状态，未假定某个异构体更优。图中 A 编号仅对应输入SMILES原子顺序，非IUPAC位次。</p></div></section>
<div class="routes"><div><h3>F：外围片段优化</h3><p>保留二酰亚胺—异吲哚啉酮—苄基脲连接架构，改变末端苯环取代。首批可考虑 F01、F05、F06、F07、F14；“先行”是设计顺序，不是活性排名。</p></div><div><h3>H：骨架跃迁</h3><p>改变末端苯环的环尺寸、芳香性或融合拓扑，保留其余锚定与连接部分。不是整分子所有环系同时替换；H01/H02、H07/H09、H13–H17构成不同几何探针。</p></div><div><h3>C：母核优化</h3><p>在核心芳环、苄位或二酰亚胺环作原子/取代改变。C01–C09为位置×末端组合矩阵，C14–C16为核心F位置扫描；高风险改造放在探索组。</p></div></div>
<h2>数据如何约束设计</h2><p>先读 E1–E5 的同样本局部线索，再阅读候选。保留脲NH、避免默认叠加取代有利，并把核心氧化状态变化当作风险。跨样本DC50不用于候选排序。所有实验数值均来自CSV；机制背景仅参考<a href="https://www.nature.com/articles/nature18611">CRBN–GSPT1三元复合物原始研究</a>，未借此补充活性数据或声称做过对接。</p>
__EVIDENCE__
<div class="toolbar"><button class="tab active" data-cat="F">片段优化 20</button><button class="tab" data-cat="H">骨架跃迁 20</button><button class="tab" data-cat="C">母核优化 20</button><button class="tab" data-cat="all">全部 60</button><input id="search" aria-label="搜索候选" placeholder="搜索编号、片段或理由"><select id="priority" aria-label="设计顺序"><option value="">全部设计顺序</option><option>先行</option><option>扩展</option><option>探索</option></select><button id="download">下载候选JSON</button><button id="print">打印</button><span id="count" aria-live="polite"></span></div>
<p class="muted">橙色为相对输入结构的最大共同子结构之外的原子/相邻键；删除或缩环不能仅靠着色表达，以改造说明和完整结构为准。对称匹配可能选择等价位置。MW、cLogP、TPSA等为计算描述符，不是实验性质，也不是活性评分。</p>
__TABLES__
<footer><details><summary>方法与数据边界</summary><p>输入：GSPT1_all.csv；SHA256 __HASH__。共 __RAW__ 条原始记录；__INVALID__ 条SMILES记录无法解析，不参与结构去重。本次候选逐项由助手设计，RDKit __VERSION__ 完成价态/自由基/单组分/去重检查和二维绘图。未调用外部LLM API、未做分子对接、未完成合成可行性评估。</p><p>相似度为Morgan半径2、2048位Tanimoto，不用于推断效力。原CSV中缺失的细胞、时间与检测方法保持缺失；重复样本不是独立支持。本文件不引入新候选的实验活性。来源编号是原CSV的样本编号，不是已核实的论文DOI。</p><p>立体中心仍未指定，候选不应直接作为单一对映体采购或合成指令。电子/空间/极性理由均为假说；三元复合物形成、细胞暴露和靶点选择性均未验证。设计日期：2026-10-01。</p></details></footer></main>
<script id="data" type="application/json">__DATA__</script><script>
const records=JSON.parse(document.getElementById('data').textContent);let category='F';
function filter(){let n=0;const q=document.getElementById('search').value.toLowerCase(),p=document.getElementById('priority').value;document.querySelectorAll('.design-section').forEach(s=>{s.hidden=category!=='all'&&s.dataset.category!==category;s.querySelectorAll('.candidate').forEach(r=>{r.hidden=!!((p&&r.dataset.priority!==p)||(q&&!r.textContent.toLowerCase().includes(q)));if(!s.hidden&&!r.hidden)n++})});document.getElementById('count').textContent=n+' / 60 个候选';}
document.querySelectorAll('.tab').forEach(b=>b.addEventListener('click',()=>{category=b.dataset.cat;document.querySelectorAll('.tab').forEach(t=>t.classList.toggle('active',t===b));filter()}));document.getElementById('search').addEventListener('input',filter);document.getElementById('priority').addEventListener('change',filter);document.getElementById('print').addEventListener('click',()=>window.print());
document.querySelectorAll('.ref').forEach(a=>a.addEventListener('click',()=>{document.querySelector(a.getAttribute('href')).open=true}));
document.querySelectorAll('.copy').forEach(b=>b.addEventListener('click',async()=>{const s=records.find(d=>d.id===b.dataset.id).smiles;try{await navigator.clipboard.writeText(s);b.textContent='已复制'}catch{window.prompt('复制SMILES',s)}}));
document.getElementById('download').addEventListener('click',()=>{const u=URL.createObjectURL(new Blob([JSON.stringify(records,null,2)],{type:'application/json'}));const a=document.createElement('a');a.href=u;a.download='gspt1_60_design_hypotheses.json';a.click();setTimeout(()=>URL.revokeObjectURL(u),1000)});filter();
</script></body></html>'''
    repl={'__SEED_SVG__':draw(BASE,False,True),'__SEED__':E(SEED),'__SEED_PROPS__':seed_properties,
          '__EVIDENCE__':''.join(evhtml),'__TABLES__':''.join(tabs),'__HASH__':source_hash,
          '__RAW__':str(data['meta']['raw_rows']),'__INVALID__':str(len(invalid)),
          '__VERSION__':rdBase.rdkitVersion,'__DATA__':payload}
    for k,v in repl.items():page=page.replace(k,v)
    (OUT/'design_report.html').write_text(page,encoding='utf-8')

if __name__=='__main__':
    build()
    if (OUT/'locked_core_designs.json').exists():
        from merge_gspt1_design_reports import merge
        merge()
