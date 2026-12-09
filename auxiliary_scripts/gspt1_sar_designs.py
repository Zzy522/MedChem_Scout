"""Hypothesis-only, single-edit candidates anchored to existing within-scaffold pairs."""
from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold


def scaffold_key(mol):
    core=MurckoScaffold.GetScaffoldForMol(mol)
    Chem.RemoveStereochemistry(core)
    return Chem.MolToSmiles(core)


def propose(core_key, pairs, existing, limit=3):
    candidates=[]; seen=set(existing)
    for p in pairs:
        if not p['fold'] or p['fold']==1:
            continue
        best=p['b'] if p['fold']>1 else p['a']
        other=p['a'] if p['fold']>1 else p['b']
        mol=Chem.MolFromSmiles(best['smiles'])
        core=Chem.MolFromSmiles(core_key)
        match=set(mol.GetSubstructMatch(core))
        edits=[]
        # Small substituent probes; these are design hypotheses, not learned potency predictions.
        for atom in mol.GetAtoms():
            idx=atom.GetIdx()
            if idx in match or atom.GetDegree()!=1:
                continue
            z=atom.GetAtomicNum(); neighbour=atom.GetNeighbors()[0]
            if z in (9,17):
                target=17 if z==9 else 9
                rw=Chem.RWMol(mol); rw.GetAtomWithIdx(idx).SetAtomicNum(target)
                edits.append((rw, f'原子 {idx+1}：{atom.GetSymbol()} → {Chem.GetPeriodicTable().GetElementSymbol(target)}',
                              '在已有卤素位点作F/Cl互换，探索该侧链末端对尺寸与电子效应的容忍；改善方向未被现有数据证明。'))
            if z==6 and atom.GetTotalNumHs()==3 and neighbour.GetIsAromatic():
                for target in (9,17):
                    rw=Chem.RWMol(mol); replacement=Chem.Atom(target);rw.ReplaceAtom(idx,replacement)
                    edits.append((rw,f'原子 {idx+1}：芳环甲基 → {Chem.GetPeriodicTable().GetElementSymbol(target)}',
                                  '以已有芳环甲基位点为变量，探索小体积卤素替换；仅将这一位点作为潜在优化区域。'))
        # Additional designs probe a hydrogen adjacent to an existing non-core aromatic substituent.
        anchors={n.GetIdx() for a in mol.GetAtoms() if a.GetIdx() not in match for n in a.GetNeighbors() if n.GetIdx() in match and n.GetIsAromatic()}
        for idx in sorted({n.GetIdx() for a in anchors for n in mol.GetAtomWithIdx(a).GetNeighbors() if n.GetIsAromatic() and n.GetAtomicNum()==6 and n.GetTotalNumHs()==1}):
            rw=Chem.RWMol(mol); new=rw.AddAtom(Chem.Atom(9));rw.AddBond(idx,new,Chem.BondType.SINGLE)
            edits.append((rw,f'原子 {idx+1}：已有取代基相邻芳环 C–H → C–F',
                          '保留较低DC50分子的现有取代，邻位单点加F探索周边取代空间；并无证据保证活性提升。'))
        for rw,edit,rationale in edits:
            try:
                product=rw.GetMol();Chem.SanitizeMol(product)
                smi=Chem.MolToSmiles(product,isomericSmiles=True)
                if smi in seen or scaffold_key(product)!=core_key: continue
            except Exception:
                continue
            seen.add(smi)
            candidates.append(dict(smiles=smi,parent=best['name'],parent_smiles=best['smiles'],edit=edit,rationale=rationale,
                                   source_rows=[best['row']['source_row'],other['row']['source_row']],article=p['article'],
                                   parent_dc50=best['segment'],comparator=other['name'],comparator_dc50=other['segment'],
                                   measured_dc50=None,activity_prediction=None,status='设计假设；未合成/未测定状态未知；CSV无此结构记录',
                                   origin='本次助手制定片段设计规则，RDKit枚举并校验；未调用外部LLM或活性预测模型'))
            if len(candidates)>=limit: return candidates
    return candidates
