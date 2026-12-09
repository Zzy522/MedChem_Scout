"""Shared chemistry and auditable storage; no model-based property prediction."""
from __future__ import annotations
import json, hashlib, csv, os, sys, time
from pathlib import Path
from collections import Counter
from functools import lru_cache
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Descriptors, Crippen, rdMolDescriptors, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'outputs/design_benchmark_20261015'
SOURCE = ROOT / 'outputs/curated_design_20261015'
ASSETS = Path('D:/Work/YJS/LNQ1011JMC')
METHODS = ['A','B1','B2','B3','C','D','E']
NAMES = {'A':'R基团枚举','B1':'LibINVENT','B2':'GenMol V2','B3':'LibINVENT + GenMol V2','C':'Agent C · 通用设计','D':'Agent D · 实例参考','E':'Agent E · 显式 SAR'}
FPGEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=True)
RDLogger.DisableLog('rdApp.*')
def read(p): return json.loads(Path(p).read_text(encoding='utf-8'))
def save(p, data):
    p=Path(p); p.parent.mkdir(parents=True,exist_ok=True)
    tmp=p.with_suffix(p.suffix+'.tmp'); tmp.write_text(json.dumps(data,ensure_ascii=False,indent=2),encoding='utf-8'); os.replace(tmp,p)
def digest(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def emit(data): print(json.dumps(data,ensure_ascii=False),flush=True)
def tasks(): return read(OUT/'inputs/tasks.json')
def fp(m): return FPGEN.GetFingerprint(m)
def canonical(s):
    m=Chem.MolFromSmiles(s)
    if m is None or len(Chem.GetMolFrags(m))!=1 or any(a.GetAtomicNum()==0 for a in m.GetAtoms()): return None
    if any(a.GetAtomicNum() not in (1,6,7,8,9,15,16,17,35,53) for a in m.GetAtoms()): return None
    for a in m.GetAtoms(): a.SetAtomMapNum(0)
    return Chem.MolToSmiles(m,isomericSmiles=True)
@lru_cache(maxsize=32)
def core_info(template):
    m=Chem.MolFromSmiles(template); assert m is not None
    ds=[a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum()==0]
    anchors=[m.GetAtomWithIdx(i).GetNeighbors()[0].GetIdx() for i in ds]
    keep=[i for i in range(m.GetNumAtoms()) if i not in ds]; mapping={old:new for new,old in enumerate(keep)}
    rw=Chem.RWMol(m)
    for i in sorted(ds,reverse=True): rw.RemoveAtom(i)
    core=rw.GetMol(); Chem.SanitizeMol(core)
    return core,[mapping[i] for i in anchors]
def validate(s,task):
    s=canonical(s)
    if not s: return None,'invalid_or_disconnected'
    if '@' in s and '@' not in task['parent_smiles']: return None,'assigned_unreported_stereochemistry'
    m=Chem.MolFromSmiles(s); core,anchors=core_info(task['template'])
    # Some pretrained representations omit bond stereochemistry. Inherit only the
    # explicitly fixed core's configuration; never invent sidechain stereochemistry.
    specified=[b for b in core.GetBonds() if b.GetStereo() in (Chem.BondStereo.STEREOE,Chem.BondStereo.STEREOZ)]
    if specified:
        for match in m.GetSubstructMatches(core,useChirality=False,uniquify=False,maxMatches=100):
            changed=False
            for cb in specified:
                tb=m.GetBondBetweenAtoms(match[cb.GetBeginAtomIdx()],match[cb.GetEndAtomIdx()])
                if tb.GetStereo()!=Chem.BondStereo.STEREONONE:continue
                sa=[match[i] for i in cb.GetStereoAtoms()]
                if tb.GetBeginAtomIdx()!=match[cb.GetBeginAtomIdx()]:sa.reverse()
                tb.SetStereoAtoms(*sa);tb.SetStereo(cb.GetStereo());changed=True
            if changed:
                Chem.SetDoubleBondNeighborDirections(m);Chem.AssignStereochemistry(m,cleanIt=False,force=True)
                s=Chem.MolToSmiles(m,isomericSmiles=True)
            break
    for match in m.GetSubstructMatches(core,useChirality=True,uniquify=False,maxMatches=1000):
        mapped=set(match); okay=True
        for ci,mi in enumerate(match):
            ca=core.GetAtomWithIdx(ci); ma=m.GetAtomWithIdx(mi)
            ext=[b for b in ma.GetBonds() if b.GetOtherAtomIdx(mi) not in mapped]
            if ci not in anchors and ext: okay=False;break
            if ci in anchors and (len(ext)!=1 or ext[0].GetBondType()!=Chem.BondType.SINGLE): okay=False;break
            if ca.GetFormalCharge()!=ma.GetFormalCharge(): okay=False;break
        if okay:
            if s==task['parent_smiles']: return None,'unchanged_parent'
            return s,'valid'
    return None,'core_or_attachment_mismatch'
def assemble(template, decorations):
    m=Chem.MolFromSmiles(template)
    ds=[a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum()==0]
    if len(ds)!=len(decorations): return None
    # Stable atom maps keep the task-defined site order despite later canonicalization.
    for i,idx in enumerate(ds): m.GetAtomWithIdx(idx).SetAtomMapNum(900+i)
    for i,s in enumerate(decorations):
        frag=Chem.MolFromSmiles(s)
        if frag is None or len(Chem.GetMolFrags(frag))!=1:return None
        fd=[a.GetIdx() for a in frag.GetAtoms() if a.GetAtomicNum()==0]
        if len(fd)!=1 or frag.GetAtomWithIdx(fd[0]).GetDegree()!=1:return None
        idx=next(a.GetIdx() for a in m.GetAtoms() if a.GetAtomMapNum()==900+i)
        ni=m.GetAtomWithIdx(idx).GetNeighbors()[0].GetIdx(); off=m.GetNumAtoms(); fj=fd[0]+off
        nj=frag.GetAtomWithIdx(fd[0]).GetNeighbors()[0].GetIdx()+off
        rw=Chem.RWMol(Chem.CombineMols(m,frag));rw.AddBond(ni,nj,Chem.BondType.SINGLE)
        for j in sorted([idx,fj],reverse=True):rw.RemoveAtom(j)
        m=rw.GetMol()
        try: Chem.SanitizeMol(m)
        except Exception:return None
    for a in m.GetAtoms():a.SetAtomMapNum(0)
    return Chem.MolToSmiles(m,isomericSmiles=True)
def properties(s):
    m=Chem.MolFromSmiles(s)
    return {'mw':round(Descriptors.MolWt(m),2),'clogp':round(Crippen.MolLogP(m),3),'tpsa':round(rdMolDescriptors.CalcTPSA(m),2),
      'hbd':rdMolDescriptors.CalcNumHBD(m),'hba':rdMolDescriptors.CalcNumHBA(m),'rotatable_bonds':rdMolDescriptors.CalcNumRotatableBonds(m),
      'rings':rdMolDescriptors.CalcNumRings(m),'fraction_csp3':round(rdMolDescriptors.CalcFractionCSP3(m),3),
      'unspecified_stereocenters':sum(c=='?' for _,c in Chem.FindMolChiralCenters(m,includeUnassigned=True))}
def pool_path(target,method):return OUT/target/method/'generation.json'
def row(s,task,method,**extra):
    return {'id':hashlib.sha256((task['target']+'|'+s).encode()).hexdigest()[:16], 'smiles':s,'target':task['target'],
      'method':method,'parent_id':task['id'],'parent_name':task['name'],**extra}
def csv_write(path,rows):
    p=Path(path);p.parent.mkdir(parents=True,exist_ok=True)
    keys=list(dict.fromkeys(k for r in rows for k in r))
    with p.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=keys);w.writeheader()
        for r in rows:w.writerow({k:json.dumps(v,ensure_ascii=False) if isinstance(v,(dict,list)) else v for k,v in r.items()})
