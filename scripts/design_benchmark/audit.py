"""Data-integrity audit, including independent connectivity/stereo checks and input hashes."""
from common import *
from rdkit.Chem import Draw
def main():
    checks=[];ts={t['id']:t for t in tasks()};grid=[];legends=[]
    for x in read(OUT/'protocol.json')['source_inputs']:
        checks.append({'check':'source_input_unchanged','path':x['path'],'pass':digest(x['path'])==x['sha256']})
    for target in ['nlrp3','gspt1']:
        for method in METHODS:
            p=pool_path(target,method)
            if not p.exists():checks.append({'check':'pool_exists','target':target,'method':method,'pass':False,'pending':True});continue
            rows=read(p)['rows'];issues=[]
            if not 100<=len(rows)<=1000:issues.append('pool_count')
            if len({r['smiles'] for r in rows})!=len(rows):issues.append('duplicates')
            for r in rows:
                m=Chem.MolFromSmiles(r['smiles']);t=ts[r['parent_id']];core,_=core_info(t['template'])
                if m is None or len(Chem.GetMolFrags(m))!=1:issues.append(r['id']+':invalid')
                elif not m.HasSubstructMatch(core,useChirality=True):issues.append(r['id']+':core_or_stereo')
                if r['id']!=hashlib.sha256((target+'|'+r['smiles']).encode()).hexdigest()[:16]:issues.append(r['id']+':identity')
            checks.append({'check':'pool_chemical_integrity','target':target,'method':method,'pass':not issues,'rows':len(rows),'parent_count':len({r['parent_id'] for r in rows}),'issues':issues[:10]})
            for pid in ts:
                rr=next((r for r in rows if r['parent_id']==pid),None)
                if rr:grid.append(Chem.MolFromSmiles(rr['smiles']));legends.append(f'{target.upper()} {method} / {ts[pid]["name"]}')
            for stage,cap in [('initial',50),('full',15)]:
                q=OUT/target/method/f'{stage}_results.json'
                if not q.exists():continue
                d=read(q);ids={r['id'] for r in rows};issues=[]
                for branch in ['novelty','activity']:
                    if len(d[branch])>cap:issues.append('cap')
                    for r in d[branch]:
                        v=r.get(stage+'_review',{})
                        if r['id'] not in ids:issues.append('not_from_pool')
                        if not v.get('reason'):issues.append('missing_reason')
                        if v.get('unrecognized_citations'):issues.append('unrecognized_citation')
                        if not r.get('numeric_filter_pass'):issues.append('failed_numeric_filter')
                checks.append({'check':stage+'_integrity','target':target,'method':method,'pass':not issues,'issues':issues})
    if grid:
        # Full molecule sample grid for visual inspection, one representative per parent and route.
        Draw.MolsToGridImage(grid[:40],molsPerRow=5,subImgSize=(420,280),legends=legends[:40]).save(str(OUT/'generation_structure_audit.png'))
    status={'checks':checks,'failed':sum(not x['pass'] and not x.get('pending') for x in checks),'pending':sum(x.get('pending',False) for x in checks)}
    save(OUT/'validation.json',status);emit({'checks':len(checks),'failed':status['failed'],'pending':status['pending']})
    if status['failed']:raise RuntimeError('Chemical integrity check failed')
if __name__=='__main__':main()
