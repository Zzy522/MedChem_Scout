from common import *
import re,csv
def main():
    results=[];count=0
    for target in ['nlrp3','gspt1']:
        for method in METHODS:
            for stage in ['initial','full']:
                d=read(OUT/target/method/f'{stage}_results.json')
                for branch in ['novelty','activity']:
                    expected=d[branch];sdf=OUT/target/method/f'{stage}_{branch}.sdf';cp=sdf.with_suffix('.csv')
                    mols=list(Chem.SDMolSupplier(str(sdf),removeHs=False));csvrows=list(csv.DictReader(cp.open(encoding='utf-8-sig',newline='')))
                    okay=len(mols)==len(expected)==len(csvrows)
                    for m,r,cr in zip(mols,expected,csvrows):
                        okay=okay and m is not None and m.GetProp('_Name')==r['id'] and canonical(Chem.MolToSmiles(m,isomericSmiles=True))==r['smiles'] and cr['id']==r['id']
                        count+=1
                    results.append({'library':f'{target}/{method}/{stage}/{branch}','rows':len(expected),'pass':bool(okay)})
    html=(OUT/'library_review.html').read_text(encoding='utf-8');start=html.index('const DATA=')+len('const DATA=');end=html.index('\nconst $',start)-1
    data=json.loads(html[start:end]);referrors=[]
    for l in data['libraries']:
        for mid in l['ids']:
            if mid not in data['molecules'] or mid not in data['svgs']:referrors.append(mid)
            r=data['molecules'][mid]
            for eid in r.get(l['stage']+'_review',{}).get('evidence_ids',[]):
                if eid not in data['evidence']:referrors.append(eid)
    assert len(data['libraries'])==56 and not data['pending']
    assert all(x['pass'] for x in results) and not referrors
    out={'branch_libraries':len(results),'sdf_csv_rows_verified':count,'all_passed':True,'html_views':len(data['libraries']),'missing_html_links':referrors,'checks':results}
    save(OUT/'export_validation.json',out);emit({k:v for k,v in out.items() if k!='checks'})
if __name__=='__main__':main()
