"""Offline source and identity audit preceding the 12/48 benchmark release."""
import csv
import hashlib
import json
import os
import re
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = Path(os.environ.get('BENCHMARK_RELEASE_OUT', ROOT / 'outputs/benchmark_release_20260906'))
GOLD_ROOT = Path(os.environ.get('BENCHMARK_GOLD_ROOT', ROOT / 'outputs/GOLD_FINAL_60'))
EXTERNAL = Path(r'D:\Work\YJS\Agent\Test_pdf\All_in_output\boosttable')
DEV = {'EJMCAgonist': {2,10}, 'EJMCDegrader': {2,7}, 'EJMCInhibitor': {3,7},
       'JMCAgonist': {2,22}, 'JMCDegrader': {7,8}, 'JMCInhibitor': {14,15}}


def read(p):
    with Path(p).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def write(p, rows, fields=None):
    p = Path(p); p.parent.mkdir(parents=True, exist_ok=True)
    if fields is None:
        fields = list(dict.fromkeys(k for r in rows for k in r))
    with p.open('w', encoding='utf-8-sig', newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,extrasaction='raise');w.writeheader();w.writerows(rows)


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def aid(dataset, sample):
    m=re.fullmatch(r'(EJMC|JMC)(Agonist|Degrader|Inhibitor)',dataset)
    return f'{m[1]}_{m[2].upper()}_{int(sample):02d}'


def labels(r, gold=False):
    cols=['compound_id','compound_name']
    if gold: cols+=['duplicate_compound_ids','duplicate_compound_names']
    return {x.strip() for k in cols for x in str(r.get(k,'') or '').split(' | ') if x.strip()}


def main():
    split=[]; files=[]
    def track(p, role):
        p=Path(p)
        files.append({'role':role,'path':str(p.resolve()),'sha256':sha(p),'bytes':p.stat().st_size})
    manifest=ROOT/'outputs/benchmark_v2_20260905/activity_split_manifest_v2.csv'
    track(manifest,'prediction_manifest')
    for m in read(manifest):
        row={k:m[k] for k in ['article_uid','benchmark_group','journal','article_type','sample_id']}
        row.update(split='development' if int(m['sample_id']) in DEV[m['benchmark_group']] else 'test',
                   split_basis='AUTHOR_CONFIRMED_DEVELOPMENT_HISTORY_AFTER_SCORE_REVIEW',
                   membership_note='Historical use supplied by author; membership was documented after per-paper scores were shown.',
                   activity_prediction_path=str(ROOT/m['activity_csv']),activity_prediction_sha256=m['activity_csv_sha256'])
        assert sha(ROOT/m['activity_csv'])==m['activity_csv_sha256']
        track(ROOT/m['activity_csv'],'activity_prediction')
        split.append(row)
    assert len(split)==60 and sum(r['split']=='test' for r in split)==48
    for d in DEV:
        assert sum(r['benchmark_group']==d and r['split']=='development' for r in split)==2
    write(OUT/'split_manifest.csv',split)
    gold_path=GOLD_ROOT/'structure/SMILES_GOLD_FINAL.csv'
    gold=read(gold_path);track(gold_path,'structure_gold')
    excluded=GOLD_ROOT/'audit/final_structure_exclusions.csv';track(excluded,'structure_exclusions')
    for p in (GOLD_ROOT/'activity').rglob('*.csv'):track(p,'activity_gold')
    sg=defaultdict(list)
    for i,r in enumerate(gold,2):sg[aid(r['dataset'],r['sample_id'])].append({'csv_row':i,**r})
    merged_path=GOLD_ROOT/'review/compounds_merged_all_annotated.csv'
    merged=read(merged_path);track(merged_path,'annotations')
    finals={}; finaljson={}; cps={}; inventory=[]
    for d in DEV:
        p=EXTERNAL/d/'export/compounds_smiles.csv';track(p,'final_structure_csv')
        for i,r in enumerate(read(p),2):finals.setdefault(aid(d,r['sample_id']),[]).append({'csv_row':i,**r})
    inv_path=ROOT/'outputs/benchmark_v2_20260905/cp_no_gold/snapshot_inventory.csv'
    track(inv_path,'snapshot_inventory_reference')
    for inv in read(inv_path):
        a=aid(inv['dataset'],inv['sample_id']);stage=inv['checkpoint'];p=inv['selected_file']
        records=[]
        if p:
            track(p,'CP-'+stage);actual=sha(p)
            inv={**inv,'previous_sha256':inv['file_sha256'],'current_sha256':actual,'hash_unchanged':actual==inv['file_sha256']}
            records=json.loads(Path(p).read_text(encoding='utf-8'))['compounds']
        cps[a,stage]=records;inventory.append(inv)
    write(OUT/'audit/snapshot_inventory.csv',inventory)
    for s in split:
        a=s['article_uid'];p=EXTERNAL/s['benchmark_group']/s['sample_id']/'main_final_output_from_parse.json'
        if p.exists():
            track(p,'final_json');finaljson[a]=json.loads(p.read_text(encoding='utf-8')).get('compounds',[])
    audits=[]
    for r in merged:
        if r.get('SMILES缺失备注','').strip()!='C':continue
        a=r['article_uid'];keys=labels(r);matches=[g for g in sg[a] if keys & labels(g,True)]
        row={k:r[k] for k in ['article_uid','dataset','sample_id','compound_id','compound_name','smiles','verification_status','source_file','source_csv_row']}
        row.update(source_note='C',meaning='AUTHOR: incorrect IUPAC in paper',
                   gold_matches=len(matches),gold_ids=' | '.join(g['compound_id'] for g in matches),
                   gold_csv_rows=' | '.join(str(g['csv_row']) for g in matches),
                   gold_notes=' | '.join(g['SMILES缺失备注'] for g in matches),
                   gold_smiles=' | '.join(g['smiles'] for g in matches),
                   gold_provenance=' | '.join(g.get('supplement_provenance','') for g in matches))
        for stage in 'ABCDE':
            mm=[p for p in cps.get((a,stage),[]) if keys & labels(p)]
            row['CP_'+stage+'_records']=json.dumps(mm,ensure_ascii=False)
        for name,source in [('final_csv',finals),('final_json',finaljson)]:
            mm=[p for p in source.get(a,[]) if keys & labels(p)]
            row[name+'_records']=json.dumps(mm,ensure_ascii=False)
        audits.append(row)
    write(OUT/'audit/C_annotation_trace.csv',audits)
    print('C annotation trace:')
    for r in audits:
        print(json.dumps({k:r[k] for k in ['article_uid','compound_id','verification_status','gold_ids','gold_notes','gold_provenance','final_csv_records']},ensure_ascii=True))
    # Freeze complete native records for the scoring stage, including fields
    # required for attribution. Record-level identifiers never use SMILES.
    (OUT/'audit/native_records.json').write_text(json.dumps({
        'cp':{a+':'+s:rr for (a,s),rr in cps.items()},'final_csv':finals,'final_json':finaljson
    },ensure_ascii=False),encoding='utf-8')
    for name in ['article_metrics.csv','compound_audit.csv','prediction_audit.csv','gold_audit.csv','input_manifest.csv','validation.json']:
        track(ROOT/'outputs/benchmark_final_evaluation_20260906/activity'/name,'activity_evaluation')
    track(ROOT/'outputs/benchmark_v2_20260905/activity_semantic_decisions_v2.json','semantic_decisions')
    write(OUT/'input_manifest.csv',files)
    print(json.dumps({'articles':60,'development':12,'test':48,'C_annotation_rows':len(audits),'input_files':len(files),
                      'changed_snapshots':sum(r.get('hash_unchanged') is False for r in inventory)}))


if __name__=='__main__':main()
