"""Check independent ledger totals and package reproducible activity results."""
from pathlib import Path
from collections import Counter
import csv
import hashlib
import json
import zipfile

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'outputs/activity_gold_evaluation_20260905'
def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
def digest(p): return hashlib.sha256(p.read_bytes()).hexdigest()

pred=rows(OUT/'prediction_audit.csv')
gold=rows(OUT/'gold_audit.csv')
comp=rows(OUT/'compound_audit.csv')
summary=rows(OUT/'summary_metrics.csv')
assert len(pred)==3540 and len(gold)==3219
assert Counter(p['status'] for p in pred)=={'TP':3091,'FP':102,'TARGET_SUPPORTED_AUX':57,'TARGET_GOLD_UNCOVERED':287,'OUT_OF_SCOPE':3}
matched=[p['gold_uid'] for p in pred if p['status']=='TP']
assert len(matched)==len(set(matched))==3091
assert set(matched)=={g['row_uid'] for g in gold if g['status']=='TP'}
assert all(p['gold_uid'].split(':')[0]==p['article_uid'] for p in pred if p['gold_uid'])
assert sum(int(c['in_gold']) for c in comp)==1334
assert sum(int(c['has_missing']) for c in comp if c['in_gold']=='1')==83
assert sum(int(c['has_error']) for c in comp if c['in_gold']=='1')==45
for s in summary:
    selector=lambda r: s['level']=='overall' or (r['article_uid'].split('_')[0]==s['name'] if s['level']=='journal' else r['article_uid'].split('_')[1]==s['name'] if s['level']=='article_type' else '_'.join(r['article_uid'].split('_')[:2])==s['name'])
    pp=[p for p in pred if selector(p)]; gg=[g for g in gold if selector(g)]
    tp=sum(p['status']=='TP' for p in pp); fp=sum(p['status']=='FP' for p in pp); fn=sum(g['status']=='FN' for g in gg)
    assert (tp,fp,fn)==tuple(int(s[k]) for k in ['tp','fp','fn'])
    assert abs(float(s['precision'])-tp/(tp+fp))<1e-12
    assert abs(float(s['recall'])-tp/(tp+fn))<1e-12
    assert abs(float(s['f1'])-2*tp/(2*tp+fp+fn))<1e-12
assert sum(p['metric']=='target_only' and p['status']=='TP' for p in pred)==84
assert sum(p['metric']=='pk' and p['status']=='TP' for p in pred)==154
assert sum(p['metric']=='other_targets' and p['status']=='TP' for p in pred)==276
assert sum(g['article_uid']=='JMC_INHIBITOR_34' and g['status']=='FN' for g in gold)==41
assert sum(g['article_uid']=='EJMC_DEGRADER_09' and g['status']=='FN' for g in gold)==26

inputs=rows(OUT/'input_manifest.csv')
for r in inputs:
    for side in ['prediction','gold']:
        assert digest(Path(r[side+'_path']))==r[side+'_sha256'], r['article_uid']

artifacts=sorted(p for p in OUT.iterdir() if p.is_file() and p.suffix in {'.csv','.json','.md','.xlsx'} and p.name not in {'workbook_data.json','semantic_candidates.json','delivery_checksums.json'})
source_files=[ROOT/'auxiliary_scripts/evaluate_activity_gold.py',ROOT/'auxiliary_scripts/package_activity_evaluation.py',ROOT/'tests/test_activity_gold_evaluation.py',ROOT/'docs/activity_benchmark/activity_gold_semantic_decisions_20260905.json',OUT/'build_workbook.mjs']
checks=[{'file':p.name,'sha256':digest(p),'bytes':p.stat().st_size} for p in artifacts]
with (OUT/'delivery_checksums.json').open('w',encoding='utf-8') as f: json.dump({'independent_ledger_checks':'passed','artifacts':checks},f,ensure_ascii=False,indent=2)
archive=OUT/'活性评价_数据与复算包.zip'
with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
    for p in artifacts+[OUT/'delivery_checksums.json']:
        z.write(p,'results/'+p.name)
    for p in source_files:
        z.write(p,'reproduce/'+p.name)
    for r in inputs:
        for side in ['prediction','gold']:
            z.write(r[side+'_path'],f"inputs/{side}/{r['article_uid']}.csv")
print(json.dumps({'independent_checks':'passed','input_hashes_rechecked':120,'archive':str(archive),'archive_sha256':digest(archive),'bytes':archive.stat().st_size},ensure_ascii=False,indent=2))
