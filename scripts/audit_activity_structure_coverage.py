"""Read-only audit of published chemistry coverage; write separate audit tables."""
from pathlib import Path
from collections import Counter, defaultdict
import csv, hashlib, json, re

BASE = Path(__file__).resolve().parents[1] / 'runs/general_validation/all_papers/deliverables'
OUT = BASE.parent / 'activity_structure_audit_20261014'
OUT.mkdir(exist_ok=True)
METRICS = ['IC50', 'Ki', 'Kd', 'DC50', 'Dmax']

def write(name, rows):
    columns = list(dict.fromkeys(k for row in rows for k in row))
    with (OUT / name).open('w', encoding='utf-8-sig', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
        writer.writerows({k:json.dumps(v, ensure_ascii=False) if isinstance(v,(list,dict)) else v
                          for k,v in row.items()} for row in rows)

def missing_reason(c):
    if c['smiles']: return 'accepted_structure'
    if 'structure_conflict' in c['review_flags']: return 'conflicting_structure_candidates'
    if 'iupac_resolution_failed' in c['review_flags']: return 'iupac_not_resolved_to_accepted_structure'
    if not c['iupac_candidates']: return 'no_verified_iupac_or_usable_structure_record'
    return 'other_structure_review'

def no_name_context(article):
    si = article['si_status']
    statuses = {s['status'] for s in si}
    if not si: return 'no_si_file_in_bundle'
    if 'read_error' in statuses: return 'si_file_read_error_present'
    if statuses == {'no_local_text'}: return 'no_local_si_text'
    if not any(s.get('iupac_count',0) for s in si): return 'no_verified_iupac_in_selected_si_text'
    return 'other_iupac_names_found_but_this_label_unresolved'

def assay_group(dataset, target):
    if not target.strip(): return 'target_not_explicit_in_extracted_record'
    if re.search('NLRP3' if dataset=='nlrp3' else 'GSPT1', target, re.I):
        return 'dataset_target_explicit'
    if dataset == 'nlrp3' and re.search(r'IL[- ]?1|IL1', target, re.I):
        return 'IL1_functional_readout_without_explicit_NLRP3_target'
    return 'other_explicit_target_or_readout'

def stats(label, articles, compounds, observations):
    measurements=[o for o in observations if o['field'] in METRICS]
    sar=[o for o in observations if o['field']=='SAR']
    numeric={cid for o in measurements for cid in o['compound_ids']}
    linked_sar={cid for o in sar for cid in o['compound_ids']}
    main={c['compound_id'] for c in compounds if c['role'] in {'final','tested'}}
    structured={c['compound_id'] for c in compounds if c['smiles']}
    reasons=Counter(missing_reason(c) for c in compounds if not c['smiles'])
    return {'population':label,'articles':len(articles),'compound_article_records':len(compounds),
        'final_or_tested_compounds':len(main),'controls':sum(c['role']=='control' for c in compounds),
        'uncertain_roles':sum(c['role']=='uncertain' for c in compounds),
        'measurement_records':len(measurements),'compounds_with_selected_measurements':len(numeric),
        'final_or_tested_with_selected_measurements':len(main & numeric),
        'controls_with_selected_measurements':sum(c['role']=='control' and c['compound_id'] in numeric for c in compounds),
        'uncertain_roles_with_selected_measurements':sum(c['role']=='uncertain' and c['compound_id'] in numeric for c in compounds),
        'with_measurement_and_structure':len(numeric & structured),
        'final_or_tested_with_measurement_and_structure':len(main & numeric & structured),
        'with_measurement_missing_structure':len(numeric-structured),
        'sar_statements':len(sar),'compounds_with_linked_sar':len(linked_sar),
        'sar_only_no_selected_measurement':len(linked_sar-numeric),
        'neither_selected_measurement_nor_linked_sar':len(compounds)-len(numeric|linked_sar),
        'accepted_structures':len(structured),'missing_structures':len(compounds)-len(structured),
        'missing_no_verified_name':reasons['no_verified_iupac_or_usable_structure_record'],
        'missing_iupac_resolution':reasons['iupac_not_resolved_to_accepted_structure'],
        'missing_conflicts':reasons['conflicting_structure_candidates'],
        'missing_other':reasons['other_structure_review'],
        'articles_with_selected_measurements':len({o['article_id'] for o in measurements}),
        'articles_without_selected_measurements':len(articles)-len({o['article_id'] for o in measurements})}

datasets={name:json.loads((BASE/name/'knowledge.json').read_text(encoding='utf-8')) for name in ['nlrp3','gspt1']}
source_hashes={name:hashlib.sha256((BASE/name/'knowledge.json').read_bytes()).hexdigest() for name in datasets}
summaries=[]; article_rows=[]; compound_rows=[]; missing=[]; conflicts=[]; metrics=[]; assays=[]; role_rows=[]
all_articles=[];all_compounds=[];all_observations=[]
for dataset,d in datasets.items():
    articles={a['article_id']:a for a in d['articles']}
    by_metric=defaultdict(lambda:defaultdict(list));by_sar=defaultdict(list)
    for o in d['observations']:
        for cid in o['compound_ids']:
            if o['field'] in METRICS:by_metric[cid][o['field']].append(o)
            elif o['field']=='SAR':by_sar[cid].append(o)
    label='NLRP3_52' if dataset=='nlrp3' else 'GSPT1_55_current'
    summaries.append(stats(label,d['articles'],d['compounds'],d['observations']))
    populations=[(label,d['articles'],d['compounds'],d['observations'])]
    if dataset=='gspt1':
        old_ids={a['article_id'] for a in d['articles'] if a['name']!='52'}
        old=([a for a in d['articles'] if a['article_id'] in old_ids],
             [c for c in d['compounds'] if c['article_id'] in old_ids],
             [o for o in d['observations'] if o['article_id'] in old_ids])
        summaries.append(stats('GSPT1_54_before_supplement',*old))
        populations.append(('GSPT1_54_before_supplement',*old))
    for pop,aa,cc,oo in populations:
        for field in METRICS:
            obs=[o for o in oo if o['field']==field]
            if not obs:continue
            ids={cid for o in obs for cid in o['compound_ids']}
            metrics.append({'population':pop,'metric':field,'measurement_records':len(obs),
                'compound_article_records':len(ids),'articles':len({o['article_id'] for o in obs}),
                'compounds_with_structure':sum(c['compound_id'] in ids and bool(c['smiles']) for c in cc),
                'compounds_missing_structure':sum(c['compound_id'] in ids and not c['smiles'] for c in cc),
                'non_exact_or_bounded_records':sum(bool(re.search(r'[<>≤≥]',o['value'])) for o in obs),
                'zero_value_records':sum(bool(re.fullmatch(r'\s*0(?:\.0+)?\s*',o['value'])) for o in obs)})
    for a in sorted(d['articles'],key=lambda a:int(a['name'])):
        aid=a['article_id'];cs=[c for c in d['compounds'] if c['article_id']==aid];obs=[o for o in d['observations'] if o['article_id']==aid]
        row={'dataset':dataset,'paper_folder':a['name'],'article_id':aid,'title':a['title'],'doi':a['doi']}
        row.update({k:v for k,v in stats('',[a],cs,obs).items() if k not in ['population','articles']})
        for field in METRICS:
            oo=[o for o in obs if o['field']==field]
            row[field+'_records']=len(oo);row[field+'_compounds']=len({cid for o in oo for cid in o['compound_ids']})
        row['si_status']=a['si_status'];article_rows.append(row)
    for c in d['compounds']:
        a=articles[c['article_id']];measurements=[o for values in by_metric[c['compound_id']].values() for o in values]
        sar=by_sar[c['compound_id']];reason=missing_reason(c)
        row={'dataset':dataset,'paper_folder':a['name'],'article_id':a['article_id'],'compound_id':c['compound_id'],
            'label':c['label'],'role':c['role'],'has_selected_measurement':bool(measurements),
            'selected_measurement_count':len(measurements),'selected_fields':sorted(by_metric[c['compound_id']]),
            'has_linked_sar':bool(sar),'linked_sar_count':len(sar),'has_structure':bool(c['smiles']),
            'structure_status':reason,'iupac_candidate_count':len(c['iupac_candidates']),
            'structure_candidate_sources':sorted(set(s['source'] for s in c['structure_candidates'])),
            'review_flags':c['review_flags'],'title':a['title'],'doi':a['doi']}
        for field in METRICS:row[field+'_records']=len(by_metric[c['compound_id']].get(field,[]))
        compound_rows.append(row)
        if not c['smiles']:
            missing.append({**row,'no_name_context':no_name_context(a) if reason=='no_verified_iupac_or_usable_structure_record' else '',
                'iupac_candidates':c['iupac_candidates'],'structure_candidates':c['structure_candidates'],
                'compound_evidence':c['evidence'],'si_status':a['si_status'],
                'measurement_observation_ids':[o['observation_id'] for o in measurements]})
        if reason=='conflicting_structure_candidates':
            sources={s['source'] for s in c['structure_candidates'] if s.get('canonical_smiles')}
            kind='iupac_vs_csv_or_spreadsheet' if 'opsin' in sources and len(sources)>1 else 'multiple_iupac_names' if sources=={'opsin'} else 'multiple_csv_or_spreadsheet_rows'
            conflicts.append({**row,'conflict_source_type':kind,'iupac_candidates':c['iupac_candidates'],
                'structure_candidates':c['structure_candidates'],'compound_evidence':c['evidence']})
    for role in ['final','tested','control','uncertain']:
        cc=[c for c in d['compounds'] if c['role']==role]
        role_rows.append({'dataset':dataset,'role':role,'compound_records':len(cc),
            'with_selected_measurement':sum(any(by_metric[c['compound_id']].values()) for c in cc),
            'missing_structure':sum(not c['smiles'] for c in cc),
            'neither_selected_measurement_nor_linked_sar':sum(not by_metric[c['compound_id']] and not by_sar[c['compound_id']] for c in cc)})
    # Reconcile counts with the separately exported wide CSV and observation CSV.
    with (BASE/dataset/'compounds.csv').open(encoding='utf-8-sig',newline='') as stream:
        wide=list(csv.DictReader(stream))
    ids={c['compound_id'] for c in wide if any(c.get(f) for f in METRICS)}
    assert ids=={cid for cid,values in by_metric.items() if any(values.values())}
    with (BASE/dataset/'observations.csv').open(encoding='utf-8-sig',newline='') as stream:
        assert Counter(o['field'] for o in csv.DictReader(stream))==Counter(o['field'] for o in d['observations'])
    for kind in ['dataset_target_explicit','IL1_functional_readout_without_explicit_NLRP3_target','other_explicit_target_or_readout','target_not_explicit_in_extracted_record']:
        obs=[o for o in d['observations'] if o['field'] in METRICS and assay_group(dataset,o['target'])==kind]
        if obs:assays.append({'dataset':dataset,'assay_target_group':kind,'measurement_records':len(obs),
            'compound_records':len({cid for o in obs for cid in o['compound_ids']}),
            'target_strings':dict(Counter(o['target'] for o in obs))})
    all_articles+=d['articles'];all_compounds+=d['compounds'];all_observations+=d['observations']
summaries.append(stats('Combined_107',all_articles,all_compounds,all_observations))
assert len(compound_rows)==1938 and len(missing)==731 and len(conflicts)==10
assert all(s['compounds_with_selected_measurements']+s['sar_only_no_selected_measurement']+s['neither_selected_measurement_nor_linked_sar']==s['compound_article_records'] for s in summaries)
assert all(s['missing_no_verified_name']+s['missing_iupac_resolution']+s['missing_conflicts']+s['missing_other']==s['missing_structures'] for s in summaries)
for name,rows in [('dataset_summary.csv',summaries),('article_activity_summary.csv',article_rows),
                  ('compound_coverage.csv',compound_rows),('missing_structure_details.csv',missing),
                  ('structure_conflicts.csv',conflicts),('metric_summary.csv',metrics),
                  ('assay_target_summary.csv',assays),('role_summary.csv',role_rows)]:write(name,rows)
diagnostics={}
for ds in datasets:
    rows=[r for r in missing if r['dataset']==ds]
    diagnostics[ds]={'no_verified_name_context':dict(Counter(r['no_name_context'] for r in rows if r['no_name_context'])),
        'missing_by_role':dict(Counter(r['role'] for r in rows)),
        'conflict_types':dict(Counter(r['conflict_source_type'] for r in conflicts if r['dataset']==ds))}
report={'source_sha256':source_hashes,'summary':summaries,'metrics':metrics,'roles':role_rows,
    'assay_targets':assays,'missing_diagnostics':diagnostics,
    'definitions':{'identity':'Each compound is article-scoped; these are not globally deduplicated molecules.',
       'measurement':'Accepted selected metrics only: IC50/Ki/Kd for NLRP3 and DC50/Dmax for GSPT1. Bounds and inactive results are retained.',
       'no_measurement':'No accepted binding to a selected numeric metric. This does not establish that the original article has no activity data.',
       'SAR':'Compound-level or series-level explicit compound links; article-only SAR is not assigned to every compound.',
       'main_compound':'Role final or tested in the current inventory; these are model-assigned roles, not an independent expert label.',
       'no_verified_name':'No verified systematic-name candidate or usable accepted structure record; absence in selected text is not proof of absence in the entire SI.',
       'read_error_context':'An SI read error affects the article; it does not prove every missing name can be recovered from that file.',
       'conflict':'Different canonical candidate structures, potentially caused by source disagreement, incomplete stereochemistry, or incorrect identity matching.'}}
(OUT/'audit_summary.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
assert all(hashlib.sha256((BASE/name/'knowledge.json').read_bytes()).hexdigest()==sha for name,sha in source_hashes.items())
print(json.dumps(report,ensure_ascii=False,indent=2))
