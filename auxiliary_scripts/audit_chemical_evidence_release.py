"""Observed pre-CSV candidate validation from preserved staged-resolution logs.

No API calls and no new candidate generation. Candidate-level checks do not
constitute end-to-end ablations; missing evidence is never counted as tested.
"""
import json
from collections import defaultdict, Counter
from pathlib import Path
from audit_benchmark_release import ROOT, OUT, GOLD_ROOT, read, write, sha, aid
from evaluate_benchmark_release import canon, primary_match, usable, summary_scopes, ratio


def main():
    info={r['article_uid']:{'article_uid':r['article_uid'],'dataset':r['benchmark_group'],'journal':r['journal'],
          'article_type':r['article_type'],'sample_id':r['sample_id'],'split':r['split']} for r in read(OUT/'split_manifest.csv')}
    registry={r['gold_uid']:r for r in read(OUT/'audit/gold_registry.csv')}
    gs=defaultdict(list)
    for line,g in enumerate(read(GOLD_ROOT/'structure/SMILES_GOLD_FINAL.csv'),2):
        if registry[f'SG:{line}']['status']=='ELIGIBLE':gs[aid(g['dataset'],g['sample_id'])].append({**g,'gold_uid':f'SG:{line}'})
    inputs=[];candidates=[];records=[]
    for inv in read(OUT/'audit/snapshot_inventory.csv'):
        if inv['checkpoint']!='B':continue
        a=aid(inv['dataset'],inv['sample_id']);rawpath=inv['selected_file']
        p=Path(rawpath).parent.parent/'final_structure_resolution_from_parse.json' if rawpath else None
        inputs.append({**info[a],'path':str(p) if p else '', 'sha256':sha(p) if p and p.exists() else '',
                       'status':'AVAILABLE' if p and p.exists() else 'NO_STAGED_LOG',
                       'selection':'Sibling of frozen CP-B, not a search for newest/best run.'})
        if not p or not p.exists():continue
        data=json.loads(p.read_text(encoding='utf-8'))
        for ri,r in enumerate(data.get('records',[])):
            matches=[g for g in gs[a] if primary_match(g,r,a)]
            g=matches[0] if len(matches)==1 else None
            selected=r.get('final') or {};v=selected.get('validation') or {}
            records.append({**info[a],'path':str(p),'record_index_0based':ri,'compound_id':r.get('compound_id',''),
                'candidate_count':len(r.get('candidates',[])),'selected_smiles':selected.get('selected_smiles',''),
                'reliability':selected.get('reliability',''),'formula_observed':v.get('formula_match') is not None,
                'mz_observed':v.get('mz_pass') is not None,'overall_pass':v.get('overall_pass'),
                'pass_without_formula_or_mz':v.get('overall_pass') is True and v.get('formula_match') is None and v.get('mz_pass') is None})
            for ci,c in enumerate(r.get('candidates',[])):
                v=c.get('validation') or {};smiles=c.get('smiles') or v.get('canonical_smiles') or ''
                if not smiles:continue
                cc=canon(smiles);gg=canon(g['smiles']) if g else ('','')
                candidates.append({**info[a],'path':str(p),'record_index_0based':ri,'candidate_index_0based':ci,
                    'compound_id':r.get('compound_id',''),'compound_name':r.get('compound_name',''),
                    'source':c.get('source',''),'smiles':smiles,'rdkit_valid':bool(cc[0]),
                    'gold_uid':g['gold_uid'] if g else '', 'gold_smiles':g['smiles'] if g else '',
                    'gold_note':g.get('SMILES缺失备注','') if g else '',
                    'gold_provenance':g.get('supplement_provenance','') if g else '', 'scorable':g is not None,
                    'gold_correct_stereo':bool(cc[0]) and cc[0]==gg[0] if g else None,
                    'gold_correct_connectivity':bool(cc[1]) and cc[1]==gg[1] if g else None,
                    'formula_match':v.get('formula_match'),'mz_pass':v.get('mz_pass'),
                    'overall_pass':v.get('overall_pass'),'formula_text_raw':v.get('formula_text_raw',''),
                    'formula_from_smiles':v.get('formula_from_smiles',''),'mz_abs_error':v.get('mz_abs_error'),
                    'mz_abs_limit':v.get('mz_abs_limit'),'validation_json':json.dumps(v,ensure_ascii=False)})
    write(OUT/'chemistry/input_manifest.csv',inputs)
    write(OUT/'chemistry/candidate_audit.csv',candidates)
    write(OUT/'chemistry/selected_record_audit.csv',records)
    paired=[r for r in candidates if r['scorable'] and r['formula_match'] is not None and r['mz_pass'] is not None]
    write(OUT/'chemistry/false_passes.csv',[r for r in paired if not r['gold_correct_stereo'] and r['formula_match'] is True and r['mz_pass'] is True])
    write(OUT/'chemistry/false_rejections.csv',[r for r in paired if r['gold_correct_stereo'] and (r['formula_match'] is False or r['mz_pass'] is False)])
    summary=[]
    # Shared-pool comparisons on BOTH evidence are descriptive offline checks,
    # with exactly the same saved candidates, not regenerated model outputs.
    for population in ['all_saved_candidates','both_evidence_fixed_pool']:
        pool=[r for r in candidates if population=='all_saved_candidates' or (r['formula_match'] is not None and r['mz_pass'] is not None)]
        for mode in ['stereo','connectivity']:
            for check in ['rdkit_only','formula_only','formula_and_mz','available_formula_or_mz']:
                for sp,lev,key,rr in summary_scopes(pool):
                    applicable=lambda r: True if check=='rdkit_only' else r['formula_match'] is not None if check=='formula_only' else (r['formula_match'] is not None and r['mz_pass'] is not None) if check=='formula_and_mz' else (r['formula_match'] is not None or r['mz_pass'] is not None)
                    passed=lambda r: r['rdkit_valid'] and (True if check=='rdkit_only' else r['formula_match'] is True if check=='formula_only' else r['formula_match'] is True and r['mz_pass'] is True if check=='formula_and_mz' else r['formula_match'] is not False and r['mz_pass'] is not False)
                    tested=[r for r in rr if applicable(r)];scored=[r for r in tested if r['scorable']]
                    accepted=[r for r in scored if passed(r)]
                    wrong=[r for r in scored if not r['gold_correct_'+mode]];correct=[r for r in scored if r['gold_correct_'+mode]]
                    ncorrect=sum(r['gold_correct_'+mode] for r in accepted);wr=sum(not passed(r) for r in wrong);cr=sum(not passed(r) for r in correct)
                    summary.append({'split':sp,'scope_level':lev,'scope_key':key,'population':population,'equivalence':mode,'check':check,
                        'saved_candidate_rows':len(rr),'papers_with_candidate_rows':len({r['article_uid'] for r in rr}),
                        'tested_candidate_rows':len(tested),'evidence_availability':ratio(len(tested),len(rr)),
                        'scorable_tested':len(scored),'accepted_scorable':len(accepted),'correct_accepted':ncorrect,
                        'pass_precision':ratio(ncorrect,len(accepted)),'known_wrong_tested':len(wrong),'wrong_rejected':wr,
                        'wrong_interception_rate':ratio(wr,len(wrong)),'known_correct_tested':len(correct),
                        'correct_rejected':cr,'false_rejection_rate':ratio(cr,len(correct)),
                        'unit':'Saved pre-CSV candidate row; duplicates/correlated candidates not independent entities.'})
    write(OUT/'chemistry/validation_summary.csv',summary)
    # RDKit parse rates are also supplied for ALL raw stage records, independent
    # of whether a Gold identity is available (missing SMILES excluded here).
    native=json.loads((OUT/'audit/native_records.json').read_text(encoding='utf-8'));rates=[]
    for a in info:
        for stage in list('ABCDE')+['Final']:
            rr=native['final_csv'].get(a,[]) if stage=='Final' else native['cp'].get(a+':'+stage,[])
            raw=[p for p in rr if p.get('smiles')]
            rates.append({**info[a],'stage':stage,'raw_records':len(rr),'nonempty_records':len(raw),
                          'rdkit_valid_records':sum(bool(canon(p['smiles'])[0]) for p in raw)})
    write(OUT/'structure/rdkit_validity_article.csv',rates)
    sums=[]
    for stage in list('ABCDE')+['Final']:
        for sp,lev,key,rr in summary_scopes([r for r in rates if r['stage']==stage]):
            row={'split':sp,'scope_level':lev,'scope_key':key,'stage':stage,**{k:sum(r[k] for r in rr) for k in ['raw_records','nonempty_records','rdkit_valid_records']}}
            row['raw_nonempty_fraction']=ratio(row['nonempty_records'],row['raw_records']);row['rdkit_parse_rate']=ratio(row['rdkit_valid_records'],row['nonempty_records']);sums.append(row)
    write(OUT/'structure/rdkit_validity_summary.csv',sums)
    alljson=[p for rr in native['final_json'].values() for p in rr]
    findings={'staged_logs':sum(r['status']=='AVAILABLE' for r in inputs),'staged_records':len(records),'candidate_rows':len(candidates),
              'final_json_records':len(alljson),'nonempty_final_mass_check_payloads':sum(bool((p.get('verification') or {}).get('mass_check')) for p in alljson),
              'selected_pass_without_formula_or_mz':sum(r['pass_without_formula_or_mz'] for r in records)}
    (OUT/'chemistry/audit_summary.json').write_text(json.dumps(findings,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(findings));print(json.dumps([r for r in summary if r['split']=='test' and r['scope_level']=='overall' and r['equivalence']=='stereo'],ensure_ascii=True))


if __name__=='__main__':main()
