"""Frozen 12/48 offline scoring, identity audits and publication data tables.

Primary structure results align the Gold primary paper ID (not a structure-set
hit). Gold-derived alias aggregation is reported separately. Activity semantic
decisions are inherited from the existing audited comparison, never invented.
"""
import json
import math
import re
import unicodedata
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger, rdBase
from scipy.stats import beta

from audit_benchmark_release import ROOT, OUT, GOLD_ROOT, EXTERNAL, read, write, sha, aid

STAGES = ['A','B','C','D','E','Final']
POLICIES = {'P1':set(), 'P2':{'A','B1'}, 'P3':{'A'}}
MODES = ['stereo_sensitive','connectivity_only']
TIERS = {'High only':{'High-Confidence'}, 'Medium only':{'Medium-Confidence'},
         'High + Medium':{'High-Confidence','Medium-Confidence'},
         'Tentative (review)':{'Tentative'}}
BAD = {'','unassigned','unknown','n/a','na','none','null','nan'}
BOOT = 2000
SEED = 20260906
RDLogger.DisableLog('rdApp.error')


def norm(s, article=''):
    s=unicodedata.normalize('NFKC',str(s or '')).strip().replace('−','-').replace('–','-').replace('‑','-')
    s=re.sub(r'\s+',' ',s)
    if article=='EJMC_AGONIST_03':s=re.sub(r'^4月(\d+)日$',lambda m:'4-'+str(int(m[1])),s)
    return s


def usable(s):return norm(s).lower() not in BAD


def labelset(row,article,extra=False):
    cols=['compound_id','compound_name']
    if extra:cols+=['duplicate_compound_ids','duplicate_compound_names']
    return {norm(s,article) for c in cols for s in str(row.get(c,'') or '').split(' | ') if usable(s)}


@lru_cache(maxsize=20000)
def canon(s):
    s=str(s or '').strip()
    m=Chem.MolFromSmiles(s) if s else None
    return (Chem.MolToSmiles(m,isomericSmiles=True),Chem.MolToSmiles(m,isomericSmiles=False)) if m else ('','')


def state(pred, g, mode):
    raw=[p.get('smiles','') for p in pred if str(p.get('smiles','') or '').strip()]
    if not raw:return 'MISSING'
    values=[canon(s) for s in raw]
    if any(not v[0] for v in values):return 'INVALID'
    idx=0 if mode=='stereo_sensitive' else 1
    ss={v[idx] for v in values}
    if len(ss)>1:return 'CONFLICT'
    if ss=={g['_canon'][idx]}:return 'CORRECT'
    if idx==0 and {v[1] for v in values}=={g['_canon'][1]}:return 'STEREO_ERROR'
    return 'CONNECTIVITY_ERROR'


def ratio(n,d):return n/d if d else None


def metrics(c):
    tp,fp,fn=[c[k] for k in ('tp','fp','fn')]
    return {'precision':ratio(tp,tp+fp),'recall':ratio(tp,tp+fn),'f1':ratio(2*tp,2*tp+fp+fn)}


def counts(tp,npred,ngold):
    assert 0<=tp<=min(npred,ngold),(tp,npred,ngold)
    return {'n_gold':ngold,'n_pred_scored':npred,'tp':tp,'fp':npred-tp,'fn':ngold-tp}


def cp_interval(k,n):
    if not n:return (None,None)
    return (0. if not k else float(beta.ppf(.025,k,n-k+1)),
            1. if k==n else float(beta.ppf(.975,k+1,n-k)))


def summary_scopes(rows):
    for split in ['test','development','all60']:
        rr=[r for r in rows if split=='all60' or r['split']==split]
        yield split,'overall','ALL',rr
        for level in ['dataset','journal','article_type']:
            for key in sorted({r[level] for r in rr}):
                yield split,level,key,[r for r in rr if r[level]==key]


def summarize(papers,dims,path):
    grouped=defaultdict(list)
    for r in papers:grouped[tuple(r[k] for k in dims)].append(r)
    summaries=[]
    for dvals,allrows in grouped.items():
        for split,level,key,rr in summary_scopes(allrows):
            if not rr:continue
            c={k:sum(r[k] for r in rr) for k in ['n_gold','n_pred_scored','tp','fp','fn']}
            out={**dict(zip(dims,dvals)),'split':split,'scope_level':level,'scope_key':key,
                 'articles_scanned':len(rr),'articles_evaluable':sum(r['n_gold']>0 for r in rr),**c,**metrics(c)}
            arr=np.array([[r[k] for k in ['tp','fp','fn']] for r in rr],dtype=float)
            rng=np.random.default_rng(SEED)
            draws=arr[rng.integers(0,len(rr),(BOOT,len(rr)))].sum(axis=1)
            for name,den,num in [('precision',draws[:,0]+draws[:,1],draws[:,0]),
                                 ('recall',draws[:,0]+draws[:,2],draws[:,0]),
                                 ('f1',2*draws[:,0]+draws[:,1]+draws[:,2],2*draws[:,0])]:
                vals=np.divide(num,den,out=np.full_like(den,np.nan),where=den>0)
                vals=vals[np.isfinite(vals)]
                out[name+'_ci95_low'],out[name+'_ci95_high']=map(float,np.quantile(vals,[.025,.975])) if len(vals) else (None,None)
                macro=[metrics(r)[name] for r in rr if metrics(r)[name] is not None]
                out['macro_'+name]=float(np.mean(macro)) if macro else None
            out['bootstrap_unit']='article';out['bootstrap_replicates']=BOOT
            summaries.append(out)
    write(path,summaries)
    return summaries


def primary_match(g,p,article):
    gi=norm(g.get('compound_id',''),article)
    if usable(gi):return norm(p.get('compound_id',''),article)==gi
    return norm(p.get('compound_name',''),article)==norm(g.get('compound_name',''),article)


def outcome(before,after):
    if before=='MISSING':return 'correct_fill' if after=='CORRECT' else 'remained_missing' if after=='MISSING' else 'wrong_fill'
    if before=='CORRECT':return 'remained_correct' if after=='CORRECT' else 'correct_to_missing' if after=='MISSING' else 'introduced_error'
    return 'corrected_error' if after=='CORRECT' else 'wrong_to_missing' if after=='MISSING' else 'still_wrong'


def run():
    split=read(OUT/'split_manifest.csv')
    info={r['article_uid']:{'article_uid':r['article_uid'],'dataset':r['benchmark_group'],
          'journal':r['journal'],'article_type':r['article_type'],'sample_id':r['sample_id'],'split':r['split']} for r in split}
    native=json.loads((OUT/'audit/native_records.json').read_text(encoding='utf-8'))
    goldpath=GOLD_ROOT/'structure/SMILES_GOLD_FINAL.csv'
    goldrows=read(goldpath);gs=defaultdict(list);excluded=defaultdict(set);goldaudit=[]
    for r in read(GOLD_ROOT/'audit/final_structure_exclusions.csv'):
        excluded[aid(r['dataset'],r['sample_id'])].update(labelset(r,aid(r['dataset'],r['sample_id']),True))
    for line,r in enumerate(goldrows,2):
        a=aid(r['dataset'],r['sample_id']);g={**r,'_labels':labelset(r,a,True),'_canon':canon(r['smiles']),
          '_uid':f'SG:{line}','_line':line,'_note':r.get('SMILES缺失备注','').strip(),
          '_prediction_derived':'COPY_FROM_CSV_AUTHORITATIVE_PREDICTION' in r.get('supplement_provenance','')}
        why=''
        if r['gold_structure_status']=='non_molecular_excluded':why='NON_MOLECULAR'
        elif not usable(r.get('compound_id')) and not usable(r.get('compound_name')):why='UNASSIGNED'
        elif not g['_canon'][0]:why='INVALID_GOLD'
        goldaudit.append({**info[a],'gold_uid':g['_uid'],'compound_id':r['compound_id'],'source_csv_row':line,
                          'gold_note':g['_note'],'status':why or 'ELIGIBLE','prediction_derived':g['_prediction_derived']})
        if why:
            excluded[a].update(g['_labels']);continue
        gs[a].append(g)
    write(OUT/'audit/gold_registry.csv',goldaudit)
    # Explicit primary-ID collisions are never arbitrarily picked.
    collisions=[]
    for a,gg in gs.items():
        buckets=defaultdict(list)
        for g in gg:buckets[norm(g['compound_id'] or g['compound_name'],a)].append(g)
        bad=set()
        for key,rr in buckets.items():
            if len(rr)>1:
                for g in rr:bad.add(g['_uid'])
                collisions.append({**info[a],'identity':key,'gold_uids':' | '.join(g['_uid'] for g in rr),
                                  'different_structures':len({g['_canon'][0] for g in rr})>1,
                                  'action':'EXCLUDE_PRIMARY_ID_COLLISION_PENDING_ADJUDICATION'})
        if bad:
            for g in gg:
                if g['_uid'] in bad:excluded[a].update(g['_labels'])
            gs[a]=[g for g in gg if g['_uid'] not in bad]
    write(OUT/'audit/gold_primary_id_collisions.csv',collisions,['article_uid','dataset','journal','article_type','sample_id','split','identity','gold_uids','different_structures','action'])

    detail=[];predaudit=[];rawstats=[];matched={};states={};notemapping=[]
    for a in info:
        gg=gs[a]
        for stage in STAGES:
            pp=native['final_csv'].get(a,[]) if stage=='Final' else native['cp'].get(a+':'+stage,[])
            ids={norm(p.get('compound_id') or p.get('compound_name'),a) for p in pp if usable(p.get('compound_id') or p.get('compound_name'))}
            rawstats.append({**info[a],'stage':stage,'raw_records':len(pp),'with_smiles':sum(bool(p.get('smiles')) for p in pp),
                             'identified_labels':len(ids),'unassigned_records':sum(not usable(p.get('compound_id') or p.get('compound_name')) for p in pp)})
            for ix,p in enumerate(pp,2):
                pl=labelset(p,a);direct=[g for g in gg if primary_match(g,p,a)];aliases=[g for g in gg if pl & g['_labels']]
                pa={**info[a],'stage':stage,'prediction_csv_or_array_row':ix,'compound_id':p.get('compound_id',''),
                    'compound_name':p.get('compound_name',''),'smiles':p.get('smiles',''),
                    'verification_status':p.get('verification_status',''),'gold_matches':' | '.join(g['_uid'] for g in direct)}
                pa['mapping_status']='PRIMARY_MATCH' if len(direct)==1 else 'GOLD_PRIMARY_COLLISION' if len(direct)>1 else 'EXCLUDED_IDENTITY' if pl & excluded[a] else 'UNASSIGNED' if not pl else 'GOLD_ALIAS_ONLY' if aliases else 'NO_GOLD'
                predaudit.append(pa)
            for g in gg:
                direct=[p for p in pp if primary_match(g,p,a)]
                alias=[p for p in pp if labelset(p,a) & g['_labels']]
                matched[a,g['_uid'],stage]=direct
                for alignment,pr in [('primary_id',direct),('gold_alias_aware',alias)]:
                    for mode in MODES:
                        st=state(pr,g,mode)
                        states[a,g['_uid'],stage,alignment,mode]=st
                        detail.append({**info[a],'stage':stage,'alignment':alignment,'equivalence':mode,
                              'gold_uid':g['_uid'],'compound_id':g['compound_id'],'compound_name':g['compound_name'],
                              'gold_note':g['_note'],'gold_smiles':g['smiles'],'gold_prediction_derived':g['_prediction_derived'],
                              'matched_prediction_count':len(pr),'predicted_ids':' | '.join(str(p.get('compound_id','')) for p in pr),
                              'predicted_smiles':' | '.join(sorted({str(p.get('smiles','')) for p in pr if p.get('smiles')})),
                              'verification_statuses':' | '.join(sorted({str(p.get('verification_status','')) for p in pr if p.get('verification_status')})),
                              'state':st})
    write(OUT/'structure/entity_stage_audit.csv',detail)
    write(OUT/'audit/prediction_to_gold.csv',predaudit)
    write(OUT/'cp/native_stage_counts.csv',rawstats)

    detailindex=defaultdict(list)
    for r in detail:detailindex[r['article_uid'],r['stage'],r['alignment'],r['equivalence']].append(r)
    papers=[]
    for a in info:
        for stage in STAGES:
            for align in ['primary_id','gold_alias_aware']:
                for mode in MODES:
                    for policy,omit in POLICIES.items():
                        rr=[r for r in detailindex[a,stage,align,mode] if r['gold_note'] not in omit]
                        c=counts(sum(r['state']=='CORRECT' for r in rr),sum(r['state']!='MISSING' for r in rr),len(rr))
                        papers.append({**info[a],'stage':stage,'alignment':align,'equivalence':mode,'policy':policy,**c,**metrics(c),
                                       'missing':sum(r['state']=='MISSING' for r in rr),'invalid':sum(r['state']=='INVALID' for r in rr),
                                       'conflict':sum(r['state']=='CONFLICT' for r in rr),
                                       'C_source_error_gold':sum(r['gold_note']=='C' for r in rr)})
    write(OUT/'structure/article_metrics.csv',papers)
    structure_summary=summarize(papers,['stage','alignment','equivalence','policy'],OUT/'structure/summary_metrics.csv')

    # Supplementary same-paper structure sets, keeping all primary reference
    # exclusions explicit. This does not replace identity-aligned accuracy.
    sets=[]
    for a in info:
        for stage in STAGES:
            pp=native['final_csv'].get(a,[]) if stage=='Final' else native['cp'].get(a+':'+stage,[])
            for mode in MODES:
                idx=MODES.index(mode)
                ggset={g['_canon'][idx] for g in gs[a]}
                prset={canon(p.get('smiles',''))[idx] for p in pp if not(labelset(p,a)&excluded[a]) and labelset(p,a)}-{''}
                c=counts(len(ggset&prset),len(prset),len(ggset))
                sets.append({**info[a],'stage':stage,'equivalence':mode,'alignment':'structure_set','policy':'P1',**c,**metrics(c)})
    write(OUT/'structure/structure_set_article_metrics.csv',sets)
    summarize(sets,['stage','equivalence','alignment','policy'],OUT/'structure/structure_set_summary.csv')

    transitions=[]
    for a in info:
        for g in gs[a]:
            for before,after in zip(STAGES,STAGES[1:]):
                for mode in MODES:
                    b=states[a,g['_uid'],before,'primary_id',mode];e=states[a,g['_uid'],after,'primary_id',mode]
                    br={canon(p.get('smiles',''))[MODES.index(mode)] for p in matched[a,g['_uid'],before] if p.get('smiles')}
                    er={canon(p.get('smiles',''))[MODES.index(mode)] for p in matched[a,g['_uid'],after] if p.get('smiles')}
                    transitions.append({**info[a],'transition':before+'->'+after,'equivalence':mode,'gold_uid':g['_uid'],
                                        'compound_id':g['compound_id'],'gold_note':g['_note'],'gold_smiles':g['smiles'],
                                        'before_smiles':' | '.join(sorted(br)),'after_smiles':' | '.join(sorted(er)),
                                        'changed':br!=er,'before_state':b,'after_state':e,'outcome':outcome(b,e),
                                        'net_correct_gain':int(e=='CORRECT')-int(b=='CORRECT')})
    write(OUT/'cp/entity_transitions.csv',transitions)
    write(OUT/'cp/CP_D_changes.csv',[r for r in transitions if r['transition']=='C->D' and r['changed']])
    write(OUT/'audit/E_to_Final_changes.csv',[r for r in transitions if r['transition']=='E->Final' and r['changed']])
    ts=[]
    for transition in [a+'->'+b for a,b in zip(STAGES,STAGES[1:])]:
        for mode in MODES:
            rr=[r for r in transitions if r['transition']==transition and r['equivalence']==mode]
            for pol,omit in POLICIES.items():
                for sp,lev,key,sub in summary_scopes([r for r in rr if r['gold_note'] not in omit]):
                    cc=Counter(r['outcome'] for r in sub)
                    ts.append({'transition':transition,'equivalence':mode,'policy':pol,'split':sp,'scope_level':lev,'scope_key':key,
                               'n_gold':len(sub),'changed':sum(r['changed'] for r in sub),
                               **{k:cc[k] for k in ['correct_fill','wrong_fill','corrected_error','introduced_error','correct_to_missing','wrong_to_missing','remained_correct','remained_missing','still_wrong']},
                               'net_correct_gain':sum(r['net_correct_gain'] for r in sub),
                               'recall_gain':ratio(sum(r['net_correct_gain'] for r in sub),len(sub))})
    write(OUT/'cp/contribution_summary.csv',ts)

    # Activity: preserve audited row decisions, but derive all denominators
    # afresh from the row ledgers so split micro scores are reproducible.
    actroot=ROOT/'outputs/benchmark_final_evaluation_20260906/activity'
    for r in read(actroot/'input_manifest.csv'):
        for side in ['prediction','gold']:
            assert sha(r[side+'_path'])==r[side+'_sha256'],r[side+'_path']
    pa=read(actroot/'prediction_audit.csv');ga=read(actroot/'gold_audit.csv');ca=read(actroot/'compound_audit.csv')
    for name,rr in [('prediction',pa),('gold',ga),('compound',ca)]:
        write(OUT/f'activity/{name}_audit.csv',[{**r,**info[r['article_uid']]} for r in rr])
    activity=[];actby={};activity_counts=[];caindex={};recordindex=defaultdict(list)
    for r in pa+ga:recordindex[r['article_uid'],r['compound_key']].append(r)
    for a in info:
        ps=[r for r in pa if r['article_uid']==a];gg=[r for r in ga if r['article_uid']==a];cc=[r for r in ca if r['article_uid']==a]
        for c in cc:caindex[a,c['compound_key']]=c
        tp=sum(p['status']=='TP' for p in ps);fp=sum(p['status']=='FP' for p in ps);fn=sum(g['status']=='FN' for g in gg)
        c=counts(tp,tp+fp,tp+fn)
        assert c['n_gold']==len(gg)
        activity.append({**info[a],'task':'activity_entry',**c,**metrics(c)})
        scoredkeys={p['compound_key'] for p in ps if p['status'] in {'TP','FP'}}
        ng=sum(c['in_gold']=='1' for c in cc);complete=sum(c['complete_correct']=='1' for c in cc)
        c=counts(complete,len(scoredkeys),ng)
        activity.append({**info[a],'task':'activity_compound',**c,**metrics(c)})
        activity_counts.append({**info[a],'raw_predictions':len(ps),'gold_rows':len(gg),
                  'auxiliary_unscored':sum(p['status']=='AUXILIARY_UNSCORED' for p in ps),
                  'target_supported_aux':sum(p['status']=='TARGET_SUPPORTED_AUX' for p in ps),
                  'out_of_scope':sum(p['status']=='OUT_OF_SCOPE' for p in ps),
                  'missing_compounds':sum(c['has_missing']=='1' and c['in_gold']=='1' for c in cc),
                  'error_compounds':sum(c['has_error']=='1' and c['in_gold']=='1' for c in cc),
                  'both':sum(c['has_missing']=='1' and c['has_error']=='1' and c['in_gold']=='1' for c in cc),
                  'gold_compounds':ng,'prediction_only_compounds':sum(c['in_gold']!='1' for c in cc)})
        for endpoint in sorted({r['metric'] for r in ps+gg}):
            ppp=[p for p in ps if p['metric']==endpoint];ggg=[g for g in gg if g['metric']==endpoint]
            tp=sum(p['status']=='TP' for p in ppp);fp=sum(p['status']=='FP' for p in ppp);fn=sum(g['status']=='FN' for g in ggg)
            c=counts(tp,tp+fp,tp+fn)
            activity.append({**info[a],'task':'endpoint_'+endpoint,**c,**metrics(c)})
    write(OUT/'activity/article_metrics.csv',activity)
    activity_summary=summarize(activity,['task'],OUT/'activity/summary_metrics.csv')
    write(OUT/'activity/article_counts.csv',activity_counts)

    # Joint records: quantitative or explicit TARGET_ONLY Gold is required;
    # prediction-only auxiliary relations are not turned into valid triplets.
    joint=[]
    for (a,ck),c in caindex.items():
        rr=recordindex[a,ck];keys={norm(r.get(k,''),a) for r in rr for k in ['compound_id','compound_name'] if usable(r.get(k,''))}
        gg=[g for g in gs[a] if norm(g['compound_id'] or g['compound_name'],a) in keys]
        ps=[r for r in rr if r['side']=='P']; scored=any(p['status'] in {'TP','FP'} for p in ps)
        aligned=len(gg)==1 and c['in_gold']=='1'
        pred=[p for p in native['final_csv'].get(a,[]) if norm(p.get('compound_id') or p.get('compound_name'),a) in keys]
        for mode in MODES:
            ss=state(pred,gg[0],mode) if aligned else 'NO_UNIQUE_STRUCTURE_GOLD'
            submitted=aligned and scored and any(p.get('smiles') for p in pred)
            correct=aligned and ss=='CORRECT' and c['complete_correct']=='1'
            joint.append({**info[a],'compound_key':ck,'compound_ids':c['observed_ids'],'compound_names':c['observed_names'],
                          'equivalence':mode,'in_activity_gold':c['in_gold']=='1','paired':aligned,'submitted':submitted,
                          'gold_uids':' | '.join(g['_uid'] for g in gg),'structure_state':ss,'activity_state':c['status'],
                          'activity_correct':c['complete_correct']=='1','joint_correct':correct,
                          'failure':'NONE' if correct else 'UNSCORABLE' if not aligned else 'BOTH' if ss!='CORRECT' and c['complete_correct']!='1' else 'STRUCTURE' if ss!='CORRECT' else 'ACTIVITY'})
    write(OUT/'joint/entity_audit.csv',joint)
    jp=[]
    for a in info:
        for mode in MODES:
            rr=[r for r in joint if r['article_uid']==a and r['equivalence']==mode and r['paired']]
            c=counts(sum(r['joint_correct'] for r in rr),sum(r['submitted'] for r in rr),len(rr))
            jp.append({**info[a],'equivalence':mode,'task':'joint_record',**c,**metrics(c)})
    write(OUT/'joint/article_metrics.csv',jp)
    joint_summary=summarize(jp,['task','equivalence'],OUT/'joint/summary_metrics.csv')

    # Structure-only harness: zero Gold look-ahead in tier assignment. An entity
    # with conflicting statuses must have all nonempty records in the tier.
    harness=[];hdetails=[]
    for a in info:
        for mode in MODES:
            for pol,omit in POLICIES.items():
                for gold_scope in ['author_gold','exclude_prediction_derived']:
                    gg=[g for g in gs[a] if g['_note'] not in omit and (gold_scope=='author_gold' or not g['_prediction_derived'])]
                    for tier,allowed in TIERS.items():
                        accepted=[];available=0
                        for g in gg:
                            pp=matched[a,g['_uid'],'Final'];nonempty=[p for p in pp if p.get('smiles')]
                            available+=bool(nonempty)
                            statuses={p.get('verification_status','') for p in nonempty}
                            accept=bool(statuses) and statuses<=allowed
                            if accept:accepted.append(g)
                            if pol=='P1' and gold_scope=='author_gold':
                                hdetails.append({**info[a],'equivalence':mode,'acceptance_tier':tier,'gold_uid':g['_uid'],
                                      'compound_id':g['compound_id'],'gold_note':g['_note'],'statuses':' | '.join(sorted(statuses)),
                                      'has_smiles':bool(nonempty),'accepted':accept,
                                      'correct':states[a,g['_uid'],'Final','primary_id',mode]=='CORRECT',
                                      'structure_state':states[a,g['_uid'],'Final','primary_id',mode]})
                        tp=sum(states[a,g['_uid'],'Final','primary_id',mode]=='CORRECT' for g in accepted)
                        c=counts(tp,len(accepted),len(gg))
                        harness.append({**info[a],'equivalence':mode,'policy':pol,'gold_scope':gold_scope,'acceptance_tier':tier,
                                        'candidate_entities_with_smiles':available,**c,**metrics(c)})
    write(OUT/'harness/entity_decisions.csv',hdetails)
    write(OUT/'harness/article_metrics.csv',harness)
    hs=summarize(harness,['equivalence','policy','gold_scope','acceptance_tier'],OUT/'harness/summary_base.csv')
    for r in hs:
        rr=[p for p in harness if all(p[k]==r[k] for k in ['equivalence','policy','gold_scope','acceptance_tier'])
            and (r['split']=='all60' or p['split']==r['split'])
            and (r['scope_level']=='overall' or p[r['scope_level']]==r['scope_key'])]
        available=sum(p['candidate_entities_with_smiles'] for p in rr)
        r['candidate_entities_with_smiles']=available
        r['decision_coverage']=ratio(r['n_pred_scored'],available)
        r['correct_gold_yield']=r['recall'];r['risk']=None if r['precision'] is None else 1-r['precision']
        r['precision_binomial_ci95_low'],r['precision_binomial_ci95_high']=cp_interval(r['tp'],r['n_pred_scored'])
        r['binomial_interval_assumption']='Entities independent; article-bootstrap also reported; zero-error bootstrap may degenerate.'
    write(OUT/'harness/summary_metrics.csv',hs)

    # Denominator audit of ALL emitted candidates, including those not covered
    # by the benchmark. Gold availability must never determine the gate itself.
    gate=[]
    for a in info:
        buckets=defaultdict(list)
        for p in predaudit:
            if p['article_uid']!=a or p['stage']!='Final' or not p['smiles']:continue
            key=norm(p['compound_id'] or p['compound_name'],a)
            if not usable(key):key='UNASSIGNED_ROW:'+str(p['prediction_csv_or_array_row'])
            buckets[key].append(p)
        for key,pp in buckets.items():
            assigned=not key.startswith('UNASSIGNED_ROW:')
            statuses={p['verification_status'] for p in pp}
            mappings={p['mapping_status'] for p in pp}
            mapping=next(iter(mappings)) if len(mappings)==1 else 'MIXED_MAPPING'
            for tier,allowed in TIERS.items():
                accept=assigned and bool(statuses) and statuses<=allowed
                gate.append({**info[a],'candidate_key':key,'acceptance_tier':tier,
                     'assigned':assigned,'accepted_by_confidence_rule':accept,
                     'mapping_status':mapping,'statuses':' | '.join(sorted(statuses)),
                     'record_count':len(pp),'primary_gold_scorable':mapping=='PRIMARY_MATCH',
                     'note':'Gold not consulted by gate; unassigned identity requires review.'})
    write(OUT/'harness/all_candidate_gate_audit.csv',gate)
    gates=[]
    for tier in TIERS:
        for sp,lev,key,rr in summary_scopes([r for r in gate if r['acceptance_tier']==tier]):
            accepted=[r for r in rr if r['accepted_by_confidence_rule']]
            assigned=sum(r['assigned'] for r in rr)
            gates.append({'split':sp,'scope_level':lev,'scope_key':key,'acceptance_tier':tier,
                'all_identified_candidates_with_smiles':assigned,
                'unassigned_candidates_requiring_review':sum(not r['assigned'] for r in rr),
                'accepted_identified_candidates':len(accepted),
                'decision_coverage_all_identified':ratio(len(accepted),assigned),
                **{'accepted_'+s.lower():sum(r['mapping_status']==s for r in accepted)
                    for s in ['PRIMARY_MATCH','GOLD_ALIAS_ONLY','EXCLUDED_IDENTITY','NO_GOLD','MIXED_MAPPING']},
                'accuracy_scope':'Accuracy elsewhere is conditional on primary Gold coverage, not all accepted output.'})
    write(OUT/'harness/all_candidate_gate_summary.csv',gates)

    # Error source C remains separate from actual structural success. Trace
    # all source rows even where Gold omits their label, without inventing truth.
    caudit=read(OUT/'audit/C_annotation_trace.csv');cf=[]
    for r in caudit:
        a=r['article_uid'];keys={norm(r['compound_id'],a)} if usable(r['compound_id']) else set()
        gg=[g for g in gs[a] if norm(g['compound_id'],a) in keys]
        sourceids=[p for p in native['final_csv'].get(a,[]) if norm(p.get('compound_id'),a) in keys]
        cf.append({**info[a],'source_file':r['source_file'],'source_csv_row':r['source_csv_row'],'compound_id':r['compound_id'],
                   'source_C_meaning':'AUTHOR: incorrect IUPAC in paper','gold_uid':' | '.join(g['_uid'] for g in gg),
                   'primary_state':state(sourceids,gg[0],'stereo_sensitive') if len(gg)==1 else 'UNASSIGNED_EXCLUDED' if not keys else 'NO_GOLD_LABEL',
                   'alias_state':states.get((a,gg[0]['_uid'],'Final','gold_alias_aware','stereo_sensitive'),'') if len(gg)==1 else '',
                   'prediction_derived_gold':any(g['_prediction_derived'] for g in gg),
                   'C_was_missing_from_dedup_gold_note':len(gg)==1 and gg[0]['_note']!='C'})
    write(OUT/'audit/C_final_disposition.csv',cf)

    # Final one-row-per-paper master; numeric fractions, no percentage strings.
    master=[]
    for a in info:
        row={**info[a]}
        for task in ['activity_entry','activity_compound']:
            r=next(r for r in activity if r['article_uid']==a and r['task']==task)
            row.update({task+'_'+k:r[k] for k in ['n_gold','n_pred_scored','tp','fp','fn','precision','recall','f1']})
        for stage in STAGES:
            r=next(r for r in papers if r['article_uid']==a and r['stage']==stage and r['alignment']=='primary_id' and r['policy']=='P1' and r['equivalence']=='stereo_sensitive')
            row.update({'structure_'+stage+'_'+k:r[k] for k in ['n_gold','n_pred_scored','tp','fp','fn','precision','recall','f1']})
        r=next(r for r in jp if r['article_uid']==a and r['equivalence']=='stereo_sensitive')
        row.update({'joint_'+k:r[k] for k in ['n_gold','n_pred_scored','tp','fp','fn','precision','recall','f1']})
        master.append(row)
    write(OUT/'article_scores_60.csv',master)
    for sp in ['test','development']:
        write(OUT/f'article_scores_{sp}.csv',[r for r in master if r['split']==sp])
    # Audit large denominator differences rather than silently presenting them
    # as extraction changes.
    audit_summary={'rdkit_version':rdBase.rdkitVersion,'seed':SEED,'bootstrap':BOOT,'split':Counter(r['split'] for r in split),
                   'gold_rows':len(goldrows),'eligible_primary_gold':sum(map(len,gs.values())),
                   'primary_id_collisions':len(collisions),'C_rows':len(cf),
                   'C_primary_states':Counter(r['primary_state'] for r in cf),
                   'E_Final_changes':sum(r['transition']=='E->Final' and r['changed'] and r['equivalence']=='stereo_sensitive' for r in transitions)}
    (OUT/'validation_scoring.json').write_text(json.dumps(audit_summary,indent=2,ensure_ascii=False),encoding='utf-8')
    print(json.dumps(audit_summary,ensure_ascii=True,default=dict))
    for r in activity_summary+joint_summary:
        if r['split']=='test' and r['scope_level']=='overall':print(json.dumps(r,ensure_ascii=True))
    print('SCORING_COMPLETE')


if __name__=='__main__':run()
