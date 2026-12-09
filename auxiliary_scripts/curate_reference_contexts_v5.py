"""Apply user-approved duplicate/context rules, retaining stable Gold row IDs.

Only the observed explicit off-target binding and thermal-shift families are
handled here. Equal values in distinct genuinely specified assays are never
globally deduplicated. Changes are independent of model performance.
"""
from pathlib import Path
from collections import defaultdict,Counter
import json,re,copy
R=Path(__file__).resolve().parents[1];V4=R/'outputs/GOLD_V4_REFERENCE_SCOPED_20260917';O=R/'outputs/GOLD_V5_REFERENCE_SCOPED_20260917';O.mkdir(exist_ok=True)
x=json.loads((V4/'publication_input.json').read_text(encoding='utf-8'))
changes=[];removed=[];retained=[];modified_uids=set();families=Counter()
for f in x['files']:
 rows=copy.deepcopy(f['rows']);groups=defaultdict(list);delete=set()
 for row in rows:
  aid=row.get('article_uid') or row.get('article_id');metric=row.get('metric_name') or row.get('metric');value=row.get('extracted_value',row.get('value',''));target=row.get('target','');cid=row.get('compound_id') or row.get('compound_name')
  family=None
  if metric.lower()=='other_targets':
   if aid=='JMC_AGONIST_01' and 'STING^WT (binding IC50' in value:family='STING_WT_BINDING'
   elif aid=='JMC_AGONIST_24' and 'pKi' in value and 'D2' in value and ('α1' in value or 'alpha1' in value):family='ALPHA1_D2_AFFINITY'
   elif aid=='JMC_AGONIST_05' and 'THP1-Blue' in target and 'ΔTm' in value:
    delete.add(row['gold_record_uid']);families['THERMAL_SHIFT_IN_CELLULAR_CONTEXT']+=1
    removed.append(dict(**row,exclusion_reason='User-approved removal of a thermal-shift fact assigned to a cellular reporter context. Correctly framed PTS records retained; differing table measurements are not asserted to be false.'))
    changes.append(dict(gold_uid=row['gold_record_uid'],action='EXCLUDE_UNCLEAR_CONTEXT',family='THERMAL_SHIFT_IN_CELLULAR_CONTEXT',old_target=target,old_value=value,retained_gold_uid=''))
  if family:groups[family,cid,value].append(row)
 for (family,cid,value),rr in groups.items():
  keep=rr[0];uid=keep['gold_record_uid'];newtarget='STING^WT (binding assay)' if family=='STING_WT_BINDING' else 'Off-target binding affinity (α1; D2)'
  oldtarget=keep['target'];keep['target']=newtarget
  if 'assay_context' in keep:keep['assay_context']=newtarget
  # No cell, timing, species or dose is inferred from the parent primary assay.
  changes.append(dict(gold_uid=uid,action='NORMALIZE_TO_EXPLICIT_FACT_CONTEXT',family=family,old_target=oldtarget,new_target=newtarget,old_value=value,retained_gold_uid=uid))
  modified_uids.add(uid);families[family]+=len(rr)
  for row in rr[1:]:
   duid=row['gold_record_uid'];delete.add(duid)
   removed.append(dict(**row,exclusion_reason='Duplicate explicit off-target fact repeated under primary-assay contexts; retained once at '+uid))
   changes.append(dict(gold_uid=duid,action='MERGE_DUPLICATE_FACT',family=family,old_target=row['target'],old_value=value,retained_gold_uid=uid))
 retained.append({**f,'rows':[r for r in rows if r['gold_record_uid'] not in delete]})
threshold_ids={'7a','7d','7f','7g','7h','7j','7l','7m','7n','7o','7ad'}
threshold_changed=[];emax_before={}
for f in retained:
 for row in f['rows']:
  if row.get('article_uid')!='EJMC_AGONIST_04' or row.get('compound_id') not in threshold_ids:continue
  if row['metric_name']=='emax_activation':
   emax_before[row['compound_id']]=row['extracted_value'];continue
  if row['metric_name']!='ec50':continue
  assert row['extracted_value']=='NA' and 'GPR27' in row['target']
  cid=row['compound_id'];bound=10 if cid=='7ad' else 100;page=7 if cid=='7ad' else 6 if cid=='7o' else 5
  corrected=f'> {bound} µM';oldvalue=row['extracted_value']
  row['extracted_value']=corrected;row['unit']='µM'
  row['source_location']=f'PDF p.{page}; Table 1; pEC50 column'
  row['source_status']='VISUALLY_VERIFIED_SOURCE_THRESHOLD_USER_CONFIRMED'
  row['notes']+='; pEC50 < '+('5' if cid=='7ad' else '4')+' converted using EC50(M)=10^(-pEC50); Emax n.d. unchanged'
  change=dict(gold_uid=row['gold_record_uid'],action='SOURCE_THRESHOLD_CORRECTION',family='GPR27_PEC50_BOUND',compound_id=cid,metric='ec50',old_value=oldvalue,new_value=corrected,original_endpoint='pEC50',original_value='<5' if cid=='7ad' else '<4',source_location=row['source_location'],source_file='D:/Work/YJS/Agent/Test_pdf/All_in_output/EJMCAgonist/4/1-s2.0-S0223523421006267-main.pdf',retained_gold_uid=row['gold_record_uid'],authorization='User confirmed threshold correction; keep Emax n.d. unchanged.')
  changes.append(change);threshold_changed.append(change)
assert len(threshold_changed)==11 and len(emax_before)==11 and set(emax_before.values())=={'n.d.'}
unit_changes=[]
auc_source={'9':(120,4,2),'11':(39,4,2),'12':(130,4,2),'21':(160,5,3),'23':(410,5,3),'24':(2800,5,3),'35':(380,6,5)}
for f in retained:
 for row in f['rows']:
  if row.get('article_id')!='JMC_INHIBITOR_35' or row.get('metric')!='pk' or row.get('unit')!='ng/mL':continue
  cid=row['compound_id'];old_unit=row['unit'];value=row['value']
  if cid in auc_source:
   number,page,table=auc_source[cid]
   assert value==f'[Rat, PO, 2 mg/kg] AUCinf = {number} h*ng/mL'
   row['unit']='h*ng/mL';row['source_location']=f'PDF p.{page}; Table {table}; Rat PO PK AUCinf'
   row['source_status']='VISUALLY_VERIFIED_SOURCE_UNIT_USER_CONFIRMED'
   action='SOURCE_AUC_UNIT_CORRECTION'
  elif cid in {'5','37'}:
   assert 'CL =' in value and 'h' in value
   row['unit']='';action='COMPOSITE_PK_REMOVE_GLOBAL_UNIT'
  else:raise AssertionError('Unexpected PK unit record '+cid)
  change=dict(gold_uid=row['gold_record_uid'],action=action,family='JMC_INHIBITOR_35_PK_UNITS',compound_id=cid,metric='pk',old_value=value,new_value=value,old_unit=old_unit,new_unit=row['unit'],source_location=row['source_location'],retained_gold_uid=row['gold_record_uid'],authorization='User approved source-based correction of seven AUC units and two mixed-unit composite PK fields.')
  changes.append(change);unit_changes.append(change)
assert len(unit_changes)==9
assert len({r['gold_record_uid'] for f in retained for r in f['rows']})==sum(len(f['rows']) for f in retained)
meta=dict(version=O.name,source_version=V4.name,status='USER_ADJUDICATED_CONTEXT_CURATION_SCORING_PENDING',
 original_disputed_exclusions=3,additional_removed_records=len(removed),normalized_retained_records=len(modified_uids),
 retained_records=sum(len(f['rows']) for f in retained),families=dict(families),source_threshold_corrections=len(threshold_changed),pk_unit_corrections=len(unit_changes),emax_nd_preserved=emax_before,
 authorization='User explicitly approved 2026-09-17: retain one source-grounded fact in its own assay context; remove duplicates/unclear contexts; apply to analogous records with a change log.')
out=dict(files=retained,excluded=x['excluded']+removed,context_changes=changes,metadata=meta)
(O/'publication_input.json').write_text(json.dumps(out,ensure_ascii=False),encoding='utf-8')
(O/'VERSION.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2),encoding='utf-8')
(O/'context_changes.json').write_text(json.dumps(changes,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(meta,ensure_ascii=False,indent=2))
