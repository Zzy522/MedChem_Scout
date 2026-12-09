"""Expand explicitly labelled target/value pairs without inferring assignments."""
from copy import deepcopy
import re
from medchem_scout.core.checkpoints import digest


def atomic_measurements(row):
    target=str(row.get('target',''));value=str(row.get('value',''))
    if ';' not in target or ';' not in value:return [row]
    targets=[t.strip() for t in target.split(';') if t.strip()]
    pairs=[]
    for segment in value.split(';'):
        match=re.fullmatch(r'\s*([^:;]+?)\s*:\s*(.+?)\s*',segment)
        if not match:return [{**row,'_measurement_issue':'composite_measurement_requires_review'}]
        pairs.append((match[1].strip(),match[2].strip()))
    if len(pairs)<2 or len({t for t,v in pairs})!=len(pairs) or {t for t,v in pairs}!=set(targets):
        return [{**row,'_measurement_issue':'composite_measurement_requires_review'}]
    results=[]
    for t,v in pairs:
        result={**row,'target':t,'value':v,'statement':'','design_summary':'',
            'review_flags':list(dict.fromkeys(row.get('review_flags',[])+['explicit_target_pairs_split']))}
        if 'observation_id' in row:
            result['observation_id']=digest([row['article_id'],{k:v for k,v in result.items() if k not in {'evidence','observation_id'}}])[:24]
        results.append(result)
    return results


def normalize_results(results,profile):
    results=deepcopy(results);fields={f['name'] for f in profile['fields'] if f['type']=='measurement'}
    for result in results:
        rows=[]
        for row in result['observations']:
            for item in atomic_measurements(row) if row['field'] in fields else [row]:
                if item.get('_measurement_issue'):
                    result['rejected'].append({**item,'reason':item['_measurement_issue']})
                else:rows.append(item)
        result['observations']=rows
    return results
