"""Explicit offline engineering fixture; never presented as literature extraction."""
from medchem_scout.scout.provenance import apply_csv
from medchem_scout.scout.engine import article_result

def result(g,config):
    compounds=[{'compound_id':'demo-1','compound_name':'ethanol fixture','smiles':'CCO',
        'verification':{'status':'High-Confidence','method':'opsin_fixture','mass_check':None},
        'activities':[{'header':'IC50','extracted_value':'10','unit':'nM','target':'synthetic fixture',
            'original_sentence':'Engineering fixture: demo-1 IC50 = 10 nM. This is not experimental data.'}]}]
    compounds,_=apply_csv(compounds,{'demo-1':'CCN'})
    parsed={'blocks':[{'page_index':1,'text':'Engineering fixture: demo-1 IC50 = 10 nM. This is not experimental data.'}]}
    payload={'compounds':compounds,'article_type':'engineering_fixture'}
    value=article_result(g,payload,parsed,None)
    value['article']['review_flags']=['offline_engineering_fixture_not_literature']
    # Custom mode reports only the supplied fixture field when requested.
    if config['workflow']=='custom':
        enabled={f['name'] for f in config['profile']['fields'] if f['enabled']}
        value['observations']=[v for v in value['observations'] if v['field'] in enabled]
        value['article']['field_status']={n:'fixture_present' if n=='IC50' else 'not_present_in_fixture' for n in enabled}
    return value
