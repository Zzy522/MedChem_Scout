from common import *
def main():
    target=sys.argv[1]
    for t in tasks():
        if t['target']!=target:continue
        if '--compact' in sys.argv:
            examples=read(OUT/'inputs'/f'{t["id"]}_D.json')
            emit({'parent':t['name'],'examples':[{'names':x['aliases'],'smiles':x['smiles'],'q':[{k:y.get(k) for k in ['observation_id','field','value','unit','time','system']} for y in x['measurements'][:2]]} for x in examples[:3]]})
            if target=='nlrp3' and t['ordinal']==3:
                lib=read(SOURCE/target/'library/curated_knowledge.json')
                emit([{'id':d.get('statement_id'),'s':d.get('statement')} for d in lib['design_knowledge'] if t['id'] in d.get('molecule_ids',[])])
            continue
        d=read(OUT/'inputs'/f'{t["id"]}_full.json')['selection']
        emit({'name':t['name'],'id':t['id'],'template':t['template'],'measurements':[{k:x.get(k) for k in ['observation_id','field','value','unit','system','time','target']} for x in d.get('primary_measurements',[])],
          'selection_fields':{k:v for k,v in d.items() if k in ['reason','modification_hypothesis','evidence_boundary','decision','selection_reason']},
          'design':[{k:x.get(k) for k in ['statement_id','observation_id','statement','design_summary','molecule_ids']} for x in d.get('linked_design_knowledge',d.get('design_knowledge',[]))]})
        # Selection JSON format varies; authoritative library records are linked by molecule ID.
        lib=read(SOURCE/target/'library/curated_knowledge.json')
        for x in lib['design_knowledge']:
            if t['id'] in x.get('molecule_ids',[]):emit({'sar_id':x.get('statement_id') or x.get('observation_id'),'statement':x.get('statement'),'summary':x.get('design_summary')})
        examples=read(OUT/'inputs'/f'{t["id"]}_D.json')
        emit({'nearest_numeric_examples':[{'id':x['molecule_id'],'names':x['aliases'],'similarity':x['similarity'],'measurements':x['measurements'][:2]} for x in examples[:5]]})
if __name__=='__main__':main()
