"""Reuse the selected text export's recorded merges, without guessing chemical identity."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scripts.run_vision_0926_batch import ROOT, SOURCE, CSV
from medchem_scout.core.checkpoints import read_json, atomic_json
from medchem_scout.vision.supplement import read_table

def flatten(record):
    yield record
    for child in record.get('merged_records', []):
        yield from flatten(child)

def main():
    records = read_json(SOURCE/'exports/ee499568060b/extraction_evidence.json')['records']
    by_key = {(r['document_id'],r['record_id']):r for r in records}
    rows = read_table(CSV)[1]
    audit = []
    for article in read_json(ROOT/'vision/manifest.json')['articles']:
        target = ROOT/'vision'/article['folder']/'compounds.json'
        old = read_json(target, [])
        canonical, consumed = [], set()
        for row in rows:
            if row['DocumentID'] != article['id']:
                continue
            record = by_key.get((row['DocumentID'],row['RecordID']))
            aliases = [row['Name']]
            source_ids = []
            for child in flatten(record) if record else []:
                source_ids.append(child['record_id'])
                aliases.extend([child.get('label',''), child.get('fields',{}).get('Name','')])
            consumed.update(source_ids)
            consumed.add(row['RecordID'])
            if article['name']=='118' and row['RecordID']=='2b760004e67fec7cf851':
                aliases.append('JWZ')  # Explicit abbreviation in this record's Name.
            if article['name']=='118' and row['RecordID']=='ad7845e4e4963864a7cc':
                aliases.append('PRLX')
            aliases = list(dict.fromkeys(a for a in aliases if a))
            canonical.append({'id':row['RecordID'],'name':row['Name'],'aliases':aliases})
            audit.append({'DocumentID':article['id'],'ArticleID':article['name'],
                'RecordID':row['RecordID'],'aliases':aliases,'historical_record_ids':source_ids,
                'basis':'selected export record and its explicit merged_records; 118 abbreviation from original Name'})
        atomic_json(target.with_name('compounds_before_export_aliases.json'), old)
        atomic_json(target, canonical+[c for c in old if c['id'] not in consumed])
    atomic_json(ROOT/'alias_provenance.json',audit)
    print(f'Prepared aliases for {len(audit)} source records')

if __name__=='__main__':
    main()
