"""Offline regression checks for the generated scaffold report and hypotheses."""
import csv
import json
import re
import subprocess
from pathlib import Path
from rdkit import Chem, RDLogger
from gspt1_sar_designs import scaffold_key

RDLogger.DisableLog('rdApp.error')
out=Path('outputs/gspt1_sar')
data=json.loads((out/'sar_evidence.json').read_text(encoding='utf-8'))
index=json.loads((out/'scaffold_index.json').read_text(encoding='utf-8'))
designs=json.loads((out/'design_hypotheses.json').read_text(encoding='utf-8'))
page=(out/'gspt1_sar_report.html').read_text(encoding='utf-8')
existing=set()
with Path(data['meta']['source']).open(encoding='utf-8-sig') as source:
    for row in csv.DictReader(source):
        mol=Chem.MolFromSmiles(row.get('smiles',''))
        if mol: existing.add(Chem.MolToSmiles(mol,isomericSmiles=True))
seen=set()
for d in designs:
    mol=Chem.MolFromSmiles(d['smiles'])
    assert mol is not None
    assert scaffold_key(mol)==d['scaffold_smiles']
    assert d['smiles'] not in existing|seen
    assert d['measured_dc50'] is None and d['activity_prediction'] is None
    assert all(any(o['row']['source_row']==r for o in data['observations']) for r in d['source_rows'])
    seen.add(d['smiles'])
assert len(index)==page.count('class="scaffold-page"')
assert sum(x['observations'] for x in index)==len(data['observations'])
assert sum(x['design_candidates'] for x in index)==len(designs)
assert page.count('id="assessment-toggle"')==1
assert '待验证建议：在统一细胞系' not in page
assert 'class="extreme"' in page
assert '#FFB74C' in page or '#FFB74D' in page
for script in re.findall(r'<script>(.*?)</script>',page,re.S):
    subprocess.run(['node','--check'],input=script,text=True,check=True,capture_output=True)
print(json.dumps(dict(scaffolds=len(index),observations=len(data['observations']),
                     candidates=len(designs),candidate_scaffolds=len({d['scaffold_id'] for d in designs}),
                     checks='passed'),ensure_ascii=False))
