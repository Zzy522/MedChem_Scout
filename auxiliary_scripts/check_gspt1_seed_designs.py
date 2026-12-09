"""Independent checks of structure identity, evidence references, and document markup."""
import csv
import json
import re
import subprocess
from collections import Counter
from html.parser import HTMLParser
from pathlib import Path
from rdkit import Chem, RDLogger
from build_gspt1_seed_designs import ROOT, OUT, SOURCE, BASE
RDLogger.DisableLog('rdApp.error')

class ReportParser(HTMLParser):
    def __init__(self):
        super().__init__(); self.ids=[]; self.refs=[]; self.rows=0; self.svgs=0
    def handle_starttag(self,tag,attrs):
        a=dict(attrs)
        if 'id' in a: self.ids.append(a['id'])
        if tag=='a' and a.get('href','').startswith('#'): self.refs.append(a['href'][1:])
        if tag=='tr' and a.get('class')=='candidate': self.rows+=1
        if tag=='svg': self.svgs+=1

d=json.loads((OUT/'designs.json').read_text(encoding='utf-8'))
records=d['designs'];page=(OUT/'design_report.html').read_text(encoding='utf-8')
assert Counter(r['code'] for r in records)=={'F':20,'H':20,'C':20}
existing=set()
with SOURCE.open(encoding='utf-8-sig') as source:
    for row in csv.DictReader(source):
        m=Chem.MolFromSmiles(row['smiles'])
        if m: existing.add(Chem.MolToSmiles(m,isomericSmiles=False))
seen=set(); sdf=list(Chem.SDMolSupplier(str(OUT/'designs.sdf')))
assert len(sdf)==60
anchor=Chem.MolFromSmiles('O=C1CCC(N2Cc3cc(CNC(=O)N)ccc3C2=O)C(=O)N1')
for r,m_sdf in zip(records,sdf):
    m=Chem.MolFromSmiles(r['smiles']);Chem.SanitizeMol(m)
    k=Chem.MolToSmiles(m,isomericSmiles=False)
    assert k not in seen|existing
    seen.add(k)
    assert not any(a.GetNumRadicalElectrons() for a in m.GetAtoms())
    assert len(Chem.GetMolFrags(m))==1
    assert Chem.MolToSmiles(m_sdf)==Chem.MolToSmiles(m)
    assert r['activity'] is None and r['predicted_activity'] is None
    if r['code']=='F': assert m.HasSubstructMatch(BASE)
    if r['code'] in ('F','H'): assert m.HasSubstructMatch(anchor)
parser=ReportParser();parser.feed(page)
assert parser.rows==60 and parser.svgs==61
assert len(parser.ids)==len(set(parser.ids))
assert set(parser.refs)<=set(parser.ids)
assert not re.search(r'__[A-Z_]+__',page)
scripts=re.findall(r'<script>(.*?)</script>',page,re.S)
assert len(scripts)==1
subprocess.run(['node','--check'],input=scripts[0],text=True,capture_output=True,check=True)
print(json.dumps(dict(candidates=len(records),counts=dict(Counter(r['code'] for r in records)),
                     svg_count=parser.svgs,unique_nonstereo=True,source_links='resolved',
                     js_syntax='passed',sdf_roundtrip='passed'),ensure_ascii=False))
