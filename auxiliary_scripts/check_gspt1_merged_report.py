import json
import re
from html.parser import HTMLParser
from build_gspt1_seed_designs import OUT
from build_gspt1_locked_core import locked
from rdkit import Chem

class Audit(HTMLParser):
    def __init__(self):
        super().__init__();self.ids=[];self.refs=[];self.candidates=[];self.svg=0
    def handle_starttag(self,t,attrs):
        a=dict(attrs)
        if 'id' in a:self.ids.append(a['id'])
        if t=='a' and a.get('href','').startswith('#'):self.refs.append(a['href'][1:])
        if a.get('class')=='candidate':self.candidates.append(a['data-id'])
        if t=='svg':self.svg+=1

page=(OUT/'design_report.html').read_text(encoding='utf-8')
a=Audit();a.feed(page)
data=json.loads(re.search(r'<script id="data" type="application/json">(.*?)</script>',page,re.S)[1])
assert len(data)==len(a.candidates)==len(set(a.candidates))==80
assert len(a.ids)==len(set(a.ids)) and set(a.refs)<=set(a.ids)
assert a.svg==91
short=json.loads((OUT/'priority10.json').read_text(encoding='utf-8'))
assert len(short)==len({x['id'] for x in short})==10
for d in short:
    locked(Chem.MolFromSmiles(d['smiles']))
    assert d['id'] in a.candidates and d['activity'] is None
assert '全部 60' not in page and '/ 60 个候选' not in page
assert 'locked_core_report.html' not in page
print('PASS: 80 unique rows, 10 shortlisted structures, 91 SVGs, embedded download data and all internal links.')
