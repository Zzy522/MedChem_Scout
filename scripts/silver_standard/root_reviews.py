"""Source decisions transcribed by the current primary reviewer, no remote calls."""
from pathlib import Path
import copy
from decimal import Decimal, InvalidOperation
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from reviewer import *

def scalar(v,u=''):
    s=str(v).replace(',','').replace('≤','<=').replace('≥','>=')
    m=re.match(r'\s*([<>~≈]=?|=)?\s*([-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?)',s)
    if not m:return None
    n=Decimal(m[2]); unit=u.replace('μ','u').replace('µ','u').lower()
    if unit in {'um','nm','mm','pm','m'}:n*= {'um':Decimal(1000),'nm':Decimal(1),'mm':Decimal(1000000),'pm':Decimal('.001'),'m':Decimal(1000000000)}[unit]
    return (m[1] or '=',n)

def page_ev(d,page,quote='',locator=''):
    if quote:return evidence(d,'MAIN',page,quote)
    return {'source':'MAIN','page':page,'quote':'','locator':locator or 'PDF page visually reviewed',
            'file':d['sources'][0]['path'],'source_reviewed':True}

def finish(r,d,visual=(),identity_sources=()):
    r['coverage']={'main_pages_read':[p['page'] for p in d['sources'][0]['pages']],
                   'visual_pages':list(visual),'identity_sources_read':list(identity_sources),
                   'gap_check_complete':True}
    for row in r['identities']+r['observations']:
        if row.get('noise'):continue
        for k,v in row['fields'].items():
            if v=='H' and k not in row['human_reasons']:
                row['human_reasons'][k]='原文证据不足以唯一确认当前字段，需人工复核。'
    print(save(d,r))

def nlrp38():
    d=item('nlrp3',38);r=blank(d,'primary');truth={}
    # Directly read original PDF Tables 1–4 (pages 3–6), not the SI CSV.
    tables={3:{'12a':['.013','>5'],'12b':['.399','.078'],'23a':['4.62','.878']},
    4:{'23b':['1.27','.187','.446','.189'],'23c':['.341','.078','.191','.132'],
       '23d':['.659','.082','.147','.014'],'23e':['.003','.006','.0009','.034'],
       '23f':['1.43','.233','.446','1.53'],'23g':['.543','.913','.217','.449'],
       '23h':['>5','.316','>5','>5'],'23i':['>5','>5','>5','>5'],
       '35a':['1.69','1.20','.077','.145'],'35b':['.080','.041','.026','.016'],
       '35c':['>5','>5','3.96','.175'],'35d':['3.99','>5','1.77','.061']},
    5:{'35e':['>5','>5','2.33','.361'],'35f':['>5','>5','>5','.455'],
       '35g':['2.86','2.34','1.59','.037'],'35h':['>5','4.38','>5','.073'],
       '35i':['>5','3.23','4.61','.110'],'35j':['>5','>5','3.13','.843'],
       '35k':['3.19','>5','1.43','.235'],'35l':['2.30','>5','1.61','.042'],
       '35m':['1.53','2.06','1.03','.019'],'35n':['2.26','>5','1.16','.047'],
       '35o':['2.27','4.39','.469','.076'],'35p':['2.52','4.12','.563','.037'],
       '35q':['>5','>5','1.85','.173'],'35r':['>5','>5','3.95','.250'],
       '35s':['3.92','>5','>5','.105']}}
    for pg,tt in tables.items():
        for label,values in tt.items():
            for target,value in zip(['HDAC1','HDAC6'] if pg==3 else ['HDAC1','HDAC2','HDAC3','HDAC6'],values):truth[(label,target)]=(value,pg)
    for t,v in zip(['HDAC1','HDAC2','HDAC3','HDAC4','HDAC5','HDAC6','HDAC7','HDAC8','HDAC9','HDAC11'],['.130','.403','.295','>5','>5','.007','>5','>5','>5','>5']):
        truth[('ACY-1215',t)]=(v,6);truth[('ACY1215',t)]=(v,6)
    for t in ['HDAC4','HDAC5','HDAC7','HDAC8','HDAC9','HDAC11']:truth[('35m',t)]=('>5',6)
    for i,(o,a) in enumerate(zip(d['observations'],r['observations'])):
        lab=o['labels'][0];target=o['target'];pg=6
        if i in range(132,137):v=['.572','.257','.078','.028','.025'][i-132];pg=7
        elif i in (137,230):v='2.61';pg=10
        else:v,pg=truth.get((lab,target),('',6))
        a['evidence']=[page_ev(d,pg,locator='Table '+str({3:1,4:2,5:3,6:4}.get(pg,''))),page_ev(d,19,locator='In Vitro HDACs Inhibition Fluorescence Assay'),page_ev(d,20,locator='assay methods')]
        a['fields']={k:('N' if k in ('unit','target','system','time','method') and not o.get(k) else 'C') for k in FIELDS}
        actual=scalar(o['value'],o.get('unit',''));expected=scalar(v,'μM') if v else None
        if not actual or not expected:a['fields']['value']='H';a['human_reasons']['value']='原文表格与当前条目无法唯一对应。'
        else:
            a['fields']['value']='C' if actual[1]==expected[1] else 'W'
            a['fields']['inequality']='C' if actual[0]==expected[0] else 'W'
        if lab=='35j' and target=='HDAC6':
            a['fields']['value']='H';a['human_reasons']['value']='正文第4页段落为0.834 μM，第5页表3为0.843 μM，原文内部不一致。'
        if i==230:a['fields']['target']='W' # The cell line is not a molecular target/readout.
        if i>=138:
            a['missing_fields']={'system':'Recombinant HDAC enzyme, 4 nM','time':'1 h preincubation','method':'Fluorogenic HDAC inhibition assay; GraphPad Prism IC50 fitting'}
            if i==230:a['missing_fields']={'system':'J774A.1 murine macrophages','time':'LPS priming 4.5 h; compound 30 min; ATP 30 min','method':'IL-1β ELISA'}
    # All table and synthesis labels were read directly; use full named headings for identity.
    names={}
    pat=r'[^.\n]{4,}(?:\n[^.\n]{0,95}){0,3}\((23[a-i]|35[a-s])\)\.'
    for p in d['sources'][0]['pages']:
        for m in re.finditer(pat,p['text']):
            heading=m.group(0);name=re.sub(r'^Method [A-Z]:\s*','',heading[:heading.rfind('(')]).strip()
            name=re.sub(r'(?<=[A-Za-z])\-\n(?=[a-z])','',name).replace('\n',' ')
            names[m[1]]=(name,p['page'],heading)
    graphrows={x['compound_id']:x for x in read(OUT/'local_checks/structure_checks.json') if x['target']=='nlrp3'}
    for c,a in zip(d['compounds'],r['identities']):
        lab=c['label'];a['fields']['label']='C';a['fields']['name']='C';a['evidence']=[page_ev(d,6 if lab.startswith('ACY') else 11 if lab=='MCC950' else 12 if lab=='JC124' else 9 if lab=='Vorinostat' else names.get(lab,('',3,''))[1])]
        if lab in names:
            name,pg,q=names[lab];a['evidence']=[evidence(d,'MAIN',pg,q)]
            if c.get('iupac'):
                # Names differ only in prefix order/line hyphenation; graphs independently re-resolved.
                a['fields']['iupac']='C'
                a['fields']['structure']='C' if graphrows[c['compound_id']]['comparison']=='exact_graph' else 'H'
                if a['fields']['structure']=='H':a['human_reasons']['structure']='需要人工核对盐形式／结构与完整系统命名的对应。'
            else:
                a['additions']['iupac']=name
                a['fields']['structure']='H';a['human_reasons']['structure']='已补充正文系统命名，需完成名称解析及结构图对应确认。'
        elif lab in ('12a','12b'):
            a['fields']['structure']='H';a['human_reasons']['structure']='结构只在正文表1图像中给出，需要人工识别。'
        else:
            a['fields']['structure']='H';a['human_reasons']['structure']='对照化合物名称可确认，当前缺失结构，需依据来源图及已缓存PubChem候选确认。'
        if c.get('aliases'):a['fields']['aliases']='C' # Vorinostat (SAHA), original page 6.
    # New original-study metric values explicitly reported in Table 4, not calculated here.
    for lab,vals in [('35m',['.875','1.04','.430','.003']),('ACY-1215',['.074','.204','.123','.001']),('Tubastatin A',['1.28',None,None,'.004'])]:
        for target,value in zip(['HDAC1','HDAC2','HDAC3','HDAC6'],vals):
            if value:r['additions'].append({'field':'Ki','labels':[lab],'value':value,'unit':'μM','target':target,'system':'Recombinant HDAC enzyme, 4 nM','time':'1 h preincubation','method':'Author-reported Cheng–Prusoff Ki','status':'added','evidence':[page_ev(d,6,'Ki values were calculated based on the Cheng−Prusoff equation.','Table 4'),page_ev(d,6,locator='Table 4 Ki cell for '+lab+' / '+target)]})
    tub=['2.24','>5','>5','>5','>5','.027','>5','>5','>5','>5']
    for target,value in zip(['HDAC1','HDAC2','HDAC3','HDAC4','HDAC5','HDAC6','HDAC7','HDAC8','HDAC9','HDAC11'],tub):
        r['additions'].append({'field':'IC50','labels':['Tubastatin A'],'value':value,'unit':'μM','target':target,'system':'Recombinant HDAC enzyme, 4 nM','time':'1 h preincubation','method':'Fluorogenic HDAC inhibition assay','status':'added','evidence':[page_ev(d,6,locator='Table 4 Tubastatin A / '+target)]})
    r['new_compounds']=[{'label':'Tubastatin A','name':'Tubastatin A','aliases':['Tub A'],'role':'control','iupac':'','smiles':'','status':'added','evidence':[page_ev(d,3,'Tubastatin A and ACY-1215 were used as positive controls')]}]
    finish(r,d,visual=[3,4,5],identity_sources=['MAIN'])

def nlrp42():
    d=item('nlrp3',42);r=blank(d,'primary')
    values=['6.39','2.69','2.74','2.44','2.57','3.18','2.98','>10','2.40','5.91','4.32','5.58','6.50','4.85','>10','5.96','5.61','>10','3.52','6.27','7.63']
    for o,a in zip(d['observations'],r['observations']):
        label=int(o['labels'][0]);pg=2 if label<9 else 3
        a['fields']={k:'C' if k=='inequality' or k not in ('unit','target','system','time','method') or o.get(k) else 'N' for k in FIELDS}
        a['fields']['value']='C' if scalar(o['value'],o['unit'])==scalar(values[label-1],'μM') else 'W'
        a['evidence']=[page_ev(d,pg,locator='Table '+str(1 if pg==2 else 2)),page_ev(d,pg,'Production of IL-1β was mea-\nsured by ELISA') if pg==2 else page_ev(d,pg,locator='Table 2 footnote c')]
    for c,a in zip(d['compounds'],r['identities']):
        label=c['label'];pg=2 if label.isdigit() and int(label)<9 else 3
        a['fields']['label']=a['fields']['name']='C';a['evidence']=[page_ev(d,pg)]
        if label=='Testosterone':a['fields']['structure']='H';a['human_reasons']['structure']='当前无结构；代谢对照名称与PubChem候选需确认具体立体构型。'
        else:
            si=d['sources'][1]
            if label=='1':q='(Z)-4-((4-oxo-2-thioxo-3-(3-(trifluoromethyl)phenyl)thiazolidin-5-ylidene)methyl) \nbenzoic acid (1, CFTRinh-172).';p=11
            else:
                found=[]
                for sp in si['pages'][:20]:
                    for m in re.finditer(r'[^.\n]{10,}(?:\n[^.\n]{0,95}){0,3}\('+label+r'\)\.',sp['text']):found.append((sp['page'],m.group(0)))
                p,q=found[0] if found else (None,'')
            if q:a['evidence'].append(evidence(d,'S1',p,q))
            a['fields']['iupac']='C' if q else 'H'
            a['fields']['structure']='C' if c.get('smiles') and q else 'H'
            if label=='12':
                a['fields']['iupac']='H';a['human_reasons']['iupac']='原文系统命名括号不配对，无法唯一确认完整命名。'
                a['fields']['structure']='H';a['human_reasons']['structure']='原文系统命名存在排版错误且当前无结构，需人工识别正文表2结构。'
    finish(r,d,identity_sources=['MAIN','S1'])

def nlrp24():
    d=item('nlrp3',24);r=blank(d,'primary')
    vals=dict(zip(map(str,range(2,29)),['17','25','52','81','>20000','>20000','>20000','198','>6000','>20000','14','28','342','>20000','130','511','14','84','682','33','>2000','269','290','625','>20000','113','22']))
    cyp={'1A2':'5.3','2C9':'3.6','2C19':'4.5','2D6':'11.4','3A4':'2.8'}
    for o,a in zip(d['observations'],r['observations']):
        label=o['labels'][0];istarget=o['target'] in cyp;pg=5 if istarget or int(label) in range(9,21) else 4 if int(label)<9 else 6
        expected=cyp[o['target']] if istarget else vals[label];unit='μM' if istarget else 'nM'
        a['fields']={k:('C' if k=='inequality' or k not in ('unit','target','system','time','method') or o.get(k) else 'N') for k in FIELDS}
        a['fields']['value']='C' if scalar(o['value'],o['unit'])==scalar(expected,unit) else 'W'
        a['evidence']=[page_ev(d,pg),page_ev(d,7,locator='THP-1 NLRP3 assay and SPR methods')]
    for c,a in zip(d['compounds'],r['identities']):
        lab=c['label'];a['fields']['label']=a['fields']['name']='C';a['evidence']=[page_ev(d,2 if not lab.isdigit() else 4 if int(lab)<9 else 5 if int(lab)<21 else 6)]
        if c.get('aliases'):a['fields']['aliases']='C'
        a['fields']['structure']='H';a['human_reasons']['structure']='结构以通式／图像及取代基表给出，需人工识别具体结构；不凭系列推断。'
    for label,value,method in [('MCC950','1.73e-8','SPR kinetic fitting'),('MCC950','1.93e-8','SPR equilibrium fitting'),('3','1.23e-7','SPR kinetic fitting'),('3','1.04e-7','SPR equilibrium fitting')]:
        r['additions'].append({'field':'Kd','labels':[label],'value':value,'unit':'M','target':'NLRP3 NACHT domain (ΔPYD/ΔLRR)','system':'Human NLRP3 NACHT construct immobilized on a streptavidin sensor chip','time':'Association 240 s; dissociation 60/360 s','method':method,'status':'added','evidence':[page_ev(d,4,locator='Figure 3B' if label=='MCC950' else 'Figure 3C'),page_ev(d,7,locator='Surface plasmon resonance spectroscopy')]})
    finish(r,d,visual=[4,5],identity_sources=['MAIN','S1'])

def simple_identities(d,r,pages):
    for c,a in zip(d['compounds'],r['identities']):
        a['fields']['label']=a['fields']['name']='C'
        if c.get('aliases'):a['fields']['aliases']='C'
        a['evidence']=[page_ev(d,pages.get(c['label'],next(iter(pages.values()))))]
        a['fields']['structure']='H'
        a['human_reasons']['structure']='当前无已确认结构；复杂结构图或立体构型需人工识别。'

def nlrp13():
    d=item('nlrp3',13);r=blank(d,'primary')
    for o,a in zip(d['observations'],r['observations']):
        a['fields']={k:('C' if k=='inequality' or k not in ('unit','target','system','time','method') or o.get(k) else 'N') for k in FIELDS}
        a['evidence']=[page_ev(d,1,'LDH) release (IC₅₀ = 2.69 μM in THP-1 cells and 1.75 μM in J774A.1 cells)'),page_ev(d,2,locator='8a LDH concentration-response results'),page_ev(d,3,locator='Figure 2c–d')]
    simple_identities(d,r,{'8a':2,'8b':4,'8e':6,'8g':6,'songorine':2,'MCC950':1,'oridonin':1})
    for label in ['8c','8d']:
        r['new_compounds'].append({'label':label,'name':'compound '+label,'aliases':[],'role':'tested','iupac':'','smiles':'','status':'added','evidence':[page_ev(d,6,locator='Scheme 2 and Figure 5 individually labelled derivative')]})
        r['human_items'].append({'labels':[label],'field':'structure','current':'','page':6,'reason':'新增多环衍生物结构复杂，需要人工识别并确认立体化学。'})
    finish(r,d,visual=[6],identity_sources=['MAIN','S1'])

def nlrp22():
    d=item('nlrp3',22);r=blank(d,'primary')
    simple_identities(d,r,{'Britannin':1})
    r['identities'][0]['evidence'].append(page_ev(d,4,locator='Figure 1b Britannin structure; Bri alias in figure caption'))
    r['additions']=[{'field':'IC50','labels':['Britannin'],'value':'3.630','unit':'μM','target':'NLRP3-mediated IL-1β release','system':'LPS/ATP-challenged murine BMDMs','time':'Compound 0.5 h; ATP 0.5 h after 3 h LPS priming','method':'IL-1β ELISA','status':'added','evidence':[page_ev(d,1,'IC50 value of\n3.630 µM'),page_ev(d,4,locator='Figure 1e and caption')]},
                    {'field':'Kd','labels':['Britannin'],'value':'6.82e-5','unit':'M','target':'Human NLRP3 NACHT domain','system':'Biotinylated rhNLRP3-NACHT on streptavidin biosensors','time':'100 s association and dissociation','method':'Biolayer interferometry; 1:1 binding fit','status':'added','evidence':[page_ev(d,7,'constant (KD) was 6.82 × 10-5 M'),page_ev(d,8,locator='Figure 4f'),page_ev(d,3,locator='BLI methods')]}]
    finish(r,d,visual=[8],identity_sources=['MAIN'])

def gspt41():
    d=item('gspt1',41);r=blank(d,'primary')
    simple_identities(d,r,{'XYD113':4,'MRT-2359':4,'Pomalidomide':5,'MG132':5,'PS341':5})
    a=r['identities'][0];c=d['compounds'][0]
    a['fields']['iupac']=a['fields']['structure']='C';a['human_reasons']={}
    a['evidence'].append(evidence(d,'S1',None,c['iupac']+' (XYD113)'))
    # No numerical DC50/Dmax in main PDF: fixed-dose complete degradation is not Dmax.
    finish(r,d,identity_sources=['MAIN','S1'])

def nlrp26():
    d=item('nlrp3',26);r=blank(d,'primary');o=d['observations'][0];a=r['observations'][0]
    a['fields']={k:('C' if k=='inequality' or k not in ('unit','target','system','time','method') or o.get(k) else 'N') for k in FIELDS}
    a['evidence']=[page_ev(d,7,'Compound C4 showed an IC50 value of 0.805 μM'),page_ev(d,8,locator='Figure 6C')]
    simple_identities(d,r,{c['label']:7 for c in d['compounds']})
    for a,c in zip(r['identities'],d['compounds']):
        a['evidence']=[page_ev(d,4 if c['label']=='NP3-146' else 1 if c['label']=='MCC950' else 7)]
        a['human_reasons']['structure']='当前无结构且未提供合成命名支持文件；正文通式与取代基表需人工识别。'
    for lab,val,panel in [('NP3-146','.171','6D'),('MCC950','.126','6E')]:
        r['additions'].append({'field':'IC50','labels':[lab],'value':val,'unit':'μM','target':'NLRP3-mediated IL-1β release','system':'LPS/nigericin-stimulated BMDMs','time':'','method':'IL-1β ELISA','status':'added','evidence':[page_ev(d,8,locator='Figure '+panel+' printed IC50')]})
    finish(r,d,visual=[8],identity_sources=['MAIN'])

def nlrp1():
    d=item('nlrp3',1);r=blank(d,'primary')
    for i,(o,a) in enumerate(zip(d['observations'],r['observations'])):
        a['fields']={k:('C' if k=='inequality' or k not in ('unit','target','system','time','method') or o.get(k) else 'N') for k in FIELDS}
        a['evidence']=[page_ev(d,10 if o['field']=='Kd' else 4 if i==1 else 6),page_ev(d,3,locator='cell stimulation / SPR methods')]
        if o['field']=='Kd':a['evidence'].append(page_ev(d,11,locator='Figure 5 printed KD'))
    simple_identities(d,r,{c['label']:6 if c['label'].startswith('NIM5') else 4 for c in d['compounds']})
    r['additions']=[{'field':'Kd','labels':['MCC950'],'value':'.34','unit':'μM','target':'Human NLRP3','system':'Recombinant human NLRP3 residues 2–1036 on HC1000M chip','time':'','method':'iMSPR surface plasmon resonance; 1:1 binding fit','status':'added','evidence':[page_ev(d,11,locator='Figure 5A: KD 0.34 μM'),page_ev(d,3,locator='SPR methods')]},
        {'field':'IC50','labels':['NIM5–20'],'value':'1.04','unit':'μM','target':'NLRP3-mediated IL-1β release','system':'THP-1 cells','time':'','method':'IL-1β secretion inhibition','status':'added','evidence':[page_ev(d,6,'NIM5–20(IC50 = 1.04 μM)')]}]
    r['new_compounds']=[{'label':'NIM5–20','name':'NIM5–20','aliases':[],'role':'tested','iupac':'','smiles':'','status':'added','evidence':[page_ev(d,6,'NIM5–20(IC50 = 1.04 μM)')]}]
    r['human_items']=[{'field':'binding','labels':[],'current':'IC50 = 23.18 μM','page':6,'reason':'正文报告此值但同一段未明确化合物编号，需要人工绑定。'},
                      {'field':'structure','labels':['NIM5–20'],'current':'','page':6,'reason':'新增衍生物未给可直接解析的完整名称，需要人工识别结构。'}]
    finish(r,d,visual=[6,10,11],identity_sources=['MAIN','S1'])

def gspt19():
    d=item('gspt1',19);r=blank(d,'primary')
    for i,(o,a) in enumerate(zip(d['observations'],r['observations'])):
        a['fields']={k:('N' if k in ('unit','target','system','time','method') and not o.get(k) else 'C') for k in FIELDS}
        a['evidence']=[page_ev(d,4 if i<2 else 7,locator='Figure 2B' if i<2 else 'Figure 6B'),page_ev(d,10,locator='HiBiT assay methods')]
        if i>=2:a['missing_fields']={'system':{'value':'HiBiT N-terminal GSPT1 Jurkat cells','status':'added','evidence':[page_ev(d,10)]},'time':{'value':'6 h','status':'added','evidence':[page_ev(d,6)]}}
    simple_identities(d,r,{c['label']:8 if c['label'] in ['4a','4b','4c','4d','4e'] else 9 if c['label'].startswith('4') else 5 for c in d['compounds']})
    for c,a in zip(d['compounds'],r['identities']):
        if c.get('iupac'):
            a['fields']['iupac']=a['fields']['structure']='C';a['human_reasons']={}
        if c['label']=='4h':
            a['fields']['iupac']='H';a['human_reasons']['iupac']='正文4.1.13命名为methoxymethyl，但图6A及合成描述为羧酸甲酯，需人工确认。'
            a['human_reasons']['structure']='正文4h系统名称与图6A酯结构不一致，需人工识别。'
            a['evidence'].append(page_ev(d,7,locator='Figure 6A'))
    for metric,value,condition in [('DC50','.2 ± .1','DMSO control'),('Dmax','98.2','DMSO control'),('DC50','45.0 ± 11.5','10 μM pomalidomide co-treatment'),('Dmax','31.7','10 μM pomalidomide co-treatment')]:
        r['additions'].append({'field':metric,'labels':['4a'],'value':value,'unit':'%' if metric=='Dmax' else 'μM','target':'GSPT1','system':'HiBiT N-terminal GSPT1 Jurkat cells; '+condition,'time':'6 h','method':'Nano-Glo HiBiT lytic detection','status':'added','evidence':[page_ev(d,6,locator='Figure 4B printed degradation parameters'),page_ev(d,10,locator='4.2.8')]})
    finish(r,d,visual=[6,7],identity_sources=['MAIN','S1'])

def gspt10():
    d=item('gspt1',10);r=blank(d,'primary')
    for o,a in zip(d['observations'],r['observations']):
        a['fields']={k:('N' if k in ('unit','target','system','time','method') and not o.get(k) else 'C') for k in FIELDS}
        a['evidence']=[page_ev(d,2,locator='Figure 1d'),page_ev(d,3,locator='Figure 1 caption and CK1α footnote'),page_ev(d,10,locator='Western blot methods')]
        if o['target']=='CK1α' and '6' in o['time']:a['fields']['metric']='W'
    simple_identities(d,r,{c['label']:7 if c['label'].startswith(('ABT','ABU')) else 3 for c in d['compounds']})
    for c,a in zip(d['compounds'],r['identities']):
        lab=c['label']
        if lab=='ABT-031':
            a['fields']['label']=a['fields']['name']='H';a['human_reasons']['label']=a['human_reasons']['name']='仅SI药代方法中出现ABT-031，正文及合成均为ABU-031，疑为原文笔误。'
            a['human_reasons']['structure']='ABT-031与ABU-031是否同物需人工确认。'
            a['evidence']=[evidence(d,'S2',5,'ABT-031')]
        if c.get('iupac'):
            pg=14 if lab=='ABS-752' else 15 if lab in ['ABT-002','ABT-971'] else 16
            a['fields']['iupac']='C';a['evidence'].append(evidence(d,'S2',pg,lab))
        if lab=='AAC-215':a['additions']['iupac']={'value':'3-(5-(aminomethyl)-1-oxoisoindolin-2-yl)piperidine-2,6-dione hydrochloride','status':'added','evidence':[evidence(d,'S2',14,'hydrochloride (AAC-215; Angene Chemical')]}
    rows=[('GSPT1','Hep3B','6 h','7'),('GSPT1','Hep3B','24 h','1'),('NEK7','Hep3B','6 h','104'),('NEK7','Hep3B','24 h','9'),('CK1α','Hep3B','6 h','>1000'),('CK1α','Hep3B','24 h','35'),('SALL4','Kelly','24 h','40')]
    for target,system,time,value in rows:
        r['additions'].append({'field':'DC50','labels':['ABS-752'],'value':value,'unit':'nM','target':target,'system':system,'time':time,'method':'Western blot','status':'added','evidence':[page_ev(d,2,locator='Figure 1d'),page_ev(d,3,locator='Figure 1 caption')]})
    r['human_items'].append({'field':'value','labels':['ABS-752'],'current':'IKZF1 DC50 >1000 nM (Figure 1d); >10 μM (Figure 3a)','page':2,'reason':'两张正文图中DC50下界不一致，需要人工确认是否同一实验。','evidence':[page_ev(d,2),page_ev(d,5)]})
    finish(r,d,visual=[2,3,5],identity_sources=['MAIN','S2'])

def author_csv_identities(d,r,key):
    import csv,io
    from rdkit import Chem
    source=next(s for s in d['sources'] if s['key']==key)
    rows=list(csv.reader(io.StringIO(source['pages'][0]['text'])))
    graph=lambda s:Chem.MolToSmiles(Chem.MolFromSmiles(s),isomericSmiles=True) if s and Chem.MolFromSmiles(s) else ''
    truth={row[0].strip():row[1].strip() for row in rows[1:] if len(row)>1 and row[0].strip() and Chem.MolFromSmiles(row[1].strip())}
    for c,a in zip(d['compounds'],r['identities']):
        if c['label'] not in truth:continue
        smi=truth[c['label']];ev=evidence(d,key,None,smi);a['evidence'].append(ev)
        if c.get('smiles'):
            a['fields']['structure']='C' if graph(smi)==graph(c['smiles']) else 'W';a['human_reasons'].pop('structure',None)
        else:a['additions']['smiles']={'value':smi,'status':'added','evidence':[ev]};a['fields']['structure']='N';a['human_reasons'].pop('structure',None)
    return truth

def source_headings(d,r,labelpat,first,last):
    # Current reviewer has read these systematic names; recover exact heading text for traceability.
    for c,a in zip(d['compounds'],r['identities']):
        if not re.fullmatch(labelpat,c['label']):continue
        matches=[]
        for p in d['sources'][0]['pages'][first-1:last]:
            for m in re.finditer(r'([^.]{8,500})\('+re.escape(c['label'])+r'\)\.',p['text']):matches.append((p['page'],m.group(1).strip(),m.group(0).strip()))
        if not matches:continue
        pg,name,q=matches[-1];a['evidence'].append(page_ev(d,pg,q))
        if c.get('iupac'):a['fields']['iupac']='C'
        else:
            clean=re.sub(r'(?<=[A-Za-z])-\s*\n\s*(?=[a-z])','',name)
            clean=re.sub(r'-\s*\n\s*','-',clean)
            a['additions']['iupac']={'value':re.sub(r'\s+',' ',clean),'status':'added','evidence':[page_ev(d,pg,q)]}

def nlrp21():
    d=item('nlrp3',21);r=blank(d,'primary')
    for i,(o,a) in enumerate(zip(d['observations'],r['observations'])):
        a['fields']={k:('N' if k in ('unit','target','system','time','method') and not o.get(k) else 'C') for k in FIELDS}
        pg=4 if i in [0,3,4,5,6,7,8] else 11 if i in [1,9] else 3 if i==2 else 6 if i<12 else 12
        a['evidence']=[page_ev(d,pg),page_ev(d,18 if o['field']=='IC50' else 19,locator='assay methods')]
        if i==8:a['fields']['binding']='W'
        if i in [3,4,5,6,7,8,9]:
            a['missing_fields']['system']={'value':'PMA-differentiated THP-1 macrophages (THP-Ms)','status':'added','evidence':[page_ev(d,4)]}
            a['missing_fields']['method']={'value':'IL-1β ELISA','status':'added','evidence':[page_ev(d,4)]}
            a['missing_fields']['time']={'value':'24 h compound; LPS 3 h; ATP 1 h','status':'added','evidence':[page_ev(d,4)]}
    simple_identities(d,r,{c['label']:4 if c['label'].startswith('S-') else 9 if c['label'].startswith('P-') else 3 for c in d['compounds']})
    author_csv_identities(d,r,'S1');source_headings(d,r,r'(?:S-\d+|P-[12])',13,17)
    r['additions']=[{'field':'IC50','labels':['S-24'],'value':'14.51 ± .48','unit':'μM','target':'NLRP3-mediated IL-1β release','system':'THP-Ms','time':'24 h compound; LPS 3 h; ATP 1 h','method':'IL-1β ELISA','status':'added','evidence':[page_ev(d,4,locator='Figure 2B S-24')]}]
    finish(r,d,visual=[4],identity_sources=['MAIN','S1'])

def nlrp35():
    d=item('nlrp3',35);r=blank(d,'primary')
    for o,a in zip(d['observations'],r['observations']):
        a['fields']={k:('N' if k in ('unit','target','system','time','method') and not o.get(k) else 'C') for k in FIELDS}
        a['evidence']=[page_ev(d,6,locator='Figure 3B IC50 and 95% CI'),page_ev(d,14,locator='proteasome activity assay')]
        a['missing_fields']['time']={'value':'1 h substrate incubation','status':'added','evidence':[page_ev(d,14)]}
    simple_identities(d,r,{c['label']:3 if c['label'].isdigit() and int(c['label'])<=10 else 4 if c['label'].isdigit() else 2 for c in d['compounds']})
    author_csv_identities(d,r,'S2');source_headings(d,r,r'\d+',11,14)
    il=['6.70','7.39 ± .14','<6.00','<6.00','7.06 ± .11','<6.00','<6.00','6.38','<6.00','7.66 ± .16','6.70','6.46','6.63','7.09','6.29','7.10 ± .01','6.31','7.31 ± .04','6.71','6.06','7.19 ± .04','7.50 ± .14','7.13 ± .09','6.82','7.12 ± .08','7.07','7.55 ± .17','6.85','7.31 ± .09','7.04','7.34 ± .04']
    pro=['8.54','8.55','<7.30','<7.30','8.20','<7.30','<7.30','7.71','<7.30',None,'9.15','8.49','8.15','8.39','8.29','9.00','7.92','8.17','7.49','7.88','8.37','8.92','8.52','8.46','8.08','8.35','8.43','8.32','8.95','8.22','8.52']
    for target,values in [('NLRP3-mediated IL-1β release',il),('20S proteasome β5',pro)]:
        for n,reported in enumerate(values,1):
            if reported is None:continue
            central=reported.split(' ±')[0].lstrip('<');pg=3 if n<=10 else 4
            r['additions'].append({'field':'IC50','labels':[str(n)],'value':('>' if reported.startswith('<') else '')+'10^(-'+central+')','unit':'M','reported_scale':'pIC50','reported_value':reported,'conversion':'IC50 [M] = 10^(-pIC50); inequality reversed','target':target,'system':'20S proteasome' if target.startswith('20S') else 'LPS-primed J774A.1 cells; nigericin','time':'1 h substrate incubation' if target.startswith('20S') else 'Compound 1 h; nigericin 1 h','method':'Fluorogenic Suc-LLVY-AMC substrate' if target.startswith('20S') else 'IL-1β ELISA','status':'added','evidence':[page_ev(d,pg,locator='Table 1' if pg==3 else 'Table 2')]})
    finish(r,d,visual=[3,4,5,6],identity_sources=['MAIN','S2'])

def gspt4():
    d=item('gspt1',4);r=blank(d,'primary')
    for i,(o,a) in enumerate(zip(d['observations'],r['observations'])):
        a['fields']={k:('N' if k in ('unit','target','system','time','method') and not o.get(k) else 'C') for k in FIELDS}
        a['evidence']=[page_ev(d,8 if i in [3,4,5,6] else 5),page_ev(d,4)]
        if i==2:
            a['fields']['value']='H';a['human_reasons']['value']='正文段落10 nM，图5B印9.7 nM，当前采用前者；需人工确认取值。'
        if i in [3,4,5,6]:a['missing_fields']['method']={'value':'Immunoblot band quantification','status':'added','evidence':[page_ev(d,8)]}
    simple_identities(d,r,{c['label']:2 if c['label'] in ['1','2','3','4','5'] else 7 for c in d['compounds']})
    truth=author_csv_identities(d,r,'S2')
    for c,a in zip(d['compounds'],r['identities']):
        if c.get('iupac') and a['fields']['structure']=='C':a['fields']['iupac']='C'
    r['new_compounds']=[{'label':'14','name':'14','aliases':[],'role':'tested','iupac':'','smiles':truth['14'],'status':'added','evidence':[page_ev(d,7,locator='Table 2'),evidence(d,'S2',None,truth['14'])]}]
    for label,target,system,time,val in [('6','IKZF1','MV4-11','24 h','30'),('7','IKZF1','MV4-11','24 h','275'),('6','GSPT1','MHH-CALL-4','4 h','15'),('7','GSPT1','MHH-CALL-4','4 h','55'),('6','GSPT1','MHH-CALL-4','24 h','3.5'),('7','GSPT1','MHH-CALL-4','24 h','8.9'),('7','IKZF1','MHH-CALL-4','24 h','117')]:
        r['additions'].append({'field':'DC50','labels':[label],'value':val,'unit':'nM','target':target,'system':system+' cells','time':time,'method':'Immunoblot band quantification','status':'added','evidence':[page_ev(d,5,locator='Figure 5 printed fitted DC50')]})
    r['additions'].append({'field':'Dmax','labels':['5'],'value':'74','unit':'%','target':'GSPT1','system':'MV4-11 cells','time':'4 h','method':'Immunoblot band quantification','status':'added','evidence':[page_ev(d,8,'Dmax = 74% at 10 μM')]})
    finish(r,d,visual=[5],identity_sources=['MAIN','S2'])

def gspt45():
    d=item('gspt1',45);r=blank(d,'primary')
    for i,(o,a) in enumerate(zip(d['observations'],r['observations'])):
        a['fields']={k:('N' if k in ('unit','target','system','time','method') and not o.get(k) else 'C') for k in FIELDS}
        a['evidence']=[page_ev(d,4 if i<9 else 6),page_ev(d,3 if i<3 else 5 if i<9 else 7)]
    simple_identities(d,r,{c['label']:4 if c['label'] in ['DHC-562','DHC-563','DHC-564','DHC-565','DHC-575','DHC-549','DHC-582','DHC-583'] else 6 if c['label'] in ['5-HT','DHC-749','lenalidomide','DHC-608','SJF-620','DHC-753','DHC-781','DHC-800'] else 8 for c in d['compounds']})
    for c,a in zip(d['compounds'],r['identities']):
        if c.get('iupac'):
            found=[p for p in d['sources'][1]['pages'][21:] if c['label'] in p['text']]
            if found:a['evidence'].append(evidence(d,'S1',found[0]['page'],c['label']))
            a['fields']['iupac']='C';a['fields']['structure']='C' if c.get('smiles') else 'H'
            if c.get('smiles'):a['human_reasons']={}
        lab=c['label']
        if lab in ['DHC-562','DHC-582','DHC-575']:
            a['fields']['iupac']='H';a['human_reasons']['iupac']='SI系统名称与正文结构图/合成表征不一致，需要人工确认完整命名。'
            a['fields']['structure']='W';a['human_reasons'].pop('structure',None)
        if lab in ['DHC-287','DHC-563','DHC-282']:
            a['fields']['iupac']='H';a['human_reasons']['iupac']='当前字段合并两个不同系统名称/构型描述，需要人工确认。'
        if lab=='DHC-796':
            a['human_reasons']['structure']='正文DHC-796与SI DHC-795编号不一致，需要人工确认是否同物。'
    for lab,v8,v24 in [('DHC-286','2.1','1.2'),('DHC-562','11','1.8'),('DHC-563','4.6','2.3'),('DHC-564','33','8.4'),('DHC-565','6.0','3.4'),('DHC-575','5.2','2.8')]:
        for tm,v in [('8 h',v8),('24 h',v24)]:
            r['additions'].append({'field':'DC50','labels':[lab],'value':v,'unit':'nM','target':'GSPT1','system':'HEK293T GSPT1-HiBiT cells','time':tm,'method':'HiBiT luminescence normalized to DMSO','status':'added','evidence':[page_ev(d,4,locator='Figure 3a')]})
    for lab,v in [('DHC-549','5200'),('DHC-582','3.2'),('DHC-583','10.3'),('DHC-287','2700'),('DHC-562','2.1'),('DHC-564','10.5'),('DHC-286','3.8')]:
        r['additions'].append({'field':'DC50','labels':[lab],'value':v,'unit':'nM','target':'GSPT1','system':'HEK293T GSPT1-HiBiT cells','time':'24 h','method':'HiBiT luminescence normalized to DMSO','status':'added','evidence':[page_ev(d,6 if lab=='DHC-286' else 4,locator='Figure 3c / 24 h stereochemistry experiment text')]})
    # DHC-788 is synthesized for a cyclization experiment (not an excluded reagent).
    r['new_compounds']=[{'label':'DHC-788','name':'DHC-788','aliases':[],'role':'tested','iupac':'dimethyl 2-(5-hydroxy-1-oxo-isoindolin-2-yl)butanedioate','smiles':'','status':'added','evidence':[page_ev(d,8),evidence(d,'S1',35,'dimethyl 2-(5-hydroxy-1-oxo-isoindolin-2-yl)butanedioate (DHC-788)')]}]
    r['human_items']=[{'field':'structure','labels':['DHC-788'],'current':'','page':8,'reason':'原文系统命名与酰胺关环反应描述需人工确认，暂不强行转写结构。'}]
    finish(r,d,visual=[3,4,6],identity_sources=['MAIN','S1'])

if __name__=='__main__':
    nlrp38();nlrp42();nlrp24();nlrp13();nlrp22();gspt41();nlrp26();nlrp1();gspt19();gspt10();nlrp21();nlrp35();gspt4();gspt45()
