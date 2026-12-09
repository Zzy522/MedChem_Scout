"""Additional source decisions by primary reviewer."""
from root_reviews import *
def gspt38():
    d=item('gspt1',38);r=blank(d,'primary')
    a=r['observations'][0];o=d['observations'][0]
    a['fields']={k:('N' if k in ('unit','target','system','time','method') and not o.get(k) else 'C') for k in FIELDS}
    a['evidence']=[page_ev(d,10,'after 4 h of treatment (Figure 5e), with a DC50 value of 162.6 nM')]
    simple_identities(d,r,{c['label']:7 if c['label'] in ['L7N1-PA19','L7N1-PA19-N','L1N1-PA7','L11N2-PA3','CC-90009'] else 8 if c['label'] in ['L3N1-PA12','L3N1-PA12-N','MG132','MLN4924','MLN7243','lenalidomide'] else 10 for c in d['compounds']})
    r['additions']=[{'field':'DC50','labels':['L7N1-PA19'],'value':'27.3','unit':'nM','target':'GSPT1','system':'LNCaP cells','time':'8 h','method':'Western blot','status':'added','evidence':[page_ev(d,7,'with a DC50 value of 27.3 nM after 8 h of treatment')]}]
    finish(r,d,identity_sources=['MAIN','S1'])

def gspt53():
    d=item('gspt1',53);r=blank(d,'primary')
    simple_identities(d,r,{c['label']:19 if c['label'].isdigit() and int(c['label'])<=6 else 20 if c['label'].isdigit() and int(c['label'])<=10 else 21 if c['label'].isdigit() and int(c['label'])<=16 else 22 if c['label'].isdigit() and int(c['label'])<=19 else 24 if c['label'].isdigit() and int(c['label'])<=27 else 25 if c['label'].isdigit() and int(c['label'])<=31 else 26 if c['label'].isdigit() else 4 for c in d['compounds']})
    source_headings(d,r,r'\d+',19,26)
    for c,a in zip(d['compounds'],r['identities']):
        if c.get('iupac'):a['fields']['iupac']='C'
        if c['label'].isdigit() and c.get('iupac') and int(c['label'])<34:
            a['fields']['structure']='C';a['human_reasons'].pop('structure',None)
            if int(c['label'])>=18:
                a['fields']['structure']='H';a['human_reasons']['structure']='正文名称及分子式支持当前六碳酰基链，但作者附表SMILES少一个CH2；需要人工确认来源内部冲突。'
                a['evidence'].append(evidence(d,'S3',None,next(x for x in d['sources'][3]['pages'][0]['text'].splitlines() if re.match(r'^'+c['label']+r'(?:\D|$)',x))))
    # The principal compound appears twice upstream (21 and its alias); leave those IDs intact.
    for target,system,dc,dm in [('AR','22Rv1','3.7 ± 1.0','90.0'),('AR-V7','22Rv1','3.0 ± 1.2','92.6'),('GSPT1','22Rv1','1.2 ± .1','94.2'),('AR','VCaP','2.0 ± 1.1','82.5'),('AR-V7','VCaP','2.5 ± .3','77.9'),('GSPT1','VCaP','.6 ± .2','96.0'),('AR','LNCaP','15.6 ± 3.3','78.7'),('GSPT1','LNCaP','.9 ± .5','96.5')]:
        for metric,value in [('DC50',dc),('Dmax',dm)]:
            r['additions'].append({'field':metric,'labels':['21'],'value':value,'unit':'nM' if metric=='DC50' else '%','target':target,'system':system+' cells','time':'24 h','method':'Western blot; GAPDH-normalized protein level quantification','status':'added','evidence':[page_ev(d,8,locator='Figure 3D–F'),page_ev(d,5 if system=='22Rv1' else 6)]})
    for lab,pg in [('MG132',7),('MLN4924',7),('EPI-002',7),('thalidomide',7)]:
        r['new_compounds'].append({'label':lab,'name':lab,'aliases':[],'role':'control','iupac':'','smiles':'','status':'added','evidence':[page_ev(d,pg)]})
    finish(r,d,visual=[8],identity_sources=['MAIN','S2','S3'])
def nlrp23():
    d=item('nlrp3',23);r=blank(d,'primary')
    for o,a in zip(d['observations'],r['observations']):
        label=o['labels'][0];pg=11 if o['field']=='Kd' else 7 if label=='MCC950' or label.startswith('11') else 9
        a['fields']={k:('N' if k in ('unit','target','system','time','method') and not o.get(k) else 'C') for k in FIELDS}
        a['evidence']=[page_ev(d,pg),page_ev(d,21,locator='ELISA or SPR methods')]
        a['missing_fields']['time']={'value':'60 s association; 60 s dissociation' if o['field']=='Kd' else 'LPS 3 h; compound 30 min; MSU 4 h','status':'added','evidence':[page_ev(d,21)]}
        if o['field']=='IC50' and not o['system']:a['missing_fields']['system']={'value':'PMA-differentiated THP-1 macrophages; LPS/MSU','status':'added','evidence':[page_ev(d,6),page_ev(d,21)]}
    simple_identities(d,r,{c['label']:7 if c['label'].startswith('11') or c['label']=='MCC950' else 8 if c['label']=='MC1' else 9 for c in d['compounds']})
    for c,a in zip(d['compounds'],r['identities']):
        lab=c['label']
        if c.get('iupac'):
            a['fields']['iupac']='C';pg=15 if lab in ['11'+s for s in 'abcdefghi'] else 16 if lab.startswith('11') else 18 if lab=='28a' else 19 if lab in ['28'+s for s in 'bcdefghijk'] else 20
            a['evidence'].append(page_ev(d,pg,locator='Numbered compound systematic heading and characterization'))
        if c.get('smiles'):a['fields']['structure']='C';a['human_reasons'].pop('structure',None)
        if lab=='28d':
            a['fields']['structure']='W';a['fields']['iupac']='H';a['human_reasons']['iupac']='正文系统名称未明确甲酯，而表2结构及NMR显示甲酯；需人工确认完整命名。'
        if lab=='28v':
            a['fields']['iupac']='H';a['human_reasons']['iupac']='表2为溴代噻吩，实验标题重复28u的甲基命名，需要人工确认。'
        if lab=='28e':
            a['additions']['iupac']={'value':c['name'].replace('indene 4-yl','indene-4-yl'),'status':'added','evidence':[page_ev(d,19,locator='28e heading')]}
    r['additions']=[{'field':'IC50','labels':['28e'],'value':'.012 ± .003','unit':'μM','target':'NLRP3-mediated IL-1β secretion','system':'PMA-differentiated THP-1 macrophages; LPS/MSU','time':'LPS 3 h; compound 30 min; MSU 4 h','method':'IL-1β ELISA','status':'added','evidence':[page_ev(d,9,locator='Table 2 28e'),page_ev(d,8,'compound 28e (MC1)'),page_ev(d,21)]}]
    finish(r,d,visual=[6,7,8,9,10,11],identity_sources=['MAIN','S1'])

def nlrp10():
    d=item('nlrp3',10);r=blank(d,'primary')
    truth=dict(zip(map(str,range(1,32)),['4.5','2.6','2.1','6.3','2','1.3','1.8','41','5.4','3.7','8.3','5.8','32','955','18','11','10','13','13','282','81','3.2','6.8','8.3','4.5','8.7','6.9','22','2455','47','52']))
    for i,(o,a) in enumerate(zip(d['observations'],r['observations'])):
        lab=o['labels'][0];pg=3 if lab=='1' else 5 if int(lab)<=7 else 9 if lab=='8' else 10 if int(lab)<=18 else 13 if int(lab)<=27 else 14
        if i in [20,21]:pg=15
        a['fields']={k:('N' if k in ('unit','target','system','time','method') and not o.get(k) else 'C') for k in FIELDS}
        a['evidence']=[page_ev(d,pg),page_ev(d,35 if o['target']!='hERG' else 36,locator='PBMC / whole blood / hERG methods')]
        if i>=22:a['fields']['value']='C' if scalar(o['value'],o['unit'])==scalar(truth[lab],'nM') else 'W'
        if i in [20,21]:a['missing_fields']['target']={'value':'NLRP3-mediated IL-1β release','status':'added','evidence':[page_ev(d,35)]}
        if 'hERG' not in o['target']:
            sy='Human whole blood; LPS/BzATP' if i==20 else 'Mouse whole blood; LPS/BzATP' if i==21 else 'Human PBMCs; LPS stimulation'
            tm='LPS 1 h; compound 30 min; BzATP 1.5 h' if i==20 else 'LPS 3 h; compound 30 min; BzATP 1 h' if i==21 else '30 min compound; LPS 6 h'
            for k,v in [('time',tm),('system',sy),('method','Cytokine quantification by MSD')]:
                if not o.get(k):a['missing_fields'][k]={'value':v,'status':'added','evidence':[page_ev(d,35)]}
    simple_identities(d,r,{c['label']:3 if c['label']=='1' else 5 if int(c['label'])<=7 else 9 if c['label']=='8' else 10 if int(c['label'])<=18 else 13 if int(c['label'])<=27 else 14 for c in d['compounds']})
    author_csv_identities(d,r,'S1');source_headings(d,r,r'\d+',17,34)
    for c,a in zip(d['compounds'],r['identities']):
        if c['label']=='29':a['additions']['iupac']={'value':'2-(8-(((3S,5S)-5-Fluoro-1-methylpiperidin-3-yl)amino)imidazo[1,2-d][1,2,4]triazin-5-yl)-5-(trifluoromethyl)phenol','status':'added','evidence':[page_ev(d,33,locator='Combined compound 28 and 29 heading')]}
    for c,a in zip(d['compounds'],r['identities']):
        if c.get('iupac'):a['fields']['iupac']='C';a['evidence'].append(page_ev(d,17 if int(c['label'])<=7 else 25 if int(c['label'])<19 else 28 if int(c['label'])<28 else 33,locator='Numbered synthetic characterization'))
    def add(lab,value,target,system,time,method,pg,locator,unit='nM'):
        r['additions'].append({'field':'IC50','labels':[lab],'value':value,'unit':unit,'target':target,'system':system,'time':time,'method':method,'status':'added','evidence':[page_ev(d,pg,locator=locator),page_ev(d,35 if target!='hERG' else 36,locator='assay methods')]})
    for target in ['IL-6','TNFα']:add('1','>20',target,'LPS-triggered human PBMCs','30 min compound; LPS 6 h','MSD cytokine quantification',3,'Table 1','μM')
    for target,value,system,method in [('NLRP3-dependent caspase-1 activation','7.9','LPS/nigericin-stimulated human monocytes','Caspase1-Glo'),('NLRC4-dependent caspase-1 activation','>14000','PA/NDLF-stimulated human monocytes','Caspase1-Glo'),('NLRP3 ATP hydrolase','320','Recombinant NLRP3 protein (0.5 μM)','ADP-Glo'),('NLRP3-mediated IL-1β release','68 (2.0)','Human whole blood; LPS/BzATP','MSD cytokine quantification'),('NLRP3-mediated IL-1β release','111 (3.2)','Mouse whole blood; LPS/BzATP','MSD cytokine quantification')]:
        add('2',value,target,system,'',method,6,'Table 3; parentheses report free IC50')
    for lab,value,pg in [('9','.52',10),('10','1.1',10),('16','.85',10),('19','17',13),('20','4.6',13),('28','>30',14),('30','5.9',14),('31','7.9',14)]:
        add(lab,value,'hERG','Automated patch-clamp hERG channel assay','','Automated patch clamp',pg,'Table 6 / Table 7 hERG IC50 (exclude adjacent fixed-dose percent)','μM')
    # Explicit authors' free IC50 values, not values inferred from unreported fu.
    for lab,value,pg in [('1','2.4',3),('2','.86',5),('3','1.1',5),('4','4.4',5)]:
        add(lab,value,'IL-1β (unbound IC50)','LPS-triggered human PBMCs','30 min compound; LPS 6 h','Reported IC50 × experimentally measured fu,med',pg,'Table 1 / 2 parenthesized free IC50')
    r['human_items'].append({'field':'value','labels':['19'],'current':'CYP inhibition all >20 μM; 1A2/2C19/2C8/2C9/2D6/3A4','page':15,'reason':'表8给>20 μM，而正文方法最高测试浓度10 μM且未列2C8，需人工确认各亚型数值定义。'})
    finish(r,d,visual=[5,8,9,10,11,12,13,14],identity_sources=['MAIN','S1','S2'])

def gspt54():
    d=item('gspt1',54);r=blank(d,'primary')
    simple_identities(d,r,{c['label']:13 if c['label'].isdigit() and int(c['label'])<=11 else 15 if c['label'].isdigit() and int(c['label'])<=21 else 17 if c['label'].isdigit() and int(c['label'])<=31 else 19 if c['label'].isdigit() else 8 if c['label']=='CC-885' else 5 for c in d['compounds']})
    source_headings(d,r,r'\d+',13,20)
    for c,a in zip(d['compounds'],r['identities']):
        if c.get('iupac'):a['fields']['iupac']=a['fields']['structure']='C';a['human_reasons']={}
        if c['label']=='25':a['additions']['iupac']={'value':c['name'].replace('dioxopiperidin 3-yl','dioxopiperidin-3-yl'),'status':'added','evidence':[page_ev(d,17,locator='compound 25 heading')]}
    for target,value in [('MDM2','4.05'),('p53','29.14'),('GSPT1','.64')]:
        r['additions'].append({'field':'DC50','labels':['11'],'value':value,'unit':'nM','target':target,'system':'RS4;11 leukemia cells','time':'12 h','method':'Western blot; ImageJ band quantification normalized to DMSO','status':'added','evidence':[page_ev(d,9 if target=='GSPT1' else 7,locator='Figure 4C' if target=='GSPT1' else 'Figure 2D'),page_ev(d,8 if target=='GSPT1' else 5)]})
    r['new_compounds']=[{'label':'1','name':'Ugi MDM2 ligand 1','aliases':[],'role':'control','iupac':'','smiles':'','status':'added','evidence':[page_ev(d,8,locator='Figure 3A/B tested competitive control')]}]
    finish(r,d,visual=[5,7,8,9],identity_sources=['MAIN','S1'])

def nlrp50():
    d=item('nlrp3',50);r=blank(d,'primary')
    for o,a in zip(d['observations'],r['observations']):
        a['fields']={k:('N' if k in ('unit','target','system','time','method') and not o.get(k) else 'C') for k in FIELDS}
        a['evidence']=[page_ev(d,3 if o['labels'][0]!='Tolbutamide(13)' else 4,locator='Table 1'),page_ev(d,6,locator='NLRP3 assay methods')]
        if o['labels']==['7a']:
            a['fields']['value']='H';a['human_reasons']['value']='表1报告169 μM，正文第4页写159 μM，需人工确认。'
    simple_identities(d,r,{c['label']:3 if c['label'][-1:]==')' or c['label'].endswith('a') else 5 if c['label'].endswith('b') else 6 for c in d['compounds']})
    for c,a in zip(d['compounds'],r['identities']):
        if c.get('iupac'):a['fields']['iupac']=a['fields']['structure']='C';a['human_reasons']={};a['evidence'].append(page_ev(d,7 if c['label'].endswith('a') else 8,locator='Numbered chemical characterization'))
        if c['label'] in ['3b','5b','6a','7b','10a','14b'] and not c.get('iupac'):a['additions']['iupac']={'value':c['name'],'status':'added','evidence':[page_ev(d,7 if c['label'] in ['3b','5b'] else 8,locator='Named compound heading')]}
        if c['label']=='14':a['fields']['label']=a['fields']['name']='H';a['human_reasons']['label']=a['human_reasons']['name']='正文毒性方法列14，但主表无完整对应结构/名称，需人工确认其身份。'
    for lab,value in [('2b','536'),('3b','52'),('4b','42'),('5b','230'),('6b','167'),('7b','59'),('8b','15'),('10b','318'),('14b','57')]:
        r['additions'].append({'field':'IC50','labels':[lab],'value':value,'unit':'nM','target':'NLRP3-mediated IL-1β release','system':'LPS-primed murine BMDMs; ATP stimulation','time':'LPS 3 h; compound 30 min; ATP 1 h','method':'IL-1β ELISA','status':'added','evidence':[page_ev(d,5,locator='Table 2'),page_ev(d,6,locator='NLRP3 assay') ]})
    r['new_compounds']=[{'label':'MCC950','name':'MCC950','aliases':['CRID3','1'],'role':'control','iupac':'','smiles':'','status':'added','evidence':[page_ev(d,2),page_ev(d,3,locator='Table 1 reference control')]}]
    finish(r,d,identity_sources=['MAIN','S1'])

def nlrp8():
    d=item('nlrp3',8);r=blank(d,'primary')
    for i,(o,a) in enumerate(zip(d['observations'],r['observations'])):
        a['fields']={k:('N' if k in ('unit','target','system','time','method') and not o.get(k) else 'C') for k in FIELDS}
        a['evidence']=[page_ev(d,6 if i<18 else 8 if i==18 else 10),page_ev(d,15,locator='HTRF cytokine and trigger methods')]
        if i==2:a['fields']['value']='H';a['human_reasons']['value']='图7/8为0.013 μM，正文表4同n=15写0.012 μM，需要人工确认。';a['evidence'].append(page_ev(d,9))
        if not o.get('time'):
            tm='1 h compound; 18 h LPS' if i<18 and i%2 else '1 h compound; 2 h gramicidin' if i<18 or i==23 else ''
            if tm:a['missing_fields']['time']={'value':tm,'status':'added','evidence':[page_ev(d,15)]}
        if i==25:a['missing_fields']['target']={'value':'NLRP3-mediated IL-1β release','status':'added','evidence':[page_ev(d,10)]}
    simple_identities(d,r,{c['label']:14 if c['label'] in ['DFV890','1','(S)-1'] else 5 if c['label'] in ['20','21','23','24','(R)-21','CRID3'] else 6 if c['label'] not in ['emricasan','GSK583'] else 16 for c in d['compounds']})
    for c,a in zip(d['compounds'],r['identities']):
        if c['label'] in ['DFV890','1']:a['fields']['iupac']=a['fields']['structure']='C';a['human_reasons']={}
        elif c['label'] in ['20','21','23','24','25','26']:a['fields']['structure']='W';a['human_reasons'].pop('structure',None)
        if c['label']=='27':a['fields']['structure']='H';a['human_reasons']['structure']='当前硫原子构型与正文(R)-27图式的对应需人工确认。'
    def add(lab,v,u,sy,pg,loc,target='IL-1β release',tm='',method='HTRF cytokine quantification'):
        r['additions'].append({'field':'IC50','labels':[lab],'value':v,'unit':u,'target':target,'system':sy,'time':tm,'method':method,'status':'added','evidence':[page_ev(d,pg,locator=loc)]})
    for lab,v in [('19','.029'),('21','.020'),('22','1.74'),('23','.137'),('24','.21'),('1','.036')]:
        add(lab,v,'μM','PMA-primed THP-1 cells; 2% FBS; gramicidin',5,'Figure 6','IL-1β release','1 h compound; 2 h gramicidin')
    for lab,v in [('(R)-19','.013'),('(S)-19','1.3'),('(R)-21','.010'),('(S)-21','.700'),('(R)-23','.096'),('(S)-23','5.5'),('(S)-1','.80')]:
        add(lab,v,'μM','PMA-primed THP-1 cells; 2% FBS; gramicidin',5,'Figure 7 enantiomer comparison','IL-1β release','1 h compound; 2 h gramicidin')
    for lab in ['19','22','(R)-19','(S)-19','(S)-21','(R)-23','(S)-23']:
        r['new_compounds'].append({'label':lab,'name':lab,'aliases':[],'role':'tested','iupac':'','smiles':'','status':'added','evidence':[page_ev(d,5,locator='Figure 6 or 7 individually tested compound')]})
    for lab,v in [('CRID3','.63 ± .05'),('DFV890','.11 ± .02')]:add(lab,v,'μM','42% human whole blood; LPS',6,'Figure 8 footnote','IL-1β release','1 h compound; 18 h LPS')
    for cell,stim,total,free,serum in [('PBMC','LPS','6.1 ± 1.5','1.0 ± .3','10%'),('Human monocytes','LPS','3.2 ± .5','1.8 ± .3','2%'),('Human monocyte-derived macrophages','gramicidin','3.6 ± 1.0','.8 ± .2','5%'),('Human monocyte-derived dendritic cells','gramicidin','3.7 ± 1.2','.8 ± .3','5%'),('90% human whole blood','LPS','181 ± 17','1.6 ± .1','N/A')]:
        for v,mode in [(total,'total'),(free,'free')]:add('DFV890',v,'nM',cell+'; '+stim+'; serum '+serum,10,'Table 5; '+mode+' IC50','IL-1β release ('+mode+' IC50)')
    add('DFV890','>30','μM','hERG channel assay',9,'Table 4','hERG',method='hERG inhibition')
    for enzyme in ['1A2','2B6','2C8','2C9','2C19','2D6','3A4/5']:add('DFV890','>60','μM','Human CYP450 inhibition',9,'Table 4','CYP'+enzyme,method='CYP450 inhibition assay')
    add('DFV890','416 (95% CI 332–694)','ng/mL','Mouse acute LPS-PD model; plasma exposure',10,'In vivo PK–PD meta-analysis','IL-1β release',method='Plasma cytokine inhibition vs measured plasma compound concentration; nonlinear regression')
    finish(r,d,visual=[5,6],identity_sources=['MAIN','S1','S2'])

if __name__=='__main__':gspt38();gspt53();nlrp23();nlrp10();gspt54();nlrp50();nlrp8()
