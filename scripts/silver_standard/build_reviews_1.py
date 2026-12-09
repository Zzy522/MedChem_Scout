"""Source judgments made by reviewer 1; no remote inference."""
import sys, hashlib
sys.path.insert(0,str(__import__('pathlib').Path(__file__).parent))
import reviewer as r

def start(target,paper,visual=()):
 d=r.item(target,paper); z=r.blank(d,'current-model-reviewer-1')
 z['coverage'].update(main_pages_read=[p['page'] for p in d['sources'][0]['pages']],visual_pages=list(visual),gap_check_complete=True)
 return d,z
def ev(d,page,quote,source='MAIN',visual=False):
 e=r.evidence(d,source,page,quote)
 if visual:e.update(visual_verified=True,locator='visually inspected figure/table')
 return e
def ids(d,z,entries):
 for i,x in enumerate(z['identities']):
  c=d['compounds'][i]; config=entries[i]; e=config['evidence'];x['evidence']=e
  for k,v in config.get('fields',{}).items():x['fields'][k]=v
  x['human_reasons']=config.get('human_reasons',{})
  x['additions']=config.get('additions',{})
  x['noise']=config.get('noise',False)
def addcompound(d,z,label,page,quote,name=None):
 cid=hashlib.sha256((d['article']['article_id']+label).encode()).hexdigest()[:24]
 z['new_compounds'].append(dict(compound_id=cid,label=label,name=name or label,aliases=[],role='final',iupac='',smiles='',evidence=[ev(d,page,quote,visual=True)],status='added'))
 z['human_items'].append(dict(compound_id=cid,field='structure',current_value='',reason='正文结构图或马库什取代需人工识别',source='MAIN',page=page))
 return cid
def addobs(d,z,label,field,value,unit,page,quote,target='GSPT1',system='',time='',method='',**kw):
 z['additions'].append(dict(field=field,labels=[label],value=value,unit=unit,target=target,system=system,time=time,method=method,evidence=[ev(d,page,quote,visual=kw.pop('visual',False))],status='added',**kw))

def paper42():
 d,z=start('gspt1','42',[2])
 e=ev(d,2,'Compounds\nwere incubated for 24 h for IKZF1 and 5 h for GSPT1 assay')
 table=ev(d,2,'Fig. 2',visual=True)
 for x in z['observations']:
  x['fields']={k:'C' for k in r.FIELDS};x['evidence']=[e,table]
 ids(d,z,[dict(fields={'label':'C','name':'C'},evidence=[table],additions={'smiles':{'value':'C1CC(=O)NC(=O)C1N2C(=O)C3=CC=CC=C3C2=O','status':'added','evidence':[ev(d,2,'Fig. 1',visual=True)],'source_note':'PubChem CID 5426 cached candidate confirmed against Fig 1'}}),dict(fields={'label':'C','name':'C'},evidence=[table])])
 z['human_items'].append(dict(compound_id=d['compounds'][1]['compound_id'],field='structure',current_value='',reason='EM12结构图需人工识别录入',source='MAIN',page=2))
 labels=['4-OH-Thal','5-OH-Thal','4-NH2-Thal (Pomalidomide)','5-NH2-Thal','4-OH-EM12','5-OH-EM12','6-OH-EM12','7-OH-EM12','4-NH2-EM12 (Lenalidomide)','5-NH2-EM12','6-NH2-EM12','7-NH2-EM12']
 for label in labels:addcompound(d,z,label,2,'Fig. 1')
 rows=[('4-OH-Thal','<20','>10','μM'),('5-OH-Thal','72','130','nM'),('4-NH2-Thal (Pomalidomide)','<10','>10','μM'),('4-OH-EM12','<10','>10','μM'),('5-OH-EM12','47','10','μM'),('4-NH2-EM12 (Lenalidomide)','21','>10','μM')]
 for label,dm,dc,u in rows:
  for f,v,unit in [('Dmax',dm,'%'),('DC50',dc,u)]:addobs(d,z,label,f,v,unit,2,'Fig. 2',system='GSPT1 GFP/mCherry degradation reporter',time='5 h',method='GFP/mCherry reporter',visual=True)
 return r.save(d,z)

def paper33():
 d,z=start('gspt1','33')
 e=ev(d,3,'we evaluated our compound’s anti-proliferative effects and\ndegradation capability alongside MD-224 and CC-90009.')
 ids(d,z,[dict(fields={'label':'C','name':'C'},evidence=[e]) for _ in d['compounds']])
 z['coverage']['identity_sources_read']=['S1']
 return r.save(d,z)

def paper34():
 d,z=start('nlrp3','34',[2])
 for x in z['observations']:
  x['fields']={k:('N' if v=='N' else 'C') for k,v in x['fields'].items()}
  x['evidence']=[ev(d,4,'Table 2. SPR Binding Behavior Data of Selected'),ev(d,3,'The recombinant biotinylated human NLRP3-NACHT\ndomain, derived from HEK293T cells, was immobilized on a\nstreptavidin-functionalized sensor chip')]
 entries=[]
 for i,c in enumerate(d['compounds']):
  p=[4,5,6,6,7,8,8,9,10,11,12,12][i]
  q=c['iupac'].split('\n')[-1]; se=ev(d,p,q,'S1')
  entries.append(dict(fields={k:('C' if v!='N' else 'N') for k,v in z['identities'][i]['fields'].items()},evidence=[se,ev(d,2,'Table 1.',visual=True)]+([ev(d,1,'referred to as CRID3 or CP-456,773.')] if i==0 else [])))
 ids(d,z,entries);z['coverage']['identity_sources_read']=['S1:pages4-12']
 for lab in ['1','2']:
  addobs(d,z,lab,'Kd','15','nM',4,'15 ± 4',target='human NLRP3-NACHT domain',system='recombinant biotinylated NLRP3-NACHT from HEK293T cells; ADP; streptavidin sensor chip',method='SPR kinetic dissociation constant KD,kin; 1:1 binding model')
 return r.save(d,z)

def paper52():
 d,z=start('nlrp3','52',[2])
 for i,x in enumerate(z['observations']):
  x['fields']={k:('N' if v=='N' else 'C') for k,v in x['fields'].items()}
  x['evidence']=[ev(d,2,'in BMDMs, and it was very similar in HMDMs (IC50 = 8.1 nM).') if i==0 else ev(d,7,'the IC50 for hERG was greater than 30 µM, which suggests MCC950')]
 z['observations'][0]['missing_fields']['time']={'value':'30 min compound pretreatment followed by ATP 1 h','status':'added','evidence':[ev(d,9,'for 30 min. Cells were then stimulated')]}
 entries=[dict(fields={'label':'C','name':'C','iupac':'C','structure':'C'},evidence=[ev(d,2,'(a) MCC950 structure.',visual=True),ev(d,10,'Novel synthesis of 1-(1,2,3,5,6,7-hexahydro-s-indacen-4-yl)-3-[4-')]),dict(fields={'label':'C','name':'C','aliases':'C'},evidence=[ev(d,2,'Gly, glyburide.')]),dict(fields={'label':'C','name':'C','aliases':'C'},evidence=[ev(d,3,'MCC950 and parthenolide (Par.).')])]
 ids(d,z,entries)
 addobs(d,z,'MCC950','IC50','8.1','nM',2,'in BMDMs, and it was very similar in HMDMs (IC50 = 8.1 nM).',target='NLRP3-dependent IL-1β release',system='human monocyte-derived macrophages; LPS priming; ATP stimulation',time='30 min compound pretreatment followed by ATP 1 h',method='IL-1β ELISA')
 cid=addcompound(d,z,'Bayer compound',4,'1-(5-carboxy-2{3-[4-(3-cyclohexylpr',name='Bayer cysteinyl leukotriene-receptor antagonist')
 z['new_compounds'][-1]['role']='control'
 z['new_compounds'][-1]['iupac']='1-(5-carboxy-2{3-[4-(3-cyclohexylpropoxy)phenyl]propoxy}benzoyl)piperidine-4-carboxylic acid'
 return r.save(d,z)

def paper31():
 d,z=start('gspt1','31',[3]);entries=[]
 for i,c in enumerate(d['compounds']):
  f={k:('N' if v=='N' else 'C') for k,v in z['identities'][i]['fields'].items()}
  ee=[ev(d,1,'Among them, candidate 2 (CC-90009),')] if i==17 else [ev(d,1,c['iupac']+' ('+c['label']+')','S1'),ev(d,3,'Scheme 2.',visual=True)]
  cfg=dict(fields=f,evidence=ee)
  if c['label']=='23':
   cfg['fields']['structure']='W';cfg['fields']['iupac']='H';cfg['human_reasons']={'iupac':'SI标题为单羰基哌啶，但正文Scheme 2画为2,6-二羰基，需人工确认原文命名冲突'}
  entries.append(cfg)
 ids(d,z,entries);z['coverage']['identity_sources_read']=['S1:synthesis headings 14-30']
 return r.save(d,z)

def paper35():
 d,z=start('gspt1','35')
 ids(d,z,[dict(fields={'label':'C','name':'C'},evidence=[ev(d,2,'CC-885 promoted ubiquitination of GSPT1 in U87')]),dict(fields={'label':'C','name':'C'},evidence=[ev(d,7,'Staurosporine was purchased from Cayman Chemical')]),dict(noise=True,evidence=[ev(d,4,'CC-885 dissolved in DMSO')])])
 return r.save(d,z)

def paper41():
 d,z=start('nlrp3','41',[5]);ids(d,z,[dict(fields={'label':'C','name':'C'},evidence=[ev(d,5,'Chemical structures of TA analog TA-13',visual=True)]),dict(fields={'label':'C','name':'C'},evidence=[ev(d,3,'Aminosalicylic acid (5-ASA) were from MedChem Express')]),dict(fields={'label':'C','name':'C'},evidence=[ev(d,8,'NLRP3-IN-2 [31], is reversible')])])
 z['human_items'].append(dict(compound_id=d['compounds'][0]['compound_id'],field='structure',current_value='',reason='TA-13多环立体结构需人工识别录入',source='MAIN',page=5))
 addcompound(d,z,'TA',2,'Chemical structures of Tubocapsanolide A (TA).',name='Tubocapsanolide A')
 addobs(d,z,'TA','Kd','6.49','μM',8,'was 6.49 μM (Fig. 4B).',target='recombinant NLRP3',system='His-labelled recombinant NLRP3 immobilized on Ni-NTA biosensors; PBS 0.05% BSA 0.01% Tween20; 30 °C',method='biolayer interferometry (Octet RED96); Koff/Kon')
 return r.save(d,z)

def paper20():
 d,z=start('nlrp3','20')
 e=ev(d,6,'suggested that MCC950 and Dapansutrile (OLT1177) exhibit potent')
 ids(d,z,[dict(noise=True,evidence=[ev(d,1,'N,N-dimethylformamide (DMF) is a widely utilized chemical solvent')]),dict(fields={'label':'C','name':'C'},evidence=[e]),dict(fields={'label':'C','name':'C','aliases':'C'},evidence=[e])])
 return r.save(d,z)

if __name__=='__main__':
 for f in [paper42,paper33,paper34,paper52,paper31,paper35,paper41,paper20]:print(f())
