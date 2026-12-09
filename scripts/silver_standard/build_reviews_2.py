"""Explicit adjudications by source_review_2 after direct local source reading."""
import sys,re
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent))
from reviewer import *

def ev(d,page,quote,source='MAIN'):return evidence(d,source,page,quote)
def init(target,paper):
 d=item(target,paper);r=blank(d,'current_model_source_review_2');return d,r
def done(d,r,pages,visual=(),si=()):
 r['coverage']={'main_pages_read':list(pages),'visual_pages':list(visual),'identity_sources_read':list(si),'gap_check_complete':True}
 print(save(d,r))

def paper43():
 d,r=init('nlrp3','43')
 pb={'1':'>20','2':'>20','3':'0.45','4':'1.8','5':'2.8','6':'>20','7':'>20','8':'>20','9':'>20','10':'>20','11':'6.8','12':'1.6','13':'1.8','14':'>20','15':'>20','16':'>20','17':'>20','18':'>20','19':'>20','20':'3.1','21':'>20','22':'>20','23':'>20','24':'>20','25':'>20','26':'>20','27':'>20','28':'14','29':'>20','30':'6.1','31':'>20','32':'2.5','33':'2.0','34':'2.7','35':'1.5','36':'1.5','37':'4.2','38':'1.5','39':'>20','40':'6.8','41':'4.5','42':'3.3','43':'6.0','44':'0.036','45':'0.030','CP-456,773':'0.030'}
 table7={'human whole blood (WB)':dict(zip(['44','45','CP-456,773'],['0.16','0.37','2.9'])),'ASC speck formation':dict(zip(['44','45','CP-456,773'],['0.033','0.20','0.028'])),'TNFα release':dict(zip(['44','45','CP-456,773'],['2.7','7.6','>40'])),'IL-6 release':dict(zip(['44','45','CP-456,773'],['4.3','6.1','>40']))}
 for o,a in zip(d['observations'],r['observations']):
  label=o['labels'][0];page=5
  if o['system']=='human whole blood (WB)':expected=table7[o['system']][label]
  elif o['target'] in table7:expected=table7[o['target']][label]
  else:
   expected=pb[label];page=2 if label=='CP-456,773' else (3 if int(label)<=18 else 4 if int(label)<=31 else 5)
  assert o['value']==expected and o['unit']=='μM' and o['field']=='IC50'
  a['fields']={k:('N' if k=='time' else 'C') for k in FIELDS}
  text=d['sources'][0]['pages'][page-1]['text'];a['evidence']=[ev(d,page,text[text.index('Table '):])]
  if 'ASC' in o['target'] or o['target'] in ['TNFα release','IL-6 release']:a['evidence'].append(ev(d,5,d['sources'][0]['pages'][4]['text'][:2400]))
 for c,a in zip(d['compounds'],r['identities']):
  label=c['label'];a['fields']['label']='C';a['fields']['name']='C'
  if label=='CP-456,773':
   a['fields']['aliases']='C';a['evidence']=[ev(d,1,'CP-456,773 (aka CRID3 or MCC 950)')];continue
  n=int(label);page=2 if n<=5 else 3 if n<=18 else 4 if n<=31 else 5
  a['evidence']=[ev(d,page,d['sources'][0]['pages'][page-1]['text'])]
  if c['iupac']:
   line=next(x for x in d['sources'][1]['pages'][0]['text'].splitlines() if x.startswith(label+': ') and len(x)>20)
   a['fields']['iupac']='C';a['fields']['structure']='C';a['evidence'].append(ev(d,None,line,'S1'))
  if n==7:
   a['additions']={'iupac':'Methyl 2-[(1,2,3,5,6,7-hexahydro-s-indacen-4-yl)carbamoyl]acetate','smiles':'COC(=O)CC(=O)Nc1c2c(cc3c1CCC3)CCC2','status':'added'}
   a['evidence'].append(ev(d,None,'7: Methyl 2‐[(1,2,3,5,6,7‐hexahydro‐s‐indacen‐4‐yl)carbamoyl]acetate','S1'))
  if n in (44,45):
   ring='c1ncccn1' if n==44 else 'c1cnccn1'
   a['additions']={'smiles':'CCOC(=O)[C@@H](C'+ring+')NC(=O)Nc1c2c(cc3c1CCC3)CCC2','aliases':['NDT-15930' if n==44 else 'NDT-30707'],'status':'added'}
   a['evidence'].append(ev(d,None,'Assay data for 44 (NDT-15930) and 45 (NDT-30707)','S1'))
 for label in ['1','2','3','4']:
  r['additions'].append({'status':'added','field':'IC50','labels':[label],'value':pb[label],'unit':'μM','target':'IL-1β release','system':'human peripheral blood mononuclear cells (PBMC)','time':'','method':'LPS and ATP stimulation; PBMC IL-1β release','evidence':[ev(d,2,d['sources'][0]['pages'][1]['text'][d['sources'][0]['pages'][1]['text'].index('Table 1'):])]})
 done(d,r,range(1,7),[2,3,4,5],['S1'])

def paper36():
 d,r=init('nlrp3','36')
 vals={1:'3.136',8:'0.2392',35:'0.3873',37:'2.821',38:'2.208',39:'0.1768',40:'12.42',44:'3.986',45:'0.6453',46:'1.083',47:'2.318',48:'0.3803',51:'3.625',53:'1.621',58:'5.035',59:'0.077',60:'13.22',65:'4.146',67:'7.096'}
 for o,a in zip(d['observations'],r['observations']):
  label=o['labels'][0]
  if label.isdigit():
   n=int(label);expected=vals.get(n,'>100');assert o['value'].split(' ±')[0]==expected
   page=4 if n<=30 else 6 if n<=58 and n not in [42,43,44,45,46] else 7
   if n in (14,15,29,30):page=5
   a['fields']={k:('N' if k in ['time','method'] else 'C') for k in FIELDS}
   a['missing_fields']={'method':'MTT cell viability assay','time':'30 min compound pretreatment; nigericin stimulation for 3 h'}
   a['evidence']=[ev(d,page,d['sources'][0]['pages'][page-1]['text']),ev(d,19,d['sources'][0]['pages'][18]['text'][d['sources'][0]['pages'][18]['text'].index('4.5. Screening'):])]
  else:
   page=12 if o['field']=='Kd' else 10;a['fields']={k:('C' if o.get(k) or k in ['metric','value','inequality','binding'] else 'N') for k in FIELDS};a['evidence']=[ev(d,page,d['sources'][0]['pages'][page-1]['text'])]
   if o['field']=='IC50':a['fields']['unit']='W';a['evidence'].append(ev(d,11,d['sources'][0]['pages'][10]['text']))
   else:a['missing_fields']={'time':'30 min at room temperature'};a['evidence'].append(ev(d,21,d['sources'][0]['pages'][20]['text'][:1200]))
 for c,a in zip(d['compounds'],r['identities']):
  label=c['label'];a['fields']['label']='C';a['fields']['name']='C'
  if label=='MCC950':a['evidence']=[ev(d,3,'NLRP3 inﬂammasome inhibitor MCC950')];continue
  if label=='J114':a['evidence']=[ev(d,18,'N-(3-hydroxyphenyl)-2-(1H-indol-6-yl)acetamide (59, J114).')];a['additions']={'aliases':['59'],'iupac':'N-(3-hydroxyphenyl)-2-(1H-indol-6-yl)acetamide','smiles':'O=C(Cc1ccc2cc[nH]c2c1)Nc1cccc(O)c1','status':'added'};continue
  page=19 if label=='J170' else 14 if int(label)<=12 else 15 if int(label)<=27 else 16 if int(label)<=38 else 17 if int(label)<=53 else 18 if int(label)<=64 else 19
  a['evidence']=[ev(d,page,d['sources'][0]['pages'][page-1]['text'])]
  if c['iupac']:a['fields']['iupac']='C'
  if c['smiles']:a['fields']['structure']='C'
  if label=='59':a['fields']['aliases']='C'
  additions={
   '5':{'iupac':'Methyl 3-(2-(4-methoxyphenyl)acetamido)benzoate','smiles':'COC(=O)c1cccc(NC(=O)Cc2ccc(OC)cc2)c1'},
   '13':{'smiles':'COc1ccc(CC(=O)Nc2cccc(C(C)(C)O)c2)cc1'},
   '15':{'iupac':'N-(3-acetylphenyl)-2-(4-methoxyphenyl)acetamide','smiles':'COc1ccc(CC(=O)Nc2cccc(C(C)=O)c2)cc1'},
   '16':{'iupac':'2-(4-methoxyphenyl)-N-(3-nitrophenyl)acetamide','smiles':'COc1ccc(CC(=O)Nc2cccc([N+](=O)[O-])c2)cc1'},
   '24':{'smiles':'COc1ccc(CC(=O)Nc2ccc3c(c2)COC3)cc1'},
   '25':{'smiles':'COc1ccc(CC(=O)Nc2ccc3c(c2)C(=O)CC3)cc1'}}
  if label in additions:a['additions']={**additions[label],'status':'added'}
 for target,value in [('IL-1β release','98'),('IL-18 release','58')]:
  r['additions'].append({'status':'added','field':'IC50','labels':['J114'],'value':value,'unit':'nM','target':target,'system':'LPS-primed human THP-1 macrophages; nigericin','time':'30 min pretreatment; 30 min nigericin','method':'ELISA','evidence':[ev(d,5,'J114 inhibited\nthe release of IL-1b and IL-18 with IC50 values of 98 nM and 58 nM,\nrespectively.'),ev(d,9,d['sources'][0]['pages'][8]['text'])]})
 done(d,r,range(1,23),[4,5,6,7,11,13])

def paperg40():
 d,r=init('gspt1','40')
 for c,a in zip(d['compounds'],r['identities']):
  a['fields']['label']=a['fields']['name']='C'
  page=4 if c['label']=='AB138' else 3
  a['evidence']=[ev(d,page,d['sources'][0]['pages'][page-1]['text'])]
  if c['label']=='AB138':
   a['fields']['structure']='H';a['human_reasons']['structure']='图1A提供结构图片，原字段为空；需人工识别并转写结构。'
 done(d,r,range(1,11),[4,5],['S1'])

def paperg11():
 d,r=init('gspt1','11')
 for c,a in zip(d['compounds'],r['identities']):
  a['fields']['label']=a['fields']['name']='C';label=c['label'];page=1 if label in ['GBD-9','GBD-2','GBD-3','L18I','ibrutinib'] else 2 if label in ['GBD-9-neg','pomalidomide'] else 3
  a['evidence']=[ev(d,page,d['sources'][0]['pages'][page-1]['text'])]
  if label.startswith('GBD-') or label=='L18I':
   a['fields']['structure']='H';a['human_reasons']['structure']='原结构字段为空，SI表S1/S2中的多片段结构需人工识别。'
   a['evidence'].append(ev(d,6 if label not in ['GBD-9-neg','GBD-9-Me'] else 7,d['sources'][1]['pages'][5 if label not in ['GBD-9-neg','GBD-9-Me'] else 6]['text'],'S1'))
 for n in [4,5,6,7,8,10,11,12,13,14,15]:
  label=f'GBD-{n}'
  r['new_compounds'].append({'status':'added','label':label,'name':label,'aliases':[],'role':'tested','iupac':'','smiles':'','structure_review':'H','human_reason':'正文列出该合成测试化合物，SI表S1结构图片需人工识别。','evidence':[ev(d,1,d['sources'][0]['pages'][0]['text'])]})
 done(d,r,range(1,5),si=['S1:1-8'])

def paper49():
 d,r=init('nlrp3','49')
 for c,a in zip(d['compounds'],r['identities']):
  page=1 if c['label']=='Oridonin' else 4 if c['label']=='R-Ori' else 7
  a['fields']['label']=a['fields']['name']='C';a['evidence']=[ev(d,page,d['sources'][0]['pages'][page-1]['text'])]
  if c['aliases']:a['fields']['aliases']='C'
  a['fields']['structure']='H';a['human_reasons']['structure']='原字段为空，多环天然产物及衍生物的立体结构需人工识别；Oridonin有PubChem候选可辅助。'
 r['new_compounds'].append({'status':'added','label':'bio-Ori','name':'biotinylated oridonin','aliases':['biotinylated Ori'],'role':'probe','iupac':'','smiles':'','structure_review':'H','human_reason':'多环生物素化探针的连接位点及立体结构需人工识别。','evidence':[ev(d,3,'a synthesized biotinylated Ori (bio-Ori)'),ev(d,8,d['sources'][0]['pages'][7]['text'])]})
 r['additions'].append({'status':'added','field':'Kd','labels':['Oridonin'],'value':'52.5 ± 5.65','unit':'nM','target':'human NLRP3','system':'purified GFP-NLRP3','time':'','method':'microscale thermophoresis (MST)','evidence':[ev(d,3,'The equili-\nbrium dissociation constant (KD) between Ori and puriﬁed GFP-\nNLRP3 was around 52.5 nM (Fig. 3f).'),ev(d,5,'KD = 52.5 ± 5.65 nM')]})
 done(d,r,range(1,13),[5])

def paper19():
 d,r=init('nlrp3','19')
 for c,a in zip(d['compounds'],r['identities']):
  a['fields']['label']=a['fields']['name']='C';a['evidence']=[ev(d,6,d['sources'][0]['pages'][5]['text'])]
  if c['aliases']:a['fields']['aliases']='C'
 for label in ['Tafenoquine (succinate)','Riboflavin (phosphate sodium)']:
  r['new_compounds'].append({'status':'added','label':label,'name':label,'aliases':[],'role':'computational_hit','iupac':'','smiles':'','structure_review':'H','human_reason':'图3中结构含盐形式及立体化学，需人工识别。','evidence':[ev(d,6,d['sources'][0]['pages'][5]['text'])]})
 done(d,r,range(1,15))

def paper15():
 d,r=init('nlrp3','15')
 for o,a in zip(d['observations'],r['observations']):
  a['fields']={k:('C' if o.get(k) or k in ['metric','value','inequality','binding'] else 'N') for k in FIELDS}
  pages=[6,7] if o['field']=='IC50' else [4,9] if o['value']=='117' else [4,5,9]
  a['evidence']=[ev(d,p,d['sources'][0]['pages'][p-1]['text']) for p in pages]
  if o['field']=='IC50':a['missing_fields']={'time':'30 min compound pretreatment; 30 min ATP stimulation','system':'J774A.1 cells primed with LPS and activated with ATP'}
 for c,a in zip(d['compounds'],r['identities']):
  a['fields']['label']=a['fields']['name']='C';label=c['label'];page=2 if label in ['YQ128','MCC950','curcumin'] else 3 if label=='YM-I-85' else 6 if label in ['YM-I-27','CY-09'] else 7
  a['evidence']=[ev(d,page,d['sources'][0]['pages'][page-1]['text'])]
  if label in ['YM-I-27','YM-I-85']:
   line=next(x for x in d['sources'][2]['pages'][0]['text'].splitlines() if x.startswith(label+','));a['additions']={'status':'added','smiles':line.split(',',1)[1]};a['evidence'].append(ev(d,None,line,'S2'))
  if label=='YQ128':a['fields']['structure']='H';a['human_reasons']['structure']='原字段为空，图1A中的结构需人工识别并转写。'
 r['additions'].append({'status':'added','field':'IC50','labels':['YM-I-85'],'value':'2.4','unit':'μM','target':'IL-1β production','system':'LPS-primed and ATP-activated J774A.1 cells','time':'','method':'ELISA','evidence':[ev(d,3,'production of IL-1β upon LPS/ATP activation with an IC50\nof 2.4 μM.')]})
 r['additions'].append({'status':'added','field':'Kd','labels':['MCC950'],'value':'28.5','unit':'nM','target':'NLRP3 NACHT domain','system':'purified biotinylated NACHT protein','time':'','method':'surface plasmon resonance (SPR)','evidence':[dict(ev(d,4,'MCC950 (F) bind to the NLRP3 NACHT domain, as measured by SPR.'),visual_locator='Figure 3F: Kd = 28.5 nM'),ev(d,9,d['sources'][0]['pages'][8]['text'][:3000])]})
 done(d,r,range(1,13),[4],['S1:1-5','S2'])

def paper51():
 d,r=init('nlrp3','51')
 for o,a in zip(d['observations'],r['observations']):
  page=7 if o['field']=='Kd' else 8
  a['fields']={k:('C' if o.get(k) or k in ['metric','value','inequality','binding'] else 'N') for k in FIELDS};a['evidence']=[ev(d,page,d['sources'][0]['pages'][page-1]['text'])]
  if o['field']=='Kd':a['missing_fields']={'time':'40 min'};a['evidence'].append(ev(d,15,d['sources'][0]['pages'][14]['text']))
  else:a['missing_fields']={'method':'human liver microsomes substrate cocktail; LC-MS/MS; three-parameter logistic IC50 fitting'};a['evidence'].append(ev(d,17,d['sources'][0]['pages'][16]['text']))
 for c,a in zip(d['compounds'],r['identities']):
  a['fields']['label']=a['fields']['name']='C';a['evidence']=[ev(d,2,d['sources'][0]['pages'][1]['text'])]
  if c['aliases']:a['fields']['aliases']='C'
  if c['label']=='C172':a['additions']={'status':'added','aliases':['CFTR(inh)-172']}
 for label,name,role,page in [('biotin–CY-09','biotinylated CY-09','probe',6),('flufenamic acid','flufenamic acid','control',5),('mefenamic acid','mefenamic acid','control',4),('BAY 11-7082','BAY 11-7082','control',4)]:
  r['new_compounds'].append({'status':'added','label':label,'name':name,'aliases':[],'role':role,'iupac':'','smiles':'','evidence':[ev(d,page,d['sources'][0]['pages'][page-1]['text'])]})
 done(d,r,range(1,21))

def paper16():
 d,r=init('nlrp3','16')
 for o,a in zip(d['observations'],r['observations']):
  a['fields']={k:('N' if k=='time' else 'C') for k in FIELDS};a['missing_fields']={'time':'2 h'};a['evidence']=[ev(d,7,d['sources'][0]['pages'][6]['text']),ev(d,21,d['sources'][0]['pages'][20]['text'])]
 for c,a in zip(d['compounds'],r['identities']):
  label=c['label'];a['fields']['label']=a['fields']['name']='C';page=7 if label in ['MCC950','RRx-001','CY09'] else 22 if label.lower()=='methotrexate' else 3
  a['evidence']=[ev(d,page,d['sources'][0]['pages'][page-1]['text'])]
  if c['aliases']:a['fields']['aliases']='C'
  if label=='ZAP-180013':a['additions']={'status':'added','smiles':'CCS(=O)(=O)c1ncc(Cl)c(C(=O)N(Cc2ccc(Cl)cc2)Cc2ccco2)n1'};a['evidence'].extend([ev(d,4,'C'),ev(d,21,'ZAP-180013 (PubChem ID: 2988718)')])
 r['additions'].append({'status':'added','field':'IC50','labels':['ZAP-180013'],'value':'4.48','unit':'μM','target':'NLRP3','system':'HEK293T cells expressing NLRP3-Nanoluc','time':'2 h','method':'NLRP3 NanoBRET target engagement assay','evidence':[ev(d,7,'value of 4.48 μM (Figures 3B and 3C).'),ev(d,21,d['sources'][0]['pages'][20]['text'])]})
 for label in ['Belnacasan','Acevaltrate','NSC697923','Withaferin A','CDDO-3P-Im','NF-κB-IN-1']:
  r['new_compounds'].append({'status':'added','label':label,'name':label,'aliases':[],'role':'screening_hit','iupac':'','smiles':'','evidence':[ev(d,3,d['sources'][0]['pages'][2]['text'])]})
 done(d,r,range(1,24),[4])

def paper32():
 d,r=init('nlrp3','32')
 values=['0.014','>20','>20','>20','3.723','0.691','0.168','4.999','1.677','0.722','0.025','>10','0.063','>10','>10','1.726','1.247','3.690','>10','>10','>10','>10','0.138','1.484','1.859','>5','>5','1.121','>5','>5','>5','>5']
 for n,(o,a) in enumerate(zip(d['observations'],r['observations']),1):
  assert o['value'].split(' ±')[0]==values[n-1];page=6 if n<=19 else 7 if n<=25 else 8
  a['fields']={k:'C' for k in FIELDS};a['evidence']=[ev(d,page,d['sources'][0]['pages'][page-1]['text']),ev(d,7,d['sources'][0]['pages'][6]['text']),ev(d,21,d['sources'][0]['pages'][20]['text'][:2100])]
  if n in (17,18):a['fields']['value']='H';a['human_reasons']['value']='表1给出具体IC50，正文第7页却将17–19概括为IC50>10 μM，需人工决定冲突来源。'
 suffix='S(=O)(=O)NC(=O)Nc2c3c(cc4c2CCC4)CCC3'
 missing={'13':'CCN(C)Cc1ccc('+suffix+')cc1','15':'CCCCN(C)Cc1ccc('+suffix+')cc1',
 '20':'CN(C)Cc1ccc(S(=O)(=O)NC(=O)Nc2cc(C)cc(C)c2)cc1',
 '21':'CN(C)Cc1ccc(S(=O)(=O)NC(=O)Nc2c(C)cccc2C)cc1',
 '22':'CN(C)Cc1ccc(S(=O)(=O)NC(=O)Nc2c(CC)cccc2CC)cc1',
 '23':'CN(C)Cc1ccc(S(=O)(=O)NC(=O)Nc2c(C(C)C)cccc2C(C)C)cc1',
 '24':'CN(C)Cc1ccc(S(=O)(=O)NC(=O)Nc2c(-c3ccccc3)cccc2-c2ccccc2)cc1',
 '25':'CN(C)Cc1ccc(S(=O)(=O)NC(=O)Cc2c(C(C)C)cccc2C(C)C)cc1',
 '26':'CC(C)(C)OC(=O)Nc1ccc(-c2c3c(c(NC(=O)NS(=O)(=O)c4cc(C(C)(C)O)co4)c4c2CCC4)CCC3)cc1',
 '28':'COC(=O)c1ccc(-c2c3c(c(NC(=O)NS(=O)(=O)c4cc(C(C)(C)O)co4)c4c2CCC4)CCC3)cc1'}
 for c,a in zip(d['compounds'],r['identities']):
  label=c['label'];a['fields']['label']=a['fields']['name']='C'
  if label in ('MCC950','N14'):
   a['evidence']=[ev(d,6,d['sources'][0]['pages'][5]['text']),ev(d,7,d['sources'][0]['pages'][6]['text'])]
   if label=='N14':a['fields']['structure']='H';a['human_reasons']['structure']='摘要命名与表1/实验段连接链长度冲突，需人工确认N14最终结构。'
   continue
  n=int(label);page=16 if n<=3 else 17 if n<=5 else 18 if n<=15 else 19 if n<=25 else 20
  a['evidence']=[ev(d,page,d['sources'][0]['pages'][page-1]['text']),ev(d,6 if n<=19 else 7 if n<=25 else 8,d['sources'][0]['pages'][5 if n<=19 else 6 if n<=25 else 7]['text'])]
  if c['aliases']:a['fields']['aliases']='C'
  if c['iupac']:a['fields']['iupac']='C'
  if c['smiles']:a['fields']['structure']='C'
  if label in ['3','31','32']:
   a['fields']['iupac']='H';a['human_reasons']['iupac']='原文实验标题名称与表中结构、合成原料或分子式不一致，需人工识别。';a['fields']['structure']='W'
  if label=='11':
   a['fields']['name']=a['fields']['iupac']='H';a['human_reasons']['name']='摘要名称为二碳连接链，表1及实验段为单碳连接链，原文存在冲突。';a['human_reasons']['iupac']='当前字段合并了两种连接链长度的名称，原文摘要与实验段冲突。';a['fields']['structure']='H';a['human_reasons']['structure']='N14的原文名称与图结构连接链长度冲突，需人工确认。'
  if label in missing:a['additions']={'status':'added','smiles':missing[label]}
 done(d,r,range(1,25),[6,7,8])

def paper7():
 d,r=init('nlrp3','7')
 for o,a in zip(d['observations'],r['observations']):
  assert o['value']=={'12':'8.36','24':'8.32','25':'>10','26':'>10','32':'>10'}[o['labels'][0]]
  a['fields']={k:('N' if k in ['system','time'] else 'C') for k in FIELDS};a['evidence']=[ev(d,8,d['sources'][0]['pages'][7]['text']),ev(d,13,d['sources'][0]['pages'][12]['text'][d['sources'][0]['pages'][12]['text'].index('Table 5'):])]
 for c,a in zip(d['compounds'],r['identities']):
  label=c['label'];a['fields']['label']=a['fields']['name']='C'
  if label=='MCC950':a['evidence']=[ev(d,2,d['sources'][0]['pages'][1]['text'])];continue
  n=int(label);page=9 if n==1 else 10 if n<=6 else 11 if n<=12 else 13 if n<=17 else 14 if n<=29 else 15 if n<=36 else 16
  a['evidence']=[ev(d,page,d['sources'][0]['pages'][page-1]['text'])]
  if c['aliases']:a['fields']['aliases']='C';a['evidence'].append(ev(d,1 if n==1 else 5 if n==12 else 6,d['sources'][0]['pages'][0 if n==1 else 4 if n==12 else 5]['text']))
  if c['iupac']:a['fields']['iupac']='C'
  if c['smiles']:a['fields']['structure']='C'
  if label in ['7','11','35']:
   a['fields']['iupac']='H';a['human_reasons']['iupac']='原文实验标题名称与表格图结构或合成试剂/分子式冲突，需人工确认。';a['fields']['structure']='W';a['evidence'].append(ev(d,8 if n<=12 else 10,d['sources'][0]['pages'][7 if n<=12 else 9]['text']))
  if n==38:a['additions']={'status':'added','smiles':'NS(=O)(=O)c1ccc(-c2ccc(C(F)(F)F)cc2O)nn1'};a['evidence'].append(ev(d,10,d['sources'][0]['pages'][9]['text']))
  if n==39:a['additions']={'status':'added','smiles':'O=S(=O)(Cc1ccccc1)c1ccc(-c2ccc(C(F)(F)F)cc2O)nn1'};a['evidence'].append(ev(d,10,d['sources'][0]['pages'][9]['text']))
 done(d,r,range(1,19),[8,10])

def paper3():
 d,r=init('nlrp3','3')
 for i,(o,a) in enumerate(zip(d['observations'],r['observations'])):
  a['fields']={k:('N' if k=='time' and not o['time'] else 'C') for k in FIELDS};a['evidence']=[ev(d,7,d['sources'][0]['pages'][6]['text']),ev(d,8 if i==0 else 12,d['sources'][0]['pages'][7 if i==0 else 11]['text']),ev(d,24 if i<3 else 25,d['sources'][0]['pages'][23 if i<3 else 24]['text'])]
  if i in [3,4]:
   for k in ['value','binding']:a['fields'][k]='H';a['human_reasons'][k]='正文将19c/19g对应10/39 μM，图7却将19g/19c对应10.5/39.4 μM，编号与数值存在冲突。'
 # Names and simple graphs were compared with tables 1–3 and experimental headings.
 missing={'10j':'CCC(C)NS(=O)(=O)c1c[nH]c2ccc(-c3cc(C(C)(C)O)co3)cc12','11a':'CNS(=O)(=O)c1cn(C)c2ccc(-c3cc(C(C)(C)O)co3)cc12','11c':'CCCN(C)S(=O)(=O)c1cn(C)c2ccc(-c3cc(C(C)(C)O)co3)cc12','20l':'COC(=O)c1coc(-c2ccc3c(c2)c(S(=O)(=O)N(C)CC[N+]2(C)CCCCC2)cn3C)c1','24b':'CN(C)S(=O)(=O)c1cn(C(C)C)c2ccc(-c3cc(C(C)(C)O)co3)cc12','24c':'CN(C)S(=O)(=O)c1cn(CCCC)c2ccc(-c3cc(C(C)(C)O)co3)cc12','24d':'CN(C)S(=O)(=O)c1cn(CC(C)C)c2ccc(-c3cc(C(C)(C)O)co3)cc12','24e':'CN(C)S(=O)(=O)c1cn(CCC(C)C)c2ccc(-c3cc(C(C)(C)O)co3)cc12','24g':'CN(C)S(=O)(=O)c1cn(Cc2ccc(F)cc2)c2ccc(-c3cc(C(C)(C)O)co3)cc12'}
 indoles=['c1c[nH]c2ccccc12','c1cccc2[nH]ccc12','c1ccc2[nH]ccc2c1','c1ccc2cc[nH]c2c1','c1cccc2cc[nH]c12']
 for n,ind in zip(range(38,43),indoles):missing[str(n)]='COC(=O)c1coc(S(=O)(=O)NC'+ind+')c1'
 for c,a in zip(d['compounds'],r['identities']):
  l=c['label'];a['fields']['label']=a['fields']['name']='C'
  if l in ['MCC950','Parthenolide','Glyburide']:
   a['evidence']=[ev(d,7,d['sources'][0]['pages'][6]['text'])]
   if c['aliases']:a['fields']['aliases']='C';a['evidence'] += [ev(d,2,d['sources'][0]['pages'][1]['text']),ev(d,24,d['sources'][0]['pages'][23]['text'])]
   continue
  page=16 if l.startswith('19') and l[-1] in 'abcdefghi' else 17 if l.startswith('19') or l in ['20a','20b','20c','20d','20e','20f'] else 18 if l.startswith('20') or l.startswith('23') and l[-1] in 'abcde' else 19 if l.startswith('10') and l[-1] in 'abdeh' else 20 if l.startswith('10') or l.startswith('11') and l[-1] in 'abcefgkm' else 21 if l.startswith('11') or l.startswith('24') or l=='21' else 22 if l in ['38','39','40','41'] else 23 if l in ['42','12a','12b','12c'] else 24
  a['evidence']=[ev(d,page,d['sources'][0]['pages'][page-1]['text'])]
  if c['iupac']:a['fields']['iupac']='C'
  if c['smiles']:a['fields']['structure']='C'
  if l in ['19k','19l','19m','19n']:a['noise']=True;a['evidence'].append(ev(d,5,d['sources'][0]['pages'][4]['text']))
  if l in ['20f','10d']:
   a['fields']['iupac']=a['fields']['structure']='H';a['human_reasons']['iupac']='原文实验标题与表1取代位点或甲基化状态冲突，需人工确认。';a['human_reasons']['structure']='当前结构遵循实验标题，但表1及合成前体显示不同结构，需人工识别。';a['evidence'].append(ev(d,4,d['sources'][0]['pages'][3]['text']))
  if l=='11j':
   a['fields']['label']=a['fields']['name']='H';a['human_reasons']['label']=a['human_reasons']['name']='讨论中出现11j，但表1和实验段未定义此编号，可能与11g混淆。';a['evidence'].append(ev(d,10,d['sources'][0]['pages'][9]['text']))
  if l in missing:
   a['additions']={'status':'added','smiles':missing[l]}
   if not c['iupac']:
    text=d['sources'][0]['pages'][page-1]['text'];m=re.search(r'Synthesis\s+of\s+(.+?)\s*\('+re.escape(l)+r'\)',text,re.S)
    if m:a['additions']['iupac']=' '.join(m.group(1).split())
 for l,v,p,system,method,time in [('19g','30.7',8,'PMA-differentiated THP-1 macrophages','IL-1β HTRF; LPS+nigericin','1 h compound; 1.5 h nigericin'),('19e','29.01',8,'PMA-differentiated THP-1 macrophages','IL-1β HTRF; LPS+nigericin','1 h compound; 1.5 h nigericin'),('19j','28.8',8,'PMA-differentiated THP-1 macrophages','IL-1β HTRF; LPS+nigericin','1 h compound; 1.5 h nigericin'),('19c','26.2',8,'PMA-differentiated THP-1 macrophages','IL-1β HTRF; LPS+nigericin','1 h compound; 1.5 h nigericin'),('Parthenolide','12.6',8,'PMA-differentiated THP-1 macrophages','IL-1β HTRF; LPS+nigericin','1 h compound; 1.5 h nigericin'),('MCC950','0.112',8,'PMA-differentiated THP-1 macrophages','IL-1β HTRF; LPS+nigericin','1 h compound; 1.5 h nigericin'),('MCC950','0.0079',11,'primary human macrophages (hMDMs)','IL-1β HTRF; LPS+nigericin','1 h compound; 1.5 h nigericin'),('MCC950','0.0082',12,'NLRP3–NanoLuc HEK293 stable cells','NanoBRET target engagement',''),('Glyburide','10.6',12,'NLRP3–NanoLuc HEK293 stable cells','NanoBRET target engagement',''),('Parthenolide','17.4',12,'NLRP3–NanoLuc HEK293 stable cells','NanoBRET target engagement','')]:
  e=ev(d,p,d['sources'][0]['pages'][p-1]['text']);e['visual_locator']='Fig. 3' if p==8 else 'Fig. 6' if p==11 else 'Fig. 7';r['additions'].append({'status':'added','field':'IC50','labels':[l],'value':v,'unit':'µM','target':'NLRP3-dependent IL-1β release' if p!=12 else 'NLRP3 NACHT domain','system':system,'time':time,'method':method,'evidence':[e]})
 for l,name,smiles,p in [('20g','methyl 5-(1-methyl-3-(morpholinosulfonyl)-1H-indol-5-yl)furan-3-carboxylate','COC(=O)c1coc(-c2ccc3c(c2)c(S(=O)(=O)N2CCOCC2)cn3C)c1',18),('11g','2-(5-(1-methyl-3-(morpholinosulfonyl)-1H-indol-5-yl)furan-3-yl)propan-2-ol','CC(C)(O)c1coc(-c2ccc3c(c2)c(S(=O)(=O)N2CCOCC2)cn3C)c1',20),('23f','methyl 5-(3-(N,N-dimethylsulfamoyl)-1-(2-hydroxyethyl)-1H-indol-5-yl)furan-3-carboxylate','COC(=O)c1coc(-c2ccc3c(c2)c(S(=O)(=O)N(C)C)cn3CCO)c1',19),('23g','methyl 5-(3-(N,N-dimethylsulfamoyl)-1-(4-fluorobenzyl)-1H-indol-5-yl)furan-3-carboxylate','COC(=O)c1coc(-c2ccc3c(c2)c(S(=O)(=O)N(C)C)cn3Cc2ccc(F)cc2)c1',19),('23h','methyl 5-(3-(N,N-dimethylsulfamoyl)-1-(3-phenylpropanoyl)-1H-indol-5-yl)furan-3-carboxylate','COC(=O)c1coc(-c2ccc3c(c2)c(S(=O)(=O)N(C)C)cn3C(=O)CCc2ccccc2)c1',19)]:r['new_compounds'].append({'status':'added','label':l,'name':name,'aliases':[],'role':'tested','iupac':name,'smiles':smiles,'evidence':[ev(d,p,d['sources'][0]['pages'][p-1]['text']),ev(d,7,d['sources'][0]['pages'][6]['text'])]})
 done(d,r,range(1,29),[4,8,11,12])

def paperg51():
 d,r=init('gspt1','51')
 for i,(o,a) in enumerate(zip(d['observations'],r['observations'])):
  a['fields']={k:('N' if k=='time' and not o['time'] else 'C') for k in FIELDS}
  p=5 if i in [0,1,9,10] else 22 if i>=11 and i!=13 else 30
  a['evidence']=[ev(d,p,d['sources'][0]['pages'][p-1]['text']),ev(d,14,d['sources'][0]['pages'][13]['text'])]
  if i in [0,1]:a['evidence'].append(ev(d,6,d['sources'][0]['pages'][5]['text']))
  if not o['time']:a['missing_fields']['time']='24 h'
  if 2<=i<=8 or i==13:a['source_eligible']=False;a['exclusion_reason']='SI_activity';a['source_policy']='exclude_si_activity'
 for c,a in zip(d['compounds'],r['identities']):
  a['fields']['label']=a['fields']['name']='C';a['evidence']=[ev(d,12,d['sources'][0]['pages'][11]['text'])]
  if c['label']=='ZHX-1-161':
   a['fields']['label']=a['fields']['name']='H';a['human_reasons']['label']=a['human_reasons']['name']='图注写ZHX-1-161，方法及正文写ZXH-1-161，原文编号拼写冲突。';a['evidence'].append(ev(d,18,d['sources'][0]['pages'][17]['text']))
 for f,v,t,s,p,m in [('DC50','17','RBM39 wt','HEK293T',5,'HiBiT'),('DC50','17','RBM39 RDAdel','HEK293T',5,'HiBiT'),('Dmax','81','RBM39-EGFP wt','MOLM-13',5,'EGFP-IRES-mCherry flow cytometry'),('Dmax','73','RBM39-EGFP RDAdel','MOLM-13',6,'EGFP-IRES-mCherry flow cytometry'),('Dmax','73.56','RBM39-EGFP wt','K562',20,'EGFP-IRES-mCherry flow cytometry'),('Dmax','62.06','RBM39-EGFP RDAdel','K562',20,'EGFP-IRES-mCherry flow cytometry')]:
  e=ev(d,p,d['sources'][0]['pages'][p-1]['text']);e['visual_locator']='Figure 3g' if p==20 else '';r['additions'].append({'status':'added','field':f,'labels':['E7820'],'value':v,'unit':'nM' if f=='DC50' else '%','target':t,'system':s,'time':'24 h','method':m,'evidence':[e]})
 done(d,r,range(1,38),[19,20,22,30])

def paperg30():
 d,r=init('gspt1','30');v={'1':['0.28','0.28','8'],'2':['0.09','0.12','14'],'3':['0.70','0.70','19'],'4':['0.09','0.06','7']}
 for o,a in zip(d['observations'],r['observations']):
  l=o['labels'][0];assert o['value']==('<1' if l=='CC-885' else v[l][['MOLT4','MV4;11','BE(2)-C'].index(o['system'])]);a['fields']=dict.fromkeys(FIELDS,'C');a['evidence']=[ev(d,4,d['sources'][0]['pages'][3]['text']),ev(d,5,d['sources'][0]['pages'][4]['text'])]
 tails=['CCOc4c(C)cccc4Cl','CCc4ccccc4OCCC(C)C','CCC(C)(CC)c4ccccc4OC','Cc4ccccc4OCCC']
 for c,a in zip(d['compounds'],r['identities']):
  l=c['label'];p=9 if l.isdigit() else 3 if l in ['MLN4924','Carfilzomib'] else 10 if l=='lenalidomide' else 4;a['fields']['label']=a['fields']['name']='C';a['evidence']=[ev(d,p,d['sources'][0]['pages'][p-1]['text'])]
  if l.isdigit():a['additions']={'status':'added','smiles':'O=C1CCC(N2Cc3cc(NS(=O)(=O)N'+tails[int(l)-1]+')ccc3C2=O)C(=O)N1'};a['evidence'].append(ev(d,4,d['sources'][0]['pages'][3]['text']))
 for l,p in [('pomalidomide',3),('DBET6',6)]:r['new_compounds'].append({'status':'added','label':l,'name':l,'aliases':[],'role':'control','iupac':'','smiles':'','evidence':[ev(d,p,d['sources'][0]['pages'][p-1]['text'])]})
 done(d,r,range(1,11),[4])

def paperg60():
 d,r=init('gspt1','60')
 for i,(o,a) in enumerate(zip(d['observations'],r['observations'])):
  a['fields']=dict.fromkeys(FIELDS,'C');p=4 if i in [0,6] else 5;a['evidence']=[ev(d,p,d['sources'][0]['pages'][p-1]['text']),ev(d,12,d['sources'][0]['pages'][11]['text'])]
 for c,a in zip(d['compounds'],r['identities']):
  l=c['label'];a['fields']['label']=a['fields']['name']='C';p=6 if l=='4' else 10 if l=='16' else 11 if l in ['17','18','19','20'] else 9 if l in ['8k','9h','10h'] else 5 if l=='44b' else 2
  a['evidence']=[ev(d,p,d['sources'][0]['pages'][p-1]['text'])]
  if c['iupac']:a['fields']['iupac']='C'
  if c['smiles']:a['fields']['structure']='C'
  if l in ['C','D','E']:a['evidence'].append(ev(d,15 if l=='C' else 16,d['sources'][1]['pages'][14 if l=='C' else 15]['text'],'S1'))
  if l in ['8k','9h','10h']:a['noise']=True
  if l=='4':a['fields']['structure']='H';a['human_reasons']['structure']='缺失稠合环结构，需人工从图1和方案3识别。'
 for f,v,t,s,p,m in [('DC50','1.5','GSPT1','Flp293T GSPT1(389-499)-GFP reporter',4,'GFP/mCherry flow cytometry'),('Dmax','65','GSPT1','Flp293T GSPT1(389-499)-GFP reporter',4,'GFP/mCherry flow cytometry')]+[('DC50',v,'BRD4','HEK293T BRD4-HiBiT knock-in',5,'HiBiT') for v in ['7.6','9.9','5.0','>1000','>1000']]:
  l='Eragidomide' if p==4 else ['44b','17','18','19','20'][['7.6','9.9','5.0','>1000','>1000'].index(v)]
  if v=='>1000':l='19' if not any(x['labels']==['19'] for x in r['additions']) else '20'
  r['additions'].append({'status':'added','field':f,'labels':[l],'value':v,'unit':'nM' if f=='DC50' else '%','target':t,'system':s,'time':'5 h','method':m,'evidence':[ev(d,p,d['sources'][0]['pages'][p-1]['text'])]})
 r['new_compounds'].append({'status':'added','label':'Eragidomide','name':'Eragidomide','aliases':['CC-90009'],'role':'control','iupac':'','smiles':'','evidence':[ev(d,4,d['sources'][0]['pages'][3]['text'])]})
 done(d,r,range(1,14),[2],['S1'])

def paperg6():
 d,r=init('gspt1','6')
 pages={1:8,2:9,3:9,4:9,5:10,6:10,7:11,8:14,9:14,10:15,11:15,12:15,13:16,14:11,15:12,16:12,17:13,18:13,19:16,20:18,21:18,22:26,23:19,24:19,25:19,26:20,27:20,28:21,29:21,30:22,31:22,32:27,33:27,34:28,35:28,36:29,37:22,38:23,39:29,40:23,41:24,42:24,43:25,44:25,45:26,46:31,47:32,48:32,49:33,50:33,51:34,52:35}
 for c,a in zip(d['compounds'],r['identities']):
  l=c['label'];a['fields']['label']=a['fields']['name']='C'
  if not l.isdigit():
   a['evidence']=[ev(d,7,d['sources'][0]['pages'][6]['text'])]
   if c['aliases']:a['fields']['aliases']='C'
   continue
  n=int(l);a['fields']['iupac']='C';a['fields']['structure']='C' if c['smiles'] else 'N';a['fields']['aliases']='C' if c['aliases'] else 'N';a['evidence']=[ev(d,pages[n],d['sources'][1]['pages'][pages[n]-1]['text'],'S1'),ev(d,3,d['sources'][0]['pages'][2]['text'])]
  if n in [4,14]:
   a['fields']['iupac']=a['fields']['structure']='H';a['human_reasons']['iupac']=a['human_reasons']['structure']='SI产物名称与所用脯氨醇原料的R/S标识相反，需人工确认立体化学。'
  if n==5:a['fields']['iupac']='H';a['human_reasons']['iupac']='SI名称为苯并二氧杂环戊烯，原料及正文表图为苯并二氧杂六元环。';a['fields']['structure']='W'
  if n==51:a['fields']['aliases']='H';a['human_reasons']['aliases']='正文表1写ZXH-2-164，方法写ZXH-1-164，原文别名冲突。';a['evidence'].append(ev(d,7,d['sources'][0]['pages'][6]['text']))
  if n==42:a['additions']={'status':'added','smiles':'O=C1CCC(N2Cc3c(Nc4ccnc(NC56CC7CC(CC(C7)C5)C6)n4)cccc3C2=O)C(=O)N1'}
  if n==52:a['additions']={'status':'added','aliases':['DGY-11-133']};a['evidence'].append(ev(d,5,d['sources'][1]['pages'][4]['text'],'S1'))
 for l,p in [('carfilzomib',5),('MLN4924',5),('dBET6',7)]:r['new_compounds'].append({'status':'added','label':l,'name':l,'aliases':[],'role':'control','iupac':'','smiles':'','evidence':[ev(d,p,d['sources'][0]['pages'][p-1]['text'])]})
 done(d,r,range(1,10),[3],['S1'])

def paperg43():
 import csv,io
 d,r=init('gspt1','43');author={}
 for line in d['sources'][2]['pages'][0]['text'].splitlines()[1:]:
  inner=next(csv.reader([line]))[0];parts=inner.split(',',1);sm=parts[0];lab=parts[1].replace('"','').split(',')[0];author[lab]=sm
 for c,a in zip(d['compounds'],r['identities']):
  l=c['label'];key='3' if l=='CC-885' else l;a['fields']['label']=a['fields']['name']='C';a['evidence']=[ev(d,3 if l in ['CC-885','7','8',"16'"] else 7,d['sources'][0]['pages'][2 if l in ['CC-885','7','8',"16'"] else 6]['text'])]
  if c['aliases']:a['fields']['aliases']='C'
  if key in author:a['additions']={'status':'added','smiles':author[key]};a['evidence'].append(ev(d,None,next(x for x in d['sources'][2]['pages'][0]['text'].splitlines() if author[key] in x),'S2'))
  elif l=='2':
   a['fields']['label']=a['fields']['name']='H';a['human_reasons']['label']=a['human_reasons']['name']='正文一处写2，但表1及作者SMILES将母体列为3(CC885)，需确认编号笔误。'
 done(d,r,range(1,12),[3],['S2'])

def paperg24():
 d,r=init('gspt1','24')
 for c,a in zip(d['compounds'],r['identities']):
  l=c['label'];p=9 if l=='CC-90009' else 5 if l!='DMSO' else 6;a['fields']['label']=a['fields']['name']='C';a['evidence']=[ev(d,p,d['sources'][0]['pages'][p-1]['text'])]
  if l=='DMSO':a['noise']=True
  if l in ['GU3341','BSJ-03-123','CST651']:a['fields']['structure']='H';a['human_reasons']['structure']='缺失PROTAC结构，需人工从正文图1A识别。';a['evidence'].append(ev(d,6,d['sources'][0]['pages'][5]['text']))
 done(d,r,range(1,17))

def paperg59():
 d,r=init('gspt1','59');pmap={'2':13,'4':14,'5':17,'7':20,'8':22,'9':23,'11':26,'13':28,'14':29,'16':34}
 for c,a in zip(d['compounds'],r['identities']):
  l=c['label'];a['fields']['label']=a['fields']['name']='C';p=2 if l=='CC-885' else 4 if l=='3' else 5 if l in ['dBRD9-A','VZ185'] else pmap[l];src='MAIN' if l not in pmap else 'S1';a['evidence']=[ev(d,p,next(s for s in d['sources'] if s['key']==src)['pages'][p-1]['text'],src)]
  if c['aliases']:a['fields']['aliases']='C'
  if c['iupac']:a['fields']['iupac']='C'
  if c['smiles']:a['fields']['structure']='C'
 for l,name,sm,p in [('6','4-Amino-2-(2,6-dioxopiperidin-3-yl)-5-methoxyisoindoline-1,3-dione','COc1ccc2c(c1N)C(=O)N(C1CCC(=O)NC1=O)C2=O',19),('10','4-Amino-2-(2,6-dioxopiperidin-3-yl)-7-fluoroisoindoline-1,3-dione','Nc1ccc(F)c2c1C(=O)N(C1CCC(=O)NC1=O)C2=O',24),('12','4-Amino-2-(2,6-dioxopiperidin-3-yl)-5-fluoroisoindoline-1,3-dione','Nc1c(F)ccc2c1C(=O)N(C1CCC(=O)NC1=O)C2=O',27)]:r['new_compounds'].append({'status':'added','label':l,'name':name,'aliases':[],'role':'tested','iupac':name,'smiles':sm,'evidence':[ev(d,p,d['sources'][1]['pages'][p-1]['text'],'S1'),ev(d,4,d['sources'][0]['pages'][3]['text'])]})
 for l,p in [('MG132',3),('MLN4924',3),('VHL ligand 1',6)]:r['new_compounds'].append({'status':'added','label':l,'name':l,'aliases':['18'] if p==6 else [],'role':'control','iupac':'','smiles':'','evidence':[ev(d,p,d['sources'][0]['pages'][p-1]['text'])]})
 done(d,r,range(1,15),si=['S1'])

def paperg23():
 d,r=init('gspt1','23');base=next(c for c in d['compounds'] if c['label']=='10')['smiles'];wb=base.replace('C(=O)CCCC#C','C(=O)CCCCC#C');namewb=next(c for c in d['compounds'] if c['label']=='11')['name']
 for c,a in zip(d['compounds'],r['identities']):
  l=c['label'];a['fields']['label']=a['fields']['name']='C'
  if l.isdigit():
   n=int(l);p=13 if n<=7 else 14 if n<=14 else 15 if n<=17 else 16 if n<=22 else 17 if n<=28 else 18 if n<=32 else 19
  else:p=14 if l=='WB214' else 5 if l in ['WB156','WB138'] else 8 if l in ['CC-885','lenalidomide','MG132','MLN4924','AMG232'] else 2
  a['evidence']=[ev(d,p,d['sources'][0]['pages'][p-1]['text'])]
  if c['aliases']:a['fields']['aliases']='C';a['evidence'].append(ev(d,3,d['sources'][0]['pages'][2]['text']))
  if c['iupac']:a['fields']['iupac']='C'
  if c['smiles']:a['fields']['structure']='C'
  if l in ['11','WB214']:a['additions']={'status':'added','iupac':namewb,'smiles':wb}
  if l in ['24','25']:
   ref=next(x for x in d['compounds'] if x['label']=='26');sm=ref['smiles'].replace('C(=O)CCCCC#C','C(=O)CCC#C' if l=='24' else 'C(=O)CCCC#C');name=ref['iupac'].replace('7-(2-','5-(2-' if l=='24' else '6-(2-').replace('hept-6-ynamido','pent-4-ynamido' if l=='24' else 'hex-5-ynamido');a['additions']={'status':'added','iupac':name,'smiles':sm}
 for target,value,p in [('MDM2','4.1',5),('p53','29',5),('GSPT1','0.64',8)]:r['additions'].append({'status':'added','field':'DC50','labels':['WB214'],'value':value,'unit':'nM','target':target,'system':'RS4;11 leukemia cells','time':'12 h','method':'Western blot; ImageJ band quantification and GraphPad Prism curve fit','evidence':[ev(d,p,d['sources'][0]['pages'][p-1]['text']),ev(d,7 if p==5 else 9,d['sources'][0]['pages'][6 if p==5 else 8]['text'])]})
 done(d,r,range(1,23))

def paperg25():
 d,r=init('gspt1','25')
 for o,a in zip(d['observations'],r['observations']):
  a['fields']={k:('C' if o.get({'metric':'field','binding':'labels','inequality':'inequality'}.get(k,k)) else 'N') for k in a['fields']};a['evidence']=[ev(d,5,d['sources'][0]['pages'][4]['text']),ev(d,6,d['sources'][0]['pages'][5]['text'])]
 for c,a in zip(d['compounds'],r['identities']):
  l=c['label'];p=13 if l in ['DIX-01','DIX-02','DIX-03','DIX-04'] else 14 if l.startswith('DIX-') and int(l[-2:])<16 else 15 if l in ['DIX-16','DIX-17'] else 4
  a['fields']['label']=a['fields']['name']='C';a['evidence']=[ev(d,p,d['sources'][0]['pages'][p-1]['text'])]
  if c['iupac']:a['fields']['iupac']='C'
  if c['smiles']:a['fields']['structure']='C'
  if l=='DIX-06':a['evidence'].append(ev(d,3,d['sources'][0]['pages'][2]['text']))
  if l in ['DIX-10','DIX-13','DIX-14','DIX-16']:
   if l=='DIX-10':
    ref=next(x for x in d['compounds'] if x['label']=='DIX-09');name=ref['iupac'].replace('-4-(3-','-5-(3-');sm=ref['smiles'].replace('c4cccc5c4','c4ccc5c(c4)')
   elif l=='DIX-16':
    ref=next(x for x in d['compounds'] if x['label']=='DIX-15');name=ref['iupac'].replace('4-((','5-((');sm=ref['smiles'].replace('c3cccc(NCCO','c3ccc(NCCO').replace('c3C2=O','cc3C2=O')
   else:
    pos='4' if l=='DIX-13' else '5';name='2-(2,6-dioxopiperidin-3-yl)-'+pos+'-((2-((5-oxo-5,6,7,8-tetrahydronaphthalen-2-yl)oxy)ethyl)amino)isoindoline-1,3-dione';sm='O=C1CCCc2cc(OCCN'+('c3cccc4c3' if pos=='4' else 'c3ccc4c(c3)')+'C(=O)N(C3CCC(=O)NC3=O)C4=O)ccc21'
   a['additions']={'status':'added','iupac':name,'smiles':sm};a['evidence'].append(ev(d,3 if l=='DIX-10' else 4,d['sources'][0]['pages'][2 if l=='DIX-10' else 3]['text']))
 r['new_compounds'].append({'status':'added','label':'MG132','name':'MG132','aliases':[],'role':'control','iupac':'','smiles':'','evidence':[ev(d,5,d['sources'][0]['pages'][4]['text'])]})
 done(d,r,range(1,19),visual=[3,4,6],si=['S2'])

def paperg28():
 d,r=init('gspt1','28');pm={'G7':48,'H7':48,'J7':49,'K7':49,'C9':50,'F9':50,'N9':50,'O9':51,'F11':51,'K11':51,'M11':52,'H12':52,'G13':53,'L13':53,'E14':53,'L18':54,'H23':55,'P24':55}
 for c,a in zip(d['compounds'],r['identities']):
  l=c['label'];p=pm.get(l,7);src='S1' if l in pm else 'MAIN';a['fields']['label']=a['fields']['name']='C';a['evidence']=[ev(d,p,next(s for s in d['sources'] if s['key']==src)['pages'][p-1]['text'],src)]
  if c['iupac']:a['fields']['iupac']='C'
  if c['smiles']:a['fields']['structure']='C'
 for l,vals in [('E14',[('GSPT1','0.88'),('IKZF1','11.54'),('IKZF3','13.84')]),('CC-885',[('GSPT1','0.10'),('IKZF1','0.71'),('IKZF3','0.52')])]:
  for tar,v in vals:r['additions'].append({'status':'added','field':'DC50','labels':[l],'value':v,'unit':'nM','target':tar,'system':'MM.1S cells','time':'16 h','method':'Western blot; ImageJ quantitative protein analysis','evidence':[ev(d,9,d['sources'][0]['pages'][8]['text'])]})
 name='N-(2-((4-((2-(2,6-dioxopiperidin-3-yl)-1,3-dioxoisoindolin-4-yl)amino)butyl)amino)-2-oxoethyl)-N-(2-hydroxyethyl)-2-methoxybenzamide'
 r['new_compounds'].append({'status':'added','label':'I19','name':'I19','aliases':[],'role':'tested','iupac':name,'smiles':'COc1ccccc1C(=O)N(CCO)CC(=O)NCCCCNc1cccc2c1C(=O)N(C1CCC(=O)NC1=O)C2=O','evidence':[ev(d,54,d['sources'][1]['pages'][53]['text'],'S1'),ev(d,5,d['sources'][0]['pages'][4]['text'])]})
 for l in ['pomalidomide','lenalidomide']:r['new_compounds'].append({'status':'added','label':l,'name':l,'aliases':['Pom' if l=='pomalidomide' else 'Len'],'role':'control','iupac':'','smiles':'','evidence':[ev(d,7,d['sources'][0]['pages'][6]['text'])]})
 done(d,r,range(1,13),visual=[5],si=['S1'])

def paperg9():
 import re
 d,r=init('gspt1','9');pm={'MI-389':39,'15':34,'20':37,'21':38,'8':28,'9':29,'23':41,'27':46};names={};pages={}
 for p in d['sources'][2]['pages'][22:44]:
  for m in re.finditer(r'\(Z\).*?\((\d+)(?:/MI-389)?\)\s*In',p['text'],re.S):
   n=int(m.group(1));s=m.group().rsplit('(Z)',1)[-1];s='(Z)'+s;s=re.sub(r'\s+',' ',s).rsplit(' ('+str(n),1)[0];names[n]=s;pages[n]=p['page']
 for c,a in zip(d['compounds'],r['identities']):
  l=c['label'];p=pm.get(l,3);src='S2' if l in pm else 'MAIN';a['fields']['label']=a['fields']['name']='C';a['evidence']=[ev(d,p,next(s for s in d['sources'] if s['key']==src)['pages'][p-1]['text'],src)]
  if c['aliases']:a['fields']['aliases']='C'
  if c['iupac']:a['fields']['iupac']='C'
  if c['smiles']:a['fields']['structure']='C'
  if l=='20':a['additions']={'status':'added','iupac':names[20],'smiles':next(x for x in d['compounds'] if x['label']=='MI-389')['smiles'].replace('NCCCCCCNc1ccc2','NCCCCCCCCNC(=O)c1ccc2')}
 base=next(x for x in d['compounds'] if x['label']=='15')['smiles'].split('C(=O)NCCCCCCN')[0]+'C(=O)N'
 cr4='c1cccc2c1C(=O)N(C1CCC(=O)NC1=O)C2=O';cr5='c1ccc2c(c1)C(=O)N(C1CCC(=O)NC1=O)C2=O'
 links={1:'CCCCN',2:'CCCCCN',3:'CCCCCCN',4:'CCOCCN',5:'CCOCCOCCN',6:'CCCCN',7:'CCCCCN',10:'CCOCCN',11:'CCOCCOCCN',12:'CCCCNC(=O)CO',13:'CCCCCCCCNC(=O)CO',14:'CCCOCCOCCOCCCNC(=O)CO',16:'CCCCCCCCN',17:'CCN(CC)CCCCCCCCN',18:'CCCCCCCCNC(=O)c3ccc(CN',19:'CCCCCCNC(=O)',24:'CCCCCCCCNC(=O)c3ccc(CN',25:'CCOCCN',26:'CCOCCOCCN'}
 for n,link in links.items():
  cr=cr4 if n in [1,2,3,4,5,12,13,14,16,17,18] else cr5;sm=base+link+cr+(')cc3' if n in [18,24] else '')
  if n<=11:sm=sm.replace('ccc(F)cc32','ccc(S(=O)(=O)Cc4c(Cl)cccc4Cl)cc32')
  r['new_compounds'].append({'status':'added','label':str(n),'name':str(n),'aliases':[],'role':'tested','iupac':names[n],'smiles':sm,'evidence':[ev(d,pages[n],d['sources'][2]['pages'][pages[n]-1]['text'],'S2'),ev(d,3,d['sources'][0]['pages'][2]['text'])]})
 done(d,r,range(1,9),si=['S2'])

def paperg47():
 d,r=init('gspt1','47');pm={'XZ2223':10,'XZ2223-NC':11,'Pro-CC-885':7,'Pro-dBET6':8}
 for c,a in zip(d['compounds'],r['identities']):
  l=c['label'];p=pm.get(l,4 if l=='CyNH2' else 3);src='S1' if l in pm else 'MAIN';a['fields']['label']=a['fields']['name']='C';a['evidence']=[ev(d,p,next(s for s in d['sources'] if s['key']==src)['pages'][p-1]['text'],src)]
  if c['iupac']:a['fields']['iupac']='C'
  if c['smiles']:a['fields']['structure']='C'
  if l in ['CC-885','dBET6']:
   ref=next(x for x in d['compounds'] if x['label']=='Pro-'+l);sm=ref['smiles'].replace('N(CN(CCS(C)(=O)=O)C(=O)OC4/C=C/CCCCC4)','N');a['additions']={'status':'added','smiles':sm}
  if l=='CyNH2':a['additions']={'status':'added','smiles':'Nc1ccc2c(c1)OC1=C(/C=C/C3=[N+](CC)c4ccccc4C3(C)C)CCCC1=C2.[I-]'}
 for l in ['MG132','bortezomib','MLN4924']:r['new_compounds'].append({'status':'added','label':l,'name':l,'aliases':['MG-132'] if l=='MG132' else [],'role':'control','iupac':'','smiles':'','evidence':[ev(d,8,d['sources'][0]['pages'][7]['text'])]})
 done(d,r,range(1,12),visual=[3,4],si=['S1'])

def paperg58():
 import re,json
 d,r=init('gspt1','58');t=d['sources'][1]['pages'][0]['text'];other=json.loads(Path('outputs/silver_standard_20261016/reviews/gspt1/181e01add42ac11eb9fd.json').read_text(encoding='utf-8'));od=item('gspt1','39');omap={c['label']:a for c,a in zip(od['compounds'],other['identities'])}
 for o,a in zip(d['observations'],r['observations']):
  a['fields']={k:('C' if o.get({'metric':'field','binding':'labels'}.get(k,k)) else 'N') for k in a['fields']};a['evidence']=[ev(d,10,d['sources'][0]['pages'][9]['text']),ev(d,11,d['sources'][0]['pages'][10]['text'])]
 for c,a in zip(d['compounds'],r['identities']):
  l=c['label'];a['fields']['label']=a['fields']['name']='C';a['evidence']=[ev(d,5 if l.startswith('A') or l=='dBET1' else 10 if l.startswith('12') or l.startswith('CC') else 7,d['sources'][0]['pages'][4 if l.startswith('A') or l=='dBET1' else 9 if l.startswith('12') or l.startswith('CC') else 6]['text'])]
  if c['iupac']:a['fields']['iupac']='C'
  if c['smiles']:a['fields']['structure']='C'
  if c['iupac']:
   header=next(line for line in t.splitlines() if '('+l+')' in line);a['evidence'].append(ev(d,None,header[:header.find('1H NMR')] if '1H NMR' in header else header,'S1'))
  if l in ['A12','A21']:
   for k in ['iupac','structure']:a['fields'][k]='H';a['human_reasons'][k]='正文图4c与SI的A12/A21连接体对应相反，疑似编号互换。'
   a['evidence'].append(ev(d,6,d['sources'][0]['pages'][5]['text']))
  if l in ['12–60','12–60-N','CC-90009']:
   a['additions']=omap[l]['additions'];a['additions']['status']='added';look=l.replace('–','-');header=next((line for line in t.splitlines() if '('+look+')' in line),'')
   if header:a['evidence'].append(ev(d,None,header[:header.find('1H NMR')],'S1'))
  if l.startswith('A') and not c['smiles']:r['human_items'].append({'compound_id':c['compound_id'],'label':l,'field':'structure','reason':'SI以图式提供完整PROTAC及连接体，需人工识别结构。'})
 for l,vals in [('A10',[('102.3','solid-phase synthesis'),('23.1','re-synthesis in solution')]),('A11',[('16.1','solid-phase synthesis'),('66.5','re-synthesis in solution')]),('A12',[('8.4','solid-phase synthesis'),('9.6','re-synthesis in solution')]),('A21',[('>200','solid-phase synthesis'),('>200','re-synthesis in solution')])]:
  for value,origin in vals:r['additions'].append({'status':'added','field':'DC50','labels':[l],'value':value,'unit':'nM','target':'BRD4','secondary_target':True,'system':'MDA-MB-231 CRBN-WT cells','time':'12 h','method':'HiBiT luminescence assay; '+origin,'evidence':[dict(ev(d,6,d['sources'][0]['pages'][5]['text']),visual_locator='Figure 4d dose-response legend; Figure 4a assay conditions')]})
 for l in ['MG132','MLN4924']:r['new_compounds'].append({'status':'added','label':l,'name':l,'aliases':[],'role':'control','iupac':'','smiles':'','evidence':[ev(d,10,d['sources'][0]['pages'][9]['text'])]})
 done(d,r,range(1,14),visual=[6],si=['S1'])

def paperg5():
 d,r=init('gspt1','5')
 for c,a in zip(d['compounds'],r['identities']):
  l=c['label'];p=1 if l in ['2','pomalidomide'] else 4 if l.isdigit() and 7<=int(l)<=15 else 5 if l.isdigit() and 16<=int(l)<=23 else 6;a['fields']['label']=a['fields']['name']='C';a['evidence']=[ev(d,p,d['sources'][0]['pages'][p-1]['text'])]
  if c['aliases']:a['fields']['aliases']='C'
  if c['iupac']:a['fields']['iupac']='C';q=8 if l in ['17','21','24'] else 9 if l in ['25','26'] else 10 if l in ['27','28'] else 11;a['evidence'].append(ev(d,q,d['sources'][0]['pages'][q-1]['text']))
  if c['smiles']:a['fields']['structure']='C'
  if l in ['2','pomalidomide']:a['additions']={'status':'added','smiles':'Nc1cccc2c1C(=O)N(C1CCC(=O)NC1=O)C2=O'}
 r['new_compounds'].append({'status':'added','label':'1','name':'lenalidomide','aliases':['lenalidomide'],'role':'control','iupac':'','smiles':'Nc1cccc2c1C(=O)N(C1CCC(=O)NC1=O)C2','evidence':[ev(d,1,d['sources'][0]['pages'][0]['text'])]})
 done(d,r,range(1,13),visual=[4,5,6],si=['S1'])

def paperg7():
 d,r=init('gspt1','7');pm={'CC-885':3,'CC-90009':3,'G418':5,'lenalidomide':7,'pomalidomide':11,'omacetaxine':12,'daunorubicin':8,'cytarabine':8}
 for c,a in zip(d['compounds'],r['identities']):
  p=pm[c['label']];a['fields']['label']=a['fields']['name']='C';a['evidence']=[ev(d,p,d['sources'][0]['pages'][p-1]['text'])]
 r['new_compounds'].append({'status':'added','label':'nutlin-3A','name':'nutlin-3A','aliases':['nutlin'],'role':'control','iupac':'','smiles':'','evidence':[ev(d,12,d['sources'][0]['pages'][11]['text'])]})
 done(d,r,range(1,18))

def paperg36():
 d,r=init('gspt1','36');pm={'CC-885':1,'CA-4948':4,'KME-3859':4,'CC-90009':5,'A51':5,'APTO-253':8,'SJ6986':8,'Mivebresib':4,'Alobresib':4,'Alisertib':4,'Venetoclax':4,'OT-82':4,'MG132':8,'DMSO':2,'MG-132':10,'cycloheximide':2}
 for c,a in zip(d['compounds'],r['identities']):
  l=c['label'];p=pm[l];a['noise']=l=='DMSO';a['fields']['label']=a['fields']['name']='C';a['evidence']=[ev(d,p,d['sources'][0]['pages'][p-1]['text'])]
  if c['aliases']:a['fields']['aliases']='C'
 for l in ['mezigdomide','Larotrectinib','Bortezomib','Fluzoparib','Oprozomib','Rocilinostat']:r['new_compounds'].append({'status':'added','label':l,'name':l,'aliases':[],'role':'tested','iupac':'','smiles':'','evidence':[ev(d,5 if l=='mezigdomide' else 4,d['sources'][0]['pages'][4 if l=='mezigdomide' else 3]['text'])]})
 done(d,r,range(1,12))

def paperg26():
 d,r=init('gspt1','26');pm={'SJPYT-195':22,'SJPYT-216':23,'SJPYT-217':23,'SJPYT-219':24,'SJPYT-220':25,'SJPYT-223':26,'SJPYT-226':27,'SJPYT-228':29,'SJPYT-229':30,'SJPYT-231':32}
 for o,a in zip(d['observations'],r['observations']):
  a['fields']={k:('C' if o.get({'metric':'field','binding':'labels'}.get(k,k)) else 'N') for k in a['fields']};a['secondary_target']=True;a['evidence']=[ev(d,4,d['sources'][0]['pages'][3]['text']),ev(d,3,d['sources'][0]['pages'][2]['text'])]
 for c,a in zip(d['compounds'],r['identities']):
  l=c['label'];p=pm.get(l,3 if l=='SPA70' else 4 if l=='MG-132' else 2);src='S1' if l in pm else 'MAIN';a['fields']['label']=a['fields']['name']='C';a['evidence']=[ev(d,p,next(s for s in d['sources'] if s['key']==src)['pages'][p-1]['text'],src)]
  if c['iupac']:a['fields']['iupac']='C'
  if c['smiles']:a['fields']['structure']='C'
  if l=='SJPYT-217':
   a['fields']['iupac']='H';a['human_reasons']['iupac']='SI标题为氨基连接，但合成底物、分子式、作者SMILES及正文图8为氧连接。';a['additions']={'status':'added','smiles':next(z for z in d['sources'][2]['pages'][1]['text'].splitlines() if z.startswith('SJPYT-217 |')).split(' | ')[1]};a['evidence'].extend([ev(d,None,next(z for z in d['sources'][2]['pages'][1]['text'].splitlines() if z.startswith('SJPYT-217 |')),'S2'),ev(d,7,d['sources'][0]['pages'][6]['text'])])
 rows=d['sources'][2]['pages'][1]['text'].splitlines()
 for l in ['SJPYT-81','SJPYT-82','SJPYT-83','SJPYT-93','SJPYT-159','SJPYT-182','SJPYT-187','SJPYT-188']:
  line=next(z for z in rows if z.startswith(l+' |'));r['new_compounds'].append({'status':'added','label':l,'name':l,'aliases':[],'role':'tested','iupac':'','smiles':line.split(' | ')[1],'evidence':[ev(d,None,line,'S2'),ev(d,4,d['sources'][0]['pages'][3]['text'])]})
 r['new_compounds'].append({'status':'added','label':'T0901317','name':'T0901317','aliases':[],'role':'control','iupac':'','smiles':'','evidence':[ev(d,4,d['sources'][0]['pages'][3]['text'])]})
 done(d,r,range(1,11),visual=[7],si=['S1','S2'])

def paperg52():
 d,r=init('gspt1','52')
 for o,a in zip(d['observations'],r['observations']):
  a['fields']={k:('C' if o.get({'metric':'field','binding':'labels'}.get(k,k)) else 'N') for k in a['fields']};a['secondary_target']=True;a['missing_fields']={'status':'added','time':'24 h','method':'Western blot; anti-FLT3 #3462 CST'};a['evidence']=[ev(d,4,d['sources'][0]['pages'][3]['text']),ev(d,11,d['sources'][0]['pages'][10]['text'])]
 for c,a in zip(d['compounds'],r['identities']):
  l=c['label'];p=9 if l in ['A1','A2','A3','A4','A5','A6'] else 10 if l.startswith('A') or l.startswith('B') else 5 if l=='Gilteritinib' else 5;a['fields']['label']=a['fields']['name']='C';a['evidence']=[ev(d,p,d['sources'][0]['pages'][p-1]['text'])]
  if c['iupac']:a['fields']['iupac']='C'
  if c['smiles']:a['fields']['structure']='C'
 done(d,r,range(1,13))

def paper6():
 d,r=init('nlrp3','6');s2=d['sources'][2]['pages'][0]['text'];smiletable=s2.split('Compound | SMILE structure',1)[1].split('No |',1)[0];raw={z.split(' | ')[0].strip():z for z in smiletable.splitlines() if len(z.split(' | '))==2};copies={c['label'].replace('PubChem-',''):c for c in d['compounds'] if c['label'].startswith('PubChem-')}
 for c,a in zip(d['compounds'],r['identities']):
  l=c['label'];p=6 if l=='NSC828779' else 13 if l=='quercetin' else 9 if l.replace('PubChem-','').isdigit() else 3;a['fields']['label']=a['fields']['name']='C';a['evidence']=[ev(d,p,d['sources'][0]['pages'][p-1]['text'])]
  if c['aliases']:a['fields']['aliases']='C'
  if c['iupac']:a['fields']['iupac']='C'
  if c['smiles']:a['fields']['structure']='C'
  if l in ['NSC828779','glyburide','PubChem-134258228','MCC950']:
   key='Glyburide' if l=='glyburide' else '134258228' if l.startswith('PubChem') else l;line=raw[key];a['additions']={'status':'added','smiles':line.split(' | ')[1].strip()};a['evidence'].append(ev(d,None,line,'S2'))
  if l in ['155577739','166496171','155577716','160296113']:
   ref=copies[l];a['additions']={'status':'added','iupac':ref['iupac'],'smiles':ref['smiles'],'aliases':['PubChem-'+l]}
 done(d,r,range(1,21),visual=[9,10],si=['S2'])

def paperg48():
 d,r=init('gspt1','48');rows=d['sources'][1]['pages'][0]['text'].splitlines();names={'30':'1-(1-Methyl-1H-indazol-3-yl)dihydropyrimidine-2,4(1H,3H)-dione','31':'1-(7-Amino-1-methyl-1H-indazol-3-yl)dihydropyrimidine-2,4(1H,3H)-dione','38':'1-(3-((4-(Morpholinomethyl)benzyl)oxy)phenyl)dihydropyrimidine-2,4(1H,3H)-dione','40':'1-(4-((4-(Morpholinomethyl)benzyl)oxy)phenyl)dihydropyrimidine-2,4(1H,3H)-dione'}
 def page(l):
  n=int(l)
  return 2 if n<7 else 7 if n==7 else 8 if n<=10 else 9 if n<=13 else 10 if n<=20 else 11 if n<=26 else 12 if n<=32 else 13 if n<=41 else 14 if n==42 else 15 if n<=46 else 16
 for c,a in zip(d['compounds'],r['identities']):
  l=c['label'];p=page(l);a['fields']['label']=a['fields']['name']='C';a['evidence']=[ev(d,p,d['sources'][0]['pages'][p-1]['text'])]
  if c['iupac']:a['fields']['iupac']='C'
  if c['smiles']:a['fields']['structure']='C'
  if l in names:
   row=next(z for z in rows if z.startswith(l+','));a['additions']={'status':'added','iupac':names[l],'smiles':row.split(',')[1]};a['evidence'].append(ev(d,None,row,'S1'))
  if l=='5':a['additions']={'status':'added','aliases':['CC-220'],'smiles':'O=C1CC[C@H](N2Cc3c(OCc4ccc(CN5CCOCC5)cc4)cccc3C2=O)C(=O)N1'}
  if l=='6':a['additions']={'status':'added','smiles':'O=C1CCC(N2Cc3cc(CNC(=O)Nc4ccc(C)c(Cl)c4)ccc3C2=O)C(=O)N1'}
  if int(l)>=7:
   row=next(z for z in rows if z.startswith(l+','));a['evidence'].append(ev(d,None,row.split(',')[0]+','+row.split(',')[1],'S1'))
 for l,name,sm in [('1','Thalidomide','O=C1CCC(N2C(=O)c3ccccc3C2=O)C(=O)N1'),('2','Lenalidomide','Nc1cccc2c1C(=O)N(C1CCC(=O)NC1=O)C2'),('3','Pomalidomide','Nc1cccc2c1C(=O)N(C1CCC(=O)NC1=O)C2=O'),('4','Avadomide','Cc1nc2cccc(N)c2c(=O)n1C1CCC(=O)NC1=O')]:r['new_compounds'].append({'status':'added','label':l,'name':name,'aliases':[],'role':'control','iupac':'','smiles':sm,'evidence':[dict(ev(d,2,d['sources'][0]['pages'][1]['text']),visual_locator='Figure 1 numbered structure')]})
 done(d,r,range(1,23),visual=[2,3,4,5],si=['S1'])

if __name__=='__main__':globals()['paper'+sys.argv[1]]()
