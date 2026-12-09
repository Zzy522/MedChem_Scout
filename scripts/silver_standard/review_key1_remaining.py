import sys,re
sys.path.insert(0,str(__import__('pathlib').Path(__file__).parent))
import reviewer as r

def start(target,paper):
 d=r.item(target,paper);v=r.blank(d,'source_review_1_remaining')
 v['coverage']['main_pages_read']=[p['page'] for p in d['sources'][0]['pages']]
 return d,v
def ev(d,page,quote,source='MAIN'):
 e=r.evidence(d,source,page,quote);assert e['quote_verified'],quote
 return e
def fields(row,values,evidence,reason=None):
 row['fields'].update(values);row['evidence']=evidence
 for k,v in row['fields'].items():
  if v=='H':row['human_reasons'][k]=(reason or {}).get(k,'现有文本不足以独立核实该字段，需人工核对原始图示。')
def finish(d,v):
 v['coverage']['gap_check_complete']=True;print(r.save(d,v))

def paper18():
 d,v=start('gspt1','18');v['coverage'].update(visual_pages=[5],identity_sources_read=['S1'])
 o=v['observations'][0]
 fields(o,{k:'C' for k in ('metric','value','unit','inequality','binding','target','system')},[ev(d,4,'A2 significantly degraded FLT3 protein in MV-4-11\ncells, with DC50 = 1.2 nM')])
 o['scope_status']='original_secondary_target_metric'
 o['missing_fields']={'time':'24 h','method':'Western blotting'}
 v['human_items'].append({'kind':'scope','observation_id':o['observation_id'],'reason':'该DC50属于当前研究FLT3次级靶点，原记录target正确，保留；正文GSPT1图5仅条带，无DC50或Dmax。'})
 for c,row in zip(d['compounds'],v['identities']):
  label=c['label']
  if label=='Gilteritinib':
   fields(row,{'label':'C','name':'C'},[ev(d,5,'Gilteritinib')]);continue
  page=9 if label in ['A1','A2','A3','A4','A5'] else 10
  txt=next(p['text'] for p in d['sources'][0]['pages'] if p['page']==page)
  token='('+label+')'; pos=txt.index(token)
  b=txt.rfind('3-(',0,pos)
  quote=txt[b:pos+len(token)] if b>=0 else token
  ee=[ev(d,page,quote)]
  if label=='A6':
   ee.insert(0,ev(d,9,'3-((4-(4-(4-(2-(2-(2,6-dioxopiperidin-3-yl)-1,3-dioxoisoindolin-5-\nyl)-2-azaspiro[3.3]heptan-6-yl)piperazin-1-yl)piperidin-1-yl)-3-\nmethoxyphenyl)amino)-6-ethyl-5-((tetrahydro-2H-pyran-4-yl)amino)'))
  vals={'label':'C','name':'C','iupac':'C','structure':'C'}
  if label in ['A3','B2']:vals['structure']='H'
  fields(row,vals,ee,{'structure':'文中命名为(3S)，合成前体文本出现R标记；需人工确认结构图立体标记与SMILES绝对构型。'})
 finish(d,v)

def paper27():
 d,v=start('gspt1','27');v['coverage'].update(visual_pages=[6,12],identity_sources_read=['S3'])
 for c,row in zip(d['compounds'],v['identities']):
  label=c['label'];vals={'label':'C','name':'C'}
  if label in ['MDEG-541','619']:
   s=d['sources'][3]['pages'][0]['text'];token='('+label+')';p=s.index(token)
   startpos=s.rfind('\n',0,p)+1
   ee=[ev(d,None,s[startpos:p+len(token)],'S3')]
   vals.update(iupac='C',structure='C')
   if label=='MDEG-541':
    vals['iupac']='H'
    ee.append(ev(d,12,'The correct structure of MDEG-541 is shown below.'))
   fields(row,vals,ee,{'iupac':'SI系统名为octyl，与更正图中8碳链及现有SMILES相符；2024更正文图下名称却印propyl，文字与结构存在冲突，需人工确认采用哪一名称。'})
  else:
   vals.update(aliases='C' if label=='Volasertib' else 'N')
   fields(row,vals,[ev(d,2,{'10058-F4':'10058-F4 (S7153)','Thalidomide':'Thalidomide','CC-885':'CC-885 (HY-101488)','CC-90009':'CC-90009 (207005)','Volasertib':'Volasertib (BI 6727)','ARV-771':'ARV-771','Bortezomib':'Bortezomib (5043140001)','MG132':'MG132 (M8699)'}[label])])
 v['gap_check_note']='正文涉及GSPT1/2条带及蛋白组学相对表达，无报告的DC50/Dmax；GI50不纳入。已检查所附2024结构更正。'
 finish(d,v)

def paper34():
 d,v=start('gspt1','34');v['coverage']['visual_pages']=[9,21]
 for c,row in zip(d['compounds'],v['identities']):
  label=c['label'];vals={'label':'C','name':'C'}
  if label=='CYRS381':
   vals['aliases']='C';ee=[ev(d,2,'CYRS381\n(previously known as SJ6986)')]
   row['additions']['structure']={'status':'H','reason':'正文图1A提供结构；原字段为空，需人工将含磺酰胺/邻苯二甲酰亚胺结构转为SMILES。','evidence':[ev(d,8,'A Chemical structure of\u00a0CYRS381.')]}
  elif label=='MRT-2359':ee=[ev(d,3,'MRT-\n2359 was synthesized')]
  elif label in ['Lenalidomide','Pomalidomide']:ee=[ev(d,12,'Lenalidomide and Pomalidomide')]
  else:ee=[ev(d,23,'etoposide or cisplatin')]
  fields(row,vals,ee)
 v['additions'].append({'labels':['CYRS381'],'field':'DC50','value':'10','unit':'nM','inequality':'=','target':'GSPT1','system':'HL-60 cells','time':'4 h','method':'JESS','evidence':[{'source':'MAIN','page':21,'quote':'Fig. 7D: DC50 = 10 nM (HL-60_4h)','quote_verified':False,'visual_verified':True,'file':d['sources'][0]['path']},ev(d,20,'GSPT1 degradation potency of\u00a0CYRS381 in\u00a0the\u00a0HL-60 cell line was\u00a0measured using JESS')],'status':'added'})
 v['new_compounds'].append({'labels':['CC-90009'],'label':'CC-90009','name':'CC-90009','aliases':[],'iupac':'','smiles':'','field':'identity','value':'CC-90009','unit':'','target':'GSPT1','system':'HiBiT-GSPT1 HEK293','time':'','method':'HiBiT assay','evidence':[ev(d,9,'CC-90009')],'status':'added','human_reasons':{'structure':'现有正文仅提供CYRS381结构图，CC-90009需额外身份结构支持。'}})
 finish(d,v)

def paper39():
 d,v=start('nlrp3','39');v['coverage'].update(visual_pages=[4],identity_sources_read=['S2'])
 for src,row in zip(d['observations'],v['observations']):
  q='(IC50: 0.23 nM)' if src['labels']==['4b'] else '(IC50: 0.39 nM)'
  fields(row,{k:'C' for k in r.FIELDS},[ev(d,3,q),ev(d,4,'Compound 4b inhibits NLRP3 inﬂammasome in macrophages.'),ev(d,8,'ELISA. IL-1β levels were measured in the cell supernatant')])
  row['fields']['unit']='H';row['human_reasons']['unit']='正文印nM，但图2剂量轴为μM且0.01 μM低点仍无50%抑制，图与文字存在数量级冲突；保留原数值不擅改。'
 for c,row in zip(d['compounds'],v['identities']):
  label=c['label']
  if label=='MCC950':fields(row,{'label':'C','name':'C'},[ev(d,3,'known NLRP3 inhibitor MCC950')]);continue
  page=5 if label in ['1b','2b'] else 6 if label in ['3b','4b','5b'] else 8 if label=='14b' else 7
  txt=next(p['text'] for p in d['sources'][0]['pages'] if p['page']==page);pos=txt.index('('+label+')');b=txt.rfind('Sodium',0,pos)
  quote=txt[b:pos+len(label)+2];line=next(x for x in d['sources'][2]['pages'][0]['text'].splitlines() if x.startswith(label+';'))
  vals={'label':'C','name':'C','iupac':'C','structure':'C'}
  if label=='7b':vals.update(name='H',iupac='H',structure='W')
  fields(row,vals,[ev(d,page,quote),ev(d,None,line,'S2')],{'name':'正文实验段名称误写cyclopentadienyl，而同文共同骨架、原料及作者CSV均为furan；需人工确认名称修订。','iupac':'正文命名与作者结构CSV不一致：cyclopentadienyl/furan。'})
 finish(d,v)

def paper49():
 d,v=start('gspt1','49');v['coverage']['identity_sources_read']=['S1']
 for src,row in zip(d['observations'],v['observations']):
  pg=4 if src['labels']==['16'] else 5
  txt=next(p['text'] for p in d['sources'][0]['pages'] if p['page']==pg)
  tab=txt[txt.index('Table '+('1.' if pg==4 else '2.')):]
  fields(row,{k:'C' for k in r.FIELDS},[ev(d,pg,tab)])
  if src['labels']==['16']:row['missing_fields']={}
 for c,row in zip(d['compounds'],v['identities']):
  lab=c['label'];vals={'label':'C','name':'C'}
  if lab in ['C','D','E']:
   pg=15 if lab=='C' else 16;s=next(p['text'] for p in d['sources'][1]['pages'] if p['page']==pg);p=s.index('('+lab+')');b=s.rfind('\n',0,p)
   quote=s[b+1:p+3];ee=[ev(d,pg,quote,'S1')];vals.update(iupac='C',structure='C')
  elif lab in ['16','17','18','19','20']:
   pg=10 if lab=='16' else 11;s=next(p['text'] for p in d['sources'][0]['pages'] if p['page']==pg)
   token='('+lab+')' if lab=='16' else '(PROTAC '+lab+')';p=s.index(token);b=s.rfind('\n2-(',0,p) if lab in ['16','19','20'] else s.rfind('\n'+('4-' if lab=='17' else '5-'),0,p)
   quote=s[b+1:p+len(token)];ee=[ev(d,pg,quote)];vals.update(iupac='C',structure='C')
  elif lab=='4':
   ee=[ev(d,6,'rac-Cemsidomide (4)'),ev(d,2,'cemsidomide (CFT7455)')];vals['aliases']='C'
  else:ee=[ev(d,2,'oxoisoindoline EM12')] if lab=='EM12' else [ev(d,5,'Cmpd 44b')]
  fields(row,vals,ee)
 for lab,field,value,unit,target,system,method,page in [
  ('Eragidomide','DC50','1.5','nM','GSPT1','Flp293T GSPT1 389–499-GFP reporter cells','Flow cytometry',4),
  ('Eragidomide','Dmax','65','%','GSPT1','Flp293T GSPT1 389–499-GFP reporter cells','Flow cytometry',4),
  ('44b','DC50','7.6','nM','BRD4','HEK293T BRD4-HiBiT knock-in cells','HiBiT',5),
  ('17','DC50','9.9','nM','BRD4','HEK293T BRD4-HiBiT knock-in cells','HiBiT',5),
  ('18','DC50','5.0','nM','BRD4','HEK293T BRD4-HiBiT knock-in cells','HiBiT',5),
  ('19','DC50','>1000','nM','BRD4','HEK293T BRD4-HiBiT knock-in cells','HiBiT',5),
  ('20','DC50','>1000','nM','BRD4','HEK293T BRD4-HiBiT knock-in cells','HiBiT',5)]:
  txt=next(p['text'] for p in d['sources'][0]['pages'] if p['page']==page);q=txt[txt.index('Table '+('1.' if page==4 else '2.')):]
  v['additions'].append({'labels':[lab],'field':field,'value':value,'unit':unit,'target':target,'system':system,'time':'5 h','method':method,'evidence':[ev(d,page,q)],'status':'added'})
 v['new_compounds'].append({'labels':['Eragidomide','CC-90009'],'label':'Eragidomide','name':'Eragidomide','aliases':['CC-90009'],'iupac':'','smiles':'','field':'identity','value':'Eragidomide','unit':'','target':'GSPT1','system':'Flp293T reporter','time':'5 h','method':'Flow cytometry','evidence':[ev(d,4,'eragidomide (CC-90009)')],'status':'added','human_reasons':{'structure':'正文方案3有结构，需人工转录SMILES。'}})
 finish(d,v)

def paper46():
 d,v=start('gspt1','46');v['coverage'].update(visual_pages=[3],identity_sources_read=['S1'])
 mapping={'2':13,'4':14,'5':16,'7':19,'8':21,'9':23,'11':26,'13':28,'14':29,'16':34}
 for c,row in zip(d['compounds'],v['identities']):
  lab=c['label'];vals={'label':'C','name':'C'}
  if lab in mapping:
   pg=mapping[lab];s=next(p['text'] for p in d['sources'][1]['pages'] if p['page']==pg);pos=s.index('('+lab+')');b=s.rfind('\n\n',0,pos);q=s[b+2:pos+len(lab)+2]
   ee=[ev(d,pg,q,'S1')];vals.update(iupac='C',structure='C')
  else:
   pg=2 if lab=='CC-885' else 4 if lab in ['pomalidomide','3'] else 5
   q='CC-885 (1)' if lab=='CC-885' else 'pomalidomide (3)' if pg==4 else 'dBRD9-A (15)' if lab=='dBRD9-A' else 'VZ185 (17)'
   ee=[ev(d,pg,q)];vals['aliases']='C'
  fields(row,vals,ee)
 v['human_items'].append({'kind':'duplicate_identity','compound_ids':[d['compounds'][2]['compound_id'],d['compounds'][14]['compound_id']],'reason':'pomalidomide与编号3为同一化合物，原始ID均保留。'})
 for lab,pg,name in [('6',19,'4-Amino-2-(2,6-dioxopiperidin-3-yl)-5-methoxyisoindoline-1,3-dione'),('10',24,'4-Amino-2-(2,6-dioxopiperidin-3-yl)-7-fluoroisoindoline-1,3-dione'),('12',27,'4-Amino-2-(2,6-dioxopiperidin-3-yl)-5-fluoroisoindoline-1,3-dione')]:
  p=next(p for p in d['sources'][1]['pages'] if p['page']==pg);idx=p['text'].index('('+lab+')');b=p['text'].rfind('\n\n',0,idx)
  q=p['text'][b+2:idx+len(lab)+2]
  v['new_compounds'].append({'labels':[lab],'label':lab,'name':name,'aliases':[],'iupac':name,'smiles':'','field':'identity','value':name,'unit':'','target':'CRBN neosubstrates','system':'','time':'','method':'','evidence':[ev(d,pg,q,'S1')],'status':'added','human_reasons':{'structure':'原记录缺失的最终取代类似物；结构需人工转录，未纳入SI活性值。'}})
 v['gap_check_note']='正文GSPT1仅Western blot定性/单点；未报告DC50或Dmax，正文IC50均为CRBN结合或靶点占有，不纳入本GSPT1指标范围。'
 finish(d,v)

def paper32():
 d,v=start('gspt1','32');v['coverage']['identity_sources_read']=['S1']
 fields(v['observations'][0],{k:'C' for k in r.FIELDS},[ev(d,6,'with a DC50 value\nof 19 nM'),ev(d,4,'GSPT1 in 22Rv1 cells\nafter treatment with the indicated concentrations of 7d for 6 h.')])
 for c,row in zip(d['compounds'],v['identities']):
  lab=c['label'];vals={'label':'C','name':'C'}
  if lab[0] in '678' and len(lab)==2:
   pg=10 if lab=='6a' else 11 if lab.startswith('6') else 12 if lab.startswith('7') else 13
   s=next(p['text'] for p in d['sources'][0]['pages'] if p['page']==pg);pos=s.index('('+lab+')');b=s.rfind('2-((5-((5-Bromo',0,pos)
   line=next(x for x in d['sources'][1]['pages'][0]['text'].splitlines() if x.startswith(lab+','));ee=[ev(d,pg,s[b:pos+4]),ev(d,None,line.split(',>')[0] if ',>' in line else line.split(',0.')[0],'S1')];vals.update(iupac='C',structure='C')
   if lab=='7d':vals['aliases']='C';ee.append(ev(d,1,'7d (XYD049)'))
  else:
   pg=1 if lab in ['1','4'] else 3 if lab=='3' else 6
   quote={'1':'1 (CC-90009)','3':'3 (Y06036)','4':'4 (pomalidomide)','5':'5 (dBET1)'}[lab]
   ee=[ev(d,pg,quote)];vals['aliases']='C'
  fields(row,vals,ee)
 v['gap_check_note']='正文唯一明确DC50为7d 19 nM（22Rv1，6h）。正文结合Kd不属GSPT1 DC50/Dmax范围，未补入。'
 finish(d,v)

def paper44():
 d,v=start('gspt1','44');v['coverage']['visual_pages']=[2,7]
 table=next(p['text'] for p in d['sources'][0]['pages'] if p['page']==5);table=table[table.index('Table 1'):table.index('Fig. 2.')]
 for src,row in zip(d['observations'],v['observations']):
  vals={k:'C' for k in r.FIELDS}
  for k in ['unit','time','method','system','target']:
   if not src.get(k):vals[k]='N'
  fields(row,vals,[ev(d,5,table),ev(d,7,'following a 6-h compound treatment.')])
  if not src.get('time'):row['missing_fields']['time']='6 h'
 for c,row in zip(d['compounds'],v['identities']):
  lab=c['label'];vals={'label':'C','name':'C'}
  if lab in ['2','2bis','3','4','5','6','2met']:
   pg=10 if lab=='2bis' else 11 if lab in ['2','3','4'] else 12
   s=next(p['text'] for p in d['sources'][0]['pages'] if p['page']==pg);pos=s.index('('+lab+')');b=s.rfind('4.1.2.',0,pos);q=s[b:pos+len(lab)+2]
   ee=[ev(d,pg,q)];vals.update(iupac='C',structure='C')
   if lab=='2bis':
    vals.update(iupac='H',structure='W');ee.append(ev(d,2,'(B) Coupling reaction\nresulting in 2bis.'))
   fields(row,vals,ee,{'iupac':'实验标题写propenamide，但方案1B结构与所用propanoate及分子式对应饱和propanamide，源内不一致。'})
  else:
   fields(row,vals,[ev(d,13,{'Retro-2.1':'Retro-2.1 was syn­\nthesized in-house','CC-885':'CC-885 (19966, Cayman)','MG-132':'MG-132 (10012628, Cayman)','pomalidomide':'pomalidomide (P0018, Sigma)','thalidomide-F':'thalidomide-F (BLD pharm, BD00862360)','bortezomib':'bortezomib (179324-69-7, TargetMol)'}[lab])])
 for lab,num in [('2','74'),('2bis','96'),('3','29')]:
  v['additions'].append({'labels':[lab],'field':'Dmax','value':num,'unit':'%','target':'GSPT1','system':'HeLa cells','time':'6 h','method':'Lumit assay','evidence':[ev(d,3,'74% (2), 96% (2bis) and 29% (3)')],'status':'added'})
 finish(d,v)

def paper21():
 d,v=start('gspt1','21');v['coverage']['visual_pages']=[3]
 txt=next(p['text'] for p in d['sources'][0]['pages'] if p['page']==3);tab=txt[txt.index('Table 1'):txt.index('Y. Wei et al.')]
 for src,row in zip(d['observations'],v['observations']):
  fields(row,{k:'C' for k in r.FIELDS},[ev(d,3,tab)] if src['field']=='DC50' else [ev(d,3,'(Dmax) of 81.65% was achieved at a concentration of 300 nM')])
 for c,row in zip(d['compounds'],v['identities']):
  lab=c['label'];vals={'label':'C','name':'C'}
  if lab=='2':fields(row,vals,[ev(d,1,'CC-90009 (2)')]);continue
  pg=7 if lab in ['9a','9b','9c','9d','9e','9f','9g'] else 9 if lab in ['9p','9q'] else 8
  s=next(p['text'] for p in d['sources'][0]['pages'] if p['page']==pg);token='(9 m)' if lab=='9m' else '('+lab+')';pos=s.index(token);b=s.rfind('6.1.3.',0,pos);q=s[b:pos+len(token)]
  vals.update(iupac='C' if c.get('iupac') else 'N',structure='C' if c.get('smiles') else 'N')
  if lab=='9c':vals.update(name='H',iupac='H',structure='W')
  fields(row,vals,[ev(d,pg,q),ev(d,3,'9c \nH \n-CH2CH2- \n4 \nCH2 \n3063') ] if lab=='9c' else [ev(d,pg,q)],{'name':'实验段命名propenamide，但表1为饱和CH2CH2且NMR/分子式也支持饱和链，来源文字与图表冲突。','iupac':'实验段名称误写不饱和propenamide，表1及谱学说明为饱和propanamide。'})
  if lab=='9m':row['additions']['iupac']={'value':c['name'],'evidence':[ev(d,pg,q)],'status':'added'}
  if lab in ['9j','9m']:row['additions']['structure']={'status':'H','reason':'正文表1与系统名可支持结构，原SMILES空，需人工转录后核验。','evidence':[ev(d,pg,q)]}
 v['gap_check_note']='18条DC50完整，对应表1逐行核实；9q Dmax81.65%为正文明确值，无其他明确DC50/Dmax遗漏。'
 finish(d,v)

def paper12():
 d,v=start('gspt1','12');v['coverage']['identity_sources_read']=['S2']
 for src,row in zip(d['observations'],v['observations']):
  vals={k:'C' for k in r.FIELDS}
  for k in ['system','time','method']:
   if not src.get(k):vals[k]='N'
  fields(row,vals,[ev(d,9,'MG-277, MG-278, and MG-279 achieve DC50 (concentration\nrequired to degrade 50% of protein) values of 1.1, 1.3, 1.8, and\n1.2 nM, respectively, in the RS4;11 cell line with 24 h treatment.'),ev(d,9,'MG-274 (DC50 = 2.3 μM) with no linker and MG-275 (DC50 =\n0.12 μM)')])
  row['missing_fields']['method']='Western blotting'
  if not src.get('system'):row['missing_fields'].update(system='RS4;11 cells',time='24 h')
 for c,row in zip(d['compounds'],v['identities']):
  lab=c['label'];vals={'label':'C','name':'C'}
  if c.get('smiles'):
   line=next(x for x in d['sources'][2]['pages'][0]['text'].splitlines() if x.startswith(lab+','));ee=[ev(d,None,','.join(line.split(',')[:2]),'S2')];vals['structure']='C'
   if c.get('iupac'):
    vals['iupac']='C'
    # Chemical names in the main paper support the author-supplied structures.
    ss=[]
    for p in d['sources'][0]['pages'][11:14]:
     token='('+lab+')'
     if token in p['text']:
      pos=p['text'].index(token);b=p['text'].rfind('\n(',0,pos);ss=[ev(d,p['page'],p['text'][b+1:pos+len(token)])];break
    ee+=ss
    if not ss:
     vals['iupac']='H'
   fields(row,vals,ee,{'iupac':'作者CSV可验证结构，但现有分页文本未找到该标签的完整系统名称，复杂螺环立体命名需人工逐位确认。'})
  else:
   pg=14 if lab=='SAR405838' else 2 if lab=='MD-222' else 7
   q='SAR405838 (MI-73301)' if lab=='SAR405838' else lab
   if lab=='SAR405838':vals['aliases']='C'
   fields(row,vals,[ev(d,pg,q)])
 v['gap_check_note']='正文六条DC50均核实；SI表S1不用于补充活性，正文未再明确报告额外数值DC50/Dmax。'
 finish(d,v)

if __name__=='__main__':globals()['paper'+sys.argv[1]]()
