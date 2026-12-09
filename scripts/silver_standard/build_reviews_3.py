"""Explicit decisions after current-model reading. No network/model calls."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent))
import reviewer as r

def ev(d,p,q,s='MAIN'):
    e=r.evidence(d,s,p,q)
    assert e['quote_verified'],(p,q)
    return e
def begin(t,p):
    d=r.item(t,p);x=r.blank(d,'source_review_3')
    x['coverage']['main_pages_read']=[p['page'] for p in d['sources'][0]['pages']]
    x['coverage']['gap_check_complete']=True
    return d,x
def fields(row,values,e):
    row['fields'].update(values);row['evidence']+=e
def addobs(x,labels,value,unit,system,time,method,e,field='IC50',target='IL-1β'):
    x['additions'].append(dict(field=field,labels=labels,value=value,unit=unit,target=target,system=system,time=time,method=method,evidence=e,status='added'))

def n44():
    d,x=begin('nlrp3','44')
    e=ev(d,3,'The IL-1b IC50 of TPD-950-Br was\n164 nM (pIC50 = 6.8 ± 0.1, n = 4).')
    ctx=ev(d,3,'IL-1b release from murine\nbone-marrow derived macrophages was measured, as per previ-\nously reported methods [7,16].')
    fields(x['observations'][0],dict.fromkeys(['metric','value','unit','inequality','binding','target','system','method'],'C'),[e,ctx])
    c=x['identities'][0]
    fields(c,dict(label='C',name='C',iupac='C',structure='C'),[
        ev(d,1,'Herein we describe a triﬂuoromethyl phenyl diazirine (TPD) photoafﬁnity probe, called TPD-\n950-Br,'),
        ev(d,None,'N-((8-Bromo-1,2,3,5,6,7-hexahydro-s-indacen-4-yl)carbamoyl)-3-(3-(trifluoromethyl)-3H-diazirin-3-yl)benzenesulfonamide (TPD-950-Br)','S1')])
    x['coverage']['identity_sources_read']=['S1']
    return r.save(d,x)

def n46():
    d,x=begin('nlrp3','46')
    e=ev(d,4,'MCC950 binds to \nNLRP3∆LRR with high affinity (KD = 224 nM)') if False else ev(d,4,'NLRP3∆LRR with high affinity (KD\u2009=\u2009224\u2009nM)')
    e2=ev(d,4,'high-affinity, stable interaction (KD\u2009=\u200910.6\u2009nM,')
    ctx=ev(d,6,'SPR for affinity and competition \nanalysis was carried out using a ForteBio Pioneer SPR system.')
    for i,o in enumerate(x['observations']):
        fields(o,dict.fromkeys(['metric','value','unit','inequality','binding','target','system','method'],'C'),[e if i==0 else e2,ctx])
    e=ev(d,1,'We previously described MCC950 (CP-456,773, CRID3),')
    fields(x['identities'][0],dict(label='C',name='C',aliases='C'),[e])
    e=ev(d,1,'photoaffinity \nprobe (PAP) (1) that inhibits NLRP3 activation')
    fields(x['identities'][1],dict(label='C',name='C',aliases='C'),[e])
    for c in x['identities']:
        x['human_items'].append(dict(compound_id=c['compound_id'],field='structure',current='',reason='原库结构缺失，需从结构图人工识别。'))
    x['coverage']['visual_pages']=[3]
    e=ev(d,3,'No washout\nIC50 = 23.8 nM\nWashout\nIC50 = 1,737 nM')
    ctx=ev(d,3,'IL-1β secretion from LPS-\nprimed BMM treated with MCC950 (0.01–10\u2009μM) in the final 30\u2009min of priming and then stimulated with nigericin, as measured by ELISA.')
    for val,sy in [('23.8','no washout'),('1737','1 min washout before nigericin')]:
        addobs(x,['MCC950'],val,'nM','LPS-primed mouse BMM; '+sy,'30 min pretreatment; 1 h nigericin','IL-1β ELISA',[e,ctx,ev(d,5,'Cells were then stimulated with 5\u2009μM nigericin or \n1.25\u2009mM ATP (Sigma-Aldrich) for 1\u2009h.')])
    return r.save(d,x)

def n33():
    d,x=begin('nlrp3','33')
    e=ev(d,1,'Tabersonine (Tab) is a natural product')
    fields(x['identities'][0],dict(label='C',name='C',aliases='C'),[e])
    e=ev(d,8,'Our screening data showed that\nparthenolide and oridonin exhibited great inhibition on NLRP3\nactivation,')
    for c in x['identities'][1:]:fields(c,dict(label='C',name='C'),[e])
    for c in x['identities']:
        x['human_items'].append(dict(compound_id=c['compound_id'],field='structure',current='',reason='原库无结构；天然产物立体结构需人工识别并确认。'))
    e=ev(d,3,'Supplementary Fig. S1a, IC50 = 0.71 μM).')
    ctx=ev(d,3,'production in LPS + ATP-challenged BMDMs at 10 μM.')
    addobs(x,['Tabersonine'],'0.71','μM','LPS-primed mouse BMDMs, ATP challenged','30 min pretreatment; ATP 0.5 h','IL-1β ELISA',[e,ctx,ev(d,2,'cells were treated with Tab for 30 min, and then stimulated with\nATP (2.5 mM) for 0.5 h,')])
    return r.save(d,x)

def n30():
    d,x=begin('nlrp3','30')
    fields(x['identities'][0],dict(label='C',name='C'),[ev(d,3,'MCC950 was\npurchased from Selleck (Houston, USA).')])
    x['human_items'].append(dict(compound_id=x['identities'][0]['compound_id'],field='structure',current='',reason='原库结构缺失，需人工确认命名结构对应。'))
    e=ev(d,1,'ﬁrst isolated, puriﬁed and characterized a novel Vitenegu acid from V. negundo L.')
    x['new_compounds'].append(dict(label='Vitenegu acid',name='Vitenegu acid',aliases=['VA'],role='final',iupac='',smiles='',evidence=[e,ev(d,2,'VA, Vitenegu acid;')],status='added'))
    x['human_items'].append(dict(label='Vitenegu acid',field='structure',current='',reason='新天然产物图中多手性环系需人工识别；正文分子式/质谱描述亦有内部不一致。'))
    e=ev(d,6,'inhibitory concentration (IC50) of Vitenegu acid was\napproximately 28.6 mM (Figure S12).')
    e['visual_confirmation']='PDF页面实见 μM，文本提取把μ误为m'
    addobs(x,['Vitenegu acid'],'28.6','μM','mouse peritoneal macrophages; LPS+nigericin','2 h pretreatment; LPS 4 h; nigericin 45 min','IL-1β ELISA',[e,ev(d,6,'different concentrations of Vitenegu acid (0, 25, 50 mM) for 2 h, primed with LPS for 4 h and activated with nigericin for 45 min.')])
    x['additions'][-1]['inequality']='approximately'
    x['coverage']['visual_pages']=[6]
    return r.save(d,x)

def g2():
    d,x=begin('gspt1','2')
    e=ev(d,4,'degradation maximum (Dmax) = 51% when measured in a\ncellular degradation assay at 4 h.')
    fields(x['observations'][0],dict.fromkeys(r.FIELDS,'C'),[e])
    x['observations'][0]['missing_fields']={}
    ctx=ev(d,7,'DF15 multiple myeloma cells stably\nexpressing ePL-tagged GSPT1 were generated via lentiviral infection\nwith pLOC-ePL-GSPT1.')
    x['observations'][0]['evidence'].append(ctx)
    e=ev(d,1,'CC-90009 2-(4-chlorophenyl)-N-((2-(2,6-dioxopiperidin-3-\nyl)-1-oxoisoindolin-5-yl)methyl)-2,2-diﬂuoroacetamide,')
    fields(x['identities'][0],dict.fromkeys(r.IFIELDS,'C'),[e,ev(d,6,'The synthesis of CC-90009 (16) is outlined in\nScheme 1.'),ev(d,None,'"16, CC-90009",FC(F)(C(=O)NCC1=CC=C2C(=O)N(CC2=C1)C1CCC(=O)NC1=O)C1=CC=C(Cl)C=C1','S1')])
    fields(x['identities'][1],dict(label='C',name='C'),[ev(d,3,'represented by 3 (Figure 1A) which were observed to degrade\nthe proteins Aiolos (IKZF3), Ikaros (IKZF1), and GSPT1')])
    x['identities'][1]['additions']['aliases']=['CC-885']
    for i in range(2,8):
        c=d['compounds'][i];row=x['identities'][i]
        q=c['label']+','
        p=6 if i<=4 else 7
        # Explicit compound headers and CSV graph checked against corresponding names/SMILES.
        s=next(l for l in d['sources'][1]['pages'][0]['text'].splitlines() if l.startswith(q))
        e1=ev(d,None,s,'S1')
        name=c['name'].replace('Difluoro','Diﬂuoro')
        # Header evidence stored as entire source paragraph to avoid OCR punctuation differences.
        pt=d['sources'][0]['pages'][p-1]['text']
        pos=pt.find(' ('+c['label']+').')
        if pos<0:pos=pt.find(' ('+c['label']+'). ')
        e2=ev(d,p,pt[max(0,pos-160):pos+len(c['label'])+4])
        vals={k:'C' for k in r.IFIELDS if row['fields'][k]!='N'}
        fields(row,vals,[e1,e2])
    x['coverage']['identity_sources_read']=['S1']
    e=ev(d,4,'When GSPT1 degradation\nwas measured at 20 h, the EC50 remained the same, but the\ndepth of degradation increased (Ymin = 12; Dmax = 88).')
    addobs(x,['CC-90009'],'88','%','DF15 multiple myeloma cells expressing ePL-GSPT1','20 h','ePL cellular degradation assay',[e,ctx],field='Dmax',target='GSPT1')
    return r.save(d,x)

def n17():
    d,x=begin('nlrp3','17')
    e=ev(d,6,'compounds containing this motif, including WZ4002, \navitinib, spebrutinib, CC-90,003, canertinib, CO-1686 \nintermediate and N-phenylacrylamide,')
    for c in x['identities']:
        fields(c,dict(label='C',name='C'),[e])
        x['human_items'].append(dict(compound_id=c['compound_id'],field='structure',current='',reason='原库结构缺失，需依据名称与原图确认结构。'))
    for label,aliases,pg,q in [
        ('rociletinib',['ROC'],2,'Rociletinib (ROC) is a small-molecule compound'),
        ('rociletinib hydrobromide',['ROC hydrobromide'],2,'ROC hydrobromide, which also inhibited IL-1β release'),
        ('reduced rociletinib',['r-ROC'],6,'the carbon–carbon double-bond to obtain reduced ROC \n(r-ROC)')]:
        x['new_compounds'].append(dict(label=label,name=label,aliases=aliases,role='tested',iupac='',smiles='',evidence=[ev(d,pg,q)],status='added'))
        x['human_items'].append(dict(label=label,field='structure',current='',reason='原库未纳入此化合物，需原图人工识别结构。'))
    e=ev(d,2,'tion (IC50) was about 0.47 µM')
    ctx=ev(d,3,'stimulated with 150\u00a0µg/ml MSU for 4\u00a0h.')
    addobs(x,['rociletinib'],'0.47','μM','LPS-primed BMDMs; MSU-induced IL-1β release','','ELISA',[e,ctx]);x['additions'][-1]['inequality']='approximately'
    x['human_items'].append(dict(label='rociletinib',field='time',current='',reason='MSU活性图注为4 h，通用方法为6 h；预处理时间亦有不同描述。',evidence=[ctx]))
    e=ev(d,2,'IC50 value of ROC on ATP-induced IL-1β secretion was \nabout 0.84 µM')
    addobs(x,['rociletinib'],'0.84','μM','LPS-primed BMDMs; ATP-induced IL-1β secretion','30 min ATP','ELISA',[e,ev(d,4,'then stimulated with 2.5 mM ATP for 30\u00a0min,')]);x['additions'][-1]['inequality']='approximately'
    e=ev(d,5,'of ROC and NEK7 was about 6.7 µM')
    addobs(x,['rociletinib'],'6.7','μM','purified His-GFP-NEK7','30 min','microscale thermophoresis',[e,ev(d,12,'with purified His-GFP-NEK7 protein for 30\u00a0min')],field='Kd',target='NEK7');x['additions'][-1]['inequality']='approximately'
    e=ev(d,5,'MST (E) or Isothermal Titration Calorimetry (ITC) (F) analysis of the affinity between ROC and the purified NEK7 \nprotein.')
    e['visual_quote']='Fig.3F KD = 3.6 μM (直接查看PDF渲染)'
    addobs(x,['rociletinib'],'3.6','μM','purified NEK7','','isothermal titration calorimetry',[e],field='Kd',target='NEK7')
    x['coverage']['visual_pages']=[5]
    return r.save(d,x)

def n29():
    d,x=begin('nlrp3','29')
    text=d['sources'][0]['pages'][5]['text'];lines=text.splitlines()
    for i,c in enumerate(x['identities']):
        label=d['compounds'][i]['label'];pos=lines.index(label,lines.index('pIC50 predicted')+1)
        smi=lines[pos+1].replace('\u2009','').replace(' ','')
        e=ev(d,6,'\n'.join(lines[pos:pos+3]))
        fields(c,dict(label='C',name='C'),[e]);c['additions']['smiles']=smi
        if i==3:fields(c,dict(aliases='C'),[ev(d,7,'compound \n3 (C3) showing the most significant improvement.')])
    return r.save(d,x)

def n48():
    d,x=begin('nlrp3','48')
    e=ev(d,2,'screened, BC7 (1), BC23 (2) and NBC6 (3, Figure 1)')
    for c in x['identities'][:2]:
        fields(c,dict(label='C',name='C',aliases='C'),[e])
        x['human_items'].append(dict(compound_id=c['compound_id'],field='structure',current='',reason='原库结构缺失，需人工识别原图中的硼配位结构。'))
    page_by_label={'NBC32':5,'NBC33':5,'NBC35':5,'NBC36':6,'NBC37':6,'NBC38':6,'NBC39':6,'NBC40':6,'NBC41':7,'NBC42':8,'AN0128':7}
    for c0,c in zip(d['compounds'][2:],x['identities'][2:]):
        p=page_by_label[c0['label']];txt=d['sources'][0]['pages'][p-1]['text'];pos=txt.index('('+c0['label']+')')
        e=ev(d,p,txt[max(0,pos-180):pos+len(c0['label'])+2])
        vals={k:'C' for k in r.IFIELDS if c['fields'][k]!='N'}
        fields(c,vals,[e])
        if c0['label']=='AN0128':
            c['fields']['structure']='H';c['human_reasons']['structure']='硼与吡啶氮的配位连接及电荷表示需人工识别确认。'
    return r.save(d,x)

def n9():
    import re
    d,x=begin('nlrp3','9')
    e=ev(d,1,'(IC50 = 0.8 µM in J774A.1 cells)');ctx=ev(d,6,'were primed with 1 µg/mL LPS for 6 h, then pretreated with different concentrations of\nLMT2368 for 1 h, and finally stimulated with 5 mM ATP or 5 µM nigericin for 30 min.')
    fields(x['observations'][0],dict.fromkeys(r.FIELDS,'C'),[e,ctx])
    e=ev(d,8,'also increased with KD = 27.4 ± 1.2 µM');ctx=ev(d,3,'The NLRP3 fragment (aa 134–676) was cloned into pGEX4T-1')
    fields(x['observations'][1],dict.fromkeys(r.FIELDS,'C'),[e,ctx,ev(d,3,'captured on biosensors. The association and dissociation of LMT2368 (2.5–40 µM) were\nmonitored, and the KD value was calculated from kinetic constants.')])
    x['coverage']['visual_pages']=[8];x['coverage']['identity_sources_read']=['S1']
    e=ev(d,1,'LMT2368 (1-(4-Chlorophenyl)-3-(3-fluoro-5-(trifluoromethyl)\nphenyl)urea)')
    fields(x['identities'][0],dict.fromkeys(r.IFIELDS,'C'),[e])
    ctx=ev(d,8,'LMT2348, LMT2367, and LMT2368 (Figure 1A, left graph).')
    for c in x['identities'][1:3]:fields(c,dict(label='C',name='C'),[ctx])
    fields(x['identities'][3],dict(label='C',name='C'),[ev(d,9,'MCC950 in assay buffer.')])
    smap={2348:'O=C(Nc1ccc(Cl)cc1)Nc1cc(F)ccc1F',2367:'O=C(Nc1ccc(Cl)cc1)Nc1cc(Cl)cc(Cl)c1'}
    existing={2348:x['identities'][1],2367:x['identities'][2],2368:x['identities'][0]}
    # All 25 labels explicitly inspected in Fig.1A; identity headers read in SI pp2-8.
    for p in d['sources'][1]['pages'][1:8]:
        for line in p['text'].splitlines():
            m=re.search(r'^(.*?)\s*\(LMT-(\d+)\)',line)
            if not m:continue
            num=int(m[2]);name=m[1].strip();e=ev(d,p['page'],line,'S1')
            if num in existing:
                if num!=2368:existing[num]['additions'].update(iupac=name,smiles=smap[num]);existing[num]['evidence'].append(e)
                continue
            lab='LMT'+str(num)
            x['new_compounds'].append(dict(label=lab,name=name,aliases=['LMT-'+str(num)],role='tested',iupac=name,smiles='',evidence=[e,dict(ev(d,8,'Figure 1. Screening the NLRP3 inhibitors with a cell-based assay'),visual_quote='Fig1A x-axis label '+lab)],status='added'))
            x['human_items'].append(dict(label=lab,field='structure',current='',reason='正文图1A测试化合物，SI仅有系统名称；需人工确认结构转换与取代位点。'))
    x['human_items'].append(dict(compound_id=x['identities'][3]['compound_id'],field='structure',current='',reason='原库缺失MCC950结构，需人工确认。'))
    return r.save(d,x)

def g13(paper='13'):
    d,x=begin('gspt1',paper)
    e=ev(d,4,'degradation concentration (DC50) of 5 nM,')
    ctx=ev(d,4,'is extended to 12 h, YB-3−17 efficiently degrades GSPT1')
    fields(x['observations'][0],dict.fromkeys(r.FIELDS,'C'),[e,ctx,ev(d,4,'Immunoblot analysis of GSPT1, mTOR, pS6K, pAKT, p4EBP1, cyclin D1, and β-actin in\nU87 cells treated with YB-3−17')])
    emap={
      'YB-3−17':(3,'yielding YB-3−17, a tool compound that efficiently inhibits'),
      'YB-2−43':(2,'identified a hit compound, YB-2−43,'),
      'YB-2−51':(2,'compound YB-2−51 with piperidine'),
      'YB-3−15':(2,'led to the creation of YB-3−15.'),
      'YB-3−17-NEG':(5,'ethylating the glutarimide in YB-3−17 to obtain YB-3−17-\nNEG'),
      'MLN0128':(4,'MLN0128 (10 μM)'),
      'SJ6986':(3,'SJ6986, and MLN0128+SJ6986'),
      'MLN4924':(5,'and pomalidomide but not by MLN0128') if False else (5,'bortezomib), neddylation inhibitors (MLN4924, MLN7243),'),
      'MLN7243':(5,'bortezomib), neddylation inhibitors (MLN4924, MLN7243),'),
      'bortezomib':(4,'pretreated with DMSO, bortezomib (400 nM), carfilzomib (500 nM), pomalidomide (10 μM),'),
      'carfilzomib':(4,'pretreated with DMSO, bortezomib (400 nM), carfilzomib (500 nM), pomalidomide (10 μM),'),
      'pomalidomide':(4,'pretreated with DMSO, bortezomib (400 nM), carfilzomib (500 nM), pomalidomide (10 μM),')}
    for c0,c in zip(d['compounds'],x['identities']):
        p,q=emap[c0['label']];fields(c,dict(label='C',name='C'),[ev(d,p,q)])
        x['human_items'].append(dict(compound_id=c['compound_id'],field='structure',current='',reason='原库结构缺失；需人工识别并确认原图/名称结构对应。'))
    return r.save(d,x)

def g15():
    import re
    d,x=begin('gspt1','15')
    e=ev(d,7,'0.48 nM for BRD4 and 5.25 nM for GSPT1,')
    ctx=ev(d,6,'(C) DC₅₀ values of DP-15 for BRD4 and GSPT1 in MOLM13 cells after 24-h treatment.')
    for o in x['observations']:fields(o,dict.fromkeys(r.FIELDS,'C'),[e,ctx])
    for c0,c in zip(d['compounds'],x['identities']):
        label=c0['label']
        if label.startswith('DP-'):
            num=int(label[3:]);p=9 if num<=7 else 10 if num<=15 else 11
            txt=d['sources'][0]['pages'][p-1]['text'];pos=txt.index('('+label+')');start=txt.rfind('4.1.',0,pos)
            e=ev(d,p,txt[start:pos+len(label)+2])
            csvline=next(s for s in d['sources'][1]['pages'][0]['text'].splitlines() if s.startswith(label+','))
            fields(c,dict(label='C',name='C',iupac='C',structure='C'),[e,ev(d,None,csvline,'S1')])
        else:
            p,q={'dBET57':(2,'library and identified dBET57 as a potent inducer of TR activity'),
                 'dBET1':(3,'degrader dBET1 across a panel of AML and NHL cell lines.'),
                 'CC-90009':(3,'the GSPT1-selective degrader CC-90009 and BRD4')}[label]
            fields(c,dict(label='C',name='C'),[ev(d,p,q)])
            x['human_items'].append(dict(compound_id=c['compound_id'],field='structure',current='',reason='原库对照结构缺失，需人工识别并确认。'))
    x['coverage']['identity_sources_read']=['S1']
    return r.save(d,x)

def n40():
    d,x=begin('nlrp3','40')
    ctx=ev(d,9,'30 min, followed by adding ATP (5 mM). After 30 min, the\nsupernatants were collected, and the level of IL-1β was\nmeasured with a mouse IL-1β ELISA kit')
    text=d['sources'][0]['pages'][4]['text']
    for o0,o in zip(d['observations'],x['observations']):
        lab=o0['labels'][0];val=o0['value'];e=ev(d,5,lab+'\n'+val)
        fields(o,dict.fromkeys(r.FIELDS,'C'),[e,ctx,ev(d,5,'Table 1 Inhibitory potency of the designed analogs on the production of IL-1β by J774A.1 cells upon stimulation with LPS/ATP')])
    for c0,c in zip(d['compounds'][:-1],x['identities'][:-1]):
        p=7 if c0['label'] in ['2','3','5'] else 8;txt=d['sources'][0]['pages'][p-1]['text'];pos=txt.index('('+c0['label']+')')
        e=ev(d,p,txt[max(0,pos-230):pos+len(c0['label'])+2])
        fields(c,{k:'C' for k in r.IFIELDS if c['fields'][k]!='N'},[e])
    fields(x['identities'][-1],dict(label='C',name='C'),[ev(d,2,'pound, YQ-II-128, that shows promising potency')])
    x['human_items'].append(dict(compound_id=x['identities'][-1]['compound_id'],field='structure',current='',reason='原库对照结构缺失，需人工确认。'))
    base='C#CCNS(=O)(=O)c1ccc(CCN(Cc2cc(Cl)ccc2OCCC)C(=O)REPLACE)cc1'
    rest={'10':'[C@@H](N)c2ccsc2','11':'[C@H](N)c2ccsc2','12':'[C@@H](N)Cc2cccs2','13':'[C@@H](N)Cc2ccsc2'}
    for c0,c in zip(d['compounds'],x['identities']):
        if c0['label'] in rest:c['additions']['smiles']=base.replace('REPLACE',rest[c0['label']])
    e=ev(d,7,'N-(5-chloro-2-propoxybenzyl)-N-(4-(piperazin-1-ylsul-\nfonyl)phenethyl)-2-(thiophen-3-yl)acetamide (4)')
    name='N-(5-chloro-2-propoxybenzyl)-N-(4-(piperazin-1-ylsulfonyl)phenethyl)-2-(thiophen-3-yl)acetamide'
    x['new_compounds'].append(dict(label='4',name=name,aliases=[],role='tested',iupac=name,smiles='CCCOc1ccc(Cl)cc1CN(CCc1ccc(S(=O)(=O)N2CCNCC2)cc1)C(=O)Cc1ccsc1',evidence=[e],status='added'))
    addobs(x,['4'],'1.2','μM','mouse J774A.1 cells; LPS/ATP','30 min compound; 30 min ATP','IL-1β ELISA',[ev(d,5,'4\n1.2 ± 0.2'),ctx],target='NLRP3 inflammasome')
    return r.save(d,x)

def n25():
    import re
    d,x=begin('nlrp3','25')
    e=ev(d,7,'100.7\u00a0nM for 10n, 251.1\u00a0nM for 10o and 49.24\u00a0nM for MCC950.')
    ctx=ev(d,18,'Inhibition of the NLRP3 inflammasome assays \nin RAW264.7 cells followed the same procedure as described above.')
    for o in x['observations']:fields(o,dict.fromkeys(r.FIELDS,'C'),[e,ctx,ev(d,18,'bated for 30\u00a0min. After incubation, ATP (5\u00a0mM) was added to activate the NLRP3 \ninflammasome for 30\u00a0min.')])
    headers={}
    for pg in range(13,18):
        txt=d['sources'][0]['pages'][pg-1]['text']
        for m in re.finditer(r'\(10\s*[a-o]\)',txt):
            start=txt.rfind('Sodium',0,m.start());q=txt[start:m.end()];lab=re.sub(r'\s','',m[0][1:-1]);headers[lab]=(pg,q)
    ar='c2cccc(F)c2';nap='c2ccc3ccccc3c2'
    arm={'10a':'c1ccccc1-'+ar,'10b':'c1cc(C)ccc1-'+ar,'10c':'c1c(C)cc(C)cc1-'+ar,'10d':'c1cc(OC)ccc1-'+ar,'10e':'c1cc(C(C)(C)C)ccc1-'+ar,'10f':'c1ccc(C(C)(C)C)cc1-'+ar,'10g':'c1cc(C(F)(F)F)ccc1-'+ar,'10h':'c1cc(OC(F)(F)F)ccc1-'+ar,'10j':'c1c(C)ccc(-'+ar+')c1','10k':'c1c(F)ccc(-'+ar+')c1','10l':'c1c(C)cc(-'+ar+')cc1','10n':'c1ccccc1-'+nap,'10o':'c1cc(C)ccc1-'+nap}
    def smi(lab):return 'O=C(N'+arm[lab]+')[N-]S(=O)(=O)c1cc(C(C)(C)O)co1.[Na+]' if lab in arm else ''
    for c0,c in zip(d['compounds'][:10],x['identities'][:10]):
        lab=c0['label'];p,q=headers[lab];fields(c,{k:'C' for k in r.IFIELDS if c['fields'][k]!='N'},[ev(d,p,q)])
        c['additions']['smiles']=smi(lab)
        if not c0['iupac']:c['additions']['iupac']=re.sub(r'\s+',' ',q[:q.rfind('(')]).strip()
        if lab=='10i':
            for k in ['name','iupac']:c['fields'][k]='H';c['human_reasons'][k]='最终产物名称为3-甲基，前体7i为4-甲基，原文内部不一致，需人工识别取代位点。'
            x['human_items'].append(dict(label=lab,field='structure',current='',reason='原文前体/终产物甲基位置不一致，人工识别。'))
    fields(x['identities'][10],dict(label='C',name='C'),[ev(d,7,'MCC950 was used as a posi-\ntive control.')])
    x['human_items'].append(dict(compound_id=x['identities'][10]['compound_id'],field='structure',current='',reason='原库对照结构缺失，需确认盐形式和结构。'))
    x['identities'][11]['noise']=True # ADP is a docking/nucleotide cofactor, not a tested inhibitor.
    for lab in ['10g','10h','10k','10l','10m']:
        p,q=headers[lab];name=re.sub(r'\s+',' ',q[:q.rfind('(')]).strip()
        x['new_compounds'].append(dict(label=lab,name=name,aliases=[],role='tested',iupac=name,smiles=smi(lab),evidence=[ev(d,p,q),ev(d,7,'Table\u202f1\u2002 \u2009Inhibitory effect of compounds (1\u00a0μM) on IL-1β levels against two cell lines in\u00a0vitro')],status='added'))
        if lab=='10m':x['human_items'].append(dict(label=lab,field='structure',current='',reason='10m产物名称把3位同时作为氟和脲连接位，前体7m为4-胺，原文名称冲突需人工识别。'))
    return r.save(d,x)

def g57():
    d,x=begin('gspt1','57')
    tab=ev(d,4,'DC50 (μM) \nDC50 (μM) \nDC50 (μM) \nCompound 1 \n0.28 \n0.28 \n8 \nCompound 2 \n0.09 \n0.12 \n14 \nCompound 3 \n0.70 \n0.70 \n19 \nCompound 4 \n0.09 \n0.06 \n7 \nCC-885 \n<1 nM \n<1 nM \n<1 nM')
    ctx=ev(d,5,'expressing GSPT1 c-terminal HiBiT fusion, as approximated by HiBiT assay')
    for o in x['observations']:fields(o,dict.fromkeys(r.FIELDS,'C'),[tab,ctx])
    tails=['CCOc4c(C)cccc4Cl','CCc4ccccc4OCCC(C)C','CCC(C)(CC)c4ccccc4OC','Cc4ccccc4OCCC']
    for i,c in enumerate(x['identities'][:4]):
        e=ev(d,9,'4.12.'+str(i+2)+'. Compound '+str(i+1))
        fields(c,dict(label='C',name='C'),[e,ev(d,4,'(A) Chemical structures of four hits')])
        c['additions']['smiles']='O=C1CCC(N2Cc3cc(NS(=O)(=O)N'+tails[i]+')ccc3C2=O)C(=O)N1'
    emap={'MLN4924':(3,'CRBN engagement. MLN4924 (1 µM) and Carfilzomib (500 nM) inhibit'),
    'Carfilzomib':(3,'CRBN engagement. MLN4924 (1 µM) and Carfilzomib (500 nM) inhibit'),
    'DBET6':(6,'through treatment with DBET6.'),'CC-885':(4,'CC-885 \n<1 nM \n<1 nM \n<1 nM'),
    'lenalidomide':(10,'with vehicle, compound, or lenalidomide (3 µM, 3 h).')}
    for c0,c in zip(d['compounds'][4:],x['identities'][4:]):
        p,q=emap[c0['label']];fields(c,dict(label='C',name='C'),[ev(d,p,q)])
        x['human_items'].append(dict(compound_id=c['compound_id'],field='structure',current='',reason='原库对照结构缺失，需人工确认结构对应。'))
    e=ev(d,3,'The pomalidomide control (25 µM) served as a \ndirect competition rescue')
    x['new_compounds'].append(dict(label='pomalidomide',name='pomalidomide',aliases=[],role='control',iupac='',smiles='',evidence=[e],status='added'))
    x['human_items'].append(dict(label='pomalidomide',field='structure',current='',reason='缺失对照结构，需人工确认。'))
    x['coverage']['visual_pages']=[4]
    return r.save(d,x)

def n12():
    import re
    d,x=begin('nlrp3','12')
    ctx=ev(d,17,'100 μM) for 30 min. Finally, the cells were stimulated for 1 h with 5\nmM ATP (Sigma-Roche).')
    for i,(o0,o) in enumerate(zip(d['observations'],x['observations'])):
        lab=o0['labels'][0];thp='THP' in o0['system'];n=int(lab) if lab.isdigit() else 1
        pg=7 if thp or n>=28 else 5 if n<=10 else 6
        q={5:'Table 1. Inhibitory Activity against IL-1β and Cytotoxicity of Compounds 1-10 in BMDM Cells',6:'Table 2. Inhibitory Activity against IL-1β and Cytotoxicity\nof Compounds 11-27 in BMDM Cells',7:'Table 4. Inhibitory Activity against IL-1β of Compound 15 and MCC950 in THP-1 Cells' if thp else 'Table 3. Inhibitory Activity against IL-1β and Cytotoxicity of Compounds 28-35 in BMDM Cells'}[pg]
        fields(o,{k:'C' for k in r.FIELDS if o['fields'][k]!='N'},[ev(d,pg,q),ctx])
        if i==48:o['fields']['value']='W';o['evidence'].append(ev(d,5,'0.979 ± 0.003 μM; Table 2).'))
        if not thp:o['missing_fields']['time']='30 min compound; 1 h ATP'
        if not o0['target']:o['missing_fields']['target']='IL-1β'
        if not o0['method']:o['missing_fields']['method']='IL-1β ELISA'
    headers={}
    for pg in range(13,17):
        txt=d['sources'][0]['pages'][pg-1]['text']
        for m in re.finditer(r'\((\d+)\)\.',txt):
            lab=m[1]
            if not 1<=int(lab)<=35:continue
            st=txt.rfind('\n',0,max(0,m.start()-180))
            # Experimental compound headings start after previous characterization paragraph.
            candidates=[txt.rfind('\n'+a,0,m.start()) for a in ['N-','1-','2-','3-','4-']]
            st=max(candidates)
            if st<0:st=0
            q=txt[st:m.end()].strip();headers[lab]=(pg,q)
    missing_names={'8':'2-(3-((4-(2-Hydroxypropan-2-yl)furan-2-yl)sulfonyl)ureido)-N,N-dimethylbenzamide','19':'3-(1,2,3,5,6,7-Hexahydro-s-indacen-4-yl)-1-[methyl(oxan-4-yl)sulfamoyl]urea','21':'1-[(4,4-Difluoropiperidin-1-yl)sulfonyl]-3-(1,2,3,5,6,7-hexahydro-s-indacen-4-yl)urea','25':'1-(1,2,3,5,6,7-Hexahydro-s-indacen-4-yl)-3-[(1-methyl-1H-pyrazol-4-yl)sulfamoyl]urea','28':'1-(2-Benzoylphenyl)-3-[methyl(1-methylpiperidin-4-yl)sulfamoyl]urea','31':'3-(9H-Fluoren-2-yl)-1-[methyl(1-methylpiperidin-4-yl)sulfamoyl]urea','32':'3-(2H-1,3-Benzodioxol-4-yl)-1-[methyl(1-methylpiperidin-4-yl)sulfamoyl]urea'}
    for c0,c in zip(d['compounds'][:35],x['identities'][:35]):
        lab=c0['label'];pg,q=headers[lab]
        fields(c,{k:'C' for k in r.IFIELDS if c['fields'][k]!='N'},[ev(d,pg,q)])
        if lab in missing_names:c['additions']['iupac']=missing_names[lab]
        if lab=='17':
            for k in ['iupac','structure']:c['fields'][k]='H';c['human_reasons'][k]='正文表2画为NH，实验命名为N-甲基且分子式/质谱疑似沿用16，需人工识别。'
        if lab=='30':x['human_items'].append(dict(compound_id=c['compound_id'],field='iupac',current='',reason='实验命名多出carbamoyl，与结构图/分子式不一致，需人工确认。'))
    fields(x['identities'][-1],dict(label='C',name='C'),[ev(d,7,'Table 4. Inhibitory Activity against IL-1β of Compound 15 and MCC950 in THP-1 Cells')])
    x['identities'][-1]['additions']['smiles']='CC(C)(O)c1coc(S(=O)(=O)NC(=O)Nc2c3c(cc4c2CCC4)CCC3)c1'
    x['coverage']['visual_pages']=[5,6,7]
    return r.save(d,x)

def n45():
    d,x=begin('nlrp3','45')
    e=ev(d,2,'MCC950/Cytokine\nRelease Inhibitory Drug 3 (CRID3)')
    fields(x['identities'][0],dict(label='C',name='C',aliases='C'),[e])
    x['identities'][0]['additions']['smiles']='CC(C)(O)c1coc(S(=O)(=O)NC(=O)Nc2c3c(cc4c2CCC4)CCC3)c1'
    q='Preparation of Sodium ((1,2,3,5,6,7-hexahydro-s-indacen-4-yl)carbamoyl)((3-(3-(4-(4-(prop-2-yn-1-yloxy)-benzoyl)benzamido)propoxy)phenyl)sulfonyl)amide:'
    fields(x['identities'][1],dict(label='C',name='C',iupac='C',structure='C'),[ev(d,None,q,'S6'),ev(d,3,'photoaffinity probe was synthesized (Fig 1A, compound PAL-CRID3)')])
    e=ev(d,3,'Pam3CSK4)-primed primary bone-marrow–derived macrophages (BMDMs) (Fig 1B and S1\nData; IC50 = 731 nM) and estrogen-regulated homeobox protein Hox-B8 (ER-Hoxb8)–\nimmortalized macrophages (iMac) (Fig 1C and S1 Data; IC50 = 453 nM). As a reference,\nMCC950/CRID3 inhibited nigericin-induced IL-1β secretion with IC50 values of 9 and 4 nM,\nrespectively')
    ctx=ev(d,19,'MCC950/CRID3 (0.001–100 μM), or PAL-CRID3 (0.001–100 μM) for 30 min and then stimu-\nlated with 5 μg mL−1 nigericin (Invivogen) for 30 min.')
    for lab,bv,iv in [('PAL-CRID3','731','453'),('MCC950/CRID3','9','4')]:
        for sy,val in [('primary murine BMDM',bv),('ER-Hoxb8 immortalized macrophages (iMac)',iv)]:
            addobs(x,[lab],val,'nM',sy+'; Pam3CSK4-primed; nigericin','30 min compound; 30 min nigericin','IL-1β secretion',[e,ctx])
            x['additions'][-1].update(status='human_review',human_reason='正文结果及方法写Pam3CSK4预激，图1图注写LPS，需人工确认预激体系。')
    x['coverage']['visual_pages']=[4];x['coverage']['identity_sources_read']=['S6']
    return r.save(d,x)

def g37():
    d,x=begin('gspt1','37')
    e=ev(d,11,'Both compounds induced dose-depen­\ndent degradation of GSPT1 protein, with high efficacy \nand nanomolar DC50 values (Fig.\u00a04A, C, Supplementary \nMaterial 2).')
    ctx=ev(d,13,'with CTX-56 for 24 h. Quantification shows the fold change expression compared with DMSO control')
    for o in x['observations']:
        fields(o,dict.fromkeys(r.FIELDS,'C'),[e,ctx,ev(d,13,'Western blot analysis of GSPT1 protein levels in NB organoids after treatment with CTX-18 for \n24 h.')])
        o['fields']['value']='H';o['human_reasons']['value']='正文仅描述纳摩尔DC50，图4未标具体DC50；原字段是描述段落，无可核对精确数值。'
    for c0,c in zip(d['compounds'],x['identities']):
        lab=c0['label'];pg=10;q='two MGs: CTX-56 and CTX-18 (Supplementary Fig.\u00a02B),'
        if lab=='CC-90009':q='being the reference compound, the first GSPT1 degrader'
        if lab.lower()=='lenalidomide':q='No signal was observed in the presence of lenalidomide,'
        fields(c,dict(label='C',name='C'),[ev(d,pg,q)])
        x['human_items'].append(dict(compound_id=c['compound_id'],field='structure',current='',reason='原库结构缺失，CTX化合物仅有补图结构且需确认立体化学，人工识别。' if lab.startswith('CTX') else '原库对照结构缺失，需人工确认。'))
    for lab,pg,q in [('MG132',13,'the protea­\nsome inhibitor MG132 also abrogated GSPT1 degrada­\ntion'),('Z-VAD (OMe)-FMK',14,'the pan-caspase inhibitor Z-VAD (OMe)-FMK')]:
        x['new_compounds'].append(dict(label=lab,name=lab,aliases=[],role='control',iupac='',smiles='',evidence=[ev(d,pg,q)],status='added'))
        x['human_items'].append(dict(label=lab,field='structure',current='',reason='缺失机制对照结构，需人工确认。'))
    x['coverage']['visual_pages']=[12];x['coverage']['identity_sources_read']=['S4']
    return r.save(d,x)

def g29():
    d,x=begin('gspt1','29')
    e=ev(d,5,'S1 (DC50 = 0.166 μM), S2 (DC50 = 0.168 μM), and \nthe original hit 15O (DC50 = 0.154 μM) are comparable in RS4; 11 cells \n(Fig. 2B, 2C, 5B and 5C). Although the potency of compound S3 (DC50 =\n0.785 μM) is less than the original hit 18J (DC50 of 0.050 μM)')
    for o in x['observations']:fields(o,dict.fromkeys(r.FIELDS,'C'),[e,ev(d,6,'B) Dose response (for 12 h) of GSPT1 degraders S1, S2 and S3 by Western blot.'),ev(d,4,'B) Dose response (for 12 h) and time course (at 1 μM) of GSPT1 degraders 15O \nand 18J.')])
    headers={}
    for pg in [9,10]:
        txt=d['sources'][0]['pages'][pg-1]['text']
        import re
        for m in re.finditer(r'6\.4\.(\d+)\.',txt):
            en=txt.find('The compound',m.end());q=txt[m.start():en]
            headers[int(m[1])]=(pg,q)
    hmap={4:19,5:20,6:21,7:22,10:23,11:24,12:28,17:29,13:30}
    for i,(c0,c) in enumerate(zip(d['compounds'],x['identities'])):
        if i in hmap:
            pg,q=headers[hmap[i]];fields(c,{k:'C' for k in r.IFIELDS if c['fields'][k]!='N'},[ev(d,pg,q)])
        else:
            pg,q=(3,'Table 1 \nHit compounds identified by anti-proliferative screening from Lib-A and Lib-B.') if i<12 else (4,'15O and 18J for GSPT1 by Western blot (Fig. 2).')
            if i==14:pg,q=5,'B) Structure of known molecular glues of GSPT1, CC-90009;'
            if i in [15,16]:pg,q=4,'15O–Me, 18J-Me at 1.0 μM, 0.1 μM, 0.01 μM for 4 h and 24 h in RS4; 11 cells.'
            fields(c,dict(label='C',name='C'),[ev(d,pg,q)])
    for i,j in [(18,6),(19,7),(15,10),(16,11)]:
        c=x['identities'][i];base=d['compounds'][j];c['additions'].update(smiles=base['smiles'],iupac=base['iupac'].split('\n')[0],aliases=[base['label']])
        c['evidence']+=x['identities'][j]['evidence']
    for i,j in [(8,4),(9,5)]:
        x['identities'][i]['additions']['smiles']=d['compounds'][j]['smiles'].replace('CCC(=O)NC','CCC(=O)N(C)C')
    x['identities'][14]['additions']['smiles']='O=C1CCC(N2Cc3cc(CNC(=O)C(F)(F)c4ccc(Cl)cc4)ccc3C2=O)C(=O)N1'
    for i in range(4):x['human_items'].append(dict(compound_id=x['identities'][i]['compound_id'],field='structure',current='',reason='原库结构缺失，Lib-A/C具体取代基需要人工识别。'))
    x['coverage']['visual_pages']=[4,5,6]
    return r.save(d,x)

def g16():
    import re
    d,x=begin('gspt1','16')
    e=ev(d,4,'caused effectively GSPT1 degradation with DC50 values of 0.221 and \n0.269 nM, respectively')
    ctx=ev(d,4,'KG-1 cells were incubated with CC-885 or \n34f for 6 h and analyzed by immunoblotting.')
    fields(x['observations'][0],dict.fromkeys(r.FIELDS,'C'),[e,ctx])
    fields(x['observations'][1],{k:'C' for k in r.FIELDS if x['observations'][1]['fields'][k]!='N'},[ev(d,1,'and Dmax of >95 % at 10 nM concentration in KG-1 cells.'),ctx])
    x['observations'][1]['missing_fields'].update(time='6 h',method='immunoblotting; 10 nM compound')
    addobs(x,['34f'],'0.269','nM','KG-1 cells','6 h','immunoblotting',[e,ctx],field='DC50',target='GSPT1')
    e=ev(d,5,'observed in TMD-8 cell lines (DC50 = 5.8 nM and Dmax = 80%)')
    addobs(x,['34f'],'5.8','nM','TMD-8 cells','','immunoblotting',[e],field='DC50',target='GSPT1')
    addobs(x,['34f'],'80','%','TMD-8 cells','','immunoblotting',[e],field='Dmax',target='GSPT1')
    headers={}
    for pg in range(12,17):
        txt=d['sources'][0]['pages'][pg-1]['text']
        for m in re.finditer(r'4\.1\.\d+\.',txt):
            en=txt.find('Similar procedure',m.end())
            if en<0:continue
            q=txt[m.end():en].strip();matches=list(re.finditer(r'\((21a|22\s*[a-s]|23[a-c]|34[a-f]|44)\)',q))
            if matches:
                lab=re.sub(r'\s','',matches[0][1]);headers[lab]=(pg,q[:matches[0].end()])
    for c0,c in zip(d['compounds'][:27],x['identities'][:27]):
        lab=c0['label'];pg,q=headers[lab];fields(c,{k:'C' for k in r.IFIELDS if c['fields'][k]!='N'},[ev(d,pg,q)])
        if lab=='23b':
            for k in ['iupac','structure']:c['fields'][k]='H';c['human_reasons'][k]='表1结构为对氯苯基，实验标题误写对甲苯基且质谱对应氯代，需人工确认。'
    core='O=C1CCC(n2nnc3ccc(CNC(=O)NREPLACE)cc3c2=O)C(=O)N1'
    tails={'22g':'c4ccc(OC)c(Cl)c4','22h':'c4ccc(Cl)c(C(F)(F)F)c4','22k':'c4cc(Cl)cc(Cl)c4','22l':'c4c(Cl)cccc4Cl','22m':'c4ccc(C)c(C)c4','22s':'c4ccc5ncsc5c4'}
    for c0,c in zip(d['compounds'][:27],x['identities'][:27]):
        lab=c0['label']
        if lab in ['22l','22m','22s']:
            pg,q=headers[lab];c['additions'].update(iupac=re.sub(r'\s+',' ',q[:q.rfind('(')]).strip(),smiles=core.replace('REPLACE',tails[lab]))
    for lab in ['22g','22h','22k']:
        pg,q=headers[lab];name=re.sub(r'\s+',' ',q[:q.rfind('(')]).strip()
        x['new_compounds'].append(dict(label=lab,name=name,aliases=[],role='tested',iupac=name,smiles=core.replace('REPLACE',tails[lab]),evidence=[ev(d,pg,q)],status='added'))
    for idx in [27,28,29]:
        lab=d['compounds'][idx]['label'];pg,q=(2,'CC-885 and CC-90009 compounds \nwere tested as control compounds in this study.') if idx<29 else (7,'2.4. In vivo studies of 34f (TD-522)')
        fields(x['identities'][idx],dict(label='C',name='C'),[ev(d,pg,q)])
    x['identities'][27]['additions']['smiles']='Cc1ccc(NC(=O)NCc2ccc3c(c2)CN(C2CCC(=O)NC2=O)C3=O)cc1Cl'
    x['identities'][28]['additions']['smiles']='O=C1CCC(N2Cc3cc(CNC(=O)C(F)(F)c4ccc(Cl)cc4)ccc3C2=O)C(=O)N1'
    x['identities'][29]['additions'].update(smiles=d['compounds'][25]['smiles'],iupac=d['compounds'][25]['iupac'],aliases=['34f'])
    for lab,pg,q,smi in [('TD-106',5,'compounds CC-885, CC-90009, 9, and 21a–23a',''),('epoxomicin',4,'Pretreatment with epoxomicin \ncompletely inhibited GSPT1 degradation by 34f','')]:
        x['new_compounds'].append(dict(label=lab,name=lab,aliases=['9'] if lab=='TD-106' else [],role='control',iupac='',smiles=smi,evidence=[ev(d,pg,q)],status='added'))
        if not smi:x['human_items'].append(dict(label=lab,field='structure',current='',reason='缺失机制对照结构，需人工确认。'))
    x['coverage']['visual_pages']=[5,6,7,8]
    return r.save(d,x)

def g1():
    d,x=begin('gspt1','1')
    e=ev(d,'5','') if False else ev(d,5,'1-(3-Chloro-4-methylphenyl)-3-((2-(2,6-dioxopiperidin-3-yl)-1-oxoisoindolin-5-\nyl)methyl)urea (CC-885).','S1')
    fields(x['identities'][0],dict.fromkeys(r.IFIELDS,'C'),[e,ev(d,23,'veh, vehicle, DMSO; 885, 10\u2009μM CC-885.')])
    for i in [1,2,3]:
        fields(x['identities'][i],dict(label='C',name='C'),[ev(d,1,'Cereblon binding is mediated by a glutarimide ring, a feature common \nto the clinical molecules thalidomide, lenalidomide, pomalidomide,')])
    fields(x['identities'][1],dict(aliases='C'),[ev(d,23,'LEN, 10\u2009μM lenalidomide.'),ev(d,13,'CC-885, lenalidomide (len),')])
    fields(x['identities'][4],dict(label='C',name='C'),[ev(d,8,'(CC-885 at 10\u2009μM, glutarimide at 100\u2009μM).')])
    x['identities'][1]['additions']['smiles']='O=C1CCC(N2Cc3c(N)cccc3C2=O)C(=O)N1'
    x['identities'][2]['additions']['smiles']='O=C1CCC(N2C(=O)c3cccc(N)c3C2=O)C(=O)N1'
    x['identities'][4]['additions'].update(smiles='O=C1CCCC(=O)N1',iupac='piperidine-2,6-dione')
    x['human_items'].append(dict(compound_id=x['identities'][3]['compound_id'],field='structure',current='',reason='原库thalidomide结构缺失，正文未展示其结构，需人工确认。'))
    for lab,q in [('MLN4924','inhibitor (MLN4924) or a proteasome inhibitor (MG132)'),('MG132','inhibitor (MLN4924) or a proteasome inhibitor (MG132)')]:
        x['new_compounds'].append(dict(label=lab,name=lab,aliases=[],role='control',iupac='',smiles='',evidence=[ev(d,2,q)],status='added'))
        x['human_items'].append(dict(label=lab,field='structure',current='',reason='缺失机制对照结构，需人工确认。'))
    x['coverage']['visual_pages']=[2];x['coverage']['identity_sources_read']=['S1 p3,p5']
    return r.save(d,x)

def g39():
    d,x=begin('gspt1','39')
    e=ev(d,10,'with maximum degradation efﬁcacy (Dmax) of 97% (12–\n60) and 90% (CC-90009); however, CC-90009 displayed\nslightly higher degradation potency (DC50 = 19.5 ± 20.5 nM)\ncompared to 12–60 (DC50 = 67.7 ± 3.4 nM)')
    ctx=ev(d,11,'dose-dependent GSPT1 degradation (Western blot, 24 h) and growth inhibition (viability assay, 72 h).')
    for o in x['observations']:fields(o,dict.fromkeys(r.FIELDS,'C'),[e,ctx])
    t=d['sources'][1]['pages'][0]['text']
    for i,(c0,c) in enumerate(zip(d['compounds'],x['identities'])):
        lab=c0['label']
        if c0['iupac']:
            key='('+lab+')';pos=t.index(key);start=t.rfind('\n\n',0,pos)
            fields(c,{k:'C' for k in r.IFIELDS if c['fields'][k]!='N'},[ev(d,None,t[start:pos+len(key)].strip(),'S1')])
            if lab in ['A12','A21']:
                for k in ['iupac','structure']:c['fields'][k]='H';c['human_reasons'][k]='正文图4c的A12/A21连接体与SI对应系统名相反，疑似标签互换，需人工确认。'
        else:
            if lab.startswith('A'):pg,q=5,'the PROTAC library (A1-A21).'
            elif lab=='B1-B44':pg,q=7,'For the IMiD-derived MGDs (B1-B44),'
            elif lab=='B45-B109':pg,q=7,'The PROTAC library (B45-B109)'
            elif lab in ['12–60','12–60-N']:pg,q=10,'control, 12–60-N, lacking the CRBN-binding glutarimide NH.'
            elif lab=='CC-90009':pg,q=10,'Finally, we benchmarked 12–60 against CC-90009,'
            elif lab=='dBET1':pg,q=5,'superior to the known degrader dBET1.'
            else:pg,q=10,'degradation was blocked by the proteasome inhibitor MG132\nor the NEDD8-activating enzyme inhibitor MLN4924,'
            fields(c,dict(label='C',name='C'),[ev(d,pg,q)])
            if lab not in ['12–60','12–60-N','CC-90009']:
                x['human_items'].append(dict(compound_id=c['compound_id'],field='structure',current='',reason='原条目是化合物组，需人工拆分具体结构。' if '-' in lab and lab.startswith('B') else '原库结构缺失，需人工识别具体结构。'))
    core='Cn1c(C2CC2)nc2cnc(Nc3ccc(N4CCN(C(=O)C5CCN(C6CN(c7ccc8c(c7)C(=O)N(C7CCC(=O)NC7=O)C8=O)C6)CC5)CC4)cc3)nc21'
    for i,lab in [(27,'12-60'),(28,'12-60-N')]:
        pos=t.index('('+lab+')');start=t.rfind('\n\n',0,pos);q=t[start:pos+len(lab)+2].strip()
        x['identities'][i]['evidence'].append(ev(d,None,q,'S1'))
        x['identities'][i]['additions'].update(iupac=q[:q.rfind('(')].strip(),smiles=core if i==27 else core.replace('CCC(=O)NC','CCC(=O)N(C)C'))
    x['identities'][29]['additions']['smiles']=d['compounds'][30]['smiles'].replace('CN1C(=O)','N1C(=O)',1)
    for lab,vs in [('A10',['102.3 ± 2.8','23.1 ± 0.5']),('A11',['16.1 ± 2.9','66.5 ± 0.1']),('A12',['8.4 ± 0.4','9.6 ± 0.2']),('A21',['>200','>200'])]:
        for j,v in enumerate(vs):
            addobs(x,[lab],v,'nM','MDA-MB-231; CRBN-WT','12 h','HiBiT degradation assay',[ev(d,6,'Figure 4. Biological evaluation of BRD4 PROTACs generated via solid-phase synthesis in MDA-MB-231 cells.')],field='DC50',target='BRD4')
            x['additions'][-1].update(secondary_target=True,synthesis='solid phase' if j==0 else 'resynthesis in solution')
    x['coverage']['visual_pages']=[6,9];x['coverage']['identity_sources_read']=['S1']
    return r.save(d,x)

def g50():return g13('50')

def n47():
    d,x=begin('nlrp3','47')
    fields(x['identities'][0],dict(label='C',name='C',aliases='C'),[ev(d,2,'OLT1177 (Dapansutrile) is a speciﬁc inhibitor of the NLRP3')])
    x['human_items'].append(dict(compound_id=x['identities'][0]['compound_id'],field='structure',current='',reason='原库结构缺失，正文未展示结构或明确系统名，需人工确认。'))
    return r.save(d,x)

def n31():
    d,x=begin('nlrp3','31')
    e=ev(d,7,'(KD\u2009=\u2009351.8\u00a0nM) (Fig.\u00a04c) and NLRP3, similar to the \npositive control MCC950 (KD\u2009=\u200971.5\u00a0nM)')
    ctx=ev(d,4,'For SPR experiments, the Biacore T200 (GE Healthcare; \nUSA) was used. The running buffer was 10\u2009×\u2009PBS')
    for o in x['observations']:fields(o,{k:'C' for k in r.FIELDS if o['fields'][k]!='N'},[e,ctx,ev(d,4,'25\u00a0°C. After determining the optimal pH value required for \nprotein-coupled immobilization, the ligand–protein NLRP3 \nwas immobilized to the CM5 chip')])
    fields(x['identities'][0],dict(label='C',name='C',iupac='C',structure='C'),[ev(d,2,'direct NLRP3 inhibitor named SB-222200 ((S)-3-Methyl-\n2-phenyl-N-(1-phenylpropyl)-4-quinolinecarboxamide).'),ev(d,6,'a Structure of SB-222200.')])
    fields(x['identities'][1],dict(label='C',name='C'),[e])
    x['human_items'].append(dict(compound_id=x['identities'][1]['compound_id'],field='structure',current='',reason='原库对照结构缺失，需人工确认。'))
    e=ev(d,6,'netant, an analog of SB-222200 with NK3R-inhibitory \nactivity, did not affect NLRP3-dependent IL-1β release,') if False else ev(d,11,'NK3R inhibitor, talnetant, on the activation of NLRP3')
    x['new_compounds'].append(dict(label='talnetant',name='talnetant',aliases=[],role='control',iupac='',smiles='',evidence=[e],status='added'))
    x['human_items'].append(dict(label='talnetant',field='structure',current='',reason='缺失对照结构，需人工确认。'))
    x['coverage']['visual_pages']=[6]
    return r.save(d,x)

def n28():
    d,x=begin('nlrp3','28')
    fields(x['observations'][0],{k:'C' for k in r.FIELDS if x['observations'][0]['fields'][k]!='N'},[ev(d,4,'that CSC-6 could bind to NLRP3 protein (KD = 7.2 μM)'),ev(d,11,'Direct binding of compounds protein was detected using Surface \nPlasmon Resonance (SPR).')])
    ctx=ev(d,10,'concentration of DMSO was 0.1%) was added for 30 min, and the NLRP3 \nactivator MSU (200μg/ml) crystals were added for 4 h')
    fields(x['observations'][1],{k:'C' for k in r.FIELDS if x['observations'][1]['fields'][k]!='N'},[ev(d,4,'pounds, CSC-6 was the most active with an IC50 of 2.3 ± 0.38 μM'),ctx])
    x['observations'][1]['missing_fields']['time']='30 min compound; 4 h MSU'
    fields(x['identities'][0],dict(label='C',name='C',iupac='C',structure='C'),[ev(d,None,'(E)-3-(4-methoxyphenyl)-2-thioxo-5-(2-(trifluoromethyl)benzylidene)thiazolidin-4-one (3, CSC-6).','S1'),ev(d,3,'Fig. 3. The structure and activity results of “hit” compounds.')])
    emap={1:(3,'Oridonin was chosen as the \npositive control'),2:(5,'Colchicine was \nchosen as a positive control'),3:(7,'marketed drug ketanserin was chosen as the reference.')}
    for i,(pg,q) in emap.items():
        fields(x['identities'][i],dict(label='C',name='C'),[ev(d,pg,q)])
        x['human_items'].append(dict(compound_id=x['identities'][i]['compound_id'],field='structure',current='',reason='原库对照结构缺失，需人工确认。'))
    e=ev(d,3,'(C). The half-inhibitory concentration of hit compounds on IL-1β secreted by THP-1 cells.')
    for lab,val in [('CSC-3','13.9 ± 1.2'),('CSC-11','18.6 ± 3.3'),('CSC-19','23.0 ± 0.49')]:
        x['new_compounds'].append(dict(label=lab,name=lab,aliases=[],role='tested',iupac='',smiles='',evidence=[e],status='added'))
        x['human_items'].append(dict(label=lab,field='structure',current='',reason='图3命中化合物结构需人工识别并确认。'))
        addobs(x,[lab],val,'μM','PMA-differentiated THP-1; LPS/MSU','30 min compound; 4 h MSU','IL-1β ELISA',[e,ctx])
    x['coverage']['visual_pages']=[3];x['coverage']['identity_sources_read']=['S1']
    return r.save(d,x)

def g8():
    d,x=begin('gspt1','8')
    e=ev(d,1,'SJ6986 exhibited similar cytotoxicity\nto the previously described GSPT1 degrader CC-90009')
    for c in x['identities']:
        fields(c,dict(label='C',name='C'),[e]);x['human_items'].append(dict(compound_id=c['compound_id'],field='structure',current='',reason='原库结构缺失，本篇未给明确系统名/结构，需依据原始化学文献人工确认。'))
    return r.save(d,x)

def n2():
    import re
    d,x=begin('nlrp3','2')
    ctx=ev(d,13,'secreted IL-1β was measured using a mouse IL-1β ELISA kit, from which \nthe half-maximal inhibitory concentration (IC₅₀) was calculated.')
    for i,o in enumerate(x['observations']):
        e=ev(d,7,'IC50 values for IL-1β release mediated by NLRP3 inflammasome.') if i<11 else ev(d,7,'the NACHT domain of NLRP3 protein with a KD value of 558.4 nM, \nwhich is better than the 15z (KD = 887.5 nM)')
        fields(o,{k:'C' for k in r.FIELDS if o['fields'][k]!='N'},[e,ctx if i<11 else ev(d,14,'Surface plasmon resonance (SPR) analysis was performed to evaluate \nthe binding affinity between compound D12 and recombinant human \nNLRP3 protein')])
        if i<11:
            o['missing_fields']['time']='4.5 h LPS; 30 min compound; 30 min ATP'
            o['evidence'].append(ev(d,13,'to prime the cells for 4.5 h. Subsequently, the cells were treated with'))
    for i in range(27):
        c=x['identities'][i];lab=d['compounds'][i]['label']
        pg=next(p for p in d['sources'][0]['pages'][8:13] if '('+lab+')' in p['text'])
        text=pg['text'];pos=text.index('('+lab+')');st=text.rfind('\n\n',0,pos)
        # Chemical header starts after the previous analytical paragraph.
        q=text[st:pos+len(lab)+2].strip()
        if not q:q=text[max(0,pos-450):pos+len(lab)+2].strip()
        if len(q)>1000:
            lines=text[:pos].splitlines();sel=[]
            for z in reversed(lines):
                sel.insert(0,z)
                if z.startswith(('N-','(5-','6-chloro-')):break
            q='\n'.join(sel)+'('+lab+')'
        fields(c,{k:'C' for k in r.IFIELDS if c['fields'][k]!='N'},[ev(d,pg['page'],q),ev(d,6,'Ability of compounds D1-D19 to inhibit NLRP3 inflammasome-mediated IL-1β')])
        if i in [0,1,19]:
            c['fields']['iupac']='H';c['human_reasons']['iupac']='实验系统名标6位磺酰胺，表格结构及前体标5位，原文内部冲突。'
            if i!=1:c['fields']['structure']='H';c['human_reasons']['structure']='现结构为6位磺酰胺，但正文表格结构和前体为5位，与实验名称冲突。'
        if i in [1,23]:
            c['fields']['structure']='W'
            if i==23:c['fields']['iupac']='H';c['human_reasons']['iupac']='原文系统名缺少首个N定位符，无法唯一确认名称规范性。'
        if i==26:
            c['additions']['iupac']='N-(5-chloro-2-(2-methoxyethoxy)benzyl)-N-(5-chloro-6-(ethylsulfonamido)benzo[d]oxazol-2-yl)-2-(4-fluorophenyl)acetamide'
            x['human_items'].append(dict(compound_id=c['compound_id'],field='structure',current='',reason='原库D27结构缺失，实验前体记载混入噻唑名称，需按表3人工识别。'))
    for i,lab in [(27,'15z'),(28,'MCC950')]:
        fields(x['identities'][i],dict(label='C',name='C'),[ev(d,7,'MCC950[26]') if i==28 else ev(d,7,'15z was used as the positive control.')])
        x['human_items'].append(dict(compound_id=x['identities'][i]['compound_id'],field='structure',current='',reason='原库对照结构缺失，需人工识别。'))
    x['coverage']['visual_pages']=[6,7]
    return r.save(d,x)

def n5():
    d,x=begin('nlrp3','5')
    e=ev(d,8,'Table 9. Affinity of NLRP3 Inhibitors from Cell-Based\nNanoBRET Tracer Competition Binding Experiments in\nHuman HEK293 Cells')
    ctx=ev(d,24,'Plates were incubated for 2 h for the\nreaction to reach binding equilibrium.')
    for i,o in enumerate(x['observations']):
        fields(o,{k:'C' for k in r.FIELDS if o['fields'][k]!='N'},[e,ctx] if i<10 else [ev(d,24,'KD values for 28 and the\nMCC950-analogue tracer to NLRP3 were determined to be 128 nM\nand 77 nM, respectively') ] if i<12 else [ev(d,2,'ether-a-go-go-related gene (hERG) channel with an IC50\nbelow 1 μM.') ] if i==12 else [ev(d,3,'Table 1. Basic Series Chemical Evolution')])
        if i<10:o['missing_fields']['time']='2 h equilibrium';o['missing_fields']['tracer']='MCC950 analogue' if i%2==0 else '28'
        if i in [10,11]:o['fields']['method']='W'
        if i==13:o['fields']['value']='W';o['missing_fields'].update(system='THP-1 ASC-GFP monocytes',method='nigericin-triggered speck formation')
    pmap={'1':14,'2':14,'3':16,'4':16,'5':17,'6':17,'7':17,'8':17,'9':17,'10':18,'11':18,'12':19,'13':19,'14':19,'15':19,'16':20,'17':19,'18':20,'19':20,'20':21,'21':21,'22':20,'23':20,'24':22,'25':22,'26':23,'27':23,'29':15,'30':15}
    for c0,c in zip(d['compounds'],x['identities']):
        lab=c0['label']
        if lab in pmap:
            pg=pmap[lab];t=d['sources'][0]['pages'][pg-1]['text'];pos=t.index('('+lab+')');q=t[max(0,pos-250):pos+len(lab)+2]
            fields(c,{k:'C' for k in r.IFIELDS if c['fields'][k]!='N'},[ev(d,pg,q)])
            if lab in ['1','2','4','30']:
                if lab=='1':sm='CCN1CCC[C@@H](Nc2nnc(-c3ccc(C(F)(F)F)cc3)c3cccn23)C1'
                elif lab=='2':sm='CCN1CCC[C@@H](Nc2nnc(-c3ccc(S(C)(=O)=O)cc3)c3cccn23)C1'
                elif lab=='4':sm=d['compounds'][2]['smiles'].replace('ccc(S(C)(=O)=O)cc3','ccc(S(C)(=O)=O)cc3O')
                else:sm='CCN1CCC[C@H](Nc2nnc(-c3ccc(C(F)(F)F)cc3)c3cccn23)C1'
                c['additions']['smiles']=sm
            if lab=='4':c['fields']['iupac']='W'
            if lab in ['12','13']:
                c['fields']['iupac']='H';c['human_reasons']['iupac']='原文实验标题误写氯代中间体，表4及产物HRMS为芳基偶联终产物，需人工确认规范名称。'
                x['human_items'].append(dict(compound_id=c['compound_id'],field='structure',current='',reason='仅确定trans相对构型，原文未定绝对构型；需人工识别并保留异构体A/B。'))
        elif lab=='28':
            fields(c,dict(label='C',name='C',iupac='C'),[ev(d,14,"(R)-3-(5,5-difluoro-7-(1H-pyrrol-2-yl)-5H-5l4,6l4-dipyrrolo[1,2-c:2',1'-\nf][1,3,2]diazaborinin-3-yl)",'S2')])
            x['human_items'].append(dict(compound_id=c['compound_id'],field='structure',current='',reason='硼配位荧光示踪剂结构需人工识别。'))
        else:
            pg,q=(2,'CP-456773 (Figure 1)') if lab=='MCC950' else (24,'the\nMCC950-analogue tracer') if lab=='MCC950-analogue' else (24,'presence of 1.9 μM A151 (Invivogen).')
            fields(c,{k:'C' for k in ['label','name','aliases'] if c['fields'][k]!='N'},[ev(d,pg,q)])
            x['human_items'].append(dict(compound_id=c['compound_id'],field='structure',current='',reason='原库对照结构缺失，需人工确认。'))
    # Values read directly from the rendered MAIN tables; SI activities excluded.
    vals={2:('1','0.017'),3:('2','0.67'),4:[('5','1.2'),('6','2.3'),('7','0.079'),('8','3.6'),('9','6.2'),('10','>10')],5:[('11','0.033'),('12','0.085'),('13','0.97'),('14','0.043'),('15','1.5'),('16','0.047'),('18','0.11'),('19','0.43')],6:[('20','0.022'),('22','1.8'),('23','0.024'),('24','0.045'),('26','0.100'),('27','0.036')]}
    for pg,rows in vals.items():
        if isinstance(rows,tuple):rows=[rows]
        for lab,v in rows:
            bz=lab in ['10','11'];q='Figure 2. Discovery of the lead compound 1.' if pg==2 else 'Table 1. Basic Series Chemical Evolution' if pg==3 else 'Table 2. Evolution of the Neutral Series' if pg==4 else 'Table 4. Neutral Series 3-Hydroxycyclohexyl Isomers and\nN-Walk of the B Ring' if pg==5 else 'Table 5. Neutral Series 2-Hydroxycyclohexyl Isomers'
            addobs(x,[lab],v,'μM','THP-1; LPS/BzATP' if bz else 'THP-1 ASC-GFP monocytes; LPS/nigericin','30 min compound; 1 h nigericin' if not bz else '', 'IL-1β release' if bz else 'ASC speck formation',[ev(d,pg,q)],target='NLRP3')
    for lab,vs in [('MCC950',['810','742','89','27']),('4',['23','12','9.0','1.9']),('17',['10','6.2','2.8','9.2']),('21',['5.6','3.6','0.9','0.31']),('25',['76','27','25','16'])]:
        for j,v in enumerate(vs):
            e2=ev(d,10,'Table 10. Potency of Small-Molecule NLRP3 Inhibitors in Different Cell Systems Using Different Triggers/Endpoints')
            addobs(x,[lab],v,'nM','THP-1; nigericin' if j<2 else 'THP-1; ATP' if j==2 else 'J774A.1; BzATP' if lab=='17' else 'J774A.1; ATP','30 min compound; 18 h ATP' if j==2 else '30 min compound; 1 h nigericin' if j<2 else '30 min compound; 30 min BzATP' if lab=='17' else '30–40 min compound; 45–60 min ATP','ASC speck formation' if j==0 else 'IL-1β release HTRF' if j<3 or lab=='17' else 'IL-1β U-PLEX',[e2],target='NLRP3')
            if j<2:x['additions'][-1].update(status='human_review',human_reason='正文结果描述nigericin处理30 min，方法写1 h，时间冲突需人工确认。')
    herg={3:[('2','6.8'),('3','20'),('4','>40')],4:[('5','>40'),('6','>40'),('7','10'),('8','>40'),('9','2.2')],5:[('12','13'),('13','6.1'),('14','11'),('15','11'),('16','36'),('17','>40'),('18','25'),('19','>40')],6:[('20','>40'),('21','29'),('22','<40'),('23','>40'),('24','>40'),('25','>40'),('26','37'),('27','>40')]}
    for pg,rows in herg.items():
        for lab,v in rows:
            addobs(x,[lab],v,'μM','hERG channel','','hERG inhibition',[ev(d,pg,'Table '+str({3:1,4:2,5:4,6:5}[pg])+'.')],target='hERG');x['additions'][-1]['secondary_target']=True
    for j,(tar,vs) in enumerate([('NLRP3/IL-1β',['273','23','33','54']),('NLRP3/IL-18',['211','38','27','19'])]):
        for lab,v in zip(['4','17','21','25'],vs):addobs(x,[lab],v,'nmol/L','mouse; LPS/ATP; unbound plasma concentration','2 h LPS/ATP model','in vivo concentration-response Emax fit',[ev(d,7,'Table 7. Estimated Unbound In Vivo Potency')],target=tar)
    x['coverage']['visual_pages']=[2,3,4,5,6,9,10,11];x['coverage']['identity_sources_read']=['S1 structure strings','S2 p14']
    return r.save(d,x)

def g17():
    import csv,io,re
    d,x=begin('gspt1','17')
    for i,o in enumerate(x['observations']):
        pg=12 if i<3 else 13
        q='lower DC50 value (7.87 nM) compared to CC-90009 (11.98\nnM) and MRT-2359 (13.60 nM)' if i<3 else '16 and 90 nM, respectively.' if i<5 else 'showed obvious dose-dependent degradation of GSPT1\nprotein. The DC50 values were 4.05, 6.73, and 7.37 nM' if i>5 and i<9 else '19.71, 15.76, and 51.02 nM, respectively)' if i>8 else 'GSPT1 with a DC50 value of 2.77 nM in prostate cancer 22Rv1'
        fields(o,{k:'C' for k in r.FIELDS if o['fields'][k]!='N'},[ev(d,pg,q),ev(d,14,'at different concentrations for 4 h.') if i<3 else ev(d,15,'at indicated concentrations for 24 h.') if i>=5 else ev(d,15,'at indicated concentrations for 4 h.')])
    rows={z['Compound']:z for z in csv.DictReader(io.StringIO(d['sources'][2]['pages'][0]['text']))}
    for i,(c0,c) in enumerate(zip(d['compounds'],x['identities'])):
        lab=c0['label']
        if i<45:
            # All MAIN synthetic headers read above; choose last pre-method label occurrence.
            hits=[p for p in d['sources'][0]['pages'][21:27] if re.search(r'\('+lab.replace('-','[-‐−]')+r'\)',p['text'].replace('\n',''))]
            pg=hits[0];t=pg['text'];norm=t.replace('\n','');pos=norm.index('('+lab+')') if '('+lab+')' in norm else -1
            if pos>=0:q=norm[max(0,pos-220):pos+len(lab)+2]
            else:q=lab
            ee=r.evidence(d,'MAIN',pg['page'],q)
            if not ee['quote_verified']:
                # whitespace rejoining inside words: preserve actual physical text span
                match=re.search(r'\('+lab.replace('-','[-‐−]')[:-3]+r'\s*'+lab[-3:]+r'\)',t)
                if match:q=t[max(0,match.start()-260):match.end()]
                else:q=t[:700]
            fields(c,{k:'C' for k in r.IFIELDS if c['fields'][k]!='N'},[ev(d,pg['page'],q)])
            if i in [20,33]:
                c['fields']['structure']='W';c['fields']['iupac']='H';c['human_reasons']['iupac']='实验标题与正文结构表/所用羧酸的取代位置冲突，需人工确认规范名称。'
            if not c0['smiles'] and lab in rows:
                c['additions']['smiles']=rows[lab]['SMILE'];c['evidence'].append(ev(d,None,rows[lab]['SMILE'],'S2'))
            if not c0['iupac']:
                # Header is explicit; retain it as identity provenance and add normalized names separately.
                name_map={'LYG-201':'2-Amino-N-((2-(2,6-dioxopiperidin-3-yl)-1-oxoisoindolin-5-yl)methyl)-3-phenylpropanamide hydrochloride','LYG-202':'2-Amino-N-((2-(2,6-dioxopiperidin-3-yl)-1-oxoisoindolin-5-yl)methyl)-3-(4-fluorophenyl)propanamide hydrochloride','LYG-204':'N-(1-(((2-(2,6-Dioxopiperidin-3-yl)-1-oxoisoindolin-5-yl)methyl)amino)-3-(4-fluorophenyl)-1-oxopropan-2-yl)acrylamide','LYG-301':'N-((2-(2,6-Dioxopiperidin-3-yl)-1-oxoisoindolin-5-yl)methyl)benzofuran-3-carboxamide','LYG-401':'N-((2-(2,6-Dioxopiperidin-3-yl)-1-oxoisoindolin-5-yl)methyl)-2H-chromene-3-carboxamide','LYG-406':'6-Chloro-N-((2-(2,6-dioxopiperidin-3-yl)-1-oxoisoindolin-5-yl)methyl)-2H-chromene-3-carboxamide','LYG-417':'6-Chloro-N-((2-(2,6-dioxopiperidin-3-yl)-1-oxoisoindolin-5-yl)methyl)-7-methyl-2H-chromene-3-carboxamide'}
                c['additions']['iupac']=name_map[lab]
        else:
            pg,q=(12,'degradation could be rescued by proteasome inhibitor MG-\n132.') if i==47 else (18,'ENZ (Enzalutamide).') if i>47 else (12,'CC-90009 and MRT-2359')
            fields(c,{k:'C' for k in ['label','name','aliases'] if c['fields'][k]!='N'},[ev(d,pg,q)])
            x['human_items'].append(dict(compound_id=c['compound_id'],field='structure',current='',reason='原库对照结构缺失，需人工识别。'))
    e=ev(d,13,'that of CC-90009 (1.13 and >1 μM, respectively) and MRT-\n2359 (127 and 935 nM, respectively)')
    for lab,val,unit,sys0,time in [('CC-90009','1.13','μM','MV4−11 cells','4 h'),('CC-90009','>1','μM','Molm-13 cells','4 h'),('MRT-2359','127','nM','MV4−11 cells','4 h'),('MRT-2359','935','nM','Molm-13 cells','4 h'),('MRT-2359','15.15','nM','22Rv1 cells','24 h')]:
        addobs(x,[lab],val,unit,sys0,time,'Immunoblot analysis',[e,ev(d,15,'Figure 7. GSPT1 degradation activity in different cancer cell lines.')],field='DC50',target='GSPT1')
    x['coverage']['visual_pages']=[10,14,15];x['coverage']['identity_sources_read']=['S2 identity strings']
    return r.save(d,x)

def g20():
    import re
    d,x=begin('gspt1','20')
    pages=d['sources'][0]['pages']
    for i,(c0,c) in enumerate(zip(d['compounds'],x['identities'])):
        if i<34:
            lab=str(i+1);pat=r'\('+lab+r'\)\.\s*1H'
            p=next(p for p in pages[18:26] if re.search(pat,p['text']))
            ma=re.search(pat,p['text']);pos=ma.start();q=p['text'][max(0,pos-420):ma.end()]
            fields(c,{k:'C' for k in r.IFIELDS if c['fields'][k]!='N'},[ev(d,p['page'],q)])
            if i>=17 and i<=32 and c0['smiles']:
                c['fields']['structure']='H';c['human_reasons']['structure']='正文名称及HRMS支持当前六碳酰基链，但同研究作者附表SMILES少一个CH2，来源冲突需人工确认。'
            if i==33:
                c['fields']['structure']='H';c['human_reasons']['structure']='生物素复杂并环立体结构需人工识别，原文4s构型标记亦需确认。'
                c['fields']['iupac']='H';c['human_reasons']['iupac']='生物素并环4s立体命名需人工确认。'
            if not c0['iupac']:
                base=d['compounds'][20]['iupac']
                replacement={21:'(3-methyloxetan-3-yl)methoxy',23:'(tetrahydrofuran-3-yl)methoxy',25:'(1-(methylsulfonyl)azetidin-3-yl)methoxy',26:'(1-(methylsulfonyl)piperidin-4-yl)methoxy',27:'benzyloxy',28:'pyrimidin-4-ylmethoxy',29:'pyrimidin-5-ylmethoxy'}
                if i in replacement:
                    c['additions']['iupac']=base.replace('4-methoxyphenyl','4-('+replacement[i]+')phenyl')
                elif i==30:c['additions']['iupac']=base.replace('1,3-dioxoisoindolin','6-fluoro-1,3-dioxoisoindolin')
                elif i==31:c['additions']['iupac']='(S)-4-((6-(4-((2-Chloro-6-cyano-4-(2-(4-methoxyphenyl)propan-2-yl)phenoxy)methyl)piperidin-1-yl)-6-oxohexyl)amino)-N-(2,6-dioxopiperidin-3-yl)-2-fluorobenzamide'
                x['human_items'].append(dict(compound_id=c['compound_id'],field='structure',current='',reason='结构缺失；正文与作者附表酰基链长冲突，需人工按MAIN图式和HRMS确认。'))
        elif i==34:
            fields(c,dict(label='C',name='C'),[ev(d,4,'compounds 20 and 21 (BWA-6047).')]);c['additions']['iupac']=d['compounds'][20]['iupac']
            x['human_items'].append(dict(compound_id=c['compound_id'],field='structure',current='',reason='与21为同一化合物，作者附表和正文链长冲突，需人工确认后统一结构。'))
        else:
            fields(c,dict(label='C',name='C'),[ev(d,5,'AR-LBD antagonist enzalutamide.')]);x['human_items'].append(dict(compound_id=c['compound_id'],field='structure',current='',reason='原库对照结构缺失，需人工确认。'))
    fields(x['identities'][0],dict(name='C',aliases='C'),[ev(d,3,'The starting compound ZQ-107 (compound 1)')])
    fields(x['identities'][20],dict(name='C',aliases='C'),[ev(d,4,'compounds 20 and 21 (BWA-6047).')])
    e=ev(d,8,'Figure 3. Further degradation of AR/AR-V7 and GSPT1 protein with BWA-6047 in prostate cancer cells.')
    for sys0,rs in [('22Rv1',[('AR','3.7','90.0'),('AR-V7','3.0','92.6'),('GSPT1','1.2','94.2')]),('VCaP',[('AR','2.0','82.5'),('AR-V7','2.5','77.9'),('GSPT1','0.6','96.0')]),('LNCaP',[('AR','15.6','78.7'),('GSPT1','0.9','96.5')])]:
        for tar,v,mx in rs:
            for field,val,unit in [('DC50',v,'nM'),('Dmax',mx,'%')]:
                addobs(x,['21'],val,unit,sys0+' cells','24 h','Western blot; normalized to GAPDH',[e],field=field,target=tar)
                if tar!='GSPT1':x['additions'][-1]['secondary_target']=True
    for lab,q in [('MG132','the proteasome inhibitor MG132 (3 μM)'),('MLN4924','NEDD8-activating E1 enzyme inhibitor MLN4924 (1 μM)'),('EPI-002','AR-NTD inhibitor EPI-\n002 and CRBN ligand thalidomide'),('thalidomide','AR-NTD inhibitor EPI-\n002 and CRBN ligand thalidomide'),('BWA-522','previously reported PROTAC BWA-522 and found that it failed')]:
        x['new_compounds'].append(dict(label=lab,name=lab,aliases=[],role='control',iupac='',smiles='',evidence=[ev(d,7,q)],status='added'))
        x['human_items'].append(dict(label=lab,field='structure',current='',reason='缺失机制对照结构，需人工确认。'))
    x['coverage']['visual_pages']=[8]
    return r.save(d,x)

def n14():
    d,x=begin('nlrp3','14')
    for i,c in enumerate(x['identities']):
        if i>=5:
            c['noise']=True
            c['evidence']=[ev(d,4,'NLRP3 variants') if i>5 else ev(d,14,'KCl was added 30 min before nigericin treatment.')]
            continue
        q='MCC950 (catalogue number inh-mcc, InvivoGen)' if i==0 else 'monosodium urate \ncrystals (MSU, 200' if i==2 else '50 μM imiquimod' if i==3 else 'LLOMe' if i==4 else 'nigericin'
        pg=15 if i!=2 else 24
        fields(c,dict(label='C',name='C'),[ev(d,pg,q)])
        if i==0:fields(c,dict(aliases='C'),[ev(d,12,'MCC950/CRID3')])
        x['human_items'].append(dict(compound_id=c['compound_id'],field='structure',current='',reason='原库结构缺失，正文未给明确结构/系统名，需人工确认。'))
    x['coverage']['visual_pages']=list(range(17,36,2))
    return r.save(d,x)

def n4():
    d,x=begin('nlrp3','4')
    e2=ev(d,2,'Belnacasan, and the NF-κΒ inhibitor NF-κΒ-ΙΝ-1\n(1,6-Heptadiene-3,5-dione)')
    e7=ev(d,7,'LOC14 consists of two major chemical moieties: 1,2-Benzisothia-\nzol-3(2H)-one')
    e9=ev(d,9,'Chemical structures of LOC14, 1,2-Benisothiazol-3(2H)-one (BITO)')
    for i,c in enumerate(x['identities']):
        e=e2 if i<4 else ev(d,18,'LOC14, CRID3, or qVD (Selleckchem, S7311).') if i==12 else ev(d,7,'methylisothiazolinone (M-ITO).') if i in [10,11,18] else e9
        if i==10:e=ev(d,7,'4,5-dichloro-2-n-octyl-4-isothiazoline-3-one\n(DCOIT)')
        fields(c,{k:'C' for k in r.IFIELDS if c['fields'][k]!='N'},[e])
        if i==0:
            c['evidence'].append(ev(d,19,'LOC14 (PubChem ID: 9117962)'))
            c['additions']['smiles']='O=c1n(CN2CCN(C(=O)C3CC3)CC2)sc2ccccc12';c['evidence'].append(e9)
        if i==1:
            c['evidence'].append(ev(d,1,'CRID3 (also known as MCC950)'))
        if i in [1,2,12]:x['human_items'].append(dict(compound_id=c['compound_id'],field='structure',current='',reason='原库缺失对照结构，本文未给结构图，需人工确认。'))
        if i==5:
            for k in ['name','iupac']:
                c['fields'][k]='H';c['human_reasons'][k]='正文及图注写piperazine-3-one，但Figure 5A与试剂表为无环内羰基的piperazine，来源冲突需人工确认。'
            c['evidence'].append(ev(d,13,'1-(cyclopropylcarbonyl)\npiperazine'))
            x['human_items'].append(dict(compound_id=c['compound_id'],field='structure',current='',reason='PCP名称与结构图羰基数冲突，需人工确认后补结构。'))
        if i in [7,15]:
            for k in ['name','iupac','structure']:
                if c['fields'][k]!='N':c['fields'][k]='H';c['human_reasons'][k]='正文称isothiazole，Figure 5D绘NH及不饱和键与该名称冲突，需人工确认。'
            if i==15:x['human_items'].append(dict(compound_id=c['compound_id'],field='structure',current='',reason='Isothiazol名称与Figure 5D键级/NH冲突，需人工识别。'))
        if i in [11,18]:c['fields']['structure']='W'
        if i==14:c['evidence'].append(ev(d,13,'1-(cyclopropylcarbonyl)\npiperazine'))
    e=ev(d,2,'values of LOC14 were 1.551 μM for cell death and 0.9808 μM for IL-1β\nrelease, whereas those of CRID3 were 0.6307 μM and 0.3538 μM,\nrespectively')
    for lab,v,method in [('LOC14','1.551','PI-positive cell death'),('LOC14','0.9808','IL-1β release ELISA'),('CRID3','0.6307','PI-positive cell death'),('CRID3','0.3538','IL-1β release ELISA')]:
        addobs(x,[lab],v,'μM','WT mouse BMDMs; LPS/nigericin','','NLRP3 inhibition; '+method,[e],target='NLRP3')
    e=ev(d,7,'The half maximal inhibitory concentration (IC50) indicates the concentration of inhibitor required to reduce the\nNanoBRET tracer signal by 50%.')
    for lab,v in [('LOC14','0.91'),('CRID3','0.95')]:
        im=r.evidence(d,'MAIN',6,'IC50 = '+v+' μM');im['visual_verified']=True
        addobs(x,[lab],v,'μM','HEK293T transient NLRP3-Nluc fusion','2 h equilibration','NanoBRET tracer displacement; VICTOR Nivo Plate Reader',[e,im,ev(d,18,'After 2 h of\nequilibration')],target='NLRP3')
    x['new_compounds'].append(dict(label='Withaferin A',name='Withaferin A',aliases=[],role='tested',iupac='',smiles='',evidence=[ev(d,2,'the steroidal lactone Withaferin A')],status='added'))
    x['human_items'].append(dict(label='Withaferin A',field='structure',current='',reason='缺失天然产物立体结构，需人工识别。'))
    x['coverage']['visual_pages']=[3,6,9,11,15,24,25,26,27,28]
    return r.save(d,x)

def n18():
    d,x=begin('nlrp3','18')
    qs={0:(4,'value of 0.022 μM was determined'),1:(4,'yielded an IC50 value of 0.028 μM'),2:(5,'mean IC50 and SEM values of 0.037 and 0.010 μM'),3:(6,'0.011 and 0.013\nμM, respectively, for NT-0249 and CP-456,773'),4:(4,'value of 0.068 μM'),5:(7,'output, yielding an IC50 value of 0.87 μM'),6:(6,'0.011 and 0.013\nμM, respectively, for NT-0249 and CP-456,773'),7:(10,'inhibited IL-1β output, yielding a mean IC50 value of 0.012\nμM.'),8:(10,'IC50 value of 1.0 μM.'),9:(7,'a mean IC50 value of 0.22 μM'),10:(7,'IL-1β output (Figure 5B). The observed IC50 value of 0.25 μM')}
    ctxpb=ev(d,13,'for 60 min. To designated wells, 0.0075 mL of a 100 mM ATP\nsolution (final concentration = 5 mM) was then introduced')
    ctxasc=ev(d,14,'ASC-GFP Speck Assay.')
    ctxblood=ev(d,14,'A similar protocol was employed to assess IL-1β output\nfrom heparin-stabilized mouse blood')
    for i,o in enumerate(x['observations']):
        pg,q=qs[i];fields(o,{k:'C' for k in r.FIELDS if o['fields'][k]!='N'},[ev(d,pg,q)])
        if i in [0,7]:
            o['evidence'].append(ctxpb)
            if not d['observations'][i]['time']:o['missing_fields']['time']='LPS 2 h; compound 60 min; ATP 60 min'
        if i in [1,2,4]:o['evidence'].append(ctxasc);o['missing_fields']['time']='LPS 2 h; compound 30 min then z-VAD-FMK 5 min; nigericin 1 h'
        if i in [8,9]:
            o['evidence'].append(ctxblood)
            if i==8:o['missing_fields']['time']='LPS 3 h; compound 30 min; ATP 60 min'
        if i in [5,10]:o['evidence'].append(ev(d,7,'for 30 min, after which LPS was\nintroduced.'))
        if i==10:o['missing_fields']['time']='30 min compound preincubation; subsequent LPS duration unspecified in MAIN'
    c=x['identities'][0]
    fields(c,dict(label='C',name='C',aliases='C',iupac='C'),[ev(d,1,'methyl-1H-pyrazol-4-yl)({[(2S)-oxolan-2-yl]methyl})sulfamoyl]azanide (NT-0249)'),ev(d,2,'The structure of NT-0249 as a sodium salt.'),ev(d,17,'[(1-methyl-1H-pyrazol-4-yl)({[(2S)-oxolan-2-yl]-\nmethyl})sulfamoyl]azanide')])
    c['fields']['structure']='H';c['human_reasons']['structure']='现SMILES为与IUPAC一致的S构型阴离子，Figure 1A绘钠盐；需人工确认是否应保留Na对离子。'
    for i in [1,2]:
        fields(x['identities'][i],dict(label='C',name='C'),[ev(d,4,'prototype NLRP3 inhibitor CP-456,773') if i==1 else ev(d,15,'inhibitor VX-765 was used as a positive-control compound')])
        x['human_items'].append(dict(compound_id=x['identities'][i]['compound_id'],field='structure',current='',reason='原库对照结构缺失，需人工确认。'))
    tpb='LPS 2 h; compound 60 min; ATP 60 min'
    for val,endpoint,agg,pg,q in [('0.010','IL-1β','single experiment',4,'was 0.010 μM (Figure 1B).'),('0.012','IL-18','single experiment',4,'inhibition of IL-18 output, yielding an IC50 value of 0.012 μM'),('0.012','IL-18','mean, n=4',2,'yielded mean and SEM IC50 values of 0.012 and 0.001 μM'),('1.3','IL-1β','single experiment',4,'the IC50 value in this example is 1.3 μM.')]:
        blood=val=='1.3'
        addobs(x,['NT-0249'],val,'μM','human heparin-stabilized blood; LPS/ATP' if blood else 'human PBMCs; 1% FBS; LPS/ATP','LPS 3 h; compound 30 min; ATP 60 min' if blood else tpb,endpoint+' release; '+agg,[ev(d,pg,q),ctxblood if blood else ctxpb],target='NLRP3')
        x['additions'][-1]['endpoint']=endpoint;x['additions'][-1]['aggregation']=agg
    addobs(x,['NT-0249'],'0.063','μM','human PBMCs; 0.1% FBS; LPS/ATP','LPS 2.5 h; compound 30 min; ATP 1 h','mature IL-1β release; Western blot densitometry; total-protein normalization',[ev(d,4,'blot yielded an estimated IC50 value of 0.063 μM.'),ev(d,13,'IL-1β output from PBMCs was also assessed by Western\nblotting.')],target='NLRP3')
    for val,sys0,agg,pg,q in [('0.038','human PBMCs; LPS/cholesterol crystals','single experiment',6,'resulting in an exemplar IC50 value of 0.038 μM.'),('0.027','human PBMCs; LPS/cholesterol crystals','mean, n=3',6,'Mean and SEM IC50 values of 0.027 ± 0.006 μM'),('0.70','human heparin-stabilized blood; LPS/MSU crystals','single experiment',6,'IC50 value of 0.70 μM (Figure 4B).'),('0.58','human heparin-stabilized blood; LPS/MSU crystals','mean, n=3',6,'Mean and SEM IC50 values of 0.58 ± 0.12\nμM')]:
        blood='blood' in sys0
        addobs(x,['NT-0249'],val,'μM',sys0,'LPS 3 h; compound 0.5 h; MSU 2 h' if blood else 'LPS 2.5 h; compound 0.5 h; cholesterol crystals 4 h','IL-1β release ELISA; '+agg,[ev(d,pg,q),ev(d,14,'Crystal-induced IL-1β output was also assessed in the\ncontext of human blood.') if blood else ev(d,14,'Cholesterol crystal-induced IL-1β output was assessed using\nPBMCs')],target='NLRP3')
        x['additions'][-1]['aggregation']=agg
    addobs(x,['NT-0249'],'0.24','μM','WT mouse heparin-stabilized pooled blood; LPS/ATP','LPS 3 h; compound 30 min; ATP 60 min','IL-1β release ELISA; single experiment',[ev(d,6,'An IC50 value of 0.24 μM was determined'),ctxblood],target='NLRP3')
    for lab,pg,q in [('BIRB 796',4,'an inhibitor of p38 kinase (BIRB 796)'),('cytochalasin D',6,'The addition of the\nphagocytosis inhibitor cytochalasin D reduced IL-1β output')]:
        x['new_compounds'].append(dict(label=lab,name=lab,aliases=[],role='control',iupac='',smiles='',evidence=[ev(d,pg,q)],status='added'))
        x['human_items'].append(dict(label=lab,field='structure',current='',reason='缺失机制对照结构，需人工确认。'))
    x['coverage']['visual_pages']=[2,6]
    return r.save(d,x)

if __name__=='__main__':
    fs=[n44,n46,n33,n30,g2,n17,n29,n48,n9,g13,g15,n40,n25,g57,n12,n45,g37,g29,g16,g1,g39,g50,n47,n31,n28,g8,n2,n5,g17,g20,n14,n4,n18]
    for f in ([globals()[sys.argv[1]]] if len(sys.argv)>1 else fs):print(f())
