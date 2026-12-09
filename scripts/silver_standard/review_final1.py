from reviewer import *
import re, csv, io
from rdkit import Chem

def ev(d,p,q=None,source='MAIN'):
    s=next(s for s in d['sources'] if s['key']==source)
    t=next(x['text'] for x in s['pages'] if x['page']==p)
    return evidence(d,source,p,q if q is not None else t[:180])
def start(target,paper,visual=[]):
    d=item(target,paper);r=blank(d,'source_review_1_final')
    r['coverage']={'main_pages_read':[p['page'] for p in d['sources'][0]['pages']], 'visual_pages':visual,'identity_sources_read':[], 'gap_check_complete':True}
    return d,r

def h(row,field,reason,current=None):
    row['fields'][field]='H';row['human_reasons'][field]=reason
    if current is not None:row.setdefault('current_values',{})[field]=current

def correct(row,field,value):
    row['fields'][field]='W';row.setdefault('corrections',{})[field]=value

def obs(row, d, o, page, quote=None):
    row['fields']={k:('C' if k in ('metric','value','inequality','binding') or o.get(k) else 'N') for k in FIELDS}
    row['evidence']=[ev(d,page,quote)]

def identity(row,d,c,page,source='MAIN',quote=None,structure=False):
    row['fields']={k:('C' if c.get('smiles' if k=='structure' else k) else 'N') for k in IFIELDS}
    row['evidence']=[ev(d,page,quote,source)]
    if c.get('smiles') and not structure:h(row,'structure','需人工核验结构图与SMILES逐原子及立体对应；当前内容保留待核。',c['smiles'])

def add(r,d,label,field,value,unit,target,system,page,quote,time='',method=''):
    r['additions'].append({'status':'added','labels':[label],'field':field,'value':value,'unit':unit,'target':target,'system':system,'time':time,'method':method,'evidence':[ev(d,page,quote)]})

def paper27():
    d,r=start('nlrp3',27,[4,5,6]);r['coverage']['identity_sources_read']=['S2']
    pb={'CP-456,773':('0.030','2.9'),'1':('1.6','29'),'2':('0.036','0.16'),'3':('>40','>40'),'4':('0.44','1.0'),'5':('>40','>40'),'6':('>40','>40'),'7':('5.5','6.8'),'8':('1.6','5.5'),'9':('>20','>20'),'10':('>20','>20'),'11':('0.97','2.9'),'12':('1.4','19'),'13':('0.93','1.1'),'14':('0.59','3.9'),'15':('1.5','2.4'),'16':('0.44','1.3'),'17':('3.2','19'),'18':('0.81','13'),'19':('10','>20'),'20':('1','9.2'),'21':('1.9','9.4'),'22':('0.023','0.14'),'23':('0.19','1.7'),'24':('0.0078','0.042'),'25':('0.27','1.4'),'26':('0.014','0.020'),'27':('0.0021','0.013'),'28':('0.0013','0.023'),'29':('0.00015','0.0052'),'30':('0.00058','0.013'),'31':('0.00056','0.0057'),'32':('0.00062','0.033'),'33':('0.12','>0.5'),'NT-0796':('0.00032','0.0068'),'NDT-19795':('0.066','4.7')}
    for o,row in zip(d['observations'],r['observations']):
        label=o['labels'][0]; i=int(label) if label.isdigit() else 100
        p=3 if label in ('CP-456,773','1','2') else (4 if i<=21 else (5 if i<=28 else 6))
        if o.get('target','').startswith('CYP'):p=6
        q={3:'Table 1. Example Compounds from the Urea Series',4:'Table 2. Urea Replacement' if i<=6 else 'Table 3. Synthesis and SAR of Phenyl Carbamates',5:'Table 4. Phenyl Carbamates: Combination of Potent R1',6:'Table 5. Lead Optimization and Selection of NT-0796'}[p]
        obs(row,d,o,p,q)
        if o.get('target','') in ('','IL-1β release'):
            v=pb[label][1 if ('whole blood' in o.get('system','').lower() or o.get('system')=='WB') else 0]
            raw=o['value'].split('±')[0].strip()
            if re.sub(r'[^<>]','',raw)!=re.sub(r'[^<>]','',v) or float(re.sub(r'[^0-9.]','',raw))!=float(re.sub(r'[^0-9.]','',v)):correct(row,'value',v)
            if not o.get('target'):row['missing_fields']['target']={'status':'added','value':'IL-1β release (NLRP3 inflammasome)'}
            if not o.get('method'):row['missing_fields']['method']={'status':'added','value':'IL-1β ELISA, LPS/ATP-stimulated cells'}
            row['missing_fields']['time']={'status':'added','value':'3 h LPS priming; compound 30 min; ATP 60 min'}
            row['evidence'].append(ev(d,13,'Varying\nconcentrations of the test compound were then introduced, and the\nplates were incubated for a further 30 min.'))
        if label=='33':row['notes']='正文明确该表观活性可归因约0.1% NT-0796杂质。'
    rows=list(csv.DictReader(io.StringIO(d['sources'][2]['pages'][0]['text'])))
    for c,row in zip(d['compounds'],r['identities']):
        sr=next(x for x in rows if x['Compound']==c['label']);line=next(x for x in d['sources'][2]['pages'][0]['text'].splitlines() if sr['SMILES'] in x)
        identity(row,d,c,None,'S2',line,True)
        if c['smiles']:
            if Chem.MolToSmiles(Chem.MolFromSmiles(c['smiles']))!=Chem.MolToSmiles(Chem.MolFromSmiles(sr['SMILES'])):correct(row,'structure',sr['SMILES'])
        else:row['additions']['structure']={'status':'added','smiles':sr['SMILES']}
        if c['iupac']:
            matches=[(p['page'],p['text']) for p in d['sources'][0]['pages'] if normalize(c['iupac']).lower() in normalize(p['text']).lower()]
            if matches:row['evidence'].append(ev(d,matches[0][0],c['iupac']))
            else:h(row,'iupac','原名与正文排版需人工复核；结构由作者CSV独立核验。',c['iupac'])
    for target in ['ASC speck formation','IL-6 release','TNFα release','CYP1A2/2B6/2C8/2C9/2C19/2D6/3A4','hERG']:
        v='0.0021' if target.startswith('ASC') else ('>2' if target in ['IL-6 release','TNFα release'] else '>30')
        add(r,d,'NT-0796','IC50',v,'μM',target,'THP1-ASC-GFP cells' if target.startswith('ASC') else ('human PBMCs' if 'release' in target else 'in vitro safety assay'),7,'Table 6. In Vitro Safety Studies for NT-0796',method='image analysis' if target.startswith('ASC') else ('ELISA' if 'release' in target else 'patch clamp' if target=='hERG' else 'human liver microsomes'))
    print(save(d,r))
if __name__=='__main__':
    import sys
    globals()['paper'+sys.argv[1]]()

def paper11():
    d,r=start('nlrp3',11,[4,5,6])
    for i,(o,row) in enumerate(zip(d['observations'],r['observations'])):
        p=6 if i<2 or i>=37 else (4 if i<=13 else 5)
        obs(row,d,o,p,'with a dissociation constant (KD) of 34 nM' if i<2 else 'IL-1β inhibition IC50 (nM)')
        if i<2:
            row['evidence'].append(ev(d,6,'control MCC950 (KD = 358 nM)'))
            row['missing_fields']['time']={'status':'added','value':'association 60 s; dissociation 120 s'}
            row['evidence'].append(ev(d,20,'association phase of 60 s, followed by a dissociation phase of 120 s'))
    for c,row in zip(d['compounds'],r['identities']):
        label=c['label'];p=4 if label.startswith('A') else (5 if label=='MCC950' or int(label[1:])<=22 else 6)
        identity(row,d,c,p,quote='Inhibitory activity of compounds',structure=True)
        if c['iupac']:
            n=normalize(c['iupac']).lower();hits=[p for p in d['sources'][0]['pages'] if n in normalize(p['text']).lower()]
            if hits:row['evidence'].append(ev(d,hits[0]['page'],c['iupac']))
            else:
                # Line-end discretionary hyphenation differs; explicit labelled chemistry entry was read.
                h(row,'iupac','名称断行、连接号需人工复核；正文对应合成条目与结构图已定位。',c['iupac'])
        if label=='B7':
            row['additions']['iupac']={'status':'added','value':'2-(3-Ethyl-1-((6-fluoropyridin-3-yl)methyl)ureido)-N-(1,2,3,5,6,7-hexahydro-s-indacen-4-yl)acetamide'}
            row['additions']['structure']={'status':'added','smiles':'CCNC(=O)N(CC(=O)Nc1c2c(cc3c1CCC3)CCC2)Cc1ccc(F)nc1'}
            row['evidence'].append(ev(d,15,'(6-fluoropyridin-3-yl)methyl)ureido)'))
        if label=='B28':row['additions']['structure']={'status':'added','smiles':'CCNC(=O)N(CC(=O)Nc1c(CC)cccc1CC)Cc1cccnc1'}
        if label=='B30':row['additions']['structure']={'status':'added','smiles':'CCNC(=O)N(CC(=O)NC1c2ccccc2-c2ccccc21)Cc1cccnc1'}
    r['notes']='完整正文22页，表1–4及SPR逐行核对；不存在正文未收录的其他IC50/Ki/Kd。结构按共用骨架及逐行取代基核验。'
    print(save(d,r))
def paper37():
    d,r=start('nlrp3',37,[6,7,8])
    for i,(o,row) in enumerate(zip(d['observations'],r['observations'])):
        p=4 if i in (0,30) else (6 if 2<=i<=23 else 7)
        q='the results revealed a KD of 84 nM' if i==0 else ('an IC50 of 0.91 μM' if i==30 else ('IC50 (μM)'))
        obs(row,d,o,p,q)
        if i==0:
            row['missing_fields']['time']={'status':'added','value':'40 min compound/protein incubation'}
            row['evidence'].append(ev(d,14,'the labeled NLRP3 protein for 40 min'))
        if i==30:
            row['missing_fields']['time']={'status':'added','value':'LPS 4.5 h; compound 30 min; ATP 30 min'}
            row['evidence'].append(ev(d,14,'BMDMs were \nsimilarly treated as described with J774.A1 cells followed by ELISA'))
    for c,row in zip(d['compounds'],r['identities']):
        p=7 if c['label'] in ('1','MCC950') or int(c['label'])>=42 else 6
        identity(row,d,c,p,quote='Table 1',structure=True)
        if c['label']=='1':row['additions']['structure']={'status':'added','smiles':'C#CCNS(=O)(=O)c1ccc(CCN(Cc2cc(Cl)ccc2OCCC)C(=O)Cc2ccsc2)cc1'}
        if c['iupac']:
            hits=[p for p in d['sources'][0]['pages'] if normalize(c['iupac']).lower() in normalize(p['text']).lower()]
            if hits:row['evidence'].append(ev(d,hits[0]['page'],c['iupac']))
            else:h(row,'iupac','正文合成名称存在排版断词，需人工逐字符复核；保留当前名称。',c['iupac'])
    for label in ('11','17','19'):
        for target in ('NLRC4','AIM2'):
            add(r,d,label,'IC50','>10','μM',target+' inflammasome-mediated IL-1β production','J774A.1',3,'the IC50 for all three \ncompounds is > 10 μM for both NLRC4 and AIM2 inflammasomes',time='LPS/compound 1 h; flagellin 6 h or poly(dA:dT) 4 h',method='ELISA')
    r['notes']='正文16页已核；表1、图4/5核对；缺失的次级靶点IC50按实际NLRC4/AIM2补入；无从单浓度抑制率推算IC50。'
    print(save(d,r))
