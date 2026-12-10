"""Small, versioned property definitions with explicit ownership and source scope."""
from copy import deepcopy
import re

COMMON = (' Extract only results reported by this study. Preserve the reported value, unit, inequality, uncertainty, target, '
          'experimental system, treatment duration, and assay method. Keep distinct experiments separate. Do not infer missing data. '
          'Attach verbatim source evidence and source IDs to every record. Write all generated descriptions in English; preserve source quotations exactly.')
SAR = ('Extract the authors\' own explicit SAR analyses comprehensively when they discuss SAR. Capture evidence-supported statements '
       'that inform ligand-based molecular design, covering each chemical series and relevant scaffold, substitution position, substituent, '
       'electronic or steric effect, linkage, stereochemistry, cyclization, potency, selectivity, and drug-like property. '
       'Retain negative SAR, inactive analogues, unsuccessful modifications, non-monotonic trends, exceptions, and design limitations reported by the authors. '
       'For an SAR-focused article, cover the analyzed positions and series thoroughly; do not reduce the output to a summary of the lead compound. '
       'Prioritize the authors\' analysis over generic background or unrelated mechanistic statements. Do not derive new SAR from numeric tables alone, '
       'invent causal explanations, or present your own hypotheses as author conclusions. Each record should express one complete design conclusion '
       'and may refer to multiple compounds when explicitly supported. Assign article, series, or compound scope according to the evidence; '
       'store article-level statements once rather than repeating them for every molecule. Preserve the authors\' wording in statement where possible. '
       'If useful, provide a faithful English design_summary, explicitly recorded as an evidence-based synthesis rather than a quotation. '
       'Supply verbatim evidence and source IDs for every statement. All generated text must be in English.')
INSTRUCTIONS = {
 'IC50': 'Extract explicitly reported half-maximal inhibitory concentrations (IC50). Distinguish biochemical inhibition, cellular functional inhibition, and proliferation assays. Do not substitute EC50, GI50, Ki, or Kd.',
 'Ki': 'Extract inhibition constants (Ki) explicitly reported by the authors. Do not calculate Ki from IC50 or substitute another potency or binding metric.',
 'Kd': 'Extract equilibrium dissociation constants (Kd or KD) explicitly reported by the authors. Identify the binding partners and measurement method. Do not substitute IC50 or Ki, and do not confuse equilibrium Kd with the kinetic dissociation rate constant kd or koff.',
 'DC50': 'Extract explicitly reported half-maximal degradation concentrations (DC50). Preserve the degraded protein, biological system, treatment duration, and other reported assay conditions. Do not substitute proliferation IC50, EC50, or GI50; do not relabel another metric as DC50.',
 'Dmax': 'Extract the maximal extent of degradation explicitly reported as Dmax or explicitly identified by the authors as maximal degradation. Preserve target, system, treatment duration, concentration context, and normalization reference when stated. A degradation percentage at a single fixed concentration must not automatically be treated as Dmax. Do not substitute a Ymin/Ymax value defined as residual or remaining protein, or calculate Dmax by subtracting it from 100.',
 'SAR': SAR,
}
RESERVED = {'ArticleID','CompoundID','DocumentID','EvidenceID','ObservationID','StatementID','SMILES','IUPAC','Name','ReviewFlags'}
RESERVED_KEYS={n.casefold() for n in RESERVED}|{'article_id','compound_id','document_id','evidence_id','observation_id','statement_id',
    'label','name','role','aliases','iupac','smiles','review_flags','manual_review','evidence','evidence_ids',
    'structure_candidates','iupac_candidates','sar_statement_ids','descriptors'}


def template(kind='inhibitor'):
    names = {'inhibitor':['IC50','Ki','Kd','SAR'], 'degrader':['DC50','Dmax','SAR'], 'custom':[]}[kind]
    return {'version':2,'name':kind,'output_language':'English','include_controls':True,'descriptors':False,'si_mode':'targeted','fields':[
        {'name':n,'instruction':INSTRUCTIONS[n] + ('' if n=='SAR' else COMMON),
         'scope':'auto' if n=='SAR' else 'compound','type':'text' if n=='SAR' else 'measurement',
         'sources':['main'] if n=='SAR' else ['main','activity_csv'],'enabled':True} for n in names]}


def validate(profile):
    p = deepcopy(profile)
    if not isinstance(p,dict) or not isinstance(p.get('fields'),list):
        raise ValueError('The configuration requires a fields array')
    seen=set()
    for f in p['fields']:
        n=f.get('name','') if isinstance(f,dict) else ''
        if (not isinstance(n,str) or not n.strip() or n!=n.strip() or len(n)>80
            or any(ord(c)<32 or c in '<>{}' for c in n) or n.casefold() in seen or n.casefold() in RESERVED_KEYS):
            raise ValueError('Invalid, duplicate or reserved property name: '+str(n))
        seen.add(n.casefold())
        if not isinstance(f.get('instruction'),str) or not f['instruction'].strip() or len(f['instruction'])>12000:
            raise ValueError(n+': Extraction prompts must be non-empty and no longer than 12,000 characters')
        if f.get('scope','compound') not in {'article','series','compound','auto'} or f.get('type','text') not in {'text','measurement','category'}:
            raise ValueError(n+': Invalid property scope or type')
        if not isinstance(f.get('enabled',True),bool):raise ValueError('enabled must be a boolean')
        sources=f.setdefault('sources',['main'])
        if not isinstance(sources,list) or not sources or set(sources)-{'main','activity_csv'}:
            raise ValueError('Property sources must be main text or activity CSV; SI is for IUPAC only')
        f.setdefault('scope','compound');f.setdefault('type','text');f.setdefault('enabled',True)
    if not any(f['enabled'] for f in p['fields']):raise ValueError('Enable at least one property')
    p.setdefault('name','custom');p['version']=2
    p.setdefault('include_controls',True);p.setdefault('descriptors',False)
    p['output_language']='English'
    p.setdefault('si_mode','targeted')
    if p['si_mode'] not in {'targeted','full'}:raise ValueError('SI mode must be targeted or full')
    return p
