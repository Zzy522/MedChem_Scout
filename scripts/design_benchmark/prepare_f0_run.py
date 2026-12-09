"""Freeze historical F and prepare a project-KB-free generation input directory."""
import ast,json,hashlib,shutil
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];OLD=ROOT/'outputs/design_expansion_20261016';OUT=ROOT/'outputs/design_F0_20261016';ISO=ROOT/'.runtime/f0_isolated'
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def write(p,v):p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(v,ensure_ascii=False,indent=2),encoding='utf-8')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def extract(path,names):
    text=path.read_text(encoding='utf-8');tree=ast.parse(text)
    return '\n\n'.join(ast.get_source_segment(text,n) for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in names)
def main():
    OUT.mkdir(exist_ok=True);ISO.mkdir(parents=True,exist_ok=True);sources={};mapping={};budgets={};tasks=read(OLD/'inputs/tasks.json')
    source_files=[OLD/'inputs/tasks.json',OLD/'protocol.json',ROOT/'scripts/design_benchmark/expanded_design.py',ROOT/'scripts/design_benchmark/expanded_finish.py',ROOT/'scripts/design_benchmark/screen.py']
    for target in ['nlrp3','gspt1']:
        source_files.extend((OLD/target/'F').glob('*.json'));source_files.extend((OLD/target/'F'/'design_trace').glob('*.json'))
        source_files.append(ROOT/f'outputs/curated_design_20261015/{target}/library/curated_knowledge.json')
        attempts=sum(len(read(p)['proposals']) for p in (OLD/target/'F'/'design_trace').glob('*.json'));budgets[target]=attempts
        parents=[]
        for i,t in enumerate([x for x in tasks if x['target']==target],1):
            pid=f'{target}_P{i}';mapping[pid]={'original_parent_id':t['id'],'original_parent_name':t['name']}
            parents.append({'id':pid,'smiles':t['parent_smiles']})
        payload={'target':target,'parents':parents,'goal':'Design chemically plausible candidate inhibitors' if target=='nlrp3' else 'Design chemically plausible candidate degraders',
          'design_freedom':'Open core, ring-system, connectivity, linker and substituent changes permitted; single or combined actions. No requirement to retain original core or use every parent equally.',
          'input_boundary':'Only these anonymous starting structures, target and generic chemical tools are provided. No project measurements, SAR, historical designs or curated library may be accessed.',
          'target_unique_output':960,'local_expansion_attempt_cap':attempts,'seed':20261016,
          'execution':'Agent authors framework and fragment hypotheses; local software assembles, deduplicates and preselects. Not one independent LLM emission per molecule.',
          'preselection':'1 - .001*max(0,MW-500) - .05*max(0,cLogP-4.5) - .02*max(0,rotors-8); generic diversity selector; family round-robin. No project reference scoring in generation.',
          'family_schema':{'parent_id':pid,'label':'short chemistry operation','template':'SMILES with one or more terminal * attachment atoms','palettes':[['single-attachment fragment SMILES']], 'rationale':'generic structural rationale, no activity claims'}}
        write(ISO/f'{target}_input.json',payload)
    for p in source_files:sources[str(p)]=sha(p)
    write(OUT/'private/parent_mapping.json',mapping);write(OUT/'historical_source_hashes.json',sources)
    header='''# Generic chemistry utilities only; no project knowledge or source-file imports.\nimport json,hashlib,random,itertools,math\nfrom pathlib import Path\nfrom collections import Counter\nfrom rdkit import Chem,DataStructs,RDLogger\nfrom rdkit.Chem import Descriptors,Crippen,rdMolDescriptors,rdFingerprintGenerator\nRDLogger.DisableLog('rdApp.*')\nFPGEN=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048,includeChirality=True)\ndef fp(m): return FPGEN.GetFingerprint(m)\n'''
    functions=extract(ROOT/'scripts/design_benchmark/common.py',{'assemble','properties'})+'\n\n'+extract(ROOT/'scripts/design_benchmark/screen.py',{'diverse_select'})
    (ISO/'chemistry_tools.py').write_text(header+functions+'\n',encoding='utf-8')
    protocol={'status':'prepared_awaiting_isolated_agent_authorization','historical_F_unchanged':True,'historical_F_per_target':960,'F0_target_per_target':960,'external_llm_calls':0,
      'isolation':'fresh-context agent; sanitized input/file allowlist; no OS-enforced per-agent sandbox claimed; document actual accesses and any deviations',
      'generation_KB_access':False,'exact_known_removal':'Only after output freeze, as a common evaluation filter; no knowledge feedback to F0. Historical F removed known compounds during generation; report this asymmetry.',
      'attempt_caps':budgets,'historical_compute_budget':'original model tokens/time not fully logged; cannot claim exact compute matching',
      'selection_repetition':{'random_sample':'one frozen seeded sample of 15 eligible molecules per target/route; no LLM involved',
        'historical_baseline':'preserve original deterministic rule-assisted selection; do not pretend three reruns are independent LLM opinions',
        'proposed_stability_analysis':'three fresh-context, route-blinded assessments of the same initial branch candidate pools and frozen evidence, selecting up to 15 per branch. Randomize display order only; no prior decisions shown.',
        'scope':'F0 and F, both targets, final review only; separate from the unchanged historical baseline',
        'analysis':['pairwise Jaccard and shared top-k','per-molecule selection frequency 0/3 to 3/3','score dispersion if scores obtained','family coverage and property changes'],
        'reporting':'first prespecified run as primary list; all three runs retained. Consensus lists exploratory only; no cherry-picking best run; repeats do not count as new generation or human validation'}}
    write(OUT/'protocol.json',protocol)
    write(OUT/'isolated_input_manifest.json',{str(p):sha(p) for p in ISO.iterdir() if p.is_file()})
    print(json.dumps({'output':str(OUT),'isolated_inputs':str(ISO),'caps':budgets,'frozen_source_files':len(sources)}))
if __name__=='__main__':main()
