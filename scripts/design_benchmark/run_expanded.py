"""Resume the local 960-candidate-per-route experiment; no external API calls."""
from pathlib import Path
import subprocess,sys,os
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
OUT=ROOT/'outputs/design_expansion_20261016'
env={**os.environ,'PYTHONIOENCODING':'utf-8','PYTHONDONTWRITEBYTECODE':'1'}
def run(name,*args):subprocess.run([sys.executable,str(HERE/name),*args],cwd=ROOT,env=env,check=True)
if not (OUT/'protocol.json').exists():run('expanded_design.py','setup')
if any(not (OUT/t/m/'generation.json').exists() for t in ['nlrp3','gspt1'] for m in ['C','D','E']):run('expanded_design.py','cde')
if any(not (OUT/t/'F/generation.json').exists() for t in ['nlrp3','gspt1']):run('expanded_design.py','f')
run('expanded_finish.py','calculate')
run('expanded_finish.py','review')
run('expanded_finish.py','report')
subprocess.run(['node',str(HERE/'qa_expanded.cjs')],cwd=ROOT,env=env,check=True)
run('expanded_finish.py','complete')
run('expanded_finish.py','archive')
