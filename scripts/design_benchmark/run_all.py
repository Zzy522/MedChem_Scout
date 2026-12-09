"""Resumable execution entry point. Network phases require explicit endpoint authorization."""
from common import *
import subprocess,argparse
PYTHON=Path('D:/Users/miniconda3/envs/medchem-agent/python.exe')
def run(script,*args,python=PYTHON):
    cmd=[str(python),'-B',str(ROOT/'scripts/design_benchmark'/script),*args]
    env={**os.environ,'PYTHONIOENCODING':'utf-8','PYTHONDONTWRITEBYTECODE':'1'}
    subprocess.run(cmd,cwd=str(ROOT),env=env,check=True)
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--local-only',action='store_true',help='Only A/B generation and numeric filters; otherwise complete current-Agent direct workflow.');a=ap.parse_args()
    if not (OUT/'inputs/tasks.json').exists():run('prepare.py')
    if any(not pool_path(t,'A').exists() for t in ['nlrp3','gspt1']):run('generate.py','enumerate')
    for name in ['libinvent','genmol']:
        if any(not (OUT/t/'B3'/f'{name}_part.json').exists() for t in ['nlrp3','gspt1']):
            run('neural.py',name,python=ASSETS/f'.venv_{name}/Scripts/python.exe')
    run('generate.py','merge')
    if not a.local_only:
        run('direct_proposals.py')
    run('screen.py','calculate','--reuse-existing')
    if not a.local_only:
        run('direct_review.py','initial')
        run('direct_review.py','full')
    run('audit.py')
    if not a.local_only:run('finish_direct.py')
    run('report.py');run('package.py')
    emit({'finished':'local_only' if a.local_only else 'complete','html':str(OUT/'library_review.html')})
if __name__=='__main__':main()
