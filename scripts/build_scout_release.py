"""Build a clean, reproducible source ZIP with a per-file SHA-256 manifest."""
import argparse,hashlib,json,zipfile
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
DIRS={'medchem_scout','scripts','auxiliary_scripts','docs','tests','examples'}
FILES={'.env.example','.gitattributes','.gitignore','README.md','pyproject.toml','requirements.txt','environment.yml','main.py','start-local.ps1','MANIFEST.in','AGENT_USAGE_OPTIMIZATION_MANUAL.md'}
SKIP={'__pycache__','.pytest_cache','.private','.git','runs','outputs','cache','build','dist'}

def build(out):
    entries={}
    for p in sorted(ROOT.rglob('*')):
        if not p.is_file():continue
        rel=p.relative_to(ROOT)
        if any(x in SKIP for x in rel.parts) or p.suffix in {'.pyc','.pyo','.jar','.log'}:continue
        if not (rel.parts[0] in DIRS or rel.as_posix() in FILES):continue
        entries[rel.as_posix()]=p.read_bytes()
    manifest={'schema':'medchem-scout-release/1','version':'0.1.1',
        'files':{n:hashlib.sha256(raw).hexdigest() for n,raw in entries.items()},
        'user_data_bundled':False,'credentials_bundled':False,'models_or_jar_bundled':False}
    entries['release_manifest.json']=(json.dumps(manifest,ensure_ascii=False,indent=2)+'\n').encode('utf-8')
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    archive=out/'MedChem_Scout-0.1.1-source.zip'
    with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED,compresslevel=9) as z:
        for name,raw in sorted(entries.items()):
            info=zipfile.ZipInfo('MedChem_Scout/'+name,(2026,12,10,0,0,0));info.compress_type=zipfile.ZIP_DEFLATED
            info.external_attr=0o100644<<16;z.writestr(info,raw)
    with zipfile.ZipFile(archive) as z:assert z.testzip() is None
    receipt={'archive':str(archive.resolve()),'sha256':hashlib.sha256(archive.read_bytes()).hexdigest(),'files':len(entries),'bytes':archive.stat().st_size}
    (out/(archive.name+'.sha256')).write_text(receipt['sha256']+'  '+archive.name+'\n',encoding='utf-8')
    print(json.dumps(receipt,indent=2))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',default=str(ROOT/'dist'));build(p.parse_args().out)
