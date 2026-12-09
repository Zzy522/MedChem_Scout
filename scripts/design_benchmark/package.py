from common import *
import zipfile
def main():
    manifest=[]
    for p in sorted(OUT.rglob('*')):
        if p.is_file() and p.suffix not in ('.zip','.tmp') and p.name!='artifact_manifest.json':
            manifest.append({'path':str(p.relative_to(OUT)).replace('\\','/'),'bytes':p.stat().st_size,'sha256':digest(p)})
    save(OUT/'artifact_manifest.json',manifest)
    dest=OUT/'design_benchmark_results.zip'
    with zipfile.ZipFile(dest,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p in sorted(OUT.rglob('*')):
            if p.is_file() and p.suffix not in ('.zip','.tmp'):z.write(p,str(p.relative_to(OUT)))
        for p in sorted((ROOT/'scripts/design_benchmark').glob('*')):
            if p.is_file() and p.suffix in ('.py','.cjs'):z.write(p,'reproducibility_scripts/'+p.name)
    emit({'zip':str(dest),'bytes':dest.stat().st_size,'files':len(manifest)})
if __name__=='__main__':main()
