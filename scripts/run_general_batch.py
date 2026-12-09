"""CLI for the same general workflow used by the web workbench."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import argparse,json
from medchem_scout.config.settings import Settings
from medchem_scout.core.checkpoints import atomic_json,read_json,RunLock
from medchem_scout.general.ingest import discover
from medchem_scout.general.ocr import OCRStore,run_ocr


def main():
    p=argparse.ArgumentParser()
    p.add_argument('inputs',nargs='*');p.add_argument('--manifest');p.add_argument('--output',required=True)
    p.add_argument('--cache',default='runs/general_cache');p.add_argument('--mode',choices=['ocr','extract','parsed'],default='ocr')
    p.add_argument('--parse-manifest',help='导入已完成OCR的parse_manifest.json；验证正文与解析文件校验和')
    p.add_argument('--profile-file',help='使用工作台导出的自定义属性JSON')
    p.add_argument('--si-mode',choices=['targeted','full'],default='targeted')
    p.add_argument('--workers',type=int,default=3);p.add_argument('--profile',choices=['inhibitor','degrader'],default='inhibitor')
    p.add_argument('--select',nargs='*');args=p.parse_args()
    output=Path(args.output);output.mkdir(parents=True,exist_ok=True);s=Settings()
    if not 1<=args.workers<=4:p.error('workers必须为1至4')
    groups=read_json(Path(args.manifest)) if args.manifest else []
    if args.parse_manifest:
        OCRStore(args.cache,s).import_manifest(args.parse_manifest)
        if not groups and not args.inputs:groups=[{**g,'status':'ready'} for g in read_json(Path(args.parse_manifest))['entries'] if g['status']=='completed']
    if not groups:
        for path in args.inputs:
            found=discover(path,args.cache)
            for g in found:g['dataset']=Path(path).name
            groups+=found
    if args.select:groups=[g for g in groups if g['name'] in args.select or g['article_id'] in args.select]
    if not groups:p.error('没有选中文献，请提供输入目录或清单')
    from medchem_scout.general.service import normalize_groups
    from medchem_scout.general.profiles import template,validate
    groups=normalize_groups(groups)
    profile=validate(read_json(Path(args.profile_file))) if args.profile_file else template(args.profile)
    profile['si_mode']=args.si_mode
    config={'groups':groups,'profile':profile,'cache':str(Path(args.cache).resolve()),'workers':args.workers,'mode':args.mode}
    def emit(name,status):print(json.dumps({'article':name,'status':status},ensure_ascii=True),flush=True)
    if args.mode=='ocr':
        with RunLock(output/'run.lock'):
            atomic_json(output/'input_manifest.json',groups);atomic_json(output/'config.json',config)
            result=run_ocr(groups,args.cache,output,s,args.workers,emit=emit)
    else:
        from medchem_scout.general.workflow import GeneralWorkflow
        result=GeneralWorkflow(output,config,settings=s,emit=emit).run()
    print(json.dumps({'status':result['status'],'output':str(output.resolve())},ensure_ascii=True))


if __name__=='__main__':main()
