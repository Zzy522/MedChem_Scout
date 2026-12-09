"""Reproducible image supplement of the approved 0926 export."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import json
import threading
import shutil
import csv
import io
from medchem_scout.core.checkpoints import atomic_json, read_json
from medchem_scout.molglue.jobs import prepare_config
from medchem_scout.vision.assets import prepare
from medchem_scout.vision.supplement import read_table, seed_compounds
from medchem_scout.vision.pipeline import extract
from medchem_scout.vision.workbench import run
from medchem_scout.vision.client import VisionClient
from medchem_scout.config.settings import Settings

BASE = Path(__file__).resolve().parents[1]
SOURCE = BASE/'runs/molglue/c479ebabe89e4f0f89f3d3d07314cadc'
CSV = SOURCE/'exports/ee499568060b/molgluedb_annotated_0926.csv'
ROOT = BASE/'runs/molglue/09260926a4794b10b893d3d07314cadc'
INSTRUCTION = '''以补充化合物数据库为目的，遵守原有JSON结构。每个化合物单独记录observation，简洁描述实验类型、检测蛋白、相对对照变化和明确活性结果；conditions记录细胞系、浓度、时间，缺失留空。保留图中原始标签，仅凭文献明确依据匹配候选化合物。WB使用条带增强/减弱/无明显变化等定性观察，区分总蛋白与磷酸化变化，不据此断言直接结合、降解机制或精确DC50/Dmax/IC50。蛋白组学记录实验类型、明确变化蛋白和方向；数值和单位仅记录明确标注或标记估读，不把所有变化蛋白认定为靶点。检测蛋白、内参、组学变化蛋白和作者确认靶点分别填写。正文支持的结论说明来源。多化合物面板逐一描述对应泳道，不复制面板总体结论，标记对照及联合处理，DMSO/vehicle不作为入库化合物。裁剪保留化合物标签、蛋白名、内参、条件、坐标轴及图例，共享面板只裁一次。归属或边界不确定时说明具体原因，不强行匹配。使用简洁中文，化合物和蛋白名称及单位保留原文，不输出背景知识或无证据机制。'''

def main():
    ROOT.mkdir(parents=True, exist_ok=True)
    columns, rows = read_table(CSV)
    docs = sorted({r['DocumentID'] for r in rows})
    config = read_json(ROOT/'config.json') or prepare_config(dict(execution_mode='supplement', vision_source=str(SOURCE),
        vision_articles=docs, vision_csv=str(CSV), vision_workers=4,
        vision_model='deepseek-flash', vision_instruction=INSTRUCTION), ROOT)
    atomic_json(ROOT/'state.json', {'status':'running','tasks':{},'execution_mode':'supplement'})
    output = ROOT/'vision'
    manifest = read_json(output/'manifest.json') or prepare(SOURCE/'config.json', output, docs)
    atomic_json(ROOT/'preflight.json', {'rows':len(rows),'articles':len(docs),'inventory':manifest['articles']})
    print(json.dumps({'root':str(ROOT),'prepared':sum(a['status']=='prepared' for a in manifest['articles']),
        'figures':sum(a.get('figure_count',0) for a in manifest['articles']),
        'missing':[a['name'] for a in manifest['articles'] if a['status']!='prepared']},ensure_ascii=False),flush=True)
    seed_compounds(CSV, output, manifest)
    if '--prepare-only' in sys.argv:
        return
    stop = threading.Event()
    client = VisionClient(Settings(), config['vision_model'], stop=stop)
    if not (ROOT/'pilot_passed.json').exists():
        errors = extract(output, client, articles=['118'], figures=['p8-b137','p8-b138'], workers=2, instruction=INSTRUCTION)
        atomic_json(ROOT/'pilot_check.json', {'errors':errors})
        if errors:
            raise RuntimeError('Pilot failed; inspect pilot_check.json before bulk extraction')
        atomic_json(ROOT/'pilot_passed.json', {'articles':['118'],'figures':['p8-b137','p8-b138']})
    if '--pilot-only' in sys.argv:
        return
    if not (ROOT/'pilot_second.json').exists():
        errors = extract(output, client, articles=['117'], figures=['p6-b88'], workers=1, instruction=INSTRUCTION)
        atomic_json(ROOT/'pilot_second.json', {'errors':errors})
        if errors:
            raise RuntimeError('Second pilot failed; inspect pilot_second.json')
    state = run(ROOT, config, stop, client)
    outcols, merged = read_table(output/'supplemented.csv')
    assert len(rows)==len(merged)
    assert all(all(a[c]==b[c] for c in columns) for a,b in zip(rows,merged)), 'Original CSV changed'
    missing = [r[c] for r in merged for c in ['WB_1','WB_2','WB_3','WB_4'] if r.get(c) and not (output/r[c]).is_file()]
    missing += [p for r in merged for p in r.get('ProteomicsFolderName','').split(';') if p and not (output/p).is_file()]
    assert not missing, missing
    shutil.copy2(output/'results.csv', output/'image_activity_0926.csv')
    shutil.copy2(output/'supplemented.csv', output/'molgluedb_annotated_0926_with_images.csv')
    vcols, visual = read_table(output/'results.csv')
    stream = io.StringIO(newline='')
    writer = csv.DictWriter(stream, fieldnames=vcols)
    writer.writeheader()
    writer.writerows(r for r in visual if r['CompoundID'].startswith('unresolved-'))
    (output/'image_unmatched.csv').write_bytes(stream.getvalue().encode('utf-8-sig'))
    atomic_json(ROOT/'validation.json', {'original_rows':len(rows),'merged_rows':len(merged),'original_fields_preserved':True,
        'missing_image_paths':missing,'status':state['status']})
    print('FINISHED '+str(output),flush=True)

if __name__ == '__main__':
    try:
        main()
    except Exception as exc:
        state = read_json(ROOT/'state.json', {})
        state.update(status='failed', batch_error=type(exc).__name__+': '+str(exc))
        atomic_json(ROOT/'state.json', state)
        raise
