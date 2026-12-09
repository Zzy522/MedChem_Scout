"""Write a live, read-only progress page and final delivery audit for this batch."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import time
import json
import csv
import io
import html
from collections import Counter
from scripts.run_vision_0926_batch import ROOT, CSV
from medchem_scout.core.checkpoints import read_json, atomic_json, atomic_bytes
from medchem_scout.vision.supplement import read_table

def main():
    output = ROOT/'vision'
    manifest = read_json(output/'manifest.json')
    while True:
        state = read_json(ROOT/'state.json', {})
        stats = []
        for a in manifest['articles']:
            results = [read_json(p,{}) for p in (output/a['folder']/'results').glob('*.json')]
            counts = Counter(r.get('status') for r in results)
            stats.append({'article':a['name'],'total':a.get('figure_count',0),
                'complete':counts['complete'],'error':counts['error'],
                'panels':sum(len(r.get('observations',[])) for r in results if r.get('status')=='complete')})
        summary = {'status':state.get('status'), 'complete':sum(s['complete'] for s in stats),
            'total':sum(s['total'] for s in stats),'errors':sum(s['error'] for s in stats),
            'articles':stats,'updated':time.strftime('%Y-%m-%d %H:%M:%S')}
        finished = (ROOT/'validation.json').exists()
        summary['validated'] = finished
        if finished:
            cols, rows = read_table(output/'results.csv')
            source_rows = read_table(CSV)[1]
            keys = {(r['DocumentID'],r['RecordID']) for r in source_rows}
            unmatched = [r for r in rows if (r['DocumentID'],r['CompoundID']) not in keys
                and any(r.get(c) for c in ['ProteomicsFolderName','WB_1','WB_2','WB_3','WB_4'])]
            stream = io.StringIO(newline='')
            writer = csv.DictWriter(stream,fieldnames=cols)
            writer.writeheader()
            writer.writerows(unmatched)
            atomic_bytes(output/'image_unmatched.csv',stream.getvalue().encode('utf-8-sig'))
            merged = read_table(output/'supplemented.csv')[1]
            summary.update(source_rows=len(source_rows), merged_rows=len(merged),
                rows_with_images=sum(any(r.get(c) for c in ['ProteomicsFolderName','WB_1','WB_2','WB_3','WB_4']) for r in merged),
                unmatched_image_compounds=len(unmatched))
        atomic_json(ROOT/'run_summary.json', summary)
        body = '<!doctype html><meta charset="utf-8"><meta http-equiv="refresh" content="30"><title>0926 图片补充任务</title><style>body{font:16px system-ui;max-width:1000px;margin:40px auto}td,th{padding:7px 20px;text-align:left;border-bottom:1px solid #ddd}</style>'
        body += '<h1>48 篇文章 · 图片活性补充</h1><p>状态：'+html.escape(str(summary['status']))+(' · 最终校验通过' if finished else ' · 处理中，结果尚未最终校验')+'</p>'
        body += f'<p>图片完成 {summary["complete"]}/{summary["total"]}；错误 {summary["errors"]}；更新时间 {summary["updated"]}</p>'
        if finished:
            body += '<p><a href="vision/molgluedb_annotated_0926_with_images.csv">完整合并 CSV</a> · <a href="vision/image_activity_0926.csv">独立图片 CSV</a> · <a href="vision/image_unmatched.csv">未匹配清单</a> · <a href="validation.json">校验报告</a></p>'
        body += '<p>图片与日志位于 vision/文章号/；原始 CSV 保持不变。本页每 30 秒刷新。</p><table><tr><th>文章</th><th>完成/总数</th><th>错误</th><th>实验面板</th></tr>'
        for s in stats:
            body += f'<tr><td><a href="vision/{s["article"]}/review.html">{s["article"]}</a></td><td>{s["complete"]}/{s["total"]}</td><td>{s["error"]}</td><td>{s["panels"]}</td></tr>'
        atomic_bytes(ROOT/'progress.html',(body+'</table>').encode('utf-8'))
        if finished or state.get('status')=='failed':
            print(json.dumps(summary,ensure_ascii=False),flush=True)
            return
        time.sleep(30)

if __name__=='__main__':
    main()
