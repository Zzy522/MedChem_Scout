"""Assemble existing audited scores for recalling development-set membership.

Does not change Gold, predictions, evaluation decisions, or split membership.
Produces a single UTF-8 BOM CSV; CP-E scores are explicitly snapshot scores.
"""
import csv
import hashlib
import math
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / 'outputs/benchmark_final_evaluation_20260906'
PATHS = {
    'article': BASE / 'activity/article_metrics.csv',
    'compound': BASE / 'activity/compound_audit.csv',
    'prediction': BASE / 'activity/prediction_audit.csv',
    'structure': BASE / 'structure/id_aligned_paper_metrics.csv',
    'metadata': ROOT / 'outputs/activity_review_packages_v1/upload_checklist.csv',
}
OUT = ROOT / 'outputs/benchmark_scores_60_20260906.csv'


def read(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def divide(n, d):
    return n / d if d else None


def score(tp, npred, ngold):
    return (divide(tp, npred), divide(tp, ngold), divide(2 * tp, npred + ngold))


def numeric(s):
    try:
        value = float(s)
        return value if math.isfinite(value) else None
    except (TypeError, ValueError):
        return None


def main():
    articles = read(PATHS['article'])
    assert len(articles) == len({r['article_uid'] for r in articles}) == 60
    meta = {r['article_uid']: r for r in read(PATHS['metadata'])}
    compounds = defaultdict(list)
    preds = defaultdict(list)
    for r in read(PATHS['compound']):
        compounds[r['article_uid']].append(r)
    for r in read(PATHS['prediction']):
        preds[r['article_uid']].append(r)
    structures = {}
    for r in read(PATHS['structure']):
        if r['policy'] != 'P1_strict_end_to_end':
            continue
        aid = f"{r['journal']}_{r['article_type'].upper()}_{int(r['sample_id']):02d}"
        key = (aid, r['stage'], r['equivalence'])
        assert key not in structures
        structures[key] = r
    hashes = {k: hashlib.sha256(p.read_bytes()).hexdigest() for k, p in PATHS.items()}
    rows = []
    for a in sorted(articles, key=lambda r: (r['group'], int(r['article_uid'].split('_')[-1]))):
        aid = a['article_uid']
        m = meta[aid]
        cc = compounds[aid]
        pp = preds[aid]
        ng = sum(int(c['in_gold']) for c in cc)
        correct = sum(int(c['complete_correct']) for c in cc if c['in_gold'] == '1')
        scored_ids = {p['compound_key'] for p in pp if p['status'] in {'TP', 'FP'}}
        npred = len(scored_ids)
        assert ng == int(a['gold_compounds'])
        assert correct == int(a['complete_correct'])
        assert {c['compound_key'] for c in cc if c['complete_correct'] == '1'} <= scored_ids
        cp, cr, cf = score(correct, npred, ng)
        tp, fp, fn = (int(a[k]) for k in ('tp', 'fp', 'fn'))
        ap, ar, af = score(tp, tp + fp, tp + fn)
        for expected, key in zip((ap, ar, af), ('precision', 'recall', 'f1')):
            old = numeric(a[key])
            assert expected == old or (expected is not None and old is not None and abs(expected-old) < 1e-12)
        row = {
            'article_uid': aid,
            '期刊_类型组': a['group'],
            '期刊': a['journal'],
            '文章类型': a['article_type'],
            'sample_id': m['sample_id'],
            '论文PDF文件名': m['main_source_files'].replace('\\', '/').split('/')[-1],
            '是否开发论文_待用户填写': '是_用户已确认' if aid == 'JMC_DEGRADER_07' else '待回忆',
            '回忆依据_待用户填写': '用户明确记得用于提示词开发' if aid == 'JMC_DEGRADER_07' else '',
            '活性词条_F1': af,
            '活性词条_F1组内排名': None,
            '全部活性化合物_F1': cf,
            '全部活性化合物_F1组内排名': None,
            '结构_CP_E_手性敏感_F1': None,
            '结构_CP_E_手性敏感_F1组内排名': None,
            '活性词条_Precision': ap,
            '活性词条_Recall': ar,
            '活性词条_TP': tp,
            '活性词条_FP': fp,
            '活性词条_FN': fn,
            '活性原始预测行数': int(a['pred_raw']),
            '活性计分预测行数': tp + fp,
            '活性Gold词条数': int(a['gold_rows']),
            '额外关系未计分数': int(a['target_gold_uncovered']),
            'Gold支持辅助关系数': int(a['target_supported_aux']),
            '范围外预测数': int(a['excluded_scope']),
            '全部活性化合物_Precision': cp,
            '全部活性化合物_Recall': cr,
            '全部活性化合物_正确数': correct,
            '全部活性化合物_计分预测数': npred,
            '全部活性化合物_Gold数': ng,
            '全部活性化合物_至少缺一项数': int(a['missing_compounds']),
            '全部活性化合物_至少错一项数': int(a['error_compounds']),
        }
        for mode, label in [('stereo_sensitive', '手性敏感'), ('connectivity_only', '连接结构')]:
            s = structures.get((aid, 'E', mode))
            prefix = f'结构_CP_E_{label}_'
            for sk, name in [('precision', 'Precision'), ('recall', 'Recall'), ('f1', 'F1')]:
                row[prefix + name] = numeric(s[sk]) if s else None
            for sk, name in [('correct', '正确数'), ('predicted', '预测身份数'), ('n_gold', 'Gold数'), ('missing', '缺失数')]:
                row[prefix + name] = int(s[sk]) if s else 0
            row[prefix + '非正确预测数'] = int(s['predicted']) - int(s['correct']) if s else 0
        for stage in 'ABCD':
            s = structures.get((aid, stage, 'stereo_sensitive'))
            row[f'结构_CP_{stage}_手性敏感_F1'] = numeric(s['f1']) if s else None
        row.update({
            '成绩用途': '帮助回忆开发论文；尚未划分12篇开发集与48篇测试集',
            '结构成绩口径': '既有P1同篇身份对齐CP-E快照；不代表最终CSV；源表C标记对齐待核查',
            '活性成绩口径': '既有Gold覆盖评分；额外186条关系全库未计分；PK及other_targets按整行',
            '排名说明': '组内按对应F1降序并列排名；1最高；空白表示NA；不自动指定开发集',
            '已知篇目备注': (
                '无可评分小分子结构Gold，结构成绩NA' if aid == 'EJMC_DEGRADER_05'
                else 'D49aa的CP-E与最终CSV存在差异，待核查' if aid == 'JMC_AGONIST_03'
                else 'LLC0424的CP-E与最终CSV存在差异，待核查' if aid == 'JMC_DEGRADER_10'
                else '10/10&、11/11&、12/12&及源表C标记待核查' if aid == 'JMC_INHIBITOR_11'
                else 'Danuglipron冲突结构Gold已排除' if aid == 'JMC_AGONIST_23'
                else '作者确认同提示词与规则的补运行，纳入60篇' if aid == 'JMC_INHIBITOR_34'
                else ''
            ),
            '正文原始路径': m['main_source_files'],
            '活性逐篇指标来源': str(PATHS['article']),
            '活性逐篇指标SHA256': hashes['article'],
            '化合物审计来源': str(PATHS['compound']),
            '化合物审计SHA256': hashes['compound'],
            '预测审计来源': str(PATHS['prediction']),
            '预测审计SHA256': hashes['prediction'],
            '结构逐篇指标来源': str(PATHS['structure']),
            '结构逐篇指标SHA256': hashes['structure'],
        })
        rows.append(row)
    for group in sorted({r['期刊_类型组'] for r in rows}):
        group_rows = [r for r in rows if r['期刊_类型组'] == group]
        assert len(group_rows) == 10
        for name in ['活性词条_F1', '全部活性化合物_F1', '结构_CP_E_手性敏感_F1']:
            for row in group_rows:
                value = row[name]
                row[name + '组内排名'] = None if value is None else 1 + sum(
                    r[name] is not None and r[name] > value + 1e-12 for r in group_rows
                )
    with OUT.open('w', encoding='utf-8-sig', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows([{k: 'NA' if v is None else v for k, v in r.items()} for r in rows])
    saved = read(OUT)
    assert len(saved) == 60
    assert len({r['article_uid'] for r in saved}) == 60
    assert sum(r['是否开发论文_待用户填写'] == '是_用户已确认' for r in saved) == 1
    assert sum(int(r['活性词条_TP']) for r in saved) == 3233
    assert sum(int(r['活性词条_FP']) for r in saved) == 102
    assert sum(int(r['活性词条_FN']) for r in saved) == 83
    assert sum(int(r['全部活性化合物_正确数']) for r in saved) == 1347
    assert sum(int(r['全部活性化合物_计分预测数']) for r in saved) == 1403
    assert sum(int(r['结构_CP_E_手性敏感_Gold数']) for r in saved) == 2426
    assert sum(int(r['结构_CP_E_手性敏感_正确数']) for r in saved) == 2314
    print({'output': str(OUT), 'rows': len(saved), 'groups': dict(Counter(r['期刊_类型组'] for r in saved)),
           'columns': len(saved[0]), 'sha256': hashlib.sha256(OUT.read_bytes()).hexdigest()})
    print({k: v for k, v in next(r for r in saved if r['article_uid']=='JMC_DEGRADER_07').items()
           if k in {'article_uid','活性词条_F1','全部活性化合物_F1','结构_CP_E_手性敏感_F1'}})


if __name__ == '__main__':
    main()
