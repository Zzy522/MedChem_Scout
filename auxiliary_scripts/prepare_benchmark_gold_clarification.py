"""Create provenance-labelled Gold supplements, without rescoring or overwriting Gold."""
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

from rdkit import Chem

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'outputs/benchmark_gold_clarification_20260905'
GOLD = ROOT / 'outputs/cp_gold/deduplicated/SMILES_GOLD_within_paper_deduplicated.csv'
ACT = ROOT / 'outputs/activity_gold_evaluation_20260905'
PRED = Path('D:/Work/YJS/Agent/Test_pdf/All_in_output/boosttable/JMCInhibitor/export/compounds_smiles.csv')


def read(p):
    with p.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def write(p, rows):
    with p.open('w', encoding='utf-8-sig', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    original_sha = sha(GOLD)
    rows = read(GOLD)
    original_fields = list(rows[0])
    extra = ['supplement_provenance', 'independent_verification_status', 'supplement_source_file',
             'supplement_source_csv_row', 'supplement_source_sha256', 'original_smiles_source',
             'original_verification_status', 'original_iupac_source']
    enriched = [{**r, **{k: '' for k in extra}} for r in rows]
    added = []
    for line, r in enumerate(read(PRED), 2):
        if r['sample_id'] != '11' or r['compound_id'] not in {'10', '11', '12'}:
            continue
        assert r['smiles'].strip()
        assert not any(g['dataset'] == 'JMCInhibitor' and g['sample_id'] == '11' and r['compound_id'] in g['duplicate_compound_ids'].split(' | ') for g in rows)
        mol = Chem.MolFromSmiles(r['smiles'])
        assert mol is not None
        g = {k: '' for k in original_fields + extra}
        g.update(dataset='JMCInhibitor', journal='JMC', article_type='Inhibitor', sample_id='11',
                 compound_id=r['compound_id'], compound_name=r['compound_name'], smiles=r['smiles'],
                 compound_id_original=r['compound_id'], smiles_original=r['smiles'],
                 canonical_isomeric_smiles=Chem.MolToSmiles(mol, isomericSmiles=True),
                 canonical_connectivity_smiles=Chem.MolToSmiles(mol, isomericSmiles=False),
                 gold_structure_status='prediction_derived_reference_pending_independent_check',
                 dedup_source_row_count='1', duplicate_compound_ids=r['compound_id'],
                 duplicate_compound_names=r['compound_name'], dedup_note_conflict='False',
                 source_gold_file=str(PRED), source_row_numbers=str(line),
                 supplement_provenance='USER_REQUESTED_COPY_FROM_CSV_AUTHORITATIVE_PREDICTION_EXPORT',
                 independent_verification_status='NOT_INDEPENDENTLY_VERIFIED_THIS_RUN',
                 supplement_source_file=str(PRED), supplement_source_csv_row=str(line),
                 supplement_source_sha256=sha(PRED), original_smiles_source=r['smiles_source'],
                 original_verification_status=r['verification_status'], original_iupac_source=r['iupac_source'])
        added.append(g)
    assert len(added) == 3
    enriched.extend(added)
    assert len(enriched) == len(rows) + 3
    assert [{k: r[k] for k in original_fields} for r in enriched[:len(rows)]] == rows
    write(OUT / 'SMILES_GOLD_supplemented_working.csv', enriched)
    write(OUT / 'structure_gold_3_additions.csv', added)
    ca = read(ACT / 'compound_audit.csv')
    covered = {(r['article_uid'], r['compound_key']) for r in ca if r['in_gold'] == '1'}
    pending = []
    for r in read(ACT / 'prediction_audit.csv'):
        if r['status'] == 'TARGET_GOLD_UNCOVERED':
            pending.append({**r, 'compound_already_in_activity_gold': int((r['article_uid'], r['compound_key']) in covered),
                            'scope_decision': '', 'source_truth_decision': '', 'gold_action': '',
                            'reviewer': '', 'evidence_reference': '', 'review_notes': ''})
    assert len(pending) == 287
    assert sum(r['compound_already_in_activity_gold'] for r in pending) == 11
    uncovered_ids = {(r['article_uid'], r['compound_key']) for r in pending if not r['compound_already_in_activity_gold']}
    assert len(uncovered_ids) == 223
    write(OUT / 'target_only_287_scope_review.csv', pending)
    write(OUT / 'three_compounds_11_extra_relations.csv', [r for r in pending if r['compound_already_in_activity_gold']])
    groups = []
    for group in ['EJMC_AGONIST','EJMC_DEGRADER','EJMC_INHIBITOR','JMC_AGONIST','JMC_DEGRADER','JMC_INHIBITOR']:
        rr = [r for r in pending if r['article_uid'].startswith(group + '_')]
        groups.append({'group': group, 'uncovered_relation_rows': len(rr),
                       'rows_for_gold_compounds': sum(r['compound_already_in_activity_gold'] for r in rr),
                       'rows_for_prediction_only_compounds': sum(not r['compound_already_in_activity_gold'] for r in rr),
                       'prediction_only_compounds': len({r['compound_key']+'|'+r['article_uid'] for r in rr if not r['compound_already_in_activity_gold']})})
    write(OUT / 'target_only_scope_summary.csv', groups)
    note = '''# Gold补录与范围核查文件说明

## 结构补录

按用户要求，已把JMC_INHIBITOR_11中10、11、12的原始SMILES复制到新的结构Gold工作版，共2388+3=2391行。旧Gold及历史指标不变，未重算。

这3条导出来源均为csv_authoritative，verification_status为High-Confidence，iupac_source为si。来源标签保留，但这些标签不代替本轮独立核对。新增行标记为NOT_INDEPENDENTLY_VERIFIED_THIS_RUN；用户可将其用于来源信任的参考数据集，不能把同一份输入与自己比较的100%一致率解释为独立结构准确率。独立评估应在依据原文/作者独立结构资料完成核对后纳入，或将这3条作为来源辅助子集单列。

不要直接用新工作版替换旧评价脚本的Gold路径：旧脚本尚未实现新增来源状态过滤，直接替换会造成自比较。补录本身不提升历史分数。

## 287条与223个身份

287条是预测中存在但活性Gold未覆盖的TARGET_ONLY行，不是已确认错误。11条属于3个已在Gold中的化合物；剩余276条属于223个Gold未收录的逐篇化合物身份。不是287+223两批问题。

TARGET_ONLY只表示metric/value专列没有定量端点；target文本本身可能包含单点百分比、fold变化或选择性比值，不能说这些行完全没有实验信息。

填写target_only_287_scope_review.csv时：

- scope_decision：IN_SCOPE / OUT_OF_SCOPE / UNCERTAIN。先按冻结文类定义确定是否计分，不需要全文所有活性都进入Gold。
- source_truth_decision：CORRECT / INCORRECT / UNCERTAIN。若按用户约定只核对关系，则检查化合物—靶点绑定是否有原文支持，不自动把单点百分比当作IC50等端点。
- gold_action：ADD_TARGET_ONLY / EXCLUDE_SCOPE / COUNT_FALSE_POSITIVE / PENDING。
- reviewer、evidence_reference、review_notes记录裁决依据；原文位置不参与得分，但可作为审计依据。

不能因为Gold中没有就自动判错，也不能因为模型提取到就自动补为正确。若某类信息按冻结规范整体范围外，可以规则化批量标注，不必逐行重新提取全文。

之前“3个额外靶点关系”应更正为“3个化合物上的11条额外关系”。Danuglipron同时在Gold和原始导出里有冲突结构，不应只选择能提高分数的Gold版本。
'''
    (OUT / 'README.md').write_text(note, encoding='utf-8')
    assert sha(GOLD) == original_sha
    summary = {'original_gold_unchanged_sha256': original_sha, 'original_gold_rows': len(rows), 'supplemented_gold_rows': len(enriched),
               'new_rows': len(added), 'uncovered_relations': len(pending), 'relations_on_gold_compounds': 11,
               'relations_on_prediction_only_compounds': 276, 'prediction_only_compounds': len(uncovered_ids),
               'metrics_recomputed': False, 'output_sha256': {p.name: sha(p) for p in OUT.iterdir() if p.is_file() and p.name != 'validation.json'}}
    (OUT / 'validation.json').write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding='utf-8')
    print(json.dumps({k: v for k, v in summary.items() if k != 'output_sha256'}, ensure_ascii=False, indent=2))


if __name__ == '__main__':
    main()
