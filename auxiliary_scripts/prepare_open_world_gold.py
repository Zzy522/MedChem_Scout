"""Prepare a versioned Gold subset and triage legacy decisions under open coverage.

No final scores are emitted while legacy semantic decisions require review.
Original Gold and predictions are immutable inputs. JSON is the interchange
format; the companion artifact-tool publisher authors the CSV files.
"""
import csv
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'auxiliary_scripts'))
import evaluate_activity_gold as ev

SOURCE = ROOT / 'outputs/GOLD_FINAL_60_v3_20260917'
OUT = ROOT / 'outputs/GOLD_V4_REFERENCE_SCOPED_20260917'
EXCLUSIONS = {
    'JMC_AGONIST_23:G:38': 'Danuglipron other-target composite: coverage dispute; user requested exclusion pending clarification, not a finding that all included facts are false.',
    'JMC_AGONIST_23:G:39': 'Danuglipron PK composite: coverage dispute; user requested exclusion pending clarification, not a finding that all included facts are false.',
    'JMC_DEGRADER_10:G:4': '10l / LLC0424 other-target composite: coverage dispute; user requested exclusion pending clarification, not a finding that all included facts are false.',
}


def signature(row):
    # Deliberately strict. Missing context is not inferred from a number.
    return tuple(ev.norm(row.get(k, '')) for k in
                 ('article_uid', 'compound_key', 'metric', 'target', 'cell', 'recruiter', 'context'))


def classify(p, gold, original_gold):
    """Return a decision supported without reusing closed-set inequivalence."""
    if p.get('gold_uid') in EXCLUSIONS:
        return 'EXCLUDED_GOLD_DISPUTE', 'Linked Gold composite was excluded uniformly across models.'
    same = [g for g in gold if (g['article_uid'], g['compound_key']) ==
            (p['article_uid'], p['compound_key'])]
    removed = [g for g in original_gold if g['row_uid'] in EXCLUSIONS and
               (g['article_uid'], g['compound_key'], g['metric']) ==
               (p['article_uid'], p['compound_key'], p['metric'])]
    if not same:
        return 'UNSCORED_OUTSIDE_REFERENCE', 'Compound not represented in the retained activity reference.'
    if not any(g['metric'] == p['metric'] for g in same):
        return ('EXCLUDED_GOLD_DISPUTE', 'Only relevant Gold metric was excluded.') if removed else (
            'UNSCORED_OUTSIDE_REFERENCE', 'Metric not represented for this compound; absence is not falsehood.')
    if p['status'] == 'TP':
        return 'TP_RETAINED', 'Existing positive equivalence to a retained Gold record.'
    if p['status'] in {'AUXILIARY_UNSCORED', 'TARGET_SUPPORTED_AUX', 'OUT_OF_SCOPE'}:
        return 'UNSCORED_LEGACY_SCOPE', 'Existing auxiliary/out-of-scope decision retained.'
    exact_context = [g for g in same if signature(g) == signature(p)]
    if any(ev.values_equal(p, g)[0] for g in exact_context):
        # A duplicate cannot yield another TP. A new equivalent candidate needs
        # one-to-one assignment before metrics can be produced.
        return 'REVIEW_MATCH_OR_DUPLICATE', 'Exact retained fact exists; resolve one-to-one coverage or deduplicate.'
    if p['metric'] in ev.SCALARS and len(exact_context) == 1:
        aa = ev.scalar(p['value'], p['unit'])
        bb = ev.scalar(exact_context[0]['value'], exact_context[0]['unit'])
        if aa and bb and aa[:3] != bb[:3]:
            return 'FP_CONFIRMED_SCALAR', 'Same full context; parsed value, unit dimension or comparison operator contradicts Gold.'
    return 'REVIEW_FACT_ALIGNMENT', 'Legacy non-equivalence is insufficient: distinguish extra facts, partial coverage, context mapping and contradiction.'


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    old = json.loads((SOURCE / 'audit/activity_rescore_18_arms.json').read_text(encoding='utf-8'))
    representative = old['models']['glm-5.3-flash__full']['gold']
    lookup = {r['row_uid']: r for r in representative}
    files, removed, seen = [], [], set()
    for path in sorted((SOURCE / 'activity').rglob('*.csv')):
        with path.open(encoding='utf-8-sig', newline='') as handle:
            reader = csv.DictReader(handle)
            fields = list(reader.fieldnames)
            raw_rows = list(reader)
        kept = []
        for line, row in enumerate(raw_rows, 2):
            aid = row.get('article_uid') or row.get('article_id')
            uid = f'{aid}:G:{line}'
            assert uid not in seen, uid
            seen.add(uid)
            if uid in EXCLUSIONS:
                assert row == lookup[uid]['raw'], f'Gold source drift: {uid}'
                removed.append(dict(gold_record_uid=uid, source_file=str(path),
                                    exclusion_reason=EXCLUSIONS[uid], **row))
            else:
                kept.append(dict(**row, gold_record_uid=uid))
        files.append(dict(file=path.relative_to(SOURCE).as_posix(), fields=fields + ['gold_record_uid'],
                          rows=kept, source_sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
    assert {r['gold_record_uid'] for r in removed} == set(EXCLUSIONS)
    assert len(files) == 60 and sum(len(f['rows']) for f in files) == 3313
    summaries, queue, audit = [], [], {}
    for label, records in old['models'].items():
        gs = [g for g in records['gold'] if g['row_uid'] not in EXCLUSIONS]
        assert len(gs) == 2804
        decisions = []
        for p in records['predictions']:
            status, reason = classify(p, gs, records['gold'])
            d = dict(model_arm=label, pred_uid=p['row_uid'], article_uid=p['article_uid'],
                     compound_key=p['compound_key'], compound_id=p['compound_id'],
                     metric=p['metric'], prediction_value=p['value'], prediction_target=p['target'],
                     old_status=p['status'], old_reason=p['reason'], old_gold_uid=p.get('gold_uid', ''),
                     status=status, reason=reason)
            decisions.append(d)
            if status.startswith('REVIEW_'):
                candidates = [g for g in gs if g['article_uid'] == p['article_uid'] and g['compound_key'] == p['compound_key']]
                queue.append(dict(**d, prediction=p, gold_candidates=candidates))
        counts = Counter(d['status'] for d in decisions)
        assert sum(counts.values()) == len(records['predictions'])
        summaries.append(dict(model_arm=label, prediction_rows=len(decisions), retained_gold_rows=len(gs),
                              review_required=sum(n for k, n in counts.items() if k.startswith('REVIEW_')),
                              **counts))
        audit[label] = decisions
    metadata = dict(version=OUT.name, status='GOLD_SUBSET_CREATED_SCORING_REVIEW_PENDING',
                    policy='REFERENCE_SCOPED_OPEN_COVERAGE', excluded_gold_rows=3,
                    activity_entries_all60=3313, activity_entries_test48=2804,
                    activity_entities_all60=1433, activity_entities_test48=1205,
                    joint_entities_test48=1204, final_metrics_available=False,
                    original_predictions_unchanged=True, gold_absolute_correctness_claim=False,
                    exclusions_apply_to_all_models=True,
                    pending_prediction_decisions=len(queue),
                    note='This is a selected, adjudicated reference subset. No inference about truth of unannotated predictions. Existing TP semantic reviews are inherited; this run is not an independent source-paper audit.')
    (OUT / 'publication_input.json').write_text(json.dumps(dict(files=files, excluded=removed, summaries=summaries,
        decisions=[d for rows in audit.values() for d in rows], metadata=metadata), ensure_ascii=False), encoding='utf-8')
    (OUT / 'semantic_review_queue.json').write_text(json.dumps(queue, ensure_ascii=False), encoding='utf-8')
    (OUT / 'VERSION.json').write_text(json.dumps(metadata, ensure_ascii=False, indent=2), encoding='utf-8')
    print(json.dumps(dict(metadata=metadata, glm=next(s for s in summaries if s['model_arm']=='glm-5.3-flash__full')), ensure_ascii=False, indent=2))


if __name__ == '__main__':
    main()
