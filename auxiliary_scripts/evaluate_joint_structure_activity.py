"""Offline, identity-aligned joint structure / all-activity evaluation.

Never merge across papers or use a correct structure under another ID as a hit.
Activity verdicts are inherited from the audited activity comparison, not rerun.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import unicodedata
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger, rdBase

ROOT = Path(__file__).resolve().parents[1]
ACT = ROOT / "outputs/activity_gold_evaluation_20260905"
SG = ROOT / "outputs/cp_gold/deduplicated/SMILES_GOLD_within_paper_deduplicated.csv"
FINAL = Path(r"D:\Work\YJS\Agent\Test_pdf\All_in_output\boosttable")
COUNTS = ['activity_gold_compounds', 'paired_gold_compounds', 'emitted_records', 'submitted_triplets',
          'confirmed_complete', 'potential_complete', 'structure_correct',
          'activity_correct', 'activity_gold_covered_correct',
          'structure_fail_only', 'activity_fail_only', 'both_fail', 'pending',
          'no_structure_gold', 'excluded_structure_gold', 'ambiguous_structure_gold',
          'prediction_only_compounds']


def read(path):
    with Path(path).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def write(path, rows, fields=None):
    rows = list(rows)
    with Path(path).open('w', encoding='utf-8-sig', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields or list(rows[0]), extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def norm(s):
    # Case is chemically meaningful for paper compound IDs: 1a != 1A.
    s = unicodedata.normalize('NFKC', str(s or '')).strip()
    s = s.replace('−', '-').replace('–', '-').replace('‑', '-')
    return re.sub(r'\s+', ' ', s)


def label(s, aid):
    s = norm(s)
    if aid == 'EJMC_AGONIST_03':
        s = re.sub(r'^4月(\d+)日$', lambda m: '4-' + str(int(m[1])), s)
    return s


def usable(s):
    return bool(s) and s.lower() not in {'unassigned', 'unknown', 'none', 'nan', 'n/a', 'na'}


def aid_for(dataset, sample):
    m = re.fullmatch(r'(EJMC|JMC)(Agonist|Degrader|Inhibitor)', dataset)
    assert m, dataset
    return f'{m[1]}_{m[2].upper()}_{int(sample):02d}'


def canonical(s):
    m = Chem.MolFromSmiles(s.strip()) if s.strip() else None
    return (Chem.MolToSmiles(m, isomericSmiles=True),
            Chem.MolToSmiles(m, isomericSmiles=False)) if m else ('', '')


def resolve(keys, rows, aid):
    """Explicit ID/name equality only, all matches retained to expose conflicts."""
    return [r for r in rows if keys & r['_labels']]


def structure_state(pred, gold, mode):
    raw = {r['smiles'].strip() for r in pred if r['smiles'].strip()}
    if not raw:
        return 'MISSING_SMILES'
    if any(not r['_iso'] for r in pred if r['smiles'].strip()):
        return 'INVALID_OR_MIXED_INVALID_SMILES'
    k = '_iso' if mode == 'stereo_sensitive' else '_conn'
    vals = {r[k] for r in pred if r[k]}
    if len(vals) != 1:
        return 'CONFLICTING_STRUCTURES'
    if vals == {gold[k]}:
        return 'CORRECT'
    if mode == 'stereo_sensitive' and {r['_conn'] for r in pred if r['_conn']} == {gold['_conn']}:
        return 'STEREO_ONLY_ERROR'
    return 'WRONG_CONNECTIVITY'


def metrics(c):
    div = lambda a, b: a / b if b else None
    t, u, m = (c[k] for k in ['confirmed_complete', 'potential_complete', 'submitted_triplets'])
    n = c.get('evaluation_gold_compounds', c['paired_gold_compounds'])
    return {'joint_precision_lower': div(t, m), 'joint_recall_lower': div(t, n),
            'joint_f1_lower': div(2*t, m+n),
            'joint_precision_upper': div(t+u, m), 'joint_recall_upper': div(t+u, n),
            'joint_f1_upper': div(2*(t+u), m+n),
            'paired_gold_coverage': div(c['paired_gold_compounds'], c['activity_gold_compounds']),
            'known_joint_yield_all_activity_gold': div(t, c['activity_gold_compounds']),
            'known_joint_yield_all_molecular_activity_gold': div(t, c['activity_gold_compounds']-c['excluded_structure_gold']),
            'aligned_entity_exact_match_lower': div(t, c['emitted_records'])}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--output', default='outputs/joint_structure_activity_evaluation_20260905')
    ap.add_argument('--activity-evaluation', default=str(ACT.relative_to(ROOT)))
    ap.add_argument('--structure-gold', default=str(SG.relative_to(ROOT)))
    ap.add_argument('--final-root', default=str(FINAL))
    args = ap.parse_args()
    activity_root = ROOT / args.activity_evaluation
    structure_gold = ROOT / args.structure_gold
    final_root = Path(args.final_root)
    out = ROOT / args.output
    out.mkdir(parents=True, exist_ok=True)
    RDLogger.DisableLog('rdApp.error')
    inputs = []
    def track(p, role):
        inputs.append({'role': role, 'path': str(p.resolve()), 'sha256': sha(p)})
    for r in read(activity_root / 'input_manifest.csv'):
        for side in ['prediction', 'gold']:
            p = Path(r[side + '_path'])
            assert sha(p) == r[side + '_sha256'], f'Activity input changed: {p}'
            track(p, 'activity_' + side)
    for f in ['compound_audit.csv', 'prediction_audit.csv', 'gold_audit.csv', 'validation.json', 'input_manifest.csv']:
        track(activity_root / f, 'activity_evaluation')
    track(structure_gold, 'structure_gold')
    track(Path(__file__), 'joint_evaluation_code')
    ca = read(activity_root / 'compound_audit.csv')
    pa, ga = read(activity_root / 'prediction_audit.csv'), read(activity_root / 'gold_audit.csv')
    records = defaultdict(list)
    for r in pa + ga:
        records[r['article_uid'], r['compound_key']].append(r)
    golds, finals = defaultdict(list), defaultdict(list)
    canonical_differences = []
    for idx, r in enumerate(read(structure_gold), 1):
        aid = aid_for(r['dataset'], r['sample_id'])
        r['_gid'] = f'G{idx:05d}'
        labels = []
        for k in ['compound_id', 'compound_name', 'duplicate_compound_ids', 'duplicate_compound_names']:
            labels.extend(r[k].split(' | '))
        r['_labels'] = {label(s, aid) for s in labels if usable(label(s, aid))}
        r['_iso'], r['_conn'] = canonical(r['smiles'])
        r['_excluded'] = r['gold_structure_status'] == 'non_molecular_excluded' or not r['_labels']
        if not r['_excluded']:
            assert r['_iso'], r['_gid']
            if r['_iso'] != r['canonical_isomeric_smiles']:
                canonical_differences.append({'gold_row_id': r['_gid'], 'old': r['canonical_isomeric_smiles'], 'new': r['_iso']})
        golds[aid].append(r)
    for dataset in sorted({r['dataset'] for rr in golds.values() for r in rr}):
        p = final_root / dataset / 'export/compounds_smiles.csv'
        track(p, 'original_final_structure_csv')
        for i, r in enumerate(read(p), 2):
            aid = aid_for(dataset, r['sample_id'])
            r['_labels'] = {label(r[k], aid) for k in ['compound_id', 'compound_name'] if usable(label(r[k], aid))}
            r['_iso'], r['_conn'] = canonical(r['smiles'])
            r['_file'], r['_row'] = str(p), i
            finals[aid].append(r)
    detail, exports, activity_export, alignment, cross_gold_aliases = [], [], [], [], []
    for c in ca:
        aid, ck = c['article_uid'], c['compound_key']
        rr = records[aid, ck]
        keys = {label(r[k], aid) for r in rr for k in ['compound_id', 'compound_name'] if usable(label(r[k], aid))}
        gg = resolve(keys, golds[aid], aid)
        # Dedupe aliases are used for Gold lookup, NEVER to backfill predictions
        # from another ID. No SMILES-based identity matching is performed.
        pp = resolve(keys, finals[aid], aid)
        evaluable = [r for r in gg if not r['_excluded']]
        if not gg:
            align = 'NO_STRUCTURE_GOLD'
        elif not evaluable:
            align = 'EXCLUDED_STRUCTURE_GOLD'
        elif len({r['_iso'] for r in evaluable}) > 1:
            align = 'AMBIGUOUS_STRUCTURE_GOLD'
        else:
            align = 'PAIRED'
        alignment.append({'article_uid': aid, 'compound_key': ck, 'in_activity_gold': int(c['in_gold']),
                          'activity_labels': ' | '.join(sorted(keys)), 'alignment': align,
                          'structure_gold_ids': ' | '.join(r['_gid'] for r in gg),
                          'structure_prediction_rows': ' | '.join(f"{r['_file']}:{r['_row']}" for r in pp)})
        for g in gg:
            cross_gold_aliases.append({'article_uid': aid, 'compound_key': ck, 'gold_row_id': g['_gid'], 'labels': ' | '.join(sorted(keys & g['_labels']))})
        ps = [r for r in rr if r['side'] == 'P']
        gs = [r for r in rr if r['side'] == 'G']
        emitted = bool(pp or any(r['status'] != 'OUT_OF_SCOPE' for r in ps))
        submitted = bool(any(r['smiles'].strip() for r in pp) and any(r['status'] != 'OUT_OF_SCOPE' for r in ps))
        in_gold = c['in_gold'] == '1'
        acorrect = c['complete_correct'] == '1'
        apotential = c['fn'] == '0' and c['fp'] == '0' and in_gold
        failure_known = int(c['fn']) > 0 or int(c['fp']) > 0
        for mode in ['stereo_sensitive', 'connectivity_only']:
            mode_align = align
            if mode == 'connectivity_only' and align == 'AMBIGUOUS_STRUCTURE_GOLD' and len({r['_conn'] for r in evaluable}) == 1:
                mode_align = 'PAIRED'
            st = structure_state(pp, evaluable[0], mode) if mode_align == 'PAIRED' else mode_align
            paired = in_gold and mode_align == 'PAIRED'
            scorrect = st == 'CORRECT'
            joint = paired and scorrect and acorrect
            potential = paired and scorrect and apotential and not acorrect
            full_eligible = in_gold and mode_align != 'EXCLUDED_STRUCTURE_GOLD'
            full_potential = full_eligible and submitted and apotential and not joint and (scorrect or mode_align in {'NO_STRUCTURE_GOLD', 'AMBIGUOUS_STRUCTURE_GOLD'})
            if not in_gold:
                status = 'PREDICTION_ONLY_ACTIVITY_GOLD_UNCOVERED'
            elif not paired:
                status = mode_align
            elif joint:
                status = 'JOINT_COMPLETE_CORRECT'
            elif scorrect and not failure_known:
                status = 'PENDING_ACTIVITY_GOLD_COVERAGE'
            elif scorrect:
                status = 'ACTIVITY_FAIL_ONLY'
            elif failure_known:
                status = 'BOTH_FAIL'
            elif acorrect:
                status = 'STRUCTURE_FAIL_ONLY'
            else:
                status = 'STRUCTURE_FAIL_ACTIVITY_PENDING'
            row = {'equivalence': mode, 'article_uid': aid, 'journal': aid.split('_')[0],
                   'article_type': aid.split('_')[1], 'compound_key': ck,
                   'compound_ids': c['observed_ids'], 'compound_names': c['observed_names'],
                   'in_activity_gold': int(in_gold), 'alignment': mode_align, 'paired': int(paired),
                   'emitted': int(emitted), 'submitted_triplet': int(submitted), 'structure_state': st, 'activity_state': c['status'],
                   'activity_correct': int(acorrect), 'activity_gold_covered_correct': int(apotential),
                   'joint_correct': int(joint), 'potential_joint_correct': int(potential),
                   'full_gold_eligible': int(full_eligible), 'full_potential_joint_correct': int(full_potential),
                   'full_joint_known_failure': int(full_eligible and not joint and not full_potential),
                   'gold_activity_rows': len(gs), 'predicted_activity_rows': len(ps),
                   'activity_tp': int(c['tp']), 'activity_fp': int(c['fp']), 'activity_fn': int(c['fn']),
                   'unresolved_relation_rows': sum(r['status'] == 'PENDING_SEMANTIC' for r in ps),
                   'auxiliary_unscored_relation_rows': sum(r['status'] == 'AUXILIARY_UNSCORED' for r in ps),
                   'gold_only_target_relationships': int(bool(gs) and all(r['metric'] == 'target_only' for r in gs)),
                   'gold_structure_ids': ' | '.join(r['_gid'] for r in gg),
                   'gold_smiles': ' | '.join(sorted({r['_iso'] for r in evaluable})),
                   'predicted_smiles': ' | '.join(sorted({r['smiles'] for r in pp if r['smiles']})),
                   'structure_verification_statuses': ' | '.join(sorted({r.get('verification_status', '') for r in pp if r.get('smiles', '').strip() and r.get('verification_status', '')})),
                   'prediction_structure_rows': ' | '.join(f"{r['_file']}:{r['_row']}" for r in pp),
                   'gold_activity_row_uids': ' | '.join(r['row_uid'] for r in gs),
                   'prediction_activity_row_uids': ' | '.join(r['row_uid'] for r in ps),
                   'status': status}
            detail.append(row)
            if mode == 'stereo_sensitive' and joint:
                exports.append({**row, 'activities': [{k: r[k] for k in ['row_uid', 'gold_uid', 'compound_id', 'compound_name', 'target', 'metric', 'value', 'unit', 'cell', 'recruiter', 'context']} for r in ps if r['status'] == 'TP'],
                                'auxiliary_relationships': [r for r in ps if r['status'] == 'TARGET_SUPPORTED_AUX']})
                for r in ps:
                    if r['status'] == 'TP':
                        activity_export.append({'article_uid': aid, 'compound_key': ck, 'canonical_isomeric_smiles': next(x['_iso'] for x in pp if x['_iso']), **r})
    write(out / 'compound_joint_audit.csv', detail)
    write(out / 'identity_alignment_audit.csv', alignment)
    write(out / 'cross_gold_aliases.csv', cross_gold_aliases)
    write(out / 'unresolved_and_excluded.csv', [r for r in detail if r['equivalence'] == 'stereo_sensitive' and (not r['paired'] or r['potential_joint_correct'])])
    write(out / 'complete_correct_compounds.csv', [r for r in detail if r['equivalence'] == 'stereo_sensitive' and r['joint_correct']])
    write(out / 'complete_correct_activity_rows.csv', activity_export)
    (out / 'complete_correct_records.json').write_text(json.dumps(exports, ensure_ascii=False, indent=2), encoding='utf-8')

    # Selective end-to-end acceptance.  A candidate is accepted only when all
    # of its emitted structure rows belong to the allowed verification tier;
    # joint correctness still requires the complete activity set to be right.
    tier_specs = [
        ('High only', {'High-Confidence'}, 'AUTO_ACCEPT'),
        ('Medium only', {'Medium-Confidence'}, 'DIAGNOSTIC'),
        ('High + Medium', {'High-Confidence', 'Medium-Confidence'}, 'AUTO_ACCEPT'),
        ('Tentative only (manual review)', {'Tentative'}, 'MANUAL_REVIEW'),
    ]
    joint_risk = []
    for mode in ['stereo_sensitive', 'connectivity_only']:
        base = [r for r in detail if r['equivalence'] == mode and r['paired']]
        submitted_base = [r for r in base if r['submitted_triplet']]
        for tier_index, (tier_name, allowed, disposition) in enumerate(tier_specs, 1):
            accepted = []
            for r in submitted_base:
                statuses = {x.strip() for x in r['structure_verification_statuses'].split(' | ') if x.strip()}
                if statuses and statuses.issubset(allowed):
                    accepted.append(r)
            tp = sum(r['joint_correct'] for r in accepted)
            fp = len(accepted) - tp
            fn = len(base) - tp
            precision = tp / len(accepted) if accepted else None
            recall = tp / len(base) if base else None
            joint_risk.append({
                'equivalence': mode, 'tier_index': tier_index, 'acceptance_tier': tier_name,
                'disposition': disposition, 'paired_gold_compounds': len(base),
                'submitted_paired_triplets': len(submitted_base), 'accepted_triplets': len(accepted),
                'joint_complete_correct': tp, 'joint_incorrect_or_incomplete': fp, 'fn_vs_paired_gold': fn,
                'joint_precision': precision, 'joint_recall_vs_paired_gold': recall,
                'joint_f1': (2 * tp / (2 * tp + fp + fn)) if (2 * tp + fp + fn) else None,
                'joint_risk': (1 - precision) if precision is not None else None,
                'decision_coverage_among_submitted': len(accepted) / len(submitted_base) if submitted_base else None,
                'residual_manual_review_among_submitted': 1 - len(accepted) / len(submitted_base) if submitted_base else None,
                'unscored_prediction_only_compounds': sum(r['equivalence'] == mode and not r['in_activity_gold'] for r in detail),
            })
    write(out / 'joint_risk_coverage.csv', joint_risk)
    article_rows = []
    aids = sorted({r['article_uid'] for r in ca})
    for mode in ['stereo_sensitive', 'connectivity_only']:
        for aid in aids:
            rr = [r for r in detail if r['article_uid'] == aid and r['equivalence'] == mode]
            paired = [r for r in rr if r['paired']]
            c = dict.fromkeys(COUNTS, 0)
            c.update(activity_gold_compounds=sum(r['in_activity_gold'] for r in rr),
                     paired_gold_compounds=len(paired), emitted_records=sum(r['emitted'] for r in paired),
                     submitted_triplets=sum(r['submitted_triplet'] for r in paired),
                     confirmed_complete=sum(r['joint_correct'] for r in paired), potential_complete=sum(r['potential_joint_correct'] for r in paired),
                     structure_correct=sum(r['structure_state'] == 'CORRECT' for r in paired),
                     activity_correct=sum(r['activity_correct'] for r in paired),
                     activity_gold_covered_correct=sum(r['activity_gold_covered_correct'] for r in paired),
                     structure_fail_only=sum(r['status'] == 'STRUCTURE_FAIL_ONLY' for r in paired),
                     activity_fail_only=sum(r['status'] == 'ACTIVITY_FAIL_ONLY' for r in paired),
                     both_fail=sum(r['status'] == 'BOTH_FAIL' for r in paired),
                     pending=sum('PENDING' in r['status'] for r in paired),
                     no_structure_gold=sum(r['in_activity_gold'] and r['alignment'] == 'NO_STRUCTURE_GOLD' for r in rr),
                     excluded_structure_gold=sum(r['in_activity_gold'] and r['alignment'] == 'EXCLUDED_STRUCTURE_GOLD' for r in rr),
                     ambiguous_structure_gold=sum(r['in_activity_gold'] and r['alignment'] == 'AMBIGUOUS_STRUCTURE_GOLD' for r in rr),
                     prediction_only_compounds=sum(not r['in_activity_gold'] for r in rr))
            assert c['activity_gold_compounds'] == c['paired_gold_compounds'] + c['no_structure_gold'] + c['excluded_structure_gold'] + c['ambiguous_structure_gold']
            assert c['paired_gold_compounds'] == sum(c[k] for k in ['confirmed_complete', 'structure_fail_only', 'activity_fail_only', 'both_fail', 'pending'])
            assert c['confirmed_complete'] + c['potential_complete'] <= c['emitted_records'] <= c['paired_gold_compounds']
            assert c['confirmed_complete'] + c['potential_complete'] <= c['submitted_triplets'] <= c['paired_gold_compounds']
            article_rows.append({'equivalence': mode, 'article_uid': aid, 'journal': aid.split('_')[0], 'article_type': aid.split('_')[1], **c, **metrics(c)})
    write(out / 'article_metrics.csv', article_rows)
    full_articles = []
    for ar in article_rows:
        rr = [r for r in detail if r['article_uid'] == ar['article_uid'] and r['equivalence'] == ar['equivalence'] and r['full_gold_eligible']]
        c = {k: ar[k] for k in COUNTS}
        c.update(evaluation_gold_compounds=len(rr), submitted_triplets=sum(r['submitted_triplet'] for r in rr),
                 emitted_records=sum(r['emitted'] for r in rr),
                 potential_complete=sum(r['full_potential_joint_correct'] for r in rr),
                 activity_correct=sum(r['activity_correct'] for r in rr),
                 activity_gold_covered_correct=sum(r['activity_gold_covered_correct'] for r in rr),
                 pending=sum(r['full_potential_joint_correct'] for r in rr),
                 activity_fail_only=sum(r['status'] == 'ACTIVITY_FAIL_ONLY' or (not r['paired'] and r['full_joint_known_failure'] and not r['activity_gold_covered_correct']) for r in rr),
                 known_incomplete=sum(r['full_joint_known_failure'] for r in rr))
        assert len(rr) == c['confirmed_complete'] + c['potential_complete'] + c['known_incomplete']
        full_articles.append({'equivalence': ar['equivalence'], 'article_uid': ar['article_uid'], 'journal': ar['journal'], 'article_type': ar['article_type'], **c, **metrics(c)})
    write(out / 'full_gold_article_metrics.csv', full_articles)
    full_summaries = []
    for mode in ['stereo_sensitive', 'connectivity_only']:
        aa = [r for r in full_articles if r['equivalence'] == mode]
        for level in ['overall', 'journal', 'article_type', 'six_group']:
            groups = defaultdict(list)
            for r in aa:
                key = 'ALL' if level == 'overall' else r['journal'] + '_' + r['article_type'] if level == 'six_group' else r[level]
                groups[key].append(r)
            for name, rr in sorted(groups.items()):
                cc = {k: sum(r[k] for r in rr) for k in COUNTS + ['evaluation_gold_compounds', 'known_incomplete']}
                full_summaries.append({'equivalence': mode, 'evaluation_universe': 'ALL_MOLECULAR_ACTIVITY_GOLD', 'level': level, 'name': name, 'articles_scanned': len(rr), 'articles_evaluable': sum(r['evaluation_gold_compounds'] > 0 for r in rr), **cc, **metrics(cc)})
    write(out / 'full_gold_summary_metrics.csv', full_summaries)
    full_rng = np.random.default_rng(20260905)
    full_ci = []
    for summary in full_summaries:
        aa = [r for r in full_articles if r['equivalence'] == summary['equivalence'] and (summary['level'] == 'overall' or (r['journal']+'_'+r['article_type'] if summary['level'] == 'six_group' else r[summary['level']]) == summary['name'])]
        keys = COUNTS + ['evaluation_gold_compounds']
        matrix = np.array([[r[k] for k in keys] for r in aa])
        sims = matrix[full_rng.integers(len(aa), size=(2000, len(aa)))].sum(axis=1)
        simmetrics = [metrics(dict(zip(keys, x))) for x in sims]
        for k in ['joint_precision_lower', 'joint_recall_lower', 'joint_f1_lower']:
            vals = [x[k] for x in simmetrics if x[k] is not None]
            lo, hi = np.quantile(vals, [.025, .975]) if vals else (None, None)
            full_ci.append({'equivalence': summary['equivalence'], 'level': summary['level'], 'name': summary['name'], 'metric': k, 'estimate': summary[k], 'ci95_low': lo, 'ci95_high': hi, 'replicates': 2000, 'resampling_unit': 'article'})
    write(out / 'full_gold_confidence_intervals.csv', full_ci)
    summaries, intervals = [], []
    rng = np.random.default_rng(20260905)
    for mode in ['stereo_sensitive', 'connectivity_only']:
        aa = [r for r in article_rows if r['equivalence'] == mode]
        for level in ['overall', 'journal', 'article_type', 'six_group']:
            groups = defaultdict(list)
            for r in aa:
                key = 'ALL' if level == 'overall' else r['journal'] + '_' + r['article_type'] if level == 'six_group' else r[level]
                groups[key].append(r)
            for name, rr in sorted(groups.items()):
                c = {k: sum(r[k] for r in rr) for k in COUNTS}
                base = {'equivalence': mode, 'level': level, 'name': name, 'articles': len(rr)}
                summaries.append({**base, **c, **metrics(c)})
                matrix = np.array([[r[k] for k in COUNTS] for r in rr])
                sims = matrix[rng.integers(len(rr), size=(2000, len(rr)))].sum(axis=1)
                simmetrics = [metrics(dict(zip(COUNTS, x))) for x in sims]
                for k in ['joint_precision_lower', 'joint_recall_lower', 'joint_f1_lower']:
                    vals = [v[k] for v in simmetrics if v[k] is not None]
                    lo, hi = np.quantile(vals, [.025, .975]) if vals else (None, None)
                    intervals.append({**base, 'metric': k, 'estimate': metrics(c)[k], 'ci95_low': lo, 'ci95_high': hi, 'replicates': 2000, 'resampling_unit': 'article'})
    write(out / 'summary_metrics.csv', summaries)
    for level in ['overall', 'journal', 'article_type', 'six_group']:
        write(out / f'metrics_{level}.csv', [r for r in summaries if r['level'] == level])
    write(out / 'confidence_intervals.csv', intervals)
    write(out / 'input_manifest.csv', inputs)
    validation = {'rdkit_version': rdBase.rdkitVersion, 'activity_gold_hashes_verified': 60,
                  'original_activity_prediction_hashes_verified': 60, 'activity_gold_compounds': sum(c['in_gold'] == '1' for c in ca),
                  'activity_gold_rows': len(ga), 'activity_prediction_rows': len(pa),
                  'gold_recanonicalization_differences': canonical_differences,
                  'complete_correct_exported_compounds': len(exports), 'complete_correct_exported_activity_rows': len(activity_export),
                  'primary_status_counts': dict(Counter(r['status'] for r in detail if r['equivalence'] == 'stereo_sensitive')),
                  'overall': [r for r in summaries if r['level'] == 'overall'],
                  'full_gold_overall': [r for r in full_summaries if r['level'] == 'overall'],
                  'definitions': {'gold_universe': 'same-paper activity Gold identities with unique molecular SMILES Gold match',
                                  'full_gold_universe': 'all activity Gold identities except NO-SMILES non-molecular entity; known activity failures remain failures even without structure Gold',
                                  'emitted': 'any matched final structure row OR any non-OUT_OF_SCOPE activity prediction; entity existence only',
                                  'submitted_triplet': 'nonempty original SMILES AND at least one non-OUT_OF_SCOPE activity prediction, including TARGET_ONLY',
                                  'TP': 'unique correct structure AND every Gold activity correct AND no incorrect or unresolved extra in-scope activity',
                                  'FP_lower_scenario': 'submitted triplets minus confirmed TP, includes pending as not-confirmed, not asserted false',
                                  'FN_lower_scenario': 'respective evaluation Gold universe minus confirmed TP',
                                  'pending_upper': 'allow extra TARGET_ONLY relations absent Gold, keeping all confirmed failures unchanged',
                                  'full_gold_pending_upper': 'also allow structurally unresolved Gold matches that have correct complete activity and a submitted SMILES',
                                  'not_measured': 'source-paper absolute truth; identity-disjoint output compounds absent activity Gold'}}
    (out / 'validation.json').write_text(json.dumps(validation, ensure_ascii=False, indent=2), encoding='utf-8')
    print(json.dumps(validation, ensure_ascii=False, indent=2))


if __name__ == '__main__':
    main()
