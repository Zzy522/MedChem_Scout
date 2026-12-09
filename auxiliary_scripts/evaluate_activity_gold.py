"""Reproducible, offline comparison of original activity rows against GOLD_60.

This is a comparison to the supplied Gold, not a revalidation against papers.
Each PK / other_targets CSV row stays one scoring unit. No API calls.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import unicodedata
from collections import Counter, defaultdict
from decimal import Decimal
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
NUM = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?"
SCALARS = {"ec50", "ic50_biochemical", "ic50_cellular", "dc50", "dmax", "kd", "ki", "ternary_kd", "emax_activation", "emax_inhibition"}
COUNTS = ["pred_raw", "gold_rows", "tp", "fp", "fn", "excluded_scope", "target_supported_aux", "target_gold_uncovered", "gold_compounds", "complete_correct", "missing_compounds", "error_compounds", "both_compounds", "unresolved_compounds", "pred_only_compounds"]
METRICS = ["precision", "recall", "f1", "compound_complete_correct_rate", "compound_missing_rate", "compound_error_rate"]


def read_csv(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write_csv(path, rows, fields=None):
    rows = list(rows)
    fields = fields or list(rows[0])
    with Path(path).open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def norm(x):
    s = unicodedata.normalize("NFKC", str(x or ""))
    s = s.replace("μ", "u").replace("µ", "u").replace("−", "-").replace("–", "-").replace("‑", "-")
    return re.sub(r"\s+", " ", s).strip().lower()


def ident(x):
    # Do not remove punctuation, leading zeros, stereochemical suffixes or dates.
    return norm(x)


def field_context(raw, name):
    if raw.get(name, "").strip():
        return norm(raw[name])
    # Semicolons can belong to cell names (RS4;11, MV4;11). Only a
    # semicolon followed by a named key ends the field.
    m = re.search(r"(?:^|;)\s*" + name + r"=(.*?)(?=;\s*[a-z_]+\s*=|$)", raw.get("assay_context", ""))
    return norm(m.group(1)) if m else ""


def load_row(raw, aid, side, line, path):
    return {
        "row_uid": (raw.get("gold_record_uid") if side == "G" else None) or f"{aid}:{side}:{line}", "article_uid": aid,
        "side": side, "file": str(path.resolve()), "csv_row": line,
        "compound_id": raw.get("compound_id", ""), "compound_name": raw.get("compound_name", ""),
        "target": raw.get("target", ""),
        "metric": (raw.get("metric_name") or raw.get("metric") or "TARGET_ONLY").lower(),
        "value": raw.get("extracted_value", raw.get("value", "")),
        "unit": raw.get("unit", ""),
        "cell": field_context(raw, "cell_type"),
        "recruiter": field_context(raw, "recruiting_protein"),
        "context": raw.get("assay_context", ""),
        "raw": raw,
    }


def scalar(value, unit):
    s = norm(value).replace(",", "")
    m = re.fullmatch(r"([<>]=?|[≤≥≈~])?\s*(" + NUM + r")(?:\s*(?:±|\+/-)\s*(" + NUM + r"))?\s*(pm|nm|um|mm|m|%|h|min|s)?", s)
    if not m:
        return None
    op, v, sd, u = m.groups()
    u = u or norm(unit)
    factors = {"pm": ("M", "1e-12"), "nm": ("M", "1e-9"), "um": ("M", "1e-6"), "mm": ("M", "1e-3"), "m": ("M", "1"), "%": ("%", "1"), "h": ("h", "1"), "min": ("h", str(Decimal(1) / 60)), "s": ("h", str(Decimal(1) / 3600)), "": ("", "1")}
    if u not in factors:
        return None
    dim, fac = factors[u]
    op = {"≤": "<=", "≥": ">=", "≈": "~"}.get(op, op or "=")
    return op, Decimal(v) * Decimal(fac), dim, None if sd is None else Decimal(sd) * Decimal(fac)


def values_equal(p, g):
    if norm(p["value"]) == norm(g["value"]):
        # A redundant unit column can be absent; conflicting explicit units cannot.
        if not p["unit"] or not g["unit"] or norm(p["unit"]) == norm(g["unit"]):
            return True, "EXACT_VALUE"
    if p["metric"] in SCALARS:
        a, b = scalar(p["value"], p["unit"]), scalar(g["value"], g["unit"])
        if a and b and a[:3] == b[:3] and (a[3] is None or a[3] == b[3]):
            return True, "SD_OMITTED_NONCRITICAL" if a[3] is None and b[3] is not None else "UNIT_OR_FORMAT_EQUIVALENT"
    return False, ""


def contexts_compatible(p, g):
    if norm(p["target"]) != norm(g["target"]):
        return False
    if p["metric"] in {"pk", "target_only"}:
        return True
    for k in ("cell", "recruiter"):
        if p[k] and g[k] and p[k] != g[k]:
            return False
    return True


def alias_map(gold_rows, prediction_rows, confirmed_aliases=None):
    """Assign stable compound keys without letting predictions merge Gold entities.

    Gold ID/name associations define the frozen identity universe.  A prediction
    may attach to one existing Gold entity, but its two fields must never create
    a transitive bridge between two different Gold compounds.
    """
    parents = {}
    evidence = []
    def find(k):
        parents.setdefault(k, k)
        if parents[k] != k:
            parents[k] = find(parents[k])
        return parents[k]
    for r in gold_rows:
        ids = [ident(r[k]) for k in ("compound_id", "compound_name") if ident(r[k])]
        for k in ids:
            find(k)
        if len(ids) == 2 and find(ids[0]) != find(ids[1]):
            # Only the explicit ID/name association in this article is used.
            parents[find(ids[1])] = find(ids[0])
            evidence.append({"article_uid": r["article_uid"], "id": r["compound_id"], "name": r["compound_name"], "evidence_row": r["row_uid"]})
    for r in gold_rows:
        k = ident(r["compound_id"]) or ident(r["compound_name"])
        r["compound_key"] = find(k) if k else "UNASSIGNED:" + r["row_uid"]

    token_keys = {}
    for r in gold_rows:
        for field in ("compound_id", "compound_name"):
            token = ident(r[field])
            if token:
                token_keys.setdefault(token, set()).add(r["compound_key"])

    # Propagate an unknown prediction token only when every available row-level
    # association points to one frozen Gold entity. This recovers legitimate
    # serial-number aliases used on other rows, without ever unioning Gold keys.
    while True:
        proposals = {}
        for r in prediction_rows:
            tokens = [
                token
                for token in (ident(r["compound_id"]), ident(r["compound_name"]))
                if token
            ]
            known = set().union(*(token_keys.get(token, set()) for token in tokens))
            if len(known) != 1:
                continue
            key = next(iter(known))
            for token in tokens:
                if token not in token_keys:
                    proposals.setdefault(token, set()).add(key)
        additions = {
            token: keys
            for token, keys in proposals.items()
            if len(keys) == 1
        }
        if not additions:
            break
        token_keys.update(additions)

    for r in prediction_rows:
        id_token = ident(r["compound_id"])
        name_token = ident(r["compound_name"])
        id_hits = token_keys.get(id_token, set()) if id_token else set()
        name_hits = token_keys.get(name_token, set()) if name_token else set()
        # A populated compound_name is normally the textual paper label, while
        # compound_id can be a table row number. Prefer a unique name match when
        # the two prediction fields point at different frozen Gold entities.
        if len(name_hits) == 1:
            key = next(iter(name_hits))
        elif len(id_hits) == 1:
            key = next(iter(id_hits))
        elif len(id_hits | name_hits) == 1:
            key = next(iter(id_hits | name_hits))
        else:
            token = name_token or id_token
            key = "PRED:" + token if token else "UNASSIGNED:" + r["row_uid"]
        r["compound_key"] = key
    # Optional versioned author adjudications. Preserve already grounded Gold
    # identities; only recover otherwise unassigned prediction aliases.
    for rule in confirmed_aliases or []:
        article = rule['article_uid']
        key = rule['activity_key']
        if key not in {g['compound_key'] for g in gold_rows if g['article_uid'] == article}:
            continue
        tokens = {ident(x) for x in rule['aliases'].split(' | ') if ident(x)}
        for p in prediction_rows:
            if p['article_uid'] != article or not p['compound_key'].startswith('PRED:'):
                continue
            if tokens & {ident(p['compound_id']), ident(p['compound_name'])}:
                p['compound_key'] = key
                evidence.append({'article_uid': article, 'id': p['compound_id'],
                                 'name': p['compound_name'], 'evidence_row': 'CONFIRMED_REFERENCE_ALIAS'})
    return evidence


def relation_target(s):
    # Used only to compare TARGET_ONLY relationships, never quantitative contexts.
    return norm(re.split(r"[（(]", s, maxsplit=1)[0])


def ratios(c):
    div = lambda a, b: a / b if b else None
    return dict(zip(METRICS, [div(c["tp"], c["tp"] + c["fp"]), div(c["tp"], c["tp"] + c["fn"]), div(2*c["tp"], 2*c["tp"] + c["fp"] + c["fn"]), div(c["complete_correct"], c["gold_compounds"]), div(c["missing_compounds"], c["gold_compounds"]), div(c["error_compounds"], c["gold_compounds"])]))


def run(args):
    out = ROOT / args.output
    out.mkdir(parents=True, exist_ok=True)
    manifest_path = ROOT / args.manifest
    gold_root = ROOT / args.gold_root
    manifests = read_csv(manifest_path)
    alias_path = ROOT / args.alias_file if getattr(args, 'alias_file', None) else None
    confirmed_aliases = read_csv(alias_path) if alias_path else []
    review_path = ROOT / args.reviews
    reviews = json.loads(review_path.read_text(encoding="utf-8")) if review_path.exists() else {"pairs": [], "predictions": []}
    pair_overrides = {(x["pred_uid"], x["gold_uid"]): x for x in reviews["pairs"]}
    pred_overrides = {x["pred_uid"]: x for x in reviews["predictions"]}
    filelog, allp, allg, aliases, articles, compounds, candidates = [], [], [], [], [], [], []
    decision_log = []
    for m in manifests:
        aid = m["article_uid"]
        gf = list(gold_root.rglob(aid + "_*gold*.csv"))
        assert len(gf) == 1, (aid, gf)
        pf = ROOT / m["activity_csv"]
        assert sha(pf) == m["activity_csv_sha256"], f"Prediction changed: {aid}"
        ps = [load_row(r, aid, "P", i, pf) for i, r in enumerate(read_csv(pf), 2)]
        gs = [load_row(r, aid, "G", i, gf[0]) for i, r in enumerate(read_csv(gf[0]), 2)]
        assert len(ps) == int(m["prediction_rows"])
        assert all((r["raw"].get("article_uid") or r["raw"].get("article_id")) == aid for r in ps + gs)
        filelog.append({"article_uid": aid, "prediction_path": str(pf.resolve()), "prediction_sha256": sha(pf), "prediction_rows": len(ps), "gold_path": str(gf[0].resolve()), "gold_sha256": sha(gf[0]), "gold_rows": len(gs)})
        aliases.extend(alias_map(gs, ps, confirmed_aliases))
        for p in ps:
            for rule in reviews.get('prediction_rules', []):
                if rule['article_uid'] == aid and rule['metric'] == p['metric']:
                    pred_overrides[p['row_uid']] = rule
        for p in ps:
            p.update(status="", gold_uid="", reason="", has_error=0, has_missing=0)
        for g in gs:
            g.update(status="FN", pred_uid="", reason="NO_PREDICTION", missing_cause="PURE_OMISSION")
        # Exact/format/explicit aliases first, in input order. One-to-one matching.
        for p in ps:
            for g in gs:
                if g["status"] == "TP" or p["compound_key"] != g["compound_key"] or p["metric"] != g["metric"]:
                    continue
                eq, reason = values_equal(p, g)
                if eq and contexts_compatible(p, g):
                    p.update(status="TP", gold_uid=g["row_uid"], reason=reason)
                    g.update(status="TP", pred_uid=p["row_uid"], reason=reason, missing_cause="")
                    break
        # Explicit semantic decisions are author-reviewed, not inferred from scores.
        for p in ps:
            if p["status"]:
                continue
            for g in gs:
                if p["compound_key"] != g["compound_key"]:
                    continue
                ov = pair_overrides.get((p["row_uid"], g["row_uid"]))
                if not ov:
                    continue
                assert not g["pred_uid"], (p["row_uid"], g["row_uid"])
                correct = ov["verdict"] == "CORRECT"
                p.update(status="TP" if correct else "FP", gold_uid=g["row_uid"], reason=ov["reason"], has_error=int(ov.get("has_error", not correct)), has_missing=int(ov.get("has_missing", False)))
                g.update(status="TP" if correct else "FN", pred_uid=p["row_uid"], reason=ov["reason"], missing_cause="" if correct else ("PARTIAL_OMISSION" if p["has_missing"] else "ERROR_REPLACEMENT"))
                break
        for p in ps:
            if p["status"]:
                continue
            if p["row_uid"] in pred_overrides:
                ov = pred_overrides[p["row_uid"]]
                p.update(status=ov["status"], reason=ov["reason"], has_error=int(ov.get("has_error", ov["status"] == "FP")), has_missing=int(ov.get("has_missing", False)))
                continue
            same = [g for g in gs if g["compound_key"] == p["compound_key"]]
            if p["metric"] == "target_only":
                supports = [g for g in same if relation_target(p["target"]) == relation_target(g["target"]) and relation_target(p["target"])]
                if supports:
                    p.update(status="TARGET_SUPPORTED_AUX", reason="Gold supports compound-target relation; no separate TARGET_ONLY Gold slot. Does not replace quantitative Gold.")
                else:
                    p.update(
                        status="AUXILIARY_UNSCORED",
                        reason=(
                            "Additional compound-target relationship outside the closed quantitative Gold. "
                            "Retained as auxiliary output and excluded from TP/FP/FN; non-penalization is not independent proof of correctness."
                        ),
                    )
            else:
                cands = [g for g in same if g["metric"] == p["metric"] and g["status"] != "TP"]
                # Every nontrivial candidate must receive an explicit semantic decision.
                if cands:
                    p.update(status="PENDING_SEMANTIC", reason="Requires semantic pair review")
                    for g in cands:
                        candidates.append({"pred_uid": p["row_uid"], "gold_uid": g["row_uid"], "prediction": p, "gold": g})
                else:
                    p.update(status="FP", reason="EXTRA_METRIC_NOT_IN_GOLD", has_error=1)
        # Within Gold compound universe, pure omissions and errors stay distinct.
        crows = []
        for ck in sorted({r["compound_key"] for r in ps + gs}):
            pp, gg = [r for r in ps if r["compound_key"] == ck], [r for r in gs if r["compound_key"] == ck]
            missing = any(g["status"] == "FN" and g["missing_cause"] != "ERROR_REPLACEMENT" for g in gg) or any(p["has_missing"] for p in pp)
            error = any(p["has_error"] for p in pp)
            unresolved = any(p["status"] == "PENDING_SEMANTIC" for p in pp)
            complete = bool(gg) and all(g["status"] == "TP" for g in gg) and not error and not unresolved
            state = "PREDICTION_ONLY" if not gg else "MISSING_AND_ERROR" if missing and error else "MISSING_ONLY" if missing else "ERROR_ONLY" if error else "PENDING_GOLD_COVERAGE" if unresolved else "COMPLETE_CORRECT"
            rr = {"article_uid": aid, "compound_key": ck, "observed_ids": ";".join(sorted({r['compound_id'] for r in pp+gg if r['compound_id']})), "observed_names": ";".join(sorted({r['compound_name'] for r in pp+gg if r['compound_name']})), "in_gold": int(bool(gg)), "gold_rows": len(gg), "pred_rows": len(pp), "tp": sum(g['status']=='TP' for g in gg), "fp": sum(p['status']=='FP' for p in pp), "fn": sum(g['status']=='FN' for g in gg), "has_missing": int(missing), "has_error": int(error), "has_unresolved_relation": int(unresolved), "complete_correct": int(complete), "status": state}
            crows.append(rr)
        compounds.extend(crows)
        c = dict.fromkeys(COUNTS, 0)
        c.update(pred_raw=len(ps), gold_rows=len(gs), tp=sum(p['status']=='TP' for p in ps), fp=sum(p['status']=='FP' for p in ps), fn=sum(g['status']=='FN' for g in gs), excluded_scope=sum(p['status']=='OUT_OF_SCOPE' for p in ps), target_supported_aux=sum(p['status']=='TARGET_SUPPORTED_AUX' for p in ps), target_gold_uncovered=sum(p['status']=='AUXILIARY_UNSCORED' for p in ps), gold_compounds=sum(r['in_gold'] for r in crows), complete_correct=sum(r['complete_correct'] for r in crows), missing_compounds=sum(r['has_missing'] for r in crows if r['in_gold']), error_compounds=sum(r['has_error'] for r in crows if r['in_gold']), both_compounds=sum(r['has_missing'] and r['has_error'] for r in crows if r['in_gold']), unresolved_compounds=sum(r['has_unresolved_relation'] for r in crows if r['in_gold']), pred_only_compounds=sum(not r['in_gold'] for r in crows))
        articles.append({"article_uid": aid, "journal": aid.split('_')[0], "article_type": aid.split('_')[1], "group": '_'.join(aid.split('_')[:2]), **c, **ratios(c)})
        allp.extend(ps)
        allg.extend(gs)
    expected_predictions = sum(int(m["prediction_rows"]) for m in manifests)
    assert len(allp) == expected_predictions
    assert sum(g['status']=='TP' for g in allg) == sum(p['status']=='TP' for p in allp)
    # Raw input snapshots / ledgers retain all rows and all source fields.
    (out / "normalized_records.json").write_text(json.dumps({"predictions": allp, "gold": allg}, ensure_ascii=False, indent=2), encoding="utf-8")
    (out / "semantic_candidates.json").write_text(json.dumps(candidates, ensure_ascii=False, indent=2), encoding="utf-8")
    def flat(r):
        return {k:v for k,v in r.items() if k != 'raw'}
    write_csv(out / "prediction_audit.csv", map(flat, allp))
    write_csv(out / "gold_audit.csv", map(flat, allg))
    write_csv(out / "compound_audit.csv", compounds)
    write_csv(out / "input_manifest.csv", filelog)
    write_csv(out / "compound_aliases.csv", aliases, ["article_uid", "id", "name", "evidence_row"])
    write_csv(out / "article_metrics.csv", articles)
    excluded = [flat(p) for p in allp if p['status'] in {'AUXILIARY_UNSCORED', 'TARGET_SUPPORTED_AUX', 'OUT_OF_SCOPE', 'PENDING_SEMANTIC'}]
    write_csv(out / "scope_and_coverage_audit.csv", excluded, list(flat(allp[0])))
    write_csv(out / "errors.csv", [flat(p) for p in allp if p['status']=='FP'], list(flat(allp[0])))
    write_csv(out / "missing.csv", [flat(g) for g in allg if g['status']=='FN'], list(flat(allg[0])))
    summaries, cis, subtype = [], [], []
    rng = np.random.default_rng(20260905)
    sets = [('overall','ALL',articles)]
    for level, field in [('article_type','article_type'),('journal','journal'),('six_group','group')]:
        sets += [(level, v, [a for a in articles if a[field]==v]) for v in sorted({a[field] for a in articles})]
    for level, name, aa in sets:
        c = {k:sum(a[k] for a in aa) for k in COUNTS}
        point = ratios(c)
        summaries.append({'level':level,'name':name,'articles':len(aa), **c, **point})
        # Cluster bootstrap: resample articles, preserving within-paper dependence.
        boot = {k:[] for k in METRICS}
        arr = np.array([[a[k] for k in COUNTS] for a in aa], dtype=float)
        for _ in range(args.bootstrap):
            draw = arr[rng.integers(0,len(aa),len(aa))].sum(axis=0)
            z = ratios(dict(zip(COUNTS,draw)))
            for k in METRICS:
                if z[k] is not None:
                    boot[k].append(z[k])
        for k in METRICS:
            vv = [a[k] for a in aa if a[k] is not None]
            vals = boot[k]
            cis.append({'level':level,'name':name,'metric':k,'micro':point[k], 'article_macro':float(np.mean(vv)) if vv else None,'macro_articles':len(vv),'ci95_low':float(np.quantile(vals,.025)) if vals else None,'ci95_high':float(np.quantile(vals,.975)) if vals else None,'valid_bootstrap_replicates':len(vals),'bootstrap_replicates':args.bootstrap,'seed':20260905})
        aids = {a['article_uid'] for a in aa}
        for metric in sorted({g['metric'] for g in allg if g['article_uid'] in aids} | {p['metric'] for p in allp if p['article_uid'] in aids}):
            pp=[p for p in allp if p['article_uid'] in aids and p['metric']==metric]
            gg=[g for g in allg if g['article_uid'] in aids and g['metric']==metric]
            tp=sum(p['status']=='TP' for p in pp); fp=sum(p['status']=='FP' for p in pp); fn=sum(g['status']=='FN' for g in gg)
            subtype.append({'level':level,'name':name,'metric':metric,'pred_rows':len(pp),'gold_rows':len(gg),'tp':tp,'fp':fp,'fn':fn,'precision':tp/(tp+fp) if tp+fp else None,'recall':tp/(tp+fn) if tp+fn else None,'f1':2*tp/(2*tp+fp+fn) if 2*tp+fp+fn else None})
    write_csv(out/'summary_metrics.csv',summaries)
    for level in ['overall','article_type','journal','six_group']:
        write_csv(out/f'metrics_{level}.csv',[x for x in summaries if x['level']==level])
    write_csv(out/'confidence_intervals.csv',cis)
    write_csv(out/'metric_breakdown.csv',subtype)
    # Keep unresolved relationship assumptions visible instead of silently
    # treating an incomplete relation Gold as an exhaustive negative set.
    sensitivities=[]
    for level,name,aa in sets:
        aids={a['article_uid'] for a in aa}
        pp=[p for p in allp if p['article_uid'] in aids]
        cc=[c for c in compounds if c['article_uid'] in aids]
        base={k:sum(a[k] for a in aa) for k in COUNTS}
        for scenario in ['GOLD_COVERED_ONLY', 'UNCOVERED_RELATIONS_ALL_WRONG']:
            cnt=base.copy()
            if scenario=='GOLD_COVERED_ONLY':
                cnt['complete_correct']=sum(c['in_gold'] and c['fn']==0 and c['fp']==0 for c in cc)
            else:
                cnt['fp']+=cnt['target_gold_uncovered']
                cnt['error_compounds']=sum(c['in_gold'] and (c['has_error'] or c['has_unresolved_relation']) for c in cc)
            selected_keys={(p['article_uid'],p['compound_key']) for p in pp if p['status'] in ({'TP','FP','AUXILIARY_UNSCORED'} if scenario=='UNCOVERED_RELATIONS_ALL_WRONG' else {'TP','FP'})}
            npred=len(selected_keys); ngold=cnt['gold_compounds']; correct=cnt['complete_correct']
            sensitivities.append({'level':level,'name':name,'scenario':scenario,**cnt,**ratios(cnt),'predicted_compounds_scored':npred,'compound_set_precision':correct/npred if npred else None,'compound_set_recall':correct/ngold if ngold else None,'compound_set_f1':2*correct/(npred+ngold) if npred+ngold else None})
    write_csv(out/'sensitivity_and_compound_set_metrics.csv',sensitivities)
    # A compact record of actual semantic/normalization decisions, with both
    # inputs included in normalized_records.json and row UIDs in every ledger.
    for p in allp:
        if p['row_uid'] in pred_overrides or (p['status']=='TP' and p['gold_uid']):
            g=next((x for x in allg if x['row_uid']==p['gold_uid']),None)
            changed_id=g is not None and ident(p['compound_id'])!=ident(g['compound_id'])
            composite=p['metric'] in {'pk','other_targets'}
            if p['row_uid'] in pred_overrides or changed_id or composite:
                decision_log.append({'pred_uid':p['row_uid'],'gold_uid':p['gold_uid'],'metric':p['metric'],'status':p['status'],'decision_method':'EXPLICIT_IN_SESSION_REVIEW' if p['row_uid'] in pred_overrides else 'EXACT_COMPOSITE_CONTENT' if composite else 'EXPLICIT_SAME_ROW_ID_NAME_ALIAS','reason':p['reason']})
    write_csv(out/'semantic_decision_ledger.csv',decision_log)
    (out/'workbook_data.json').write_text(json.dumps({'summaries':summaries,'articles':articles,'confidence_intervals':cis,'sensitivities':sensitivities,'subtypes':subtype},ensure_ascii=False),encoding='utf-8')
    report={'prediction_statuses':dict(Counter(p['status'] for p in allp)), 'gold_statuses':dict(Counter(g['status'] for g in allg)), 'compound_statuses':dict(Counter(c['status'] for c in compounds)), 'semantic_candidates':len(candidates), 'reviews_sha256':sha(review_path) if review_path.exists() else '', 'script_sha256':sha(__file__), 'overall':summaries[0]}
    report['confirmed_aliases_sha256'] = sha(alias_path) if alias_path else ''
    (out/'validation.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
    assert not candidates, 'Resolve semantic candidates before releasing results'
    assert report['prediction_statuses'].get('TP',0)+report['prediction_statuses'].get('FP',0)+len(excluded)==len(allp)
    assert sum(g['status']=='TP' for g in allg)+sum(g['status']=='FN' for g in allg)==len(allg)
    assert len({p['gold_uid'] for p in allp if p['status']=='TP'})==sum(p['status']=='TP' for p in allp)
    write_report(out, summaries, sensitivities, report)
    print(json.dumps(report,ensure_ascii=False,indent=2))


def write_report(out, summaries, sensitivities, validation):
    names={'ALL':'总体','AGONIST':'Agonist','DEGRADER':'Degrader','INHIBITOR':'Inhibitor'}
    pct=lambda x: 'NA' if x is None else f'{100*x:.2f}%'
    c=summaries[0]
    lines=['# 活性提取与Gold比较报告（2026-09-05）','',
           '本报告仅比较提供的60份Gold与最初保存的60份活性预测CSV，不重新阅读论文来改判Gold。原文位置、证据文本和SMILES不进入指标。所有原始文件保持不变。','',
           '## 主结果及其适用范围','',
           f"输入预测{c['pred_raw']:,}行、Gold {c['gold_rows']:,}行；TP={c['tp']}，FP={c['fp']}，FN={c['fn']}。词条Precision/ACC={pct(c['precision'])}，Recall={pct(c['recall'])}，F1={pct(c['f1'])}。",'',
           f"词条主结果仅针对可评分记录：{c['tp']+c['fp']}条预测、{c['gold_rows']:,}条Gold。原始预测另有{c['target_supported_aux']}条已有Gold支持、但没有独立Gold词条槽位的TARGET_ONLY关系，作为辅助关系保留，不重复增加TP；{c['excluded_scope']}条记录不属于所分配schema；{c['target_gold_uncovered']}条额外TARGET_ONLY关系按预设口径标为AUXILIARY_UNSCORED，不进入TP/FP/FN。未惩罚不等于已独立证明其正确。",'',
           '上述排除不是将关系一概认定为范围外：Gold中的84条TARGET_ONLY均已作为有效词条计分。未覆盖关系保留在scope_and_coverage_audit.csv；如要获得全部预测的最终正确率，需要补充这些关系的Gold，或明确采用“未在Gold出现即错误”的封闭参考集假设。','',
           f"Gold覆盖{c['gold_compounds']}个同篇化合物。当前已证实完整正确{c['complete_correct']}个，遗漏{c['missing_compounds']}个，错误{c['error_compounds']}个；另有{c['unresolved_compounds']}个Gold化合物的Gold词条均匹配，但额外靶点关系未被Gold覆盖。严格完整正确率{pct(c['compound_complete_correct_rate'])}为保守已证实比例，错误率也是已确认错误比例，不代表未覆盖关系已被证明无误。",'',
           '## 总体、文章类型、期刊','',
           '| 层面 | 类别 | 篇数 | 词条Precision/ACC | 词条Recall | 词条F1 | 化合物完整正确率* | 化合物缺失率 | 化合物错误率* |',
           '|---|---|---:|---:|---:|---:|---:|---:|---:|']
    for r in summaries:
        if r['level']=='six_group': continue
        lines.append('| '+' | '.join([r['level'],names.get(r['name'],r['name']),str(r['articles'])]+[pct(r[k]) for k in METRICS])+' |')
    lines += ['', '*完整正确率是已证实比例；额外未覆盖关系暂不推定正确。错误率为已确认比例。分期刊和文章类型的不同覆盖程度需结合分母表解读，不能直接解释为模型对某期刊更优。','',
              '## 六组计数','', '| 组别 | TP | FP | FN | Gold化合物 | 已证实完整正确 | 有遗漏 | 有错误 | 未覆盖关系 |','|---|---:|---:|---:|---:|---:|---:|---:|---:|']
    for r in summaries:
        if r['level']=='six_group': lines.append('| '+' | '.join([r['name']]+[str(r[k]) for k in ['tp','fp','fn','gold_compounds','complete_correct','missing_compounds','error_compounds','target_gold_uncovered']])+' |')
    lines += ['', '## 分母与敏感性结果','',
              '| 情景 | Precision | Recall | F1 | 化合物完整正确率 | 化合物错误率 |','|---|---:|---:|---:|---:|---:|']
    for r in sensitivities:
        if r['level']=='overall': lines.append('| '+r['scenario']+' | '+' | '.join(pct(r[k]) for k in ['precision','recall','f1','compound_complete_correct_rate','compound_error_rate'])+' |')
    lines += ['',
              'GOLD_COVERED_ONLY：只要求Gold所列内容完整正确，未覆盖额外关系完全移出评分范围。此情景是条件性结果，不能证明所有额外关系正确。UNCOVERED_RELATIONS_ALL_WRONG：将未覆盖关系全部视为FP，是假设性敏感性分析，不能写成已确认错误。两者不增加任何虚构Gold行。', '',
              '## 评价标准与统计来源','',
              '- 一行原始CSV为一个词条；PK和other_targets保持整段，不按参数或靶点数拆分。整段缺一项则不完整，有一项错误则不正确。',
              '- 常规词条按同篇化合物、指标、靶点与可区分实验背景、数值、比较符号和单位匹配。只使用同一行显式ID/名称别名，不进行跨论文合并。',
              '- TARGET_ONLY只比较化合物—靶点关系。它不能替代Gold中的定量活性。',
              '- 允许单位换算和非语义格式变化，仅省略SD不扣分，错误SD不豁免，不设置任意数值相对容差。',
              '- 页码、source_location、source_evidence不参与匹配；Gold的source_status不直接决定TP/FN。',
              '- TP：完整正确的一对一匹配；FP：错误/不完整预测或已判定的额外指标；FN：未被完整正确恢复的Gold。错误替代可同时形成FP与FN，但原因标签区分纯遗漏与错误。',
              '- Precision=TP/(TP+FP)；Recall=TP/(TP+FN)；F1=2TP/(2TP+FP+FN)。ACC若指预测词条正确率，与Precision相同；没有定义TN，不能报告分类Accuracy。',
              '- 化合物完整正确率=已证实完整且正确的Gold化合物数/Gold化合物数。缺失率和错误率分别采用has_missing、has_error；二者可重叠。没有Gold的预测化合物另列，不藏在Gold化合物分母中。',
              '- 补充化合物集合Precision=C/Np、Recall=C/Ng、F1=2C/(Np+Ng)；C为整套词条匹配且无额外错误的化合物数，Np为该情景实际评分的预测化合物数，Ng为Gold化合物数。此处Recall与化合物完整正确率同义，不是化合物发现率。',
              '- 汇总主表为微平均（先加计数再计算）；confidence_intervals.csv另列逐篇宏平均及有效篇数。零预测文章的Precision为NA、Recall和F1为0（存在Gold时）。',
              '- 95%区间通过论文级聚类bootstrap获得，固定seed=20260905。置信区间仅反映样本论文变化，不包含Gold标注错误或未覆盖关系的不确定性。', '',
              '## 差异来源','',
              '- JMC_AGONIST_21：25条emax_activation与最终Gold不符；Gold审计说明明确排除了20 µM单点效应映射为Emax。',
              '- JMC_AGONIST_24：77条kd预测在最终Gold中无对应Kd词条，按所提供Gold计为FP。当前任务没有重新查原文确认每条Kd的错误机制。',
              '- JMC_INHIBITOR_15：3条ec50按指定Inhibitor schema排除。论文分组标签不在本次自动重分类。',
              '- EJMC_DEGRADER_09：Gold为22条DC50、22条Dmax、1条PK；原预测定量/PK匹配19条，漏26条。13条靶点关系保留为辅助，不代替26条活性。',
              '- JMC_INHIBITOR_34：是否使用初始空预测或作者核对后的重新提取结果，由输入manifest及其SHA-256明确区分；版本化结果不得混写。',
              '- 154条预测PK、276条预测other_targets整段内容与Gold一致；还有1条Gold PK未提取。无需为相同字符串额外调用外部LLM。', '',
              '## 语义判断与可复现性','',
              '相同整段内容采用确定性匹配。ID/名称别名及上下文字段搬移按明确映射处理。四条TCPTP关系由当前Codex会话结合Gold中“selectivity over TCPTP”语义确认，判定记录在semantic_decision_ledger.csv；没有调用任何外部LLM API，也没有把本次匹配包装成独立、盲法的LLM源文献审核。复杂不等价候选数为0。', '',
              '脚本：auxiliary_scripts/evaluate_activity_gold.py；语义裁决配置：docs/activity_benchmark/activity_gold_semantic_decisions_20260905.json。输入manifest含所有输入SHA-256。prediction_audit.csv与gold_audit.csv保留文件路径、CSV行号、双方row_uid和判定理由；normalized_records.json保留完整原始字段。', '',
              '## 论文方法文字','',
              '以人工核对后的Gold为参照，在词条及同篇化合物两个层级评价提取结果。一个原始CSV记录定义为一个评价词条；药代动力学及多靶点字段按整段内容判断完整性与正确性。常规词条要求化合物、端点、靶点及必要实验背景、数值、比较符号和单位一致；等价单位表达及仅遗漏标准差予以接受。TARGET_ONLY记录仅要求化合物—靶点关系正确。通过同篇化合物编号或名称进行一对一对齐，原文位置和化学结构不参与评分。根据完整正确匹配数及未匹配的预测和Gold词条计算Precision、Recall和F1。化合物级要求Gold指定的全部词条完整且正确，并分别统计至少存在一项遗漏及至少存在一项错误的化合物比例。Gold未覆盖的额外靶点关系单独报告；其对完整正确性判断的影响通过保守计数和情景分析呈现。结果分别按总体、文章类型和期刊汇总，并采用论文级重采样估计95%置信区间。', '',
              '以上方法描述的是对所提供Gold的比较；不能据此声称已独立证明Gold完整、Gold绝对正确，或全部原始预测均已完成源文献核查。']
    (out/'活性提取评价报告.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')


if __name__ == '__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--output',default='outputs/activity_gold_evaluation_20260905')
    ap.add_argument('--reviews',default='docs/activity_benchmark/activity_gold_semantic_decisions_20260905.json')
    ap.add_argument('--manifest',default='outputs/activity_review_packages_v1/split_manifest.csv')
    ap.add_argument('--gold-root',default='outputs/GOLD_60')
    ap.add_argument('--alias-file', default=None, help='Versioned confirmed_aliases.csv; raw activity Gold remains unchanged')
    ap.add_argument('--bootstrap',type=int,default=2000)
    run(ap.parse_args())
