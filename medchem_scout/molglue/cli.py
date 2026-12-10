"""CLI: run, resume and review existing CSV files."""
from __future__ import annotations
import argparse
import json
import signal
import threading
from pathlib import Path
from medchem_scout.molglue.engine import Workflow
from medchem_scout.molglue.jobs import prepare_config, migrate_concurrency
from medchem_scout.molglue.profile import load_profile, validate_profile
from medchem_scout.molglue.review import audit_csv
from medchem_scout.core.checkpoints import atomic_json, read_json


def main():
    parser = argparse.ArgumentParser(description='MolGlueDB CSV field extraction and manual review')
    sub = parser.add_subparsers(dest='command', required=True)
    run = sub.add_parser('run')
    run.add_argument('input', help='A single file or a directory with one article per subfolder')
    run.add_argument('--si', nargs='*', default=[])
    run.add_argument('--compound-csv', nargs='*', default=[])
    run.add_argument('--output', required=True)
    run.add_argument('--profile')
    run.add_argument('--reference-csv', default='')
    run.add_argument('--backend', choices=['mineru', 'paddleocr_vl', 'local_text'], default='mineru')
    run.add_argument('--document-workers', type=int, default=2)
    run.add_argument('--parse-workers', type=int, default=2)
    run.add_argument('--agent-workers', type=int, default=4, help='Total LLM request limit per article')
    run.add_argument('--iupac-workers', type=int, default=2)
    run.add_argument('--field-workers', type=int, default=2)
    run.add_argument('--global-llm-workers', type=int, default=8)
    run.add_argument('--manual-branch-concurrency', action='store_true', help='Disable shared slots and use separate IUPAC / field concurrency limits')
    run.add_argument('--no-merge-aliases', action='store_true', help='Disable within-article alias checking and merging')
    run.add_argument('--no-article-accession-fallback', action='store_true')
    run.add_argument('--no-resolve-iupac', action='store_true')
    run.add_argument('--opsin-remote-fallback', action='store_true', help='Allow online OPSIN after local OPSIN fails')
    run.add_argument('--pubchem-fallback', action='store_true', help='Allow PubChem name lookup after OPSIN fails')
    resume = sub.add_parser('resume')
    resume.add_argument('output')
    resume.add_argument('--profile')
    review = sub.add_parser('review-csv')
    review.add_argument('csv')
    review.add_argument('--output', required=True)
    review.add_argument('--reference-csv')
    args = parser.parse_args()
    root = Path(args.output).resolve()
    if args.command == 'review-csv':
        print(json.dumps(audit_csv(Path(args.csv), root, args.reference_csv), ensure_ascii=False, indent=2))
        return 0
    if args.command == 'run':
        if (root / 'config.json').exists():
            parser.error('The output directory already contains a run. Use resume or a new directory.')
        data = vars(args).copy()
        data['input_path'] = args.input
        if args.si or args.compound_csv:
            data['groups'] = [{'main': args.input, 'si': args.si, 'compound_csvs': args.compound_csv}]
        data['profile'] = load_profile(args.profile)
        data['resolve_iupac'] = not args.no_resolve_iupac
        data['auto_llm_concurrency'] = not args.manual_branch_concurrency
        data['merge_aliases'] = not args.no_merge_aliases
        data['article_accession_fallback'] = not args.no_article_accession_fallback
        config = prepare_config(data, root)
    else:
        config = read_json(root / 'config.json')
        if not config:
            parser.error('config.json was not found')
        migrate_concurrency(config)
        if args.profile:
            config['profile'] = load_profile(args.profile)
        atomic_json(root / 'config.json', config)
    stop = threading.Event()
    signal.signal(signal.SIGINT, lambda *_: stop.set())
    result = Workflow(root, config, stop=stop).run()
    print(json.dumps({'status': result['status'], 'exports': result['exports']}, ensure_ascii=False, indent=2))
    return 1 if result['status'] == 'completed_with_errors' else 0


if __name__ == '__main__':
    raise SystemExit(main())
