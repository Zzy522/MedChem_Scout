"""Explicit prepare/extract/export operations for small cached-paper experiments."""
import argparse
from pathlib import Path

from medchem_scout.core.checkpoints import RunLock, read_json
from medchem_scout.vision.assets import prepare
from medchem_scout.vision.pipeline import export_all, extract


def main(argv=None):
    parser = argparse.ArgumentParser(description='Extract WB / proteomics images from an existing MinerU ZIP without calling MinerU')
    commands = parser.add_subparsers(dest='command', required=True)
    prep = commands.add_parser('prepare', help='Restore article mappings, image inventories and review pages offline')
    prep.add_argument('--run-config', required=True)
    prep.add_argument('--cache-dir', help='Defaults to cache_directory from the historical configuration')
    prep.add_argument('--articles', nargs='+', help='Original article folder name or article ID')
    prep.add_argument('--output', required=True)
    run = commands.add_parser('extract', help='Analyze images with DeepSeek and export')
    run.add_argument('--output', required=True)
    run.add_argument('--articles', nargs='+')
    run.add_argument('--figures', nargs='+', help='figure_id from figures.json')
    run.add_argument('--limit', type=int, help='Maximum source images in this run (including cache hits)')
    run.add_argument('--model', help='Override VLM_MODEL; default: deepseek-flash')
    run.add_argument('--max-side', type=int, default=2400, help='Maximum image dimension sent to the model; originals are retained for cropping')
    run.add_argument('--force', action='store_true', help='Ignore LLM request cache and retain previous logs')
    export = commands.add_parser('export', help='Rematch aliases and export CSV / review pages offline')
    export.add_argument('--output', required=True)
    args = parser.parse_args(argv)
    root = Path(args.output).resolve()
    with RunLock(root / 'vision.lock'):
        if args.command == 'prepare':
            manifest = prepare(args.run_config, root, args.articles, args.cache_dir)
            export_all(root, manifest)
            for article in manifest['articles']:
                print(f"{article['name']}: {article['status']} ({article.get('figure_count', 0)} images)")
            return 1 if any(a['status'] != 'prepared' for a in manifest['articles']) else 0
        if args.command == 'export':
            manifest = read_json(root / 'manifest.json')
            if not manifest:
                parser.error('manifest.json is missing; run prepare first')
            export_all(root, manifest)
            return 0
        if args.limit is not None and args.limit < 1:
            parser.error('--limit must be greater than 0')
        if args.max_side < 256:
            parser.error('--max-side must be at least 256')
        from medchem_scout.config.settings import Settings
        from medchem_scout.vision.client import VisionClient
        settings = Settings()
        if not settings.dashscope_api_key:
            parser.error('Configure the existing LLM API key')
        errors = extract(root, VisionClient(settings, args.model, args.max_side),
                         args.articles, args.figures, args.limit, args.force)
        for error in errors:
            print(error)
        return 1 if errors else 0
