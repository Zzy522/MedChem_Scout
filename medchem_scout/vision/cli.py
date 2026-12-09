"""Explicit prepare/extract/export operations for small cached-paper experiments."""
import argparse
from pathlib import Path

from medchem_scout.core.checkpoints import RunLock, read_json
from medchem_scout.vision.assets import prepare
from medchem_scout.vision.pipeline import export_all, extract


def main(argv=None):
    parser = argparse.ArgumentParser(description='从已有MinerU ZIP提取WB/蛋白组学图片，不调用MinerU')
    commands = parser.add_subparsers(dest='command', required=True)
    prep = commands.add_parser('prepare', help='离线恢复文章映射、图片清单和复核页')
    prep.add_argument('--run-config', required=True)
    prep.add_argument('--cache-dir', help='默认读取历史配置中的cache_directory')
    prep.add_argument('--articles', nargs='+', help='原文章文件夹名或文章ID')
    prep.add_argument('--output', required=True)
    run = commands.add_parser('extract', help='调用DeepSeek读图并导出')
    run.add_argument('--output', required=True)
    run.add_argument('--articles', nargs='+')
    run.add_argument('--figures', nargs='+', help='figures.json中的figure_id')
    run.add_argument('--limit', type=int, help='本次最多处理的源图数量（含缓存命中）')
    run.add_argument('--model', help='覆盖VLM_MODEL，默认deepseek-flash')
    run.add_argument('--max-side', type=int, default=2400, help='实际发送图片最长边；保存原图用于裁剪')
    run.add_argument('--force', action='store_true', help='忽略LLM请求缓存，保留旧日志')
    export = commands.add_parser('export', help='离线重新匹配别名并导出CSV/复核页面')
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
                parser.error('缺少manifest.json，请先prepare')
            export_all(root, manifest)
            return 0
        if args.limit is not None and args.limit < 1:
            parser.error('--limit必须大于0')
        if args.max_side < 256:
            parser.error('--max-side不能小于256')
        from medchem_scout.config.settings import Settings
        from medchem_scout.vision.client import VisionClient
        settings = Settings()
        if not settings.dashscope_api_key:
            parser.error('请配置现有LLM API密钥')
        errors = extract(root, VisionClient(settings, args.model, args.max_side),
                         args.articles, args.figures, args.limit, args.force)
        for error in errors:
            print(error)
        return 1 if errors else 0
