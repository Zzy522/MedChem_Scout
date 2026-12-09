"""Read-only previews and explicit manual overrides for the loopback UI."""
from pathlib import Path
from medchem_scout.core.checkpoints import atomic_json, digest, read_json, RunLock
from medchem_scout.vision.workbench import source_config, publish
from medchem_scout.vision.supplement import preview
from medchem_scout.agents.figure_extractor_agent import bbox, crop


def sources(value):
    path, prepared = source_config(value)
    config = read_json(path)
    manifest = read_json(prepared/'manifest.json', {}) if prepared else {}
    known = {a['id']: a for a in manifest.get('articles', [])}
    return {'articles': [{'id': g['id'], 'name': g['name'], 'status': known.get(g['id'], {}).get('status', 'cache_not_checked')}
                         for g in config['groups'] if not prepared or g['id'] in known]}


def csv_preview(data):
    articles = sources(data['source'])['articles']
    return preview(data['csv'], {'articles': articles}, data.get('mapping'), data.get('single_article', ''))


def data(root):
    output = Path(root)/'vision'
    manifest = read_json(output/'manifest.json', {'articles': []})
    result = []
    for article in manifest['articles']:
        directory = output/article['folder']
        figures = read_json(directory/'figures.json', [])
        states = read_json(directory/'extraction_status.json', {})
        lookup = {s['figure_id']: s for s in states.get('states', [])}
        observations = read_json(directory/'observations.json', [])
        uncertain = {link['observation_id'] for link in read_json(directory/'compound_figure_links.json', [])
                     if link.get('match_status') not in {'exact_alias_match', None}}
        for figure in figures:
            state = lookup.get(figure['figure_id'], {})
            related = [o for o in observations if o['figure_id'] == figure['figure_id']]
            status = state.get('status', 'not_selected')
            if status == 'complete':
                status = 'needs_review' if any((o.get('review_flags') and o['review_flags'] != ['manual_reviewed']) or
                                               o['observation_id'] in uncertain or not o['compounds'] for o in related) else ('extracted' if related else 'no_relevant')
            figure.update(status=status, error=state.get('error', ''))
        result.append({**article, 'figures': figures, 'observations': observations,
                       'compounds': read_json(directory/'compounds.json', []), 'progress': states.get('progress','')})
    return {'articles': result}


def save_override(manager, body):
    with manager.lock:
        root = manager.run_path(body['run_id'])
        active = manager.active.get(body['run_id'])
        if active and active[0].is_alive():
            raise ValueError('请等待任务完成或暂停后再保存人工修改')
        with RunLock(root/'run.lock'):
            output = root/'vision'
            manifest = read_json(output/'manifest.json', {})
            article = next((a for a in manifest.get('articles', []) if a['id'] == body['article_id']), None)
            if article is None:
                raise ValueError('文章不存在')
            directory = output/article['folder']
            observation = next((o for o in read_json(directory/'observations.json', []) if o['observation_id'] == body['observation_id']), None)
            if not observation:
                raise ValueError('实验面板不存在')
            if body.get('baseline') != observation['baseline']:
                raise ValueError('面板已更新，请刷新后再编辑')
            compounds = body.get('compounds')
            known = {c['id'] for c in read_json(directory/'compounds.json', [])}
            if not isinstance(compounds, list):
                raise ValueError('化合物观察必须是数组')
            for item in compounds:
                if not isinstance(item, dict) or not isinstance(item.get('label'), str) or not item['label'].strip():
                    raise ValueError('图中原始标签不能为空')
                if item.get('compound_id') and item['compound_id'] not in known:
                    raise ValueError('绑定的化合物不在本篇记录中')
                if not isinstance(item.get('observation', ''), str):
                    raise ValueError('观察描述必须是文本')
                if 'conditions' in item and not isinstance(item['conditions'], dict):
                    raise ValueError('实验条件必须是对象')
                item['basis'] = item.get('basis') or '人工复核'
            changes = {'compounds': compounds}
            if body.get('bbox') is not None:
                box = bbox(body['bbox'])
                source = (directory/observation['crop_source']).resolve()
                if not source.is_relative_to(directory.resolve()):
                    raise ValueError('裁剪源路径无效')
                target = directory/'manual_crops'/(digest([observation['observation_id'],box])[:24]+'.png')
                pixels = crop(source, box, target)
                changes.update(crop_bbox=box, crop_pixels=pixels, temporary_crop=target.relative_to(directory).as_posix())
            overrides = read_json(directory/'manual_overrides.json', {})
            previous = overrides.get(observation['observation_id'], {})
            if previous.get('baseline') == observation['baseline']:
                changes = {**previous.get('changes', {}), **changes}
            overrides[observation['observation_id']] = {'baseline': observation['baseline'], 'changes': changes}
            atomic_json(directory/'manual_overrides.json', overrides)
            publish(root, read_json(root/'config.json'))
            return {'ok': True}
