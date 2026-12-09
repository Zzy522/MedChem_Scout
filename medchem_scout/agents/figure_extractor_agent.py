"""Extract visual experiment evidence and verify local crops against source images."""
from __future__ import annotations

import json
import math
from pathlib import Path

from PIL import Image, ImageOps
from medchem_scout.core.checkpoints import atomic_json, digest, file_hash, read_json
from medchem_scout.vision.assets import figure_numbers
from medchem_scout.vision.prompts import EXTRACT, VERIFY, LOCATE_PAGE


def bbox(value):
    if not isinstance(value, list) or len(value) != 4 or any(
            isinstance(n, bool) or not isinstance(n, (int, float)) or not math.isfinite(n) for n in value):
        raise ValueError('bbox必须是四个有限数字')
    x0, y0, x1, y1 = value
    if not (0 <= x0 < x1 <= 1 and 0 <= y0 < y1 <= 1):
        raise ValueError('bbox必须位于0–1范围内且有正面积')
    return value


def validate_result(result):
    if not isinstance(result.get('panels'), list):
        raise ValueError('VLM结果缺少panels数组')
    for panel in result['panels']:
        if not isinstance(panel, dict) or panel.get('kind') not in {'WB', 'Proteomic'}:
            raise ValueError('非法实验面板类型')
        bbox(panel.get('bbox'))
        for key in ('boundary_certain', 'needs_page'):
            if not isinstance(panel.get(key), bool):
                raise ValueError(key + '必须是布尔值')
        if not isinstance(panel.get('compounds'), list):
            raise ValueError('面板缺少compounds数组')
        for compound in panel['compounds']:
            if not isinstance(compound, dict) or not isinstance(compound.get('label'), str) or not compound['label'].strip():
                raise ValueError('化合物标签不能为空')
            if not isinstance(compound.get('basis'), str) or not compound['basis'].strip():
                raise ValueError('化合物关联必须有依据')
    return result


def crop(source, box, target):
    box = bbox(box)
    with Image.open(source) as original:
        picture = ImageOps.exif_transpose(original).convert('RGB')
        w, h = picture.size
        # Floor left/top and ceil right/bottom to avoid clipping edge labels.
        pixels = [math.floor(box[0]*w), math.floor(box[1]*h), math.ceil(box[2]*w), math.ceil(box[3]*h)]
        target.parent.mkdir(parents=True, exist_ok=True)
        picture.crop(tuple(pixels)).save(target, format='PNG')
    return pixels


class FigureExtractorAgent:
    def __init__(self, client, instruction=''):
        self.client = client
        self.prompt = EXTRACT + (('\n附加提取要求（保留上述JSON格式）：\n' + instruction + '\nCONTEXT:\n') if instruction else '')

    def run(self, article, root, figure, compounds, force=False):
        root = Path(root)
        source = root / figure['source']
        context = {**figure, 'article': article['name'], 'compounds': compounds}
        result = validate_result(self.client.ask(root, figure['figure_id'] + ':extract',
                                                 self.prompt + json.dumps(context, ensure_ascii=False), [source], force))
        # A figure number learned visually may expose references that caption matching missed.
        numbers = figure_numbers(str(result.get('figure_number', '')))
        old_ids = {b['block_id'] for b in figure['references']}
        extra = [b for b in read_json(root / 'text_blocks.json', []) if b['type'] in {'text', 'paragraph'}
                 and b['block_id'] not in old_ids and figure_numbers(b['text']) & numbers]
        if extra:
            context['references'] = figure['references'] + extra
            context['visually_identified_figure'] = result.get('figure_number')
            result = validate_result(self.client.ask(root, figure['figure_id'] + ':context_refine',
                                                     self.prompt + json.dumps(context, ensure_ascii=False), [source], force))
        observations = []
        for index, panel in enumerate(result['panels']):
            panel = {**panel, 'figure_id': figure['figure_id'], 'figure_number': result.get('figure_number', ''),
                     'panel_index': index, 'page': figure['page'], 'review_flags': [], 'source': figure['source']}
            base = source
            box = panel['bbox'] if panel['boundary_certain'] else [0, 0, 1, 1]
            if not panel['boundary_certain']:
                panel['review_flags'].append('uncertain_boundary')
            work = root / 'logs' / 'crops' / (digest([figure['figure_id'], index, file_hash(source), panel])[:24] + '.png')
            crop(base, box, work)
            verification = self.verify(root, panel, base, work, force)
            needs_page = panel['needs_page'] or verification['needs_page']
            if needs_page:
                pdf = Path(article.get('pdf', ''))
                if pdf.is_file() and file_hash(pdf) == article.get('pdf_sha256'):
                    import fitz
                    page_image = root / 'logs' / 'pages' / f"page-{figure['page']}.png"
                    page_image.parent.mkdir(parents=True, exist_ok=True)
                    with fitz.open(pdf) as document:
                        document[figure['page']-1].get_pixmap(matrix=fitz.Matrix(2, 2)).save(page_image)
                    located = self.client.ask(root, figure['figure_id'] + ':page_locate',
                                              LOCATE_PAGE + json.dumps(panel, ensure_ascii=False), [page_image, source], force)
                    if not isinstance(located.get('certain'), bool):
                        raise ValueError('页图定位结果缺少certain布尔值')
                    base = page_image
                    box = bbox(located['bbox']) if located['certain'] else [0, 0, 1, 1]
                    if not located['certain']:
                        panel['review_flags'].append('uncertain_page_location')
                    crop(base, box, work)
                    verification = self.verify(root, panel, base, work, force)
                else:
                    panel['review_flags'].append('source_labels_missing_pdf_unavailable_or_changed')
                    verification = {**verification, 'complete': False, 'needs_page': True, 'corrected_bbox': None}
            if not verification['complete'] and verification.get('corrected_bbox') is not None:
                box = bbox(verification['corrected_bbox'])
                crop(base, box, work)
                verification = self.verify(root, panel, base, work, force)
            if not verification['complete'] or verification['needs_page']:
                box = [0, 0, 1, 1]
                crop(base, box, work)
                panel['review_flags'].append('crop_unverified_full_source_fallback')
            panel.update(crop_source=base.relative_to(root).as_posix(), crop_bbox=box,
                         crop_pixels=crop(base, box, work), crop_verification=verification)
            panel['temporary_crop'] = work.relative_to(root).as_posix()
            observations.append(panel)
        return {'figure_id': figure['figure_id'], 'source_sha256': file_hash(source),
                'observations': observations, 'notes': result.get('notes', ''), 'status': 'complete'}

    def verify(self, root, panel, source, cropped, force):
        result = self.client.ask(root, panel['figure_id'] + ':crop_verify',
                                 VERIFY + json.dumps(panel, ensure_ascii=False), [source, cropped], force)
        if not isinstance(result.get('complete'), bool) or not isinstance(result.get('needs_page'), bool):
            raise ValueError('裁剪复核结果必须包含complete和needs_page布尔值')
        if result.get('corrected_bbox') is not None:
            bbox(result['corrected_bbox'])
        return result
