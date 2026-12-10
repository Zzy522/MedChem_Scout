"""Read-only source discovery, bounded archive expansion, and local SI text."""
from pathlib import Path, PurePosixPath
import re
import stat
import zipfile
from medchem_scout.core.checkpoints import atomic_json, file_hash, digest, read_json
from medchem_scout.molglue.discovery import is_si

TEXT_TYPES={'.pdf','.docx','.doc','.txt','.md'}


def main_issue(path):
    """Detect downloaded access gates, without misclassifying a research topic."""
    path=Path(path)
    if path.suffix.lower()!='.pdf':return ''
    import fitz
    try:
        with fitz.open(path) as doc:
            if doc.needs_pass:return 'password_required'
            if not len(doc):return 'empty_pdf'
            title=(doc.metadata.get('title','') or '').strip().casefold()
            first=' '.join(doc[0].get_text().split()).casefold()
            if (len(doc)<=3 and (title in {'security verification','access denied','just a moment...'}
                or ('javascript is disabled' in first and 'your browser' in first)
                or ('verify you are human' in first and 'cloudflare' in first))):
                return 'access_verification_page_not_article'
    except Exception:return 'unreadable_pdf'
    return ''


def local_text(path):
    path=Path(path)
    if path.suffix.lower()=='.pdf':
        import fitz
        with fitz.open(path) as doc:
            return [{'page':i+1,'locator':f'page:{i+1}','text':p.get_text()} for i,p in enumerate(doc)]
    if path.suffix.lower()=='.docx':
        from docx import Document
        from docx.text.paragraph import Paragraph
        from docx.table import Table
        doc=Document(path);out=[]
        for i,element in enumerate(doc.element.body):
            if element.tag.endswith('}p'):text=Paragraph(element,doc).text
            elif element.tag.endswith('}tbl'):
                text='\n'.join('\t'.join(c.text for c in row.cells) for row in Table(element,doc).rows)
            else:continue
            if text.strip():out.append({'page':None,'locator':f'body:{i+1}','text':text})
        return out
    if path.suffix.lower() in {'.txt','.md'}:
        raw=path.read_bytes()
        encoding='utf-32' if raw.startswith((b'\xff\xfe\x00\x00',b'\x00\x00\xfe\xff')) else 'utf-16' if raw.startswith((b'\xff\xfe',b'\xfe\xff')) else 'utf-8-sig'
        return [{'page':None,'locator':'text','text':raw.decode(encoding)}]
    raise ValueError('Unsupported local text format: '+path.suffix)


def expand_zip(path, cache, depth=0, budget=None):
    budget=budget if budget is not None else {'bytes':0,'files':0}
    if depth>3:raise ValueError('Archive nesting exceeds three levels')
    path=Path(path);sha=file_hash(path);root=Path(cache)/'archives'/sha
    outputs=[]
    with zipfile.ZipFile(path) as z:
        for item in z.infolist():
            if item.is_dir():continue
            parts=PurePosixPath(item.filename).parts
            if (not parts or '\\' in item.filename or any(x in {'','..','.'} or ':' in x for x in parts)
                or PurePosixPath(item.filename).is_absolute() or stat.S_ISLNK(item.external_attr>>16)):
                raise ValueError('Archive contains an unsafe path')
            budget['files']+=1;budget['bytes']+=item.file_size
            if budget['files']>10000 or budget['bytes']>2*1024**3 or item.file_size>500*1024**2:
                raise ValueError('Archive exceeds file count or expanded size limits')
            if item.file_size>10*1024**2 and item.file_size/max(item.compress_size,1)>300:
                raise ValueError('Abnormal compression ratio')
            target=root.joinpath(*parts)
            if not target.resolve().is_relative_to(root.resolve()):raise ValueError('Extraction path is outside the allowed directory')
            if '__MACOSX' in parts or target.name.startswith('._'):continue
            from medchem_scout.core.checkpoints import atomic_bytes
            if not target.exists():atomic_bytes(target,z.read(item))
            if target.suffix.lower()=='.zip':outputs+=expand_zip(target,cache,depth+1,budget)
            else:outputs.append(target)
    return outputs


def file_role(path):
    name=path.name.lower()
    if path.suffix.lower() in {'.csv','.xlsx','.xls'}:return 'table'
    if path.suffix.lower() not in TEXT_TYPES:return 'attachment'
    if is_si(path.name) or re.search(r'suppdata|supplement|supporting',name):return 'si'
    if re.search(r'原文|正文|(?:^|[-_])main(?:[._ -]|$)|manuscript',name):return 'main'
    if re.search(r'^(?:fig|figure)[ _\d]',name):return 'attachment'
    if path.suffix.lower() in {'.docx','.doc'}:return 'si'
    if path.suffix.lower()=='.pdf':
        import fitz
        with fitz.open(path) as doc:text=doc[0].get_text()[:1400] if len(doc) else ''
        if re.search(r'^\s*(supporting information|supplementary (information|material)|electronic supplementary)',text,re.I):return 'si'
        if re.search(r'^data\d*$',path.stem,re.I):return 'attachment'
        return 'main_candidate'
    return 'attachment'


def discover(path,cache):
    path=Path(path).expanduser().resolve()
    if not path.exists():raise ValueError('Input path does not exist')
    if path.is_file() and path.suffix.lower()=='.zip':
        files=expand_zip(path,cache)
        # Preserve article folders; a single package may contain one paper or many.
        by={}
        for p in files:by.setdefault(p.parent,[]).append(p)
        groups=[(p.name,fs) for p,fs in by.items()]
    elif path.is_file():groups=[(path.stem,[path])]
    else:
        folders=sorted([p for p in path.iterdir() if p.is_dir()],key=lambda p:(not p.name.isdigit(),int(p.name) if p.name.isdigit() else p.name))
        direct=[p for p in path.iterdir() if p.is_file()]
        groups=[(p.name,list(p.rglob('*'))) for p in folders] if folders and not any(p.suffix.lower()=='.pdf' for p in direct) else [(path.name,list(path.rglob('*')))]
    result=[]
    for name,files in groups:
        expanded=[];issues=[]
        for p in files:
            if not p.is_file():continue
            if p.suffix.lower()=='.zip':
                try:expanded+=expand_zip(p,cache)
                except (ValueError,zipfile.BadZipFile) as e:issues.append({'file':str(p),'reason':str(e)})
            elif p.suffix.lower() in {'.rar','.7z'}:
                issues.append({'file':str(p),'reason':'Convert locally to ZIP or a folder; this archive was not read'})
            else:expanded.append(p)
        unique={}
        for p in expanded:
            sha=file_hash(p)
            unique.setdefault(sha,p)
        items=[]
        for sha,p in unique.items():
            try:role=file_role(p)
            except Exception as e:role='attachment';issues.append({'file':str(p),'reason':type(e).__name__})
            items.append({'path':str(p),'name':p.name,'hash':sha,'role':role})
        mains=[x for x in items if x['role']=='main']
        candidates=[x for x in items if x['role']=='main_candidate']
        if not mains and len(candidates)==1:mains=candidates;mains[0]['role']='main'
        if len(mains)==1:
            for x in candidates:
                if x is not mains[0]:x['role']='si'
        status='ready' if len(mains)==1 else 'missing_main' if not mains and not candidates else 'needs_roles'
        if len(mains)==1:
            issue=main_issue(mains[0]['path'])
            if issue:status='invalid_main';issues.append({'file':mains[0]['path'],'reason':issue})
        result.append({'name':name,'article_id':digest(['article',mains[0]['hash']])[:20] if len(mains)==1 else digest([str(path),name])[:20],
            'main':mains[0]['path'] if len(mains)==1 else '', 'files':items,'status':status,'issues':issues})
    return result


def source_blocks(path,blocks,role):
    sha=file_hash(Path(path));out=[]
    for i,b in enumerate(blocks):
        text=b.get('text','')
        if not text.strip():continue
        out.append({**b,'source_id':digest([sha,i,b.get('locator'),text])[:20],
                    'document_id':sha[:20],'file':Path(path).name,'role':role})
    return out
