"""Local SI text and auditable heuristic context selection. No OCR clients."""
from pathlib import Path
import re
from medchem_scout.core.checkpoints import Checkpoints,file_hash
from medchem_scout.core.evidence import contains_label,contains_quote
from medchem_scout.general.ingest import local_text,source_blocks

CHEMICAL = re.compile(r'(?i)(?:methyl|ethyl|phenyl|pyridin|pyrimid|piperidin|piperazin|benz|imidazol|pyrrol|azep|carbox|acetamid|propan|butan|pentan|hexan|heptan|octan|sulfon|sulphan|thiazol|triazol|fluoro|chloro|bromo|iodo|hydroxy|cyclo|naphth|quinolin|phosph|oxazol|nona|deca|spiro|bicycl|triaza|dione|trione|oxime|aza[\[\d])')


def read_si(path,cache):
    sha=file_hash(Path(path));store=Checkpoints(Path(cache)/'si_text')
    rows=store.get(sha,'local-text-v1')
    if rows is None:
        rows=local_text(path);store.put(sha,'local-text-v1',rows)
    return source_blocks(path,rows,'si')


def name_windows(blocks,labels=(),label_only=False):
    """Keep context, in original order; markers are prioritizers, not evidence."""
    spans={}
    def add(i,start,end):spans.setdefault(i,[]).append((start,end))
    for i,b in enumerate(blocks):
        text=b['text'];matches=[] if label_only else list(CHEMICAL.finditer(text))
        # Candidate identifiers rescue uncommon names that do not contain stems.
        # Numeric identifiers require a heading-like context to avoid NMR peaks.
        for label in labels:
            pattern=(r'(?im)(?:\b(?:compound|compd\.?|cpd\.?)\s*'+re.escape(label)+r'(?![A-Za-z0-9-])|\('+re.escape(label)+r'\)\s*[.:]?\s*$|^\s*'+re.escape(label)+r'\s*[:.])'
                     if str(label).isdigit() else r'(?<![A-Za-z0-9-])'+re.escape(label)+r'(?![A-Za-z0-9-])')
            matches+=list(re.finditer(pattern,text))
        if not matches:continue
        if len(text)<7000:
            add(i,0,len(text))
            for j in (i-1,i+1):
                if 0<=j<len(blocks) and blocks[j]['document_id']==b['document_id'] and len(blocks[j]['text'])<1600:
                    add(j,0,len(blocks[j]['text']))
        else:
            for m in matches:add(i,max(0,m.start()-1200),min(len(text),m.end()+1800))
    out=[]
    for i,ranges in sorted(spans.items()):
        merged=[]
        for start,end in sorted(ranges):
            if merged and start<=merged[-1][1]:merged[-1][1]=max(merged[-1][1],end)
            else:merged.append([start,end])
        out += [{**blocks[i],'text':blocks[i]['text'][a:b]} for a,b in merged]
    return out


def unseen_windows(candidates,previous):
    by={}
    for b in previous:by.setdefault(b['source_id'],[]).append(b['text'])
    return [b for b in candidates if not any(contains_quote(b['text'],t) for t in by.get(b['source_id'],[]))]


def coverage(blocks,selected):
    # Count unions, not overlapping windows or repeated passes.
    total=sum(len(b['text']) for b in blocks);count=0
    for b in blocks:
        spans=[]
        for s in selected:
            if s['source_id']!=b['source_id']:continue
            start=b['text'].find(s['text'])
            if start>=0:spans.append((start,start+len(s['text'])))
        end=0
        for a,z in sorted(spans):count+=max(0,z-max(a,end));end=max(end,z)
    return {'characters':total,'selected_characters':count,'text_coverage':round(count/total,4) if total else 0,
            'total_blocks':len(blocks),'selected_blocks':len({s['source_id'] for s in selected if any(s['source_id']==b['source_id'] for b in blocks)})}
