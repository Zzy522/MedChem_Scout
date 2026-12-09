"""Read two ZIP/XLSX identity files whose extensions are incorrectly .csv."""
import io,json
import openpyxl
from reviewer import *
for t,n,key in [('gspt1',53,'S3'),('nlrp3',32,'S2')]:
    d=item(t,n);s=next(s for s in d['sources'] if s['key']==key)
    w=openpyxl.load_workbook(io.BytesIO(Path(s['path']).read_bytes()),read_only=True,data_only=True)
    s['pages']=[{'page':None,'sheet':sh.title,'text':'\n'.join(' | '.join(str(x) if x is not None else '' for x in row) for row in sh.values)} for sh in w]
    s['detected_format']='xlsx';s['original_extension']=Path(s['path']).suffix
    dump(OUT/'sources'/t/(d['article']['article_id']+'.json'),d)
    print(t,n,key,len(s['pages']),len(s['pages'][0]['text']))
