"""Read relevant spreadsheet cells locally, never formulas/macros or images."""
from pathlib import Path
import csv,io,re
from medchem_scout.core.checkpoints import file_hash,digest,atomic_bytes


def metric_header(name,header):
    text=re.sub(r'[_{}$]','',str(header))
    return bool(re.search(r'(?<![A-Za-z0-9])'+re.escape(name)+r'(?![A-Za-z0-9])',text,re.I))


def header_kind(values,fields):
    keys={re.sub(r'[\s_.#-]','',str(v)).casefold() for v in values if v is not None}
    identity=bool(keys & {'compound','compoundid','compoundnumber','compoundno','compd','cpd','id','name','compoundname','编号','化合物编号'})
    structure=bool(keys & {'smiles','canonicalsmiles','isomericsmiles','compoundstructure'})
    metrics=any(metric_header(f['name'],h) for f in fields if f['enabled'] and f['type']=='measurement' for h in values if h is not None)
    return identity and (structure or metrics)


def spreadsheet_tables(file,cache,fields):
    path=Path(file['path']);ext=path.suffix.lower();book=None;results=[];reports=[]
    try:
        if ext=='.xlsx':
            import openpyxl
            book=openpyxl.load_workbook(path,read_only=True,data_only=True,keep_links=False)
            sheets=((s.title,enumerate(s.iter_rows(values_only=True),1)) for s in book.worksheets)
        elif ext=='.xls':
            import xlrd
            book=xlrd.open_workbook(str(path),on_demand=True)
            sheets=((s.name,((i+1,s.row_values(i)) for i in range(s.nrows))) for s in book.sheets())
        else:return [],[]
        for sheet,rows in sheets:
            header=None;header_row=None;data=[];row_numbers=[]
            for number,values in rows:
                if header is None:
                    if number>30:break
                    if not header_kind(values,fields):continue
                    header=[str(v).strip() if v is not None else '' for v in values];header_row=number
                    # Blank trailing columns are formatting, not data columns.
                    while header and not header[-1]:header.pop()
                    if any(not h for h in header) or len(set(header))!=len(header):
                        reports.append({'file':file['name'],'sheet':sheet,'status':'ambiguous_spreadsheet_header'});header=None;break
                    continue
                values=list(values)
                if any(v is not None and str(v).strip() for v in values[len(header):]):
                    reports.append({'file':file['name'],'sheet':sheet,'status':'spreadsheet_extra_columns'});header=None;break
                record=['' if v is None else str(v) for v in values[:len(header)]]
                record+=['']*(len(header)-len(record))
                if any(record):data.append(record);row_numbers.append(number)
                if len(data)>20000:raise ValueError('Relevant spreadsheet exceeds 20000 rows; split it for review')
            if header is None:
                reports.append({'file':file['name'],'sheet':sheet,'status':'no_relevant_compound_header'});continue
            buf=io.StringIO(newline='');writer=csv.writer(buf);writer.writerow(header);writer.writerows(data)
            target=Path(cache)/'tables'/file_hash(path)/(digest(sheet)[:20]+'.csv')
            content=buf.getvalue().encode('utf-8-sig')
            if not target.exists() or target.read_bytes()!=content:atomic_bytes(target,content)
            results.append({**file,'path':str(target),'origin_path':str(path),'sheet':sheet,'header_row':header_row,'row_numbers':row_numbers})
            reports.append({'file':file['name'],'sheet':sheet,'status':'local_cells_read','rows':len(data),'header_row':header_row})
    finally:
        if book is not None:
            if hasattr(book,'close'):book.close()
            elif hasattr(book,'release_resources'):book.release_resources()
    return results,reports


def prepare_tables(group,cache,fields):
    result={**group,'files':[]};reports=[]
    for file in group['files']:
        if file['role']=='table' and Path(file['path']).suffix.lower() in {'.xlsx','.xls'}:
            try:
                converted,info=spreadsheet_tables(file,cache,fields);result['files']+=converted;reports+=info
            except Exception as exc:reports.append({'file':file['name'],'status':'read_error','error':type(exc).__name__})
        else:result['files'].append(file)
    return result,reports
