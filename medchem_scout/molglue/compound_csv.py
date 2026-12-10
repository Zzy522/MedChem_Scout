"""Article-local CSV structures joined by identifiers, never by row position."""
import csv
import io
import re
from pathlib import Path
from medchem_scout.core.checkpoints import digest, file_hash
from medchem_scout.molglue.profile import COLUMNS
from medchem_scout.molglue.review import canonical_smiles


def identity_key(value):
    text = re.sub(r'^(?:compound|cpd|化合物)[ .:：]*', '', str(value).strip(), flags=re.I)
    return re.sub(r'\s+', '', text)


class SchemaMappingRequired(ValueError):
    """Structurally readable CSV whose semantic column mapping is unknown."""


def csv_encoding(value='auto'):
    if value not in {'auto', 'utf-8-sig', 'utf-16', 'gb18030', 'cp1252'}:
        raise ValueError('Unsupported CSV encoding')
    return value


def read_table(path, encoding='auto'):
    path = Path(path)
    encoding = csv_encoding(encoding)
    raw = path.read_bytes()
    # Some publisher tables use Windows-1252. In GB18030 the valid byte pair
    # B5 4D (micro sign + M in CP1252) silently becomes a CJK character. Use
    # this explicit scientific-unit signature before the GB18030 fallback;
    # do not make arbitrary undecodable Western files pass through a guess.
    micro_unit=bool(re.search(rb'(?<![\x80-\xff])\xb5(?:M|mol|g|L|l)\b',raw[:8192]))
    encodings = ([encoding] if encoding != 'auto' else
                 (['utf-16'] if raw.startswith((b'\xff\xfe', b'\xfe\xff')) else
                  ['utf-8-sig','cp1252','gb18030'] if micro_unit else ['utf-8-sig', 'gb18030']))
    if encoding == 'cp1252':
        encodings = ['utf-16'] if raw.startswith((b'\xff\xfe', b'\xfe\xff')) else ['utf-8-sig', 'cp1252']
    for candidate in encodings:
        try:
            text = raw.decode(candidate)
            break
        except UnicodeDecodeError:
            continue
    else:
        raise ValueError(f"{path}: CSV encoding could not be identified (tried {', '.join(encodings)}). Confirm the source encoding, select the correct encoding such as Windows-1252, or save as UTF-8 CSV. No bytes were ignored or replaced.")
    if '\x00' in text:
        raise ValueError(f'{path}: CSV contains null bytes and may be UTF-16 or a non-CSV file; check encoding and format')
    try:
        dialect = csv.Sniffer().sniff(text[:8192], delimiters=',\t;')
    except csv.Error:
        dialect = csv.excel
    reader = csv.DictReader(io.StringIO(text), dialect=dialect)
    headers = reader.fieldnames or []
    norm = lambda s: re.sub(r'[\s_\-]+', '', s).casefold()
    if not headers or len({norm(h) for h in headers}) != len(headers):
        raise ValueError(f'{path.name}: CSV headers are missing or duplicated')
    rows = []
    for index, row in enumerate(reader, 2):
        if None in row or any(v is None for v in row.values()):
            raise ValueError(f'{path.name}: Record {index} has an inconsistent column count')
        if any(v.strip() for v in row.values()):
            rows.append((index, row))
    return headers, rows


def validate_mapping(mapping, headers):
    if not isinstance(mapping, dict) or mapping.get('status') != 'mapped':
        raise ValueError('CSV column mapping is uncertain; inspect headers and samples')
    cols = [mapping.get(k) for k in ('smiles_column', 'id_column', 'name_column')]
    if any(c is not None and (not isinstance(c, str) or c not in headers) for c in cols):
        raise ValueError('CSV mapping references a nonexistent column')
    if not cols[0] or not (cols[1] or cols[2]) or cols[0] in cols[1:]:
        raise ValueError('CSV requires distinct structure and name / ID columns; row numbers cannot be used')
    return dict(zip(('smiles_column', 'id_column', 'name_column'), cols))


def read_compounds(path, mapping=None, encoding='auto'):
    path = Path(path)
    headers, source_rows = read_table(path, encoding)
    norm = lambda s: re.sub(r'[\s_\-]+', '', s).casefold()
    mapped = {norm(h): h for h in headers}
    if not any('smiles' in h or h in {'structure', '结构'} for h in mapped) and any(
            h in {'gene', 'geneid', 'genename', 'ensembl', 'expression', 'log2foldchange'} for h in mapped):
        return []  # An expression matrix is not a failed compound mapping.
    if len(mapped) != len(headers):
        raise ValueError(f'{path.name}: Duplicate CSV header')
    def column(aliases):
        found = [mapped[k] for k in aliases if k in mapped]
        if len(found) > 1:
            raise SchemaMappingRequired(f'{path.name}: Multiple synonymous columns: {found}; confirm the column mapping')
        return found[0] if found else None
    if mapping is not None:
        chosen = validate_mapping(mapping, headers)
        smi, cid, name = (chosen[k] for k in ('smiles_column', 'id_column', 'name_column'))
    else:
        smi = column(['smiles', 'canonicalsmiles', 'isomericsmiles', 'compoundstructure'])
        cid = column(['compoundid', 'compoundnumber', 'compoundno', 'compoundno.', 'compound#', 'compound', 'compd.', 'compd', 'cpd', 'id', '编号', '化合物编号'])
        name = column(['name', 'compoundname', '名称', '化合物名称'])
    if not smi or not (cid or name):
        raise SchemaMappingRequired(f'{path.name}: Structure CSV requires SMILES and compound_id or Name columns; row-position matching is not allowed')
    rows = []
    sha = file_hash(path)
    for index, row in source_rows:
        label = row[cid].strip() if cid else ''
        title = row[name].strip() if name else ''
        raw = row[smi].strip()
        rows.append({'compound_id': label, 'name': title, 'smiles': raw,
                     'canonical_smiles': canonical_smiles(raw), 'file': path.name,
                     'csv_record': index, 'file_hash': sha, 'raw_row': row,
                     'column_mapping': mapping, 'mapping_method': 'llm' if mapping is not None else 'header_rules'})
    if (mapping is not None or norm(smi) == 'compoundstructure') and not any(r['canonical_smiles'] and (r['compound_id'] or r['name']) for r in rows):
        raise ValueError(f'{path.name}: No verifiable name–SMILES records in the mapped columns; inspect manually')
    return rows


def attach_compounds(records, rows, document_id, doi):
    # Build the index before adding CSV-only rows: an unmatched CSV row is not evidence
    # that another CSV row has been found in the article.
    keys = [{identity_key(x) for x in [r['label']] + r['fields'].get('Name', '').split('\n') if x.strip()} for r in records]
    for row in rows:
        aliases = {identity_key(x) for x in (row['compound_id'], row['name']) if x}
        matches = [i for i, names in enumerate(keys) if names & aliases]
        if not matches:
            label = row['compound_id'] or row['name'] or f"CSV:{row['file']}:{row['csv_record']}"
            fields = {k: '' for k in COLUMNS}
            fields.update(Name=row['name'] or row['compound_id'], SourceAddress_Website='https://doi.org/' + doi if doi else '')
            records.append({'record_id': digest([document_id, row['file_hash'], row['csv_record']])[:20],
                            'document_id': document_id, 'label': label, 'fields': fields,
                            'evidence': [], 'review_flags': ['csv_only_no_article_match'], 'csv_candidates': [row]})
            if not aliases:
                records[-1]['review_flags'].append('csv_missing_compound_identifier')
            if row.get('mapping_method') == 'llm':
                records[-1]['review_flags'].append('csv_llm_column_mapping_requires_review')
            continue
        for i in matches:
            records[i].setdefault('csv_candidates', []).append(row)
            if row.get('mapping_method') == 'llm':
                records[i]['review_flags'].append('csv_llm_column_mapping_requires_review')
            if len(matches) > 1:
                records[i]['review_flags'].append('ambiguous_csv_compound_match')
    return records
