"""Structure identity, deterministic descriptors and human-review annotations."""
from __future__ import annotations
import csv
import io
from collections import defaultdict
from pathlib import Path
from rdkit import Chem, rdBase
from rdkit.Chem import Descriptors, rdMolDescriptors as D
from medchem_scout.molglue.profile import COLUMNS
from medchem_scout.core.checkpoints import atomic_bytes, atomic_json, digest, read_json


def canonical_smiles(value):
    if not str(value).strip():
        return ''
    mol = Chem.MolFromSmiles(str(value).strip())
    return Chem.MolToSmiles(mol, isomericSmiles=True) if mol is not None else ''


def calculate(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError('Invalid SMILES')
    functions = {
        'MolWeight': Descriptors.MolWt, 'ExactMass': Descriptors.ExactMolWt,
        'clogP': Descriptors.MolLogP, 'tPSA': Descriptors.TPSA,
        'HBACount': D.CalcNumLipinskiHBA, 'HBDCount': D.CalcNumLipinskiHBD,
        'RotatableBondCount': D.CalcNumRotatableBonds, 'Rings': D.CalcNumRings,
        'AliphaticRings': D.CalcNumAliphaticRings, 'AromaticRings': D.CalcNumAromaticRings,
        'AliphaticHeteroRings': D.CalcNumAliphaticHeterocycles,
        'AromaticHeteroRings': D.CalcNumAromaticHeterocycles,
        'HeavyAtoms': lambda m: m.GetNumHeavyAtoms(), 'HeteroAtoms': D.CalcNumHeteroatoms,
        'SpiroAtoms': D.CalcNumSpiroAtoms, 'BridgeheadAtoms': D.CalcNumBridgeheadAtoms,
    }
    values = {k: str(round(fn(mol), 6)) for k, fn in functions.items()}
    values.update(SMILES=Chem.MolToSmiles(mol, isomericSmiles=True),
                  StdInChl=Chem.MolToInchi(mol), StdInChIKey=Chem.MolToInchiKey(mol),
                  Formula=D.CalcMolFormula(mol, separateIsotopes=True))
    return values


def read_csv(path):
    if not path:
        return []
    with Path(path).open(encoding='utf-8-sig', newline='') as stream:
        reader = csv.DictReader(stream)
        if not reader.fieldnames or not {'SMILES', 'Name'} <= set(reader.fieldnames):
            raise ValueError('Reference CSV must contain SMILES and Name columns')
        rows = list(reader)
        if any(None in r or any(v is None for v in r.values()) for r in rows):
            raise ValueError('CSV contains records with inconsistent column counts')
        return rows


def annotate(records, reference=(), assign_ids=True):
    """Never merges rows merely because their SMILES match."""
    indexes = defaultdict(list)
    cache = {}
    for index, row in enumerate(reference):
        raw = row.get('SMILES', '')
        if raw not in cache:
            cache[raw] = canonical_smiles(raw)
        if cache[raw]:
            indexes[cache[raw]].append({'name': row.get('Name', '').strip(), 'id': row.get('DATAID', '').strip(), 'reference_row': index + 2})
    new = defaultdict(list)
    for rec in records:
        rec.setdefault('review_flags', [])
        raw = rec['fields'].get('SMILES', '')
        if raw not in cache:
            cache[raw] = canonical_smiles(raw)
        rec['canonical_smiles'] = cache[raw]
        if cache[raw]:
            new[cache[raw]].append(rec)
            mol = Chem.MolFromSmiles(cache[raw])
            if any(stereo == '?' for _, stereo in Chem.FindMolChiralCenters(mol, includeUnassigned=True)):
                rec['review_flags'].append('unspecified_stereochemistry')
            given_key = rec['fields'].get('StdInChIKey', '').strip()
            if given_key and given_key != Chem.MolToInchiKey(mol):
                rec['review_flags'].append('inchikey_smiles_mismatch')
        else:
            rec['review_flags'].append('invalid_smiles' if raw else 'missing_smiles')
        if not rec['fields'].get('Name', '').strip():
            rec['review_flags'].append('missing_name')
    for smi, group in new.items():
        existing = indexes.get(smi, [])
        names = {r['fields'].get('Name', '').strip().casefold() for r in group} | {r['name'].casefold() for r in existing}
        names.discard('')
        ids = {r['id'] for r in existing if r['id']} | {r['fields'].get('DATAID', '').strip() for r in group if r['fields'].get('DATAID', '').strip()}
        for rec in group:
            rec['matched_reference'] = existing
            if len(names) > 1:
                rec['review_flags'].append('same_smiles_different_names')
            if len(ids) > 1:
                rec['review_flags'].append('multiple_database_ids')
            elif assign_ids and len(ids) == 1 and not rec['fields'].get('DATAID'):
                rec['fields']['DATAID'] = next(iter(ids))
            # New database IDs are assigned by the database, never by the model.
    by_name = defaultdict(set)
    by_id = defaultdict(set)
    for smi, matches in indexes.items():
        for match in matches:
            if match['id']:
                by_id[match['id']].add(smi)
    for rec in records:
        key = (rec.get('document_id', ''), rec['fields'].get('Name', '').strip().casefold())
        if key[1] and rec['canonical_smiles']:
            by_name[key].add(rec['canonical_smiles'])
        if rec['fields'].get('DATAID') and rec['canonical_smiles']:
            by_id[rec['fields']['DATAID']].add(rec['canonical_smiles'])
    for rec in records:
        key = (rec.get('document_id', ''), rec['fields'].get('Name', '').strip().casefold())
        if len(by_name[key]) > 1:
            rec['review_flags'].append('same_document_name_multiple_structures')
        if len(by_id[rec['fields'].get('DATAID', '')]) > 1:
            rec['review_flags'].append('database_id_multiple_structures')
        rec['review_flags'] = sorted(set(rec['review_flags']))
    return records


def csv_bytes(rows, columns):
    out = io.StringIO(newline='')
    writer = csv.DictWriter(out, fieldnames=columns, extrasaction='ignore', lineterminator='\n')
    writer.writeheader()
    for row in rows:
        writer.writerow({k: row.get(k, '') for k in columns})
    return out.getvalue().encode('utf-8-sig')


def export_generation(run_dir, records, summary):
    """Publish the manifest last: readers only see a complete export generation."""
    import uuid
    generation = uuid.uuid4().hex[:12]
    folder = Path(run_dir) / 'exports' / generation
    groups = read_json(Path(run_dir) / 'config.json', {}).get('groups', [])
    article_names = {g['id']: g['name'] for g in groups}
    rows = [{**r['fields'], 'ArticleID': article_names.get(r.get('document_id'), r['fields'].get('ArticleID', '')),
             'DocumentID': r.get('document_id', '')} for r in records]
    columns = list(dict.fromkeys(COLUMNS + summary.get('export_columns', []) + [k for r in rows for k in r]))
    annotated = [{**row, 'RecordID': r['record_id'], 'DocumentID': r.get('document_id', ''),
                  'ReviewRequired': bool(r['review_flags']), 'ReviewFlags': ';'.join(r['review_flags']),
                  'CanonicalSMILES': r.get('canonical_smiles', ''), 'GlueRoute': r.get('glue_route', '')} for r, row in zip(records, rows)]
    columns = list(dict.fromkeys(columns + ['ArticleID', 'DocumentID']))
    extras = ['RecordID', 'ReviewRequired', 'ReviewFlags', 'CanonicalSMILES', 'GlueRoute']
    candidates = []
    for r in records:
        for original in r.get('merged_records', [r]):
            sources = original.get('structure_provenance', {}).get('candidates', [])
            if not sources:
                sources = [{'source': 'article_csv', **c} for c in original.get('csv_candidates', [])]
                if original.get('unresolved_source_smiles'):
                    sources += [{'source': 'unverified_source_smiles', 'raw': original['unresolved_source_smiles']}]
            for c in sources:
                candidates.append({'RecordID': r['record_id'], 'OriginalRecordID': original['record_id'],
                    'DocumentID': r.get('document_id', ''), 'Name': r['fields']['Name'],
                    'Source': c.get('source', ''), 'RawSMILES': c.get('smiles', c.get('raw', '')),
                    'CanonicalSMILES': c.get('canonical_smiles', ''), 'InputIUPAC': c.get('input_iupac', ''),
                    'SourceFile': c.get('file', ''), 'ReviewFlags': ';'.join(r['review_flags'])})
    outputs = {
        'molgluedb_import.csv': csv_bytes(rows, columns),
        'molgluedb_annotated.csv': csv_bytes(annotated, columns + extras),
        'review_queue.csv': csv_bytes([r for r in annotated if r['ReviewRequired']], columns + extras),
        'same_smiles_different_names.csv': csv_bytes([r for r in annotated if 'same_smiles_different_names' in r['ReviewFlags'].split(';')], columns + extras),
        'ready_for_import.csv': csv_bytes([row for r, row in zip(records, rows) if not r['review_flags']], columns),
        'structure_candidates.csv': csv_bytes(candidates, ['RecordID', 'OriginalRecordID', 'DocumentID', 'Name',
            'Source', 'RawSMILES', 'CanonicalSMILES', 'InputIUPAC', 'SourceFile', 'ReviewFlags']),
    }
    for name, data in outputs.items():
        atomic_bytes(folder / name, data)
    atomic_json(folder / 'extraction_evidence.json', {'records': records, 'calculation': {
        'engine': 'RDKit', 'version': rdBase.rdkitVersion,
        'hba': 'CalcNumLipinskiHBA', 'hbd': 'CalcNumLipinskiHBD',
        'formula': 'CalcMolFormula(separateIsotopes=True)', 'logS': 'not_computed_no_model_selected'}})
    atomic_json(folder / 'run_summary.json', summary)
    names = list(outputs) + ['extraction_evidence.json', 'run_summary.json']
    manifest = {'generation': generation, 'files': {n: f'exports/{generation}/{n}' for n in names},
                'record_count': len(records), 'review_count': sum(bool(r['review_flags']) for r in records)}
    atomic_json(Path(run_dir) / 'export_manifest.json', manifest)
    return manifest


def audit_csv(source: Path, output: Path, reference=None):
    records = [{'record_id': digest([str(source), i])[:16], 'document_id': r.get('DocumentID', r.get('SourceAddress_Website', '')),
                'fields': dict(r), 'review_flags': [], 'evidence': []} for i, r in enumerate(read_csv(source))]
    annotate(records, read_csv(reference) if reference else [], assign_ids=False)
    manifest = export_generation(output, records, {'mode': 'csv_review', 'source': str(source), 'rows': len(records)})
    return manifest
