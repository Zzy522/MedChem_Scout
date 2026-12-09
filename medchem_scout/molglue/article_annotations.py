"""Explicit article-level accession associations, distinct from ligand binding."""
import re


def accessions(field, value):
    pattern = r'\b(?:[0-9][A-Za-z0-9]{3}|pdb_[A-Za-z0-9]{8})\b' if field == 'PDB' else r'\bEMD[-_ ]?\d{4,}\b'
    return list(dict.fromkeys(re.sub(r'[-_ ]', '-', x.upper()) if field == 'CryoEM' else x.upper()
                              for x in re.findall(pattern, value, re.I)))


def associate_article_accessions(records, annotations):
    # A link found in another chunk takes precedence over the unbound mention.
    bound = {field: {v for r in records for v in accessions(field, r['fields'].get(field, ''))} for field in ('PDB', 'CryoEM')}
    for annotation in annotations:
        for field, value in annotation['fields'].items():
            if field not in bound:
                continue
            unbound = [v for v in accessions(field, value) if v not in bound[field]]
            if not unbound:
                continue
            for rec in records:
                if not rec['fields'].get('SMILES'):
                    continue
                current = rec['fields'].get(field, '').split('\n')
                rec['fields'][field] = '\n'.join(dict.fromkeys(v for v in current + unbound if v))
                rec['review_flags'].append('article_level_association:' + field)
                rec['review_flags'] += annotation.get('review_flags', [])
                item = {'field': field, 'values': unbound, 'binding_scope': 'article',
                        'not_confirmed_compound_binding': True,
                        'evidence': [e for e in annotation['evidence'] if e['field'] == field]}
                if item not in rec.setdefault('article_associations', []):
                    rec['article_associations'].append(item)
                    rec['evidence'] += [{**e, 'binding_scope': 'article'} for e in item['evidence']]
