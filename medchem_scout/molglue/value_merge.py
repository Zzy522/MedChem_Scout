"""Conservative deduplication: do not infer missing assay labels or chemistry."""
import html
import re
import unicodedata
from difflib import SequenceMatcher


def lines(value):
    # Decode HTML whitespace before comparison; retain case and chemical punctuation.
    value = html.unescape(str(value))
    return [re.sub(r'\s+', ' ', unicodedata.normalize('NFC', v)).strip()
            for v in value.splitlines() if v.strip()]


def merge_value(old, new, field):
    result, seen = [], set()
    for v in lines(old) + lines(new):
        # Lowercase r/s denote pseudoasymmetry: do not erase this distinction.
        key = re.sub(r'(?<=\d)[RSEZrsez](?=[,\-)])', lambda m: str(ord(m[0])), v).casefold() if field == 'IUPAC' else (v if field == 'SMILES' else v.casefold())
        if key not in seen:
            seen.add(key)
            result.append(v)
    return '\n'.join(result)


def flag_similar_values(record):
    for field, value in record['fields'].items():
        if field in {'Name', 'IUPAC', 'SMILES'}:
            continue
        values = lines(value)
        # Only flag; similarity never proves that assay conditions are identical.
        for i, a in enumerate(values):
            if any(len(a) >= 30 and SequenceMatcher(None, a.casefold(), b.casefold()).ratio() > .88
                   for b in values[i + 1:]):
                record['review_flags'].append('possible_duplicate_values:' + field)
                break
