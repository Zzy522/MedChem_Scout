"""Conservative source checks shared by the legacy and general workflows."""
import html
import re
import unicodedata
from medchem_scout.core.text_normalization import comparable_text
from medchem_scout.core.measurement_evidence import measurement_value_issue


def text_key(value):
    text = comparable_text(unicodedata.normalize('NFC', html.unescape(str(value))))
    text = re.sub(r'</?[A-Za-z][A-Za-z0-9]*(?:\s+[^<>]*?)?\s*/?>', ' ', text)
    return re.sub(r'\s+', '', text).replace('\u00ad', '').replace('−', '-').replace('–', '-').replace('—','-')


def contains_quote(quote, source):
    return bool(str(quote).strip()) and text_key(quote) in text_key(source)


def contains_label(label, source):
    label = re.sub(r'^(?:compound|cpd|化合物)[ .:：]*', '', str(label).strip(), flags=re.I)
    if not label:
        return False
    # Compound identifiers are case sensitive. 1 is not evidence for 10 or 1a.
    pattern = r'(?<![\w.-])' + r'\s*'.join(re.escape(x) for x in label.split()) + r'(?!\w|[-–.]\d)'
    return bool(re.search(pattern, comparable_text(html.unescape(str(source)))))


def name_key(value):
    # A line-end separator after a closing bracket is often inserted by PDF
    # layout (e.g. "...yl)- furan..."). Do not remove locant/bond punctuation.
    value = re.sub(r'(?<=[)\]])-\s+(?=[a-z])', '', str(value))
    # Printed line-break hyphens within a word are cosmetic. Preserve all
    # digits, locant commas, atom designators, brackets and stereo descriptors.
    value = re.sub(r'(?<=[a-z])-\s*(?=[a-z\[])','',value)
    text = text_key(value)
    # Chemical capitalization is cosmetic except stereo descriptors R/r and S/s.
    text = re.sub(r'(?<=[\d(,\[])[RSEZrsez](?=[,\-)\]])', lambda m: str(ord(m[0])), text)
    return text.casefold()


def value_issue(field, value, quotes):
    text = comparable_text('\n'.join(quotes))
    if field == 'IUPAC' and name_key(value) not in name_key(text):
        return 'iupac_not_supported_by_quote'
    if field == 'SMILES' and not any(str(value).strip() in q for q in quotes):
        return 'smiles_not_supported_by_quote'
    if field in {'Name', 'IUPAC', 'SMILES', 'PDB', 'CryoEM'}:
        return ''
    # A sentence-ending full stop is not part of a decimal. Still forbid
    # matching a numeric prefix of a longer number or dotted identifier.
    numbers = lambda s: set(re.findall(r'(?<![\w.])\d+(?:\.\d+)?(?:[eE][+-]?\d+)?(?!\d|\.\d)(?=$|[^\w]|(?:pM|nM|[uµμ]M|mM|M|nmol|[uµμ]mol|mmol)\b)', str(s)))
    if not numbers(value) <= numbers(text):
        return 'numeric_value_not_supported_by_quote'
    units = lambda s: set(re.findall(r'(?<![A-Za-z])(?:pM|nM|[uµμ]M|mM|M|nmol/L|[uµμ]mol/L|mmol/L|%)(?![A-Za-z])',str(s).replace('μ','u').replace('µ','u')))
    if not units(value) <= units(text):
        return 'unit_not_supported_by_quote'
    # A supplied numeric metric must be reported under that metric, not a proxy.
    if re.fullmatch(r'(?:IC50|EC50|DC50|GI50|Ki|Kd|Dmax)', field, re.I):
        readable=re.sub(r'</?[A-Za-z][A-Za-z0-9]*(?:\s+[^<>]*?)?\s*/?>',' ',html.unescape(comparable_text(text)))
        readable=re.sub(r'[_{}$]','',readable)
        metric=r'(?<![A-Za-z0-9])'+r'\s*'.join(re.escape(c) for c in field)+r'(?![A-Za-z0-9])'
        if field.casefold()=='dmax' and value:
            if re.search(r'\b(?:remaining|residual)\b',str(value),re.I):
                return 'remaining_protein_is_not_dmax'
            residual_definition=re.search(r'\bY\s*(?:max|min)\b.{0,100}\b(?:remaining|residual)\b',readable,re.I|re.S)
            if residual_definition and not re.search(metric,readable,re.I):
                return 'remaining_protein_is_not_dmax'
        if not re.search(metric,readable,re.I):
            if not (field.casefold()=='dmax' and re.search(r'\b(?:maximal|maximum)\s+(?:(?:extent|degree)\s+of\s+)?(?:protein\s+)?degradation\b',readable,re.I)):
                return 'metric_not_supported_by_quote'
        return measurement_value_issue(field, value, quotes)
    return ''
