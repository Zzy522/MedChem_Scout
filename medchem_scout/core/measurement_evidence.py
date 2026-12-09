"""Conservative, local measurement checks; ambiguous prose/tables need review.

No unit conversion or inferred 'respectively' assignment is performed. Tables
need an explicit compound column and a unique endpoint column. Merged cells are
held for review rather than guessed. These checks do not establish assay truth.
"""
import html
import re
from decimal import Decimal
from html.parser import HTMLParser

from .text_normalization import comparable_text


NUMBER = r'[+-]?(?:\d+(?:\.\d+)?|\.\d+)(?:[eE][+-]?\d+)?'
UNIT = r'(?:[pnumμµ]?mol\s*/\s*[lL]|[pnuμµm]?M|%|mg/mL|ng/mL|h|min|s)'
TOKEN = re.compile(
    r'(?<![\w.])(?P<relation><=|>=|[<>=≈])?\s*'
    r'(?P<number>' + NUMBER + r')'
    r'(?:\s*(?P<kind>±|to|[-–—])\s*(?P<second>' + NUMBER + r'))?'
    r'\s*(?P<unit>' + UNIT + r')?(?!\w|\.\d)')
ENDPOINTS = r'p?IC50|p?EC50|p?DC50|GI50|Ki|Kd|Dmax|Ymax|Ymin'


def readable(text):
    text = comparable_text(html.unescape(str(text)))
    text = re.sub(r'</?(?:sub|sup)\b[^>]*>', '', text, flags=re.I)
    text = re.sub(r'</?[A-Za-z][A-Za-z0-9]*(?:\s+[^<>]*?)?\s*/?>', ' ', text)
    text = text.replace('≤', '<=').replace('≥', '>=').replace('−', '-')
    text = text.replace('≃', '≈').replace('∼', '≈').replace('~', '≈')
    text = text.replace('+/-', '±')
    for pattern, replacement in [
        (r'\b(?:greater|more) than or equal to\b', '>='),
        (r'\bless than or equal to\b', '<='),
        (r'\b(?:at least|no less than|not less than)\b', '>='),
        (r'\b(?:at most|no more than|not more than|not greater than)\b', '<='),
        (r'\b(?:greater|more) than\b', '>'), (r'\bless than\b', '<'),
        (r'\b(?:approximately|about)\b', '≈'),
    ]:
        text = re.sub(pattern, replacement, text, flags=re.I)
    text = re.sub(r'\bbetween\s+(' + NUMBER + r')\s+and\s+(' + NUMBER + r')',
                  r'\1 to \2', text, flags=re.I)
    text = re.sub(r'(' + NUMBER + r')\s*(' + UNIT + r')\s*(to|[-–—]|±)\s*('
                  + NUMBER + r')\s*\2(?!\w)', r'\1 \3 \4 \2', text)
    return text


def field_pattern(field):
    name = re.sub(r'[_{}$\s]', '', comparable_text(field))
    if name.casefold() == 'dmax':
        body = r'D\s*m\s*a\s*x|(?:maximum|maximal)\s+(?:(?:extent|degree)\s+of\s+)?(?:protein\s+)?degradation'
    else:
        body = r'\s*'.join(re.escape(c) for c in name)
    return re.compile(r'(?<![A-Za-z0-9])(?:' + body + r')(?![A-Za-z0-9])', re.I)


def signature(match, fallback_unit=''):
    return (match['relation'] or '=', Decimal(match['number']),
            ('range' if match['kind'] and match['kind'] != '±' else match['kind']),
            Decimal(match['second']) if match['second'] else None,
            re.sub(r'\s+', '', match['unit'] or fallback_unit).replace('µ', 'u').replace('μ', 'u'))


def expected_measurement(value, unit=''):
    return TOKEN.fullmatch(readable(str(value) + (' ' + unit if unit else '')).strip())


def same_measurement(expected, actual):
    # An omitted unit is tolerated by the legacy value-only API; a supplied unit
    # must agree locally, never borrow one from another endpoint or table cell.
    return expected[:4] == actual[:4] and (not expected[4] or expected[4] == actual[4])


class Tables(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.tables = []; self.rows = None; self.row = None; self.cell = None
        self.ambiguous = False

    def handle_starttag(self, tag, attrs):
        if tag == 'table':
            if self.rows is not None:
                self.ambiguous = True
            else:
                self.rows = []; self.ambiguous = False
        elif tag == 'tr' and self.rows is not None:
            self.row = []
        elif tag in {'td', 'th'} and self.row is not None:
            self.cell = ''
            if any(k in {'rowspan', 'colspan'} and v != '1' for k, v in attrs):
                self.ambiguous = True
        elif tag == 'br' and self.cell is not None:
            self.cell += ' '

    def handle_data(self, data):
        if self.cell is not None:
            self.cell += data

    def handle_endtag(self, tag):
        if tag in {'td', 'th'} and self.cell is not None:
            self.row.append(self.cell.strip()); self.cell = None
        elif tag == 'tr' and self.row is not None:
            self.rows.append(self.row); self.row = None
        elif tag == 'table' and self.rows is not None:
            if not self.ambiguous:
                self.tables.append(self.rows)
            self.rows = None; self.row = None; self.cell = None


def table_rows(text):
    if re.search(r'<table\b', text, re.I):
        parser = Tables(); parser.feed(text)
        return parser.tables
    lines = [line for line in text.splitlines() if line.strip()]
    if len(lines) < 2:
        return []
    delimiter = '\t' if all('\t' in line for line in lines) else '|'
    if not all(delimiter in line for line in lines):
        return []
    rows = [[c.strip() for c in line.strip().strip('|').split(delimiter)] for line in lines]
    return [[row for row in rows if not all(re.fullmatch(r':?-{2,}:?', c) for c in row)]]


def records(field, source):
    """Yield (identity context, measurement signature, is_table) per local record."""
    metric = field_pattern(field)
    tables = table_rows(source)
    for rows in tables:
        if not rows:
            continue
        header = [readable(c) for c in rows[0]]
        identity = [i for i, c in enumerate(header) if re.fullmatch(
            r'(?:compound|cpd|cmpd|molecule|label|id|no\.?)(?:\s*(?:id|no\.?|number|#))?', c, re.I)]
        columns = [i for i, c in enumerate(header) if metric.search(c)]
        if len(identity) != 1 or len(columns) != 1:
            continue
        index = columns[0]
        units = re.findall(r'(?<!\w)' + UNIT + r'(?!\w)', metric.sub('', header[index]))
        if len(set(units)) > 1:
            continue
        for row in rows[1:]:
            if len(row) != len(header):
                continue
            match = expected_measurement(row[index])
            if match:
                yield row[identity[0]], signature(match, units[0] if units else ''), True
    # Do not flatten ambiguous tables into prose, or a neighbouring column could
    # supply the number. Other prose outside an HTML table remains usable.
    source = re.sub(r'<table\b.*?(?:</table\s*>|$)', ' ', source, flags=re.I | re.S)
    if re.search(r'<(?:tr|td|th)\b', source, re.I):
        return
    for clause in re.split(r'(?<=[.!?])\s+|[;\n]+|\b(?:whereas|while)\b', readable(source)):
        if '\t' in clause or '|' in clause or re.search(r'\b(?:compounds|cpds)\b', clause, re.I):
            continue
        wanted = list(metric.finditer(clause))
        if len(wanted) != 1:
            continue
        selected = wanted[0]
        if re.search(NUMBER + r'\s*[<>=]+\s*$', clause[:selected.start()]):
            continue  # Chained/reversed inequalities require explicit review.
        other = list(re.finditer(r'(?<!\w)(?:' + ENDPOINTS + r')(?!\w)', clause, re.I))
        end = min([m.start() for m in other if m.start() >= selected.end()] or [len(clause)])
        tail = clause[selected.end():end]
        # In "IC50 of compound 1 was 50 nM", 1 is an identifier, not a value.
        tail = re.sub(r'\b(?:compound|cpd|cmpd)\s+[\w.-]+', lambda m: ' ' * len(m[0]), tail, flags=re.I)
        match = TOKEN.search(tail)
        if not match:
            continue
        prefix_units = re.findall(r'\(\s*(' + UNIT + r')\s*\)', tail[:match.start()])
        actual = signature(match, prefix_units[0] if len(prefix_units) == 1 else '')
        # Hide endpoint names and measured values before checking numeric labels.
        context = clause[:selected.end()] + ' ' * match.end() + clause[selected.end()+match.end():]
        context = metric.sub(' ', context)
        context = re.sub(r'(?<!\w)(?:' + ENDPOINTS + r')(?!\w)', ' ', context, flags=re.I)
        context = TOKEN.sub(lambda m: ' ' * len(m[0]) if m['unit'] else m[0], context)
        # Restore explicit identity text removed from the prefix of the value.
        context += ' ' + ' '.join(re.findall(r'\b(?:compound|cpd|cmpd)\s+[\w.-]+', clause, re.I))
        yield context, actual, False


def measurement_value_issue(field, value, quotes):
    expected = expected_measurement(value)
    if not expected:
        return ''  # Free text/status records keep the existing lexical checks.
    wanted = signature(expected)
    if any(same_measurement(wanted, actual) for quote in quotes for _, actual, _ in records(field, quote)):
        return ''
    return 'measurement_relation_or_range_not_supported'


def measurement_binding_issue(field, value, unit, labels, compounds, evidence, sources, contains_label):
    expected = expected_measurement(value, unit)
    if not expected:
        # Do not reinterpret status words as numerical measurements. Numeric but
        # unparsed expressions need review rather than a weak set-membership gate.
        return 'measurement_format_requires_review' if re.search(r'\d', value) else ''
    wanted = signature(expected)
    aliases = {c['label']: [c['label'], *c.get('aliases', [])] for c in compounds}
    for label in labels:
        supported = False
        for e in evidence:
            # Use the verified original context, not a cherry-picked substring
            # such as "10 nM" cut out of a source reporting ">10 nM".
            ids = e.get('source_ids') or [e['source_id']]
            source = '\n'.join(sources[sid]['text'] for sid in ids if sid in sources)
            for context, actual, is_table in records(field, source):
                if not same_measurement(wanted, actual):
                    continue
                owners = {cid for cid, names in aliases.items() if any(
                    (re.sub(r'^(?:compound|cpd|cmpd)\s+', '', context.strip(), flags=re.I) == name if is_table
                     else contains_label(name, context)) for name in names)}
                explicit = re.findall(r'\b(?:compound|cpd|cmpd)\s+([\w.-]+)', context, re.I)
                unknown = any(not any(token.rstrip('.') in names for names in aliases.values()) for token in explicit)
                if owners == {label} and not unknown:
                    supported = True
                    break
            if supported:
                break
        if not supported:
            return 'measurement_compound_binding_requires_review'
    return ''
