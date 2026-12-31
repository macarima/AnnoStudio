"""Conservative joins: annotate a single resolved transcript or a CDS group.
The input is never normalized, reordered, or edited in place.
"""
from collections import defaultdict
from dataclasses import dataclass
from urllib.parse import quote, unquote
from pathlib import Path
import gzip
import re


def read_text(path):
    opener = gzip.open if str(path).lower().endswith('.gz') else open
    return opener(path, 'rt', encoding='utf-8', newline='')


def attributes(field):
    result = {}
    for item in field.strip(';').split(';'):
        if item in ('', '.'):
            continue
        key, sep, value = item.partition('=')
        if not sep or not key or key in result:
            raise ValueError(f'GFF3 attribute / 속성 오류: {item[:80]}')
        result[key] = [unquote(v) for v in value.split(',')]
    return result


@dataclass
class Mapping:
    state: str = 'none'
    target: str = ''
    rows: tuple = ()


def features(path):
    with read_text(path) as src:
        for n, line in enumerate(src, 1):
            if line.rstrip() == '##FASTA':
                break
            if not line.strip() or line.lstrip('\ufeff').startswith('#'):
                continue
            f = line.rstrip('\r\n').split('\t')
            if (len(f) != 9 or not f[3].isdigit() or not f[4].isdigit()
                    or not 1 <= int(f[3]) <= int(f[4]) or f[6] not in ('+','-','.','?')
                    or f[7] not in ('.','0','1','2')):
                raise ValueError(f'GFF3 line / 행 오류: {n}')
            yield n, f, attributes(f[-1])


def map_ids(path, query_ids):
    if not path:
        return {q: Mapping() for q in query_ids}
    targets, candidates = defaultdict(list), defaultdict(set)
    bad = set()
    kind, parents = {}, {}
    cds = []
    keys = set(query_ids)
    found = False
    for n, f, a in features(path):
        found = True
        typ = f[2].lower()
        ids = a.get('ID', [])
        if len(ids) > 1:
            raise ValueError(f'GFF3 ID / 행 {n}')
        ident = ids[0] if ids else ''
        links = tuple(a.get('Parent', []))
        if ident:
            sig = (typ, f[0], f[6], links)
            if ident in kind and (typ != 'cds' or kind[ident] != sig):
                bad.add(ident)
            kind[ident] = sig
            parents[ident] = links
        aliases = set(ids + a.get('protein_id', []) + a.get('transcript_id', []))
        if typ in ('transcript', 'mrna') and ident:
            targets[ident].append(n)
            for key in aliases & keys:
                candidates[key].add(ident)
        elif typ == 'cds':
            if ident:
                targets[ident].append(n)
            cds.append((ident, links, aliases & keys, f[0], f[6]))
    if not found:
        raise ValueError('Empty GFF3 / GFF3 데이터가 없습니다.')
    for ident, links, aliases, chrom, strand in cds:
        tx = [p for p in links if p in kind and kind[p][0] in ('mrna','transcript')]
        unknown = any(p not in kind or p in bad for p in links)
        if unknown or ident in bad or (tx and len(tx) != len(links)):
            bad.update(tx)
            bad.update(aliases)
        for t in tx:
            if kind[t][1] != chrom or kind[t][2] not in (strand,'.','?'):
                bad.add(t)
        for key in aliases:
            candidates[key].update(tx or ([ident] if ident else []))
    out = {}
    reverse = defaultdict(list)
    for q in query_ids:
        possible = candidates[q]
        if q in bad or len(possible) > 1:
            out[q] = Mapping('ambiguous')
        elif not possible:
            out[q] = Mapping('missing')
        else:
            target = next(iter(possible))
            if target in bad or any(p not in kind or p in bad for p in parents[target]):
                out[q] = Mapping('ambiguous')
            else:
                out[q] = Mapping('matched', target, tuple(targets[target]))
                reverse[target].append(q)
    for qs in reverse.values():
        if len(qs)>1:
            for q in qs:
                out[q] = Mapping('ambiguous')
    return out


def escape(value):
    return quote(str(value), safe=":._-+| /()", encoding='utf-8').replace('%20',' ')


def update_field(field, record):
    old = attributes(field)
    adds = []
    values = {'product':record.product, 'annostudio_hit':record.hit,
              'annostudio_method':record.method}
    if record.product and 'product' in old and record.product not in old['product']:
        values['annostudio_product'] = record.product
    for k, v in values.items():
        if v and k not in old:
            adds.append(k+'='+escape(v))
    for k, items in [('Ontology_term',record.go), ('Dbxref',record.domains+getattr(record,'interpro_ids',[]))]:
        new = [escape(v) for v in sorted(set(items)-set(old.get(k,[])))]
        if not new:
            continue
        if k in old:
            field = re.sub(r'(^|;)'+k+r'=[^;]*', lambda m: m[0]+','+','.join(new), field)
        else:
            adds.append(k+'='+','.join(new))
    if not adds:
        return field
    prefix = field.rstrip(';')+';' if field not in ('.','') else ''
    return prefix+';'.join(adds)


def rewrite(source, dest, records):
    if Path(source).resolve() == Path(dest).resolve() or Path(dest).exists():
        raise FileExistsError(dest)
    changes = {n:r for r in records if r.accepted and r.mapping.state=='matched'
               for n in r.mapping.rows}
    changed = 0
    with read_text(source) as src, open(dest,'x',encoding='utf-8',newline='') as out:
        for n,line in enumerate(src,1):
            if n in changes:
                raw = line.rstrip('\r\n')
                prefix, attr = raw.rsplit('\t',1)
                new = update_field(attr,changes[n])
                if new != attr:
                    changed += 1
                    line = prefix+'\t'+new+line[len(raw):]
            out.write(line)
    for _ in features(dest):
        pass
    return changed
