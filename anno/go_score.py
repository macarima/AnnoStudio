"""Local, inspectable GO selection. A follows published principles, B adds support."""
from collections import Counter, defaultdict
from dataclasses import dataclass
import csv
import re
from .gff import read_text

WEIGHTS = {
    **dict.fromkeys('EXP IDA IPI IMP IGI IEP HTP HDA HMP HGI HEP'.split(), 1.0),
    **dict.fromkeys('IC TAS'.split(), .9),
    **dict.fromkeys('ISS ISO ISA ISM IBA IBD IKR RCA NAS'.split(), .8),
    **dict.fromkeys('IGC IRD IEA'.split(), .7), 'ND':.5, 'NR':0,
}
ROOTS = {'GO:0008150','GO:0003674','GO:0005575'}
CUTOFF = 55
GO_WEIGHT = 5
CONSENSUS = 10
PFAM_BONUS = 10


class Ontology:
    def __init__(self, path, cancel=lambda:False, *, cross_namespace=False):
        self.names = {}
        self.slim = defaultdict(set)
        self.obsolete = set()
        self.regulates = defaultdict(set)
        self.alias = {}
        self.parents = {}
        self.blocked = set(ROOTS)
        self.cache = {}
        self.version = ''
        namespace = {}
        term = None
        with read_text(path) as f:
            for line in f:
                if line.startswith('data-version: '):
                    self.version = line[14:].strip()
                if line.startswith('['):
                    if cancel():
                        raise InterruptedError
                    term = None
                elif line.startswith('id: GO:'):
                    term = line[4:].strip()
                    self.parents[term] = set()
                    self.alias[term] = term
                elif term:
                    if line.startswith('name: '):
                        self.names[term] = line[6:].strip()
                    elif line.startswith('subset: goslim_'):
                        self.slim[line.split()[1]].add(term)
                    elif line.startswith('relationship: ') and line.split()[1] in (
                            'regulates','positively_regulates','negatively_regulates'):
                        self.regulates[term].add(line.split()[2])
                    elif line.startswith('namespace: '):
                        namespace[term] = line.split()[1]
                    elif line.startswith('alt_id: GO:'):
                        self.alias[line.split()[1]] = term
                    elif line.startswith('is_a: GO:'):
                        self.parents[term].add(line.split()[1])
                    elif line.startswith('relationship: part_of GO:'):
                        self.parents[term].add(line.split()[2])
                    elif line.startswith(('is_obsolete: true','subset: gocheck_do_not_annotate')):
                        self.blocked.add(term)
                        if line.startswith('is_obsolete: true'):
                            self.obsolete.add(term)
        self.namespace = namespace
        if not self.parents or not namespace:
            raise ValueError('Invalid GO OBO / GO OBO 파일을 확인하세요.')
        for term,parents in self.parents.items():
            self.parents[term] = {p for p in parents if p in self.parents and (cross_namespace or namespace.get(p)==namespace.get(term))}

    def ancestors(self, term, trail=()):
        if term not in self.cache:
            if term in trail:
                raise ValueError('Cycle in GO hierarchy / GO 계층 순환 오류')
            result = self.parents[term].copy()
            for parent in self.parents[term]:
                result.update(self.ancestors(parent,trail+(term,)))
            self.cache[term] = frozenset(result)
        return self.cache[term]

    def canonical(self, term):
        t = self.alias.get(term)
        return t if t not in self.blocked else None

    def leaves(self, passed):
        return passed.difference(*(self.ancestors(t) for t in passed))


def links(path, graph):
    mapping = defaultdict(set)
    with read_text(path) as f:
        for line in f:
            m = re.match(r'(Pfam:PF\d+)\s.*;\s*(GO:\d{7})\s*$',line)
            if m and (term:=graph.canonical(m[2])):
                mapping[m[1]].add(term)
    if not mapping:
        raise ValueError('Invalid Pfam2GO / Pfam2GO 파일을 확인하세요.')
    return mapping


def metadata(path, wanted, cancel, *, context=None, taxa=None, providers=None):
    """UniProt DAT stores evidence for each annotation, including IEA."""
    result = {}
    ids = set()
    sources = defaultdict(set)
    name = ''
    terms = []
    taxid, lineage, domains = '', [], set()
    with read_text(path) as stream:
        for line in stream:
            tag = line[:2]
            if tag == 'AC':
                ids.update(x.strip() for x in line[5:].split(';') if x.strip() in wanted)
            elif tag == '//':
                if cancel():
                    raise InterruptedError
                for acc in ids:
                    result[acc] = (name,terms)
                    if providers is not None:
                        for term, names in sources.items():
                            providers[acc,term] = frozenset(names)
                    if context is not None:
                        context[acc] = (taxid, frozenset(domains))
                sources.clear()
                ids, name, terms = set(), '', []
                if context is not None:
                    taxid, lineage, domains = '', [], set()
                elif len(result)==len(wanted):
                    break
            elif context is not None and tag=='OC':
                lineage.append(line[5:].strip())
            elif context is not None and tag=='OX' and 'NCBI_TaxID=' in line:
                taxid = line.split('NCBI_TaxID=',1)[1].split(';')[0].split()[0]
                if lineage and taxid not in taxa:
                    taxa[taxid] = tuple(' '.join(lineage).rstrip('.').split('; '))
            elif ids:
                if tag=='DE' and not name:
                    m = re.search(r'(?:RecName|SubName|AltName): Full=([^;]+)',line)
                    if m:
                        name = m[1].split(' {')[0].strip()
                elif line.startswith('DR   GO; '):
                    m = re.match(r'DR   GO; (GO:\d{7}); [^;]*; ([A-Z]+):',line)
                    if m:
                        terms.append((m[1],m[2]))
                        if providers is not None:
                            sources[m[1]].add(line[m.end():].strip().rstrip('.'))
                elif context is not None and line.startswith('DR   Pfam; PF'):
                    domains.add('Pfam:'+line.split(';')[1].strip())
    if wanted and not result:
        raise ValueError('No matching UniProt accessions / DAT에서 일치하는 단백질을 찾지 못했습니다.')
    return result


@dataclass(slots=True)
class Evidence:
    term: str
    source: str
    code: str
    direct: float
    children: int
    support: int
    donors: int
    pfam: str
    score_a: float
    score_b: float
    keep_a: bool = False
    keep_b: bool = False


def select(donors, domains, graph, mapping):
    """donors maps distinct accessions to (positive percentage, [(GO, evidence)])."""
    best = {}
    count = Counter()
    children = Counter()
    n = 0
    for acc,(sim,terms) in donors.items():
        votes = set()
        for raw,ec in terms:
            term = graph.canonical(raw)
            weight = WEIGHTS.get(ec,0)
            if not term or not weight:
                continue
            if term not in best or best[term][0] < sim*weight:
                best[term] = (sim*weight,acc,ec)
            votes.add(term)
            votes.update(graph.ancestors(term))
        if votes:
            count.update(votes)
            n += 1
    for term in best:
        children.update(graph.ancestors(term))
    supported = defaultdict(set)
    for domain in domains:
        for t in mapping.get(domain,()):
            supported[t].add(domain)
    details = {}
    for t in sorted(best.keys() | {k for k,v in children.items() if v>=2}):
        if t in graph.blocked:
            continue
        direct,acc,ec = best.get(t,(0.0,'',''))
        # A descendant reachable by several DAG paths is counted once.
        k = children[t] if children[t]>=2 else 0
        a = direct + GO_WEIGHT*k
        consensus = CONSENSUS * (2*count[t]/n-1) if n>=2 else 0
        pf = ','.join(sorted(supported.get(t,())))
        b = a + consensus + (PFAM_BONUS if pf else 0)
        details[t] = Evidence(t,acc,ec,direct,k,count[t],n,pf,a,b)
    for mode in ('a','b'):
        passed = {t for t,d in details.items() if round(getattr(d,'score_'+mode),10)>CUTOFF}
        for t in graph.leaves(passed):
            setattr(details[t],'keep_'+mode,True)
    return list(details.values())


def selected(scores, mode):
    if mode not in ('a','b'):
        raise ValueError(mode)
    return [e.term for e in scores if getattr(e,'keep_'+mode)]


def eligible_hits(path, cancel):
    from . import engine
    by_query = defaultdict(dict)
    wanted = set()
    with path.open(encoding='utf-8') as f:
        for h in csv.DictReader(f,fieldnames=engine.COLUMNS+['positive'],delimiter='\t'):
            engine.check(cancel)
            length = int(h['length'])
            if length<33 or float(h['evalue'])>=1e-6:
                continue
            acc = engine.accession(h['sseqid'])
            group = by_query[h['qseqid']]
            if acc not in group:
                group[acc] = (100*int(h['positive'])/length,h)
                wanted.add(acc)
    return by_query,wanted


def score_hits(path, records, cfg, report, status, cancel):
    from . import engine
    by_query,wanted = eligible_hits(path,cancel)
    status('metadata')
    meta = metadata(cfg.meta,wanted,cancel)
    status('scoring')
    graph = Ontology(cfg.obo,cancel)
    mapping = links(cfg.pfam2go,graph)
    report['scoring'] = dict(implementation='local-v1',ontology=graph.version,weights=WEIGHTS,
          strict_cutoff=CUTOFF,go_weight=GO_WEIGHT,consensus=CONSENSUS,pfam_bonus=PFAM_BONUS,
          evalue_lt=1e-6,min_length=33,eligible=sum(map(len,by_query.values())),
          donors=len(wanted),missing_metadata=len(wanted-set(meta)),similarity='100*positive/length')
    for i,r in enumerate(records.values(),1):
        engine.check(cancel)
        if i%500==0:
            status('scoring',i)
        group = by_query.get(r.query,{})
        if not group:
            continue
        acc = next(iter(group))
        h = group[acc][1]
        r.hit,r.identity,r.evalue = h['sseqid'],h['pident'],h['evalue']
        r.coverage = f"{100*(abs(int(h['qend'])-int(h['qstart']))+1)/int(h['qlen']):.1f}"
        r.product = meta.get(acc,('',()))[0]
        donors = {k:(sim,meta[k][1]) for k,(sim,_) in group.items() if k in meta}
        r.scores = select(donors,r.domains,graph,mapping)
        r.go = selected(r.scores,cfg.policy)
        r.policy = cfg.policy
    return graph


def export_scores(path, records):
    with path.open('w',encoding='utf-8-sig',newline='') as f:
        writer = csv.writer(f,delimiter='\t')
        writer.writerow(['query',*Evidence.__dataclass_fields__])
        for r in records:
            for e in r.scores:
                writer.writerow(["'"+s if isinstance(s,str) and s.startswith(('=','+','-','@'))
                                 else round(s,6) if isinstance(s,float) else s
                                 for s in [r.query,*(getattr(e,k) for k in Evidence.__dataclass_fields__)]])
