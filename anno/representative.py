"""C chooses a representative. D keeps the original Top 1. Both annotate support."""
from collections import Counter, defaultdict
from dataclasses import dataclass, fields
import csv
import re

from . import engine, go_score

MIN_RELATIVE_BITS = .95
RANK_WEIGHTS = {'bits':75, 'coverage':15, 'taxon':5, 'name':5}
GENERIC = re.compile(r'\b(?:uncharacteri[sz]ed|hypothetical|unknown|unnamed|'
                     r'predicted protein|protein of unknown function|putative protein\b|'
                     r'open reading frame|orf\d*|duf\d+)\b', re.I)


@dataclass(slots=True)
class Candidate:
    accession: str
    rank: int
    bits: float
    evalue: float
    qcov: float
    scov: float
    taxid: str
    shared_lineage: str
    proximity: float | None
    informative: bool
    product: str
    eligible: bool
    score: float
    selected: bool = False


@dataclass(slots=True)
class ObservedHit:
    accession: str
    primary: bool
    bits: float
    evalue: float
    qcov: float
    scov: float
    taxid: str
    product: str
    informative: bool
    contributes_vote: bool


@dataclass(slots=True)
class Support:
    term: str
    source: str
    code: str
    support: int
    others: int
    pfam: str
    domain_match: str
    level: str
    flags: str


@dataclass(slots=True)
class TopSupport(Support):
    aspect: str
    direct_taxa: int
    descendant_only_taxa: int
    comparable_taxa: int
    provider: str
    pfam_overlap: bool
    diamond_score: float | None = None
    diamond_score_without_top: float | None = None
    diamond_hits: int = 0
    diamond_total_bits: float = 0.
    diamond_term_bits: float = 0.
    diamond_anchor_bits: float = 0.
    diamond_anchor_term_bits: float = 0.
    pannzer2_alignment: bool = False


ASPECT = {'molecular_function':'MF', 'biological_process':'BP', 'cellular_component':'CC'}


def taxon_votes(rep, group, meta, context, graph):
    """One vote per known non-anchor TaxID per term. Ignore missing evidence."""
    comparable, direct, inherited = (defaultdict(set) for _ in range(3))
    if rep.taxid:
        for acc in group:
            taxid = context.get(acc, ('',))[0]
            if not taxid or taxid == rep.taxid or acc == rep.accession:
                continue
            for raw, ec in meta.get(acc, ('',()))[1]:
                term = graph.canonical(raw)
                aspect = graph.namespace.get(term)
                if not aspect or ec == 'ND' or not go_score.WEIGHTS.get(ec):
                    continue
                comparable[aspect].add(taxid)
                direct[term].add(taxid)
                for parent in graph.ancestors(term):
                    inherited[parent].add(taxid)
    return comparable, direct, inherited


def coverage(h, axis):
    return (abs(int(h[axis+'end']) - int(h[axis+'start']))+1)/int(h[axis+'len'])


def specific_name(name):
    return bool(name.strip()) and name.lower()!='protein' and not GENERIC.search(name)


def rank(group, meta, context, taxa, query_taxid):
    """Only accessions linked to DAT can supply a representative annotation."""
    available = [acc for acc in group if acc in meta]
    if not available:
        return []
    best = max(float(group[a][1]['bitscore']) for a in available)
    lineage = taxa.get(query_taxid, ())
    candidates = []
    for index, (acc,(_,h)) in enumerate(group.items(),1):
        if acc not in meta:
            continue
        bits = float(h['bitscore'])
        q,s = coverage(h,'q'),coverage(h,'s')
        name = meta[acc][0]
        informative = specific_name(name)
        taxid = context[acc][0]
        target = taxa.get(taxid, ())
        proximity, shared = None, ''
        if lineage and target:
            common = 0
            for a,b in zip(lineage,target):
                if a!=b:
                    break
                common += 1
                shared = a
            proximity = common/len(lineage)
        w = RANK_WEIGHTS
        score = w['bits']*bits/best + w['coverage']*min(q,s) + w['name']*informative
        if proximity is not None:
            score += w['taxon']*proximity
        candidates.append(Candidate(acc,index,bits,float(h['evalue']),q*100,s*100,taxid,shared,
                                    proximity,informative,name,bits>=best*MIN_RELATIVE_BITS,score))
    winner = max((x for x in candidates if x.eligible),
                 key=lambda x:(x.score,x.bits,-x.evalue,-x.rank))
    winner.selected = True
    return candidates


def evidence(rep, group, meta, context, domains, graph, mapping, *, fixed_go=None, providers=None):
    # Preserve the representative's original IDs, including less specific GO terms.
    codes = defaultdict(set)
    for term,ec in meta.get(rep.accession,('',()))[1]:
        codes[term].add(ec)
    other_support = Counter()
    others = 0
    for acc in group:
        if acc==rep.accession or acc not in meta:
            continue
        votes = set()
        for term,_ in meta[acc][1]:
            t = graph.canonical(term)
            if t:
                votes.add(t)
                votes.update(graph.ancestors(t))
        if votes:
            other_support.update(votes)
            others += 1
    local = set(domains)
    source = context.get(rep.accession,('',frozenset()))[1]
    domain_match = 'unknown' if not local or not source else ('shared' if local & source else 'disjoint')
    result = []
    if fixed_go is not None:
        comparable, direct, inherited = taxon_votes(rep, group, meta, context, graph)
    for raw in sorted(codes) if fixed_go is None else fixed_go:
        t = graph.canonical(raw)
        count = other_support[t] if t else 0
        pf = ','.join(sorted(d for d in local if t and t in mapping.get(d,())))
        flags = []
        if not t:
            flags.append('check_GO')
        if domain_match=='disjoint':
            flags.append('disjoint_Pfam')
        if min(rep.qcov,rep.scov)<50:
            flags.append('short_alignment')
        if fixed_go is None and others>=3 and not count:
            flags.append('no_other_support')
        if not rep.informative:
            flags.append('generic_name')
        ec = sorted(codes[raw],key=lambda x:(-go_score.WEIGHTS.get(x,0),x))
        if not any(go_score.WEIGHTS.get(x,0) for x in ec) or set(ec)=={'ND'}:
            flags.append('check_evidence')
        consensus = count>=2 and count*2>=others
        experimental = any(go_score.WEIGHTS.get(x)==1 for x in ec)
        if fixed_go is not None:
            ns = graph.namespace.get(t)
            n = len(comparable[ns])
            exact = len(direct[t])
            indirect = len(inherited[t] - direct[t])
            sources = (providers or {}).get((rep.accession,raw), ())
            overlap = bool(pf) and any(x.lower() in ('interpro','pfam') for x in sources)
            independent_pf = bool(pf and any(sources) and not overlap)
            if n >= 3 and not (exact or indirect):
                flags.append('no_other_support')
            if flags:
                level = 'review'
            elif exact >= 2 and 2*exact >= n and (experimental or independent_pf):
                level = 'corroborated'
            elif exact or indirect or independent_pf:
                level = 'supported'
            elif n:
                level = 'single'
            else:
                level = 'no_comparator'
            result.append(TopSupport(raw,rep.accession,','.join(ec),count,others,pf,domain_match,
                                     level,','.join(flags),ASPECT.get(ns,''),exact,indirect,n,
                                     ','.join(sorted(sources)),overlap))
            continue
        if flags:
            level = 'review'
        elif (consensus and pf) or (experimental and (consensus or pf)):
            level = 'corroborated'
        elif count or pf:
            level = 'supported'
        else:
            level = 'single'
        result.append(Support(raw,rep.accession,','.join(ec),count,others,pf,domain_match,level,','.join(flags)))
    return result


def annotate(path, records, cfg, report, status, cancel, *, query_taxa=None):
    groups,wanted = go_score.eligible_hits(path,cancel)
    status('metadata')
    context,taxa = {},{}
    meta = go_score.metadata(cfg.meta,wanted,cancel,context=context,taxa=taxa)
    if query_taxa is not None and set(query_taxa)!=set(records):
        raise ValueError('Taxon mapping does not match query IDs')
    missing = (set(query_taxa.values()) if query_taxa is not None else {cfg.taxid}) - {''} - taxa.keys()
    if missing:
        raise ValueError('TaxID missing from DAT. Check ID or leave blank. / DAT에 없는 TaxID입니다. 번호를 확인하거나 비워 두세요. '+', '.join(sorted(missing)))
    status('scoring')
    graph = go_score.Ontology(cfg.obo,cancel)
    mapping = go_score.links(cfg.pfam2go,graph)
    report['scoring'] = dict(implementation='representative-v1',ontology=graph.version,
        weights=RANK_WEIGHTS, min_relative_bits=MIN_RELATIVE_BITS, min_length=33, evalue_lt=1e-6,
        eligible=sum(map(len,groups.values())),donors=len(wanted),missing_metadata=len(wanted-set(meta)),
        taxonomy='per_query' if query_taxa is not None else (cfg.taxid or 'off'))
    for i,r in enumerate(records.values(),1):
        engine.check(cancel)
        if i%500==0:
            status('scoring',i)
        group = groups.get(r.query,{})
        tax = query_taxa[r.query] if query_taxa is not None else cfg.taxid
        r.ranking = rank(group,meta,context,taxa,tax)
        if not r.ranking:
            continue
        rep = next(c for c in r.ranking if c.selected)
        h = group[rep.accession][1]
        r.policy = 'c'
        r.hit,r.identity,r.evalue = h['sseqid'],h['pident'],h['evalue']
        r.coverage = f'{rep.qcov:.1f}'
        r.product = rep.product
        r.scores = evidence(rep,group,meta,context,r.domains,graph,mapping)
        r.go = [x.term for x in r.scores]
    return groups,meta


def diamond_pool(path, cancel):
    """All hits from the second search, before the stricter D review filters."""
    groups = defaultdict(dict)
    with path.open(encoding='utf-8') as stream:
        for h in csv.DictReader(stream, fieldnames=engine.COLUMNS+['positive'], delimiter='\t'):
            engine.check(cancel)
            if float(h['evalue']) <= 1e-3:
                acc = engine.accession(h['sseqid'])
                hits = groups[h['qseqid']]
                hits[acc] = max(hits.get(acc,0.), float(h['bitscore']))
    return groups


def add_literature_metrics(scores, h, pool, meta, graph):
    """DeepGOPlus Eq. 3 on the local pool, plus a leave-Top-1-out sensitivity check."""
    anchor = engine.accession(h['sseqid'])
    aligned = float(h['pident']) >= 40 and min(coverage(h,'q'),coverage(h,'s')) >= .60
    total = sum(pool.values())
    anchor_bits = pool.get(anchor,0.)
    bit_sum = Counter()
    anchor_terms = set()
    for acc,bits in pool.items():
        votes = set()
        for raw,_ in meta.get(acc,('',()))[1]:
            t = graph.canonical(raw)
            if t:
                votes.add(t)
                votes.update(graph.ancestors(t))
        for t in votes:
            bit_sum[t] += bits
        if acc == anchor:
            anchor_terms = votes
    for item in scores:
        term = graph.canonical(item.term)
        item.pannzer2_alignment = aligned
        item.diamond_hits = len(pool)
        item.diamond_total_bits = total
        item.diamond_anchor_bits = anchor_bits
        if term and total:
            item.diamond_term_bits = bit_sum[term]
            item.diamond_anchor_term_bits = anchor_bits if term in anchor_terms else 0.
            item.diamond_score = bit_sum[term]/total
            if total > anchor_bits:
                item.diamond_score_without_top = ((bit_sum[term]-item.diamond_anchor_term_bits)
                                                  /(total-anchor_bits))


def assess_top(primary, support, records, cfg, report, status, cancel):
    """Keep the exact Top 1 alignment even if absent from the stricter support pool."""
    groups,wanted = go_score.eligible_hits(support,cancel)
    anchors = {}
    with primary.open(encoding='utf-8') as stream:
        for h in csv.DictReader(stream,fieldnames=engine.COLUMNS,delimiter='\t'):
            engine.check(cancel)
            anchors.setdefault(h['qseqid'],h)
    if {q:h['sseqid'] for q,h in anchors.items()} != {q:r.hit for q,r in records.items() if r.hit}:
        raise ValueError('Top hit mismatch / Top 1 검색 결과 불일치')
    anchors_acc = {engine.accession(h['sseqid']) for h in anchors.values()}
    wanted.update(anchors_acc)
    pools = diamond_pool(support,cancel)
    wanted.update(acc for q in anchors for acc in pools.get(q,{}))
    status('support_metadata')
    context, providers = {}, {}
    meta = go_score.metadata(cfg.meta,wanted,cancel,context=context,taxa={},providers=providers) if wanted else {}
    graph = go_score.Ontology(cfg.obo,cancel)
    mapping = go_score.links(cfg.pfam2go,graph)
    report['scoring'] = dict(implementation='fixed-top1-v2',ontology=graph.version,
        diamond_score=dict(doi='10.1093/bioinformatics/btz595', equation=3, evalue_le=.001,
                           max_hits=20, propagation=['is_a','part_of'], include_unannotated=True),
        pannzer2_alignment=dict(doi='10.1093/nar/gky350',identity_pct=40,both_coverage_pct=60),
        review_rules=dict(exploratory=True,min_exact_taxa=2,min_fraction=.5,
                          no_support_min_taxa=3,min_coverage_pct=50),
        min_support_length=33,support_evalue_lt=1e-6,eligible=sum(map(len,groups.values())),
        missing_metadata=len(wanted-set(meta)),top_hits=len(anchors),
        absent_from_support=sum(engine.accession(h['sseqid']) not in groups.get(q,{})
                                for q,h in anchors.items()),
        support_without_top=len(groups.keys()-anchors.keys()))
    status('scoring')
    for i,(q,h) in enumerate(anchors.items(),1):
        engine.check(cancel)
        if i%500==0:
            status('scoring',i)
        r = records[q]
        r.policy = 'd'
        acc = engine.accession(r.hit)
        group = groups.get(q,{})
        def observation(key,alignment,is_top):
            title,terms = meta.get(key,('',()))
            if is_top:
                title = r.product
            votes = not is_top and any(graph.canonical(t) for t,_ in terms)
            return ObservedHit(key,is_top,float(alignment['bitscore']),float(alignment['evalue']),
                100*coverage(alignment,'q'),100*coverage(alignment,'s'),context.get(key,('',))[0],
                title,specific_name(title),votes)
        top = observation(acc,h,True)
        r.ranking = [top]+[observation(k,v,False) for k,(_,v) in group.items() if k!=acc]
        r.scores = evidence(top,group,meta,context,r.domains,graph,mapping,fixed_go=r.go,providers=providers)
        add_literature_metrics(r.scores,h,pools.get(q,{}),meta,graph)


def export_evidence(folder,records,policy='c'):
    hits = ('support_hits.tsv',ObservedHit,'ranking') if policy=='d' else ('hit_ranking.tsv',Candidate,'ranking')
    for filename,kind,key in [hits,('go_scores.tsv',TopSupport if policy=='d' else Support,'scores')]:
        names = [f.name for f in fields(kind)]
        with (folder/filename).open('w',newline='',encoding='utf-8-sig') as f:
            writer = csv.writer(f,delimiter='\t')
            writer.writerow(['query',*names])
            for r in records:
                for item in getattr(r,key):
                    values = [r.query,*(getattr(item,name) for name in names)]
                    writer.writerow(["'"+v if isinstance(v,str) and v.startswith(('=','+','-','@'))
                                     else format(v,'.10g') if isinstance(v,float) else v for v in values])
