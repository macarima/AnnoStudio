"""Offline GO operations. Analysis rows are immutable until a preview is committed."""
from collections import defaultdict, Counter
from dataclasses import asdict, dataclass, field, replace
from datetime import datetime
from functools import lru_cache
from pathlib import Path
import csv
import gzip
import hashlib
import json
import math
import re
import xml.etree.ElementTree as ET

from . import engine, __version__
from .gff import map_ids, read_text
from .go_score import Ontology, ROOTS

BUILTIN = engine.ROOT/'resources'/'go-basic.obo.gz'
ASPECT = {'biological_process':'BP','molecular_function':'MF','cellular_component':'CC'}
MODES = ('union','fill','compact','replay')


def noop():
    return False


@dataclass
class Result:
    info: dict
    columns: tuple
    rows: list
    tables: dict = field(default_factory=dict)


def load_base(fasta, gff='', table='', cancel=noop, obo='', reference=None):
    """Start from a FASTA and optional export. Never follow paths embedded in imported files."""
    if not fasta:
        raise ValueError('Choose a FASTA / 단백질 FASTA를 선택하세요.')
    cfg=engine.Config(fasta=str(fasta),gff=str(gff or ''),policy='')
    hashes={'fasta':engine.digest(fasta,cancel)}
    if obo:
        cfg.obo=str(obo)
        hashes['obo']=engine.digest(obo,cancel)
        if reference:
            if hashes['obo']!=reference['sha256']:
                raise ValueError('GO changed. Verify in Databases / GO 파일 변경 감지. DB 관리에서 검사하세요.')
            cfg.library={'obo':reference}
    if gff:
        hashes['gff']=engine.digest(gff,cancel)
    seq=sequences(fasta,cancel)
    ids=map_ids(gff,seq)
    records={q:engine.Record(q,ids[q]) for q in seq}
    report=dict(version=__version__,time=datetime.now().isoformat(),config=asdict(cfg),
                query_replacements=0,sha256=hashes)
    if table:
        hashes['import']=engine.digest(table,cancel)
        report['import_name']=Path(table).name
        if str(table).lower().endswith(('.annot','.annot.gz')):
            terms=defaultdict(set)
            with read_text(table) as f:
                for line in f:
                    engine.check(cancel)
                    parts=line.lstrip('\ufeff').rstrip('\r\n').split('\t')
                    if not line.strip() or parts[0].startswith(('!','#')):
                        continue
                    q=parts[0]
                    if q not in records or len(parts)<2:
                        raise ValueError('Invalid .annot ID / ID 확인: '+q)
                    for t in parts[1].split(','):
                        t=t.strip()
                        if t.startswith('EC:'):
                            continue
                        if not engine.GO.fullmatch(t):
                            raise ValueError('Invalid GO / GO 형식 확인: '+t)
                        terms[q].add(t)
                    if len(parts)>2 and parts[2] not in ('','-'):
                        records[q].product=parts[2]
                        records[q].prior_method='annot'
            if not terms:
                raise ValueError('No GO records / GO가 없습니다.')
            for q,go in terms.items():
                records[q].go=sorted(go)
                records[q].prior_method='annot'
        else:
            meta=Path(table).with_name('analysis.json')
            if meta.exists():
                data=json.loads(meta.read_text(encoding='utf-8-sig'))
                if data['sha256']['fasta']!=hashes['fasta']:
                    raise ValueError('Different FASTA / 기존 분석의 FASTA와 다릅니다.')
                report['import_version']=data.get('version','')
            seen=set()
            with open(table,encoding='utf-8-sig',newline='') as f:
                for a in csv.DictReader(f,delimiter='\t'):
                    engine.check(cancel)
                    q=a['id']
                    if q not in records or q in seen:
                        raise ValueError('Unknown or duplicate / 알 수 없거나 중복된 ID: '+q)
                    seen.add(q)
                    r=records[q]
                    r.go=sorted(set(filter(None,a['go'].split(','))))
                    if any(not engine.GO.fullmatch(t) for t in r.go):
                        raise ValueError('Invalid GO / GO 형식 확인: '+q)
                    r.domains=list(filter(None,a['domains'].split(',')))
                    r.interpro_ids=list(filter(None,a.get('interpro','').split(',')))
                    r.hit,r.product,r.prior_method=a['hit'],a['product'],a['method'] or 'TSV'
                    r.identity,r.coverage,r.evalue=a['identity_pct'],a['qcov_pct'],a['evalue']
            if seen!=records.keys():
                raise ValueError('Incomplete table / 전체 annotations.tsv와 FASTA가 필요합니다.')
    return list(records.values()),report


def sequences(fasta,cancel):
    seq={}
    for q,s in engine.read_fasta(fasta):
        engine.check(cancel)
        s=s.upper().rstrip('*')
        if q in seq or not s or '*' in s:
            raise ValueError('Duplicate ID, empty or internal stop / 중복 ID, 빈 서열 또는 내부 종결 기호: '+q)
        seq[q]=s
    if not seq:
        raise ValueError('Empty FASTA / 빈 FASTA')
    return seq


def graph_for(report,cancel=noop):
    path=report['config'].get('obo') or str(BUILTIN)
    sha=engine.digest(path,cancel)
    if report['sha256'].get('obo',sha)!=sha:
        raise ValueError('GO file changed / 분석 후 GO 파일이 변경됐습니다.')
    graph=Ontology(path,cancel)
    graph.sha256=sha
    return graph


def context(graph):
    return dict(ontology=graph.version,obo_sha256=getattr(graph,'sha256',''),
                timestamp=datetime.now().isoformat(timespec='seconds'))


def current(graph,t):
    t=graph.alias.get(t)
    return t if t and t not in graph.obsolete and t not in ROOTS else None


def parse_ipr(path,seq,cancel=noop):
    """Read only protein-matches. Reject DTD, entity declarations and non-UTF8 wide encodings."""
    opener=gzip.open if str(path).lower().endswith('.gz') else open
    parser=ET.XMLPullParser(events=('start','end'))
    root=None
    seen={}
    tail=b''
    with opener(path,'rb') as stream:
        while chunk:=stream.read(131072):
            engine.check(cancel)
            block=tail+chunk
            if b'\0' in block or b'<!DOCTYPE' in block or b'<!ENTITY' in block:
                raise ValueError('Use UTF-8 XML without a DTD / DTD 없는 UTF-8 XML만 지원합니다.')
            tail=chunk[-16:]
            parser.feed(chunk)
            for event,e in parser.read_events():
                e.tag=e.tag.rsplit('}',1)[-1]
                if root is None:
                    root=e
                    if e.tag!='protein-matches':
                        raise ValueError('InterProScan protein XML required / 단백질 InterProScan XML이 필요합니다.')
                if event!='end' or e.tag!='protein':
                    continue
                node=e.find('sequence')
                refs=e.findall('xref')
                if node is None or not refs or not node.text:
                    raise ValueError('Missing sequence or ID / XML에 서열 또는 ID가 없습니다.')
                s=''.join(node.text.split()).upper()
                if node.get('md5') and hashlib.md5(s.encode()).hexdigest()!=node.get('md5').lower():
                    raise ValueError('InterProScan MD5 mismatch / 서열 MD5 불일치: '+refs[0].get('id','?'))
                gos={g.get('id','') for g in e.iter('go-xref')}
                if any(not engine.GO.fullmatch(t) for t in gos):
                    raise ValueError('Invalid GO ID / XML GO ID 오류')
                iprs={g.get('ac') for g in e.iter('entry') if re.fullmatch('IPR[0-9]+',g.get('ac',''))}
                for ref in refs:
                    q=ref.get('id','')
                    if not q or q in seen or q not in seq or seq[q]!=s.rstrip('*'):
                        raise ValueError('Check ID, duplicates and sequence / ID·중복·서열 불일치: '+q)
                    seen[q]=(sorted(gos),sorted('InterPro:'+i for i in iprs))
                root.clear()
        parser.close()
    if not seen:
        raise ValueError('No protein records / 단백질 항목이 없습니다.')
    return seen


def regulatory_closure(graph):
    # Only used for explicit comparison modes, never for enrichment or default mapping.
    visiting=set()
    @lru_cache(None)
    def broader(t):
        if t in visiting:
            raise ValueError('GO cycle / GO 순환 오류')
        visiting.add(t)
        try:
            ps=graph.parents[t]|(graph.regulates.get(t,set()) & graph.parents.keys())
            return ps.union(*(broader(p) for p in ps))
        finally:
            visiting.remove(t)
    return broader


def merge(records,report,path,graph,mode='union',cancel=noop):
    if mode not in MODES:
        raise ValueError(mode)
    if 'interpro' in report:
        raise ValueError('Undo previous merge first / 이전 병합을 먼저 취소하세요.')
    fasta=report['config']['fasta']
    if engine.digest(fasta,cancel)!=report['sha256']['fasta']:
        raise ValueError('FASTA changed / 원본 FASTA 변경 감지')
    sha=engine.digest(path,cancel)
    seq=sequences(fasta,cancel)
    if set(seq)!={r.query for r in records}:
        raise ValueError('ID mismatch / FASTA ID 불일치')
    imported=parse_ipr(path,seq,cancel)
    if engine.digest(path,cancel)!=sha:
        raise ValueError('XML changed / XML 변경 감지')
    superseded=regulatory_closure(graph) if mode=='replay' else graph.ancestors
    changed=[]; evidence=[]; preview=[]
    counts=Counter()
    for r in records:
        engine.check(cancel)
        if r.query not in imported:
            changed.append(r)
            continue
        raw,ids=imported[r.query]
        old=set(r.go)
        usable={x for t in raw if (x:=current(graph,t))}
        merged=old|usable
        if mode=='fill' and old:
            merged=old
        if mode in ('compact','replay'):
            valid={x for t in merged if (x:=current(graph,t))}
            merged=valid-set().union(*(superseded(t) for t in valid))
            if mode=='compact':
                merged.update(t for t in old if not current(graph,t))
        new=sorted(merged-old);lost=sorted(old-merged)
        ipr=sorted(set(ids)|set(r.interpro_ids))
        diff=bool(new or lost or ipr!=r.interpro_ids)
        changed.append(replace(r,original_go=r.go[:],go=sorted(merged),interpro_go=raw,
                               interpro_ids=ipr,accepted=r.accepted and not diff))
        for t in raw:
            u=current(graph,t)
            evidence.append((r.query,t,u or '',int(u in old),int(u in merged),
                             'excluded' if not u else 'omitted' if u not in merged else 'both' if u in old else 'IPR'))
        counts.update(added=len(new),removed=len(lost),first=int(bool(merged) and not old),
                      changed=int(diff),recheck=int(r.accepted and diff),raw_pairs=len(raw),
                      skipped=sum(current(graph,t) is None for t in raw),
                      confirmed=len(usable&old),with_ipr_go=int(bool(raw)))
        if new or lost or ids or raw:
            preview.append((r.query,len(new),len(lost),','.join(new),','.join(lost),','.join(ids),','.join(raw)))
    if engine.digest(fasta,cancel)!=report['sha256']['fasta']:
        raise ValueError('FASTA changed / FASTA 변경 감지')
    if not counts['raw_pairs'] and mode in ('compact','replay'):
        raise ValueError('No XML GO to merge / XML에 GO가 없습니다. 보존 방식으로 ID만 추가하세요.')
    version=xml_version(path)
    info=dict(**context(graph),file=Path(path).name,sha256=sha,version=version,
              mode=mode,matched=len(imported),missing=len(seq)-len(imported),**counts)
    preview.sort(key=lambda a:(-a[1],-a[2],a[0]))
    aux={'interpro_evidence':(('id','xml_GO','canonical_GO','in_original','in_result','source'),evidence)}
    return changed,Result(info,('ID','added','removed','added_GO','removed_GO','InterPro','XML_GO'),preview,aux)


def xml_version(path):
    with (gzip.open if str(path).lower().endswith('.gz') else open)(path,'rb') as f:
        r=re.search(rb'interproscan-version=["\x27]([^"\x27]+)',f.read(8192))
        return r[1].decode() if r else 'unknown'


def join_ids(ids):
    return ','.join(sorted(ids))


def slim(records,graph,subset='goslim_generic',specific=True,cancel=noop,custom='',compare=False):
    info=context(graph)
    if compare:
        if custom or subset!='goslim_generic':
            raise ValueError('Generic Slim required / 비교 모드에는 Generic Slim을 사용하세요.')
        source=engine.ROOT/'resources'/'goslim_generic.obo'
        sub=Ontology(source,cancel,cross_namespace=True)
        release=r'\d{4}-\d{2}-\d{2}'
        dates=[re.search(release,x.version) for x in (graph,sub)]
        if all(dates) and dates[0][0]!=dates[1][0]:
            raise ValueError('GO releases differ. Use standard Slim / GO 배포일이 다릅니다. 비교 모드를 해제하세요.')
        targets=set(sub.parents)-sub.obsolete-ROOTS
        paths=regulatory_closure(graph)
        reduce_paths=regulatory_closure(sub)
        info.update(slim_sha256=engine.digest(source,cancel),slim_version=sub.version)
    elif custom:
        with read_text(custom) as f:
            requested={m[1] for line in f if (m:=re.match(r'^(?:id:\s*)?(GO:\d{7})(?:\s|$)',line.strip()))}
        targets={t for k in requested if (t:=current(graph,k))}
        info.update(custom_sha256=engine.digest(custom,cancel),excluded_custom=len(requested)-len(targets))
        subset=Path(custom).name
    else:
        targets=graph.slim.get(subset,set())-graph.obsolete-ROOTS
    if not targets:
        raise ValueError('Empty GO Slim subset / 유효한 GO Slim 항목이 없습니다.')
    @lru_cache(None)
    def mapping(t):
        u=current(graph,t)
        if not u:
            return ()
        if compare:
            return tuple(sorted(targets & (paths(u)|{u})))
        matches=targets & (graph.ancestors(u)|{u})
        return tuple(sorted(graph.leaves(matches) if specific else matches))
    groups=defaultdict(list)
    detail=[]
    linked=0
    for r in records:
        engine.check(cancel)
        sources=sorted(set(r.go))
        terms=set().union(*(mapping(t) for t in sources))
        if compare:
            terms-=set().union(*(reduce_paths(t) for t in terms))
        for t in sources:
            result=terms.intersection(mapping(t))
            state='mapped' if result else 'pruned' if mapping(t) else 'outside' if current(graph,t) else 'invalid_or_root'
            detail.append((r.query,t,join_ids(result),state))
        linked+=bool(terms)
        for t in terms:
            groups[t].append(r.query)
    n=len(records)
    summary=[(t,ASPECT.get(graph.namespace.get(t),'?'),graph.names.get(t,''),len(qs),
              round(100*len(qs)/n,5),join_ids(qs)) for t,qs in groups.items()]
    summary.sort(key=lambda a:(-a[3],a[0]))
    info.update(subset=subset,specific=specific,targets=len(targets),proteins=n,mapped=linked,
                unmatched=n-linked,groups=len(summary),comparison=compare,
                relations=['is_a','part_of']+(['regulates','positively_regulates','negatively_regulates'] if compare else []))
    return Result(info,('GO','aspect','term','proteins','percent','IDs'),summary,
                  {'slim_mapping':(('id','GO','slim_GO','status'),detail)})


def parse_ids(text):
    return {x for line in text.lstrip('\ufeff').splitlines() if not line.strip().startswith('#')
            for x in re.split(r'[,;\s]+',line.strip()) if x}


def gene_map(path):
    result={}
    with read_text(path) as f:
        for line in f:
            if line.strip() and not line.lstrip().startswith('#'):
                v=line.lstrip('\ufeff').strip().split('\t')
                if len(v)!=2 or not all(v) or v[0] in result:
                    raise ValueError('Use unique protein ID + tab + gene ID / 단백질 ID와 유전자 ID를 탭으로 구분하세요.')
                result[v[0]]=v[1]
    return result


def fisher_over(N,n,K,k,logfact=None):
    """Survival probability of Hypergeom(N,K,n) at k-1, including the observed table."""
    lo=max(0,n+K-N)
    hi=min(n,K)
    if not 0<=K<=N or not 0<=n<=N or not lo<=k<=hi:
        raise ValueError('Invalid contingency table')
    if k==lo:
        return 1.0
    lf=(lambda a:math.lgamma(a+1)) if logfact is None else logfact.__getitem__
    def choose(a,b):
        return lf(a)-lf(b)-lf(a-b)
    def pmf(j):
        return math.exp(choose(K,j)+choose(N-K,n-j)-choose(N,n))
    mode=((n+1)*(K+1))//(N+2)
    if k>mode:
        # Scale the right tail relative to its first mass to avoid premature underflow.
        s=w=1.0
        for j in range(k,hi):
            w*=((K-j)*(n-j))/((j+1)*(N-K-n+j+1))
            s+=w
            if w<1e-17*s:
                break
        p=pmf(k)*s
    else:
        s=w=1.0
        for j in range(k-1,lo,-1):
            w*=j*(N-K-n+j)/((K-j+1)*(n-j+1))
            s+=w
            if w<1e-17*s:
                break
        p=1.0-pmf(k-1)*s
    return min(1.0,max(0.0,p))


def bh(pvalues):
    n=len(pvalues)
    order=sorted(range(n),key=pvalues.__getitem__)
    q=[1.0]*n
    last=1.0
    for j in range(n-1,-1,-1):
        i=order[j]
        last=min(last,pvalues[i]*n/(j+1))
        q[i]=last
    return q


def enrich(records,graph,study,background=None,*,genes=None,aspect='all',
           propagate=True,min_count=1,alpha=0.05,cancel=noop,annotated_only=False,compare=False):
    """Protein IDs by default. For an explicit ID map, count each gene once."""
    if aspect not in ('all','BP','MF','CC') or min_count<1 or not 0<alpha<=1:
        raise ValueError('Invalid options / 설정값 오류')
    by_id=defaultdict(set)
    ignored=0
    group_map=[]
    for r in records:
        engine.check(cancel)
        if genes is not None and r.query not in genes:
            raise ValueError('No gene mapping / 유전자 연결 누락: '+r.query)
        key=genes[r.query] if genes is not None else r.query
        if genes is not None:
            group_map.append((r.query,key))
        go=by_id[key]
        for t in set(r.go):
            u=current(graph,t)
            if u:
                go.add(u)
            else:
                ignored+=1
    universe=set(by_id) if background is None else set(background)
    selected=set(study)
    unknown=universe-by_id.keys()
    if unknown:
        raise ValueError('Unknown background IDs / 배경 ID 확인: '+join_ids(sorted(unknown)[:8]))
    outside=selected-universe
    if outside:
        raise ValueError('Outside background / 배경에 없는 대상 ID: '+join_ids(sorted(outside)[:8]))
    before=(len(universe),len(selected))
    if annotated_only:
        universe={u for u in universe if by_id[u]}
        selected&=universe
    N,n=len(universe),len(selected)
    if not 0<n<N:
        raise ValueError('Choose a nonempty proper subset / 배경보다 작은 비어 있지 않은 대상 목록이 필요합니다.')
    if compare and not propagate:
        raise ValueError('Comparison requires ancestor expansion / 비교 모드는 상위 GO 포함이 필요합니다.')
    ancestors=regulatory_closure(graph) if compare else graph.ancestors
    hit=defaultdict(list)
    total=Counter()
    for q in sorted(universe):
        engine.check(cancel)
        terms=by_id[q].copy()
        if propagate:
            for t in by_id[q]:
                terms.update(ancestors(t))
        for t in terms-ROOTS-graph.obsolete:
            if aspect!='all' and ASPECT.get(graph.namespace.get(t))!=aspect:
                continue
            total[t]+=1
            if q in selected:
                hit[t].append(q)
    tests=sorted(t for t,v in total.items() if v>=min_count)
    if not tests:
        raise ValueError('No testable terms / 검정할 GO가 없습니다. 부문과 최소 개수를 확인하세요.')
    lf=[math.lgamma(j+1) for j in range(N+1)]
    p=[]
    memo={}
    for t in tests:
        engine.check(cancel)
        pair=(total[t],len(hit[t]))
        if pair not in memo:
            memo[pair]=fisher_over(N,n,*pair,lf)
        p.append(memo[pair])
    adj=bh(p)
    rows=[]
    for t,prob,fdr in zip(tests,p,adj):
        K,k=total[t],len(hit[t])
        rows.append((t,ASPECT.get(graph.namespace.get(t),'?'),graph.names.get(t,''),k,n,K,N,
                     k*N/(K*n),prob,fdr,int(fdr<=alpha),join_ids(hit[t])))
    rows.sort(key=lambda a:(a[9],a[8],-a[7],a[0]))
    info=dict(**context(graph),unit='gene' if genes is not None else 'protein',
              study=n,background=N,requested_background=before[0],requested_study=before[1],
              annotated_only=annotated_only,annotated_study=sum(bool(by_id[q]) for q in selected),
              annotated_background=sum(bool(by_id[q]) for q in universe),ignored_source_pairs=ignored,
              aspect=aspect,propagate=propagate,comparison=compare,
              relations=(['is_a','part_of'] if propagate else [])+
                        (['regulates','positively_regulates','negatively_regulates'] if compare else []),
              min_count=min_count,test='Fisher greater',correction='Benjamini-Hochberg across all tested GO',
              alpha=alpha,tests=len(tests),significant=sum(f<=alpha for f in adj))
    aux={'enrichment_sets':(('id','study','has_GO'),[(q,int(q in selected),int(bool(by_id[q]))) for q in sorted(universe)])}
    if genes is not None:
        aux['enrichment_genes']=(('protein','gene'),group_map)
    return Result(info,('GO','aspect','term','k','n','K','N','fold','p','FDR','pass','study_IDs'),rows,aux)


def tsv(path,columns,rows):
    with open(path,'w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f,delimiter='\t')
        w.writerow(columns)
        for row in rows:
            w.writerow(["'"+x if isinstance(x,str) and x.startswith(('=','+','-','@')) else x for x in row])


def export_results(folder,records,results):
    for name,result in results.items():
        tsv(folder/(name+'.tsv'),result.columns,result.rows)
        for filename,(columns,rows) in result.tables.items():
            tsv(folder/(filename+'.tsv'),columns,rows)
    if 'slim' in results:
        with open(folder/'slim.annot','w',encoding='utf-8') as f:
            for term,_,_,_,_,ids in results['slim'].rows:
                for q in ids.split(','):
                    print(q,term,sep='\t',file=f)
    with open(folder/'go_settings.json','w',encoding='utf-8') as f:
        json.dump({k:v.info for k,v in results.items()},f,indent=2,ensure_ascii=False)
    with open(folder/'annotations.annot','w',encoding='utf-8') as f:
        for r in records:
            for go in sorted(set(r.go)):
                print(r.query,go,sep='\t',file=f)
