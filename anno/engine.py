"""Offline CPU workers. Search fields adapted from Eukgene (see licenses)."""
import csv
import hashlib
import gzip
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import time
from contextlib import contextmanager
from dataclasses import dataclass, field, asdict
from datetime import datetime

from . import __version__
from ._protein_fasta import sanitise
from .gff import read_text, map_ids, Mapping, rewrite

ROOT = Path(getattr(sys, '_MEIPASS', Path(__file__).resolve().parent.parent))
COLUMNS = ("qseqid sseqid pident length mismatch gapopen qstart qend sstart send "
           "evalue bitscore qlen slen").split()
GO = re.compile(r'GO:\d{7}\b')


DEFAULT_POLICY = 'd'


@dataclass
class Config:
    fasta: str
    gff: str = ''
    db: str = ''
    meta: str = ''
    pfam: str = ''
    threads: int = 2
    policy: str = DEFAULT_POLICY
    obo: str = ''
    pfam2go: str = ''
    taxid: str = ''
    source: str = 'diamond'
    external: str = ''
    blast_bin: str = ''
    expect: float = 1e-5
    limit: int = 20
    word_size: str = ''
    threshold: str = ''
    window_size: str = ''
    matrix: str = ''
    library: dict = field(default_factory=dict)

    def __post_init__(self):
        if self.policy and (self.meta or self.db):
            folder = Path(self.meta or self.db).parent
            for key, name in [('obo','go-basic.obo'), ('pfam2go','pfam2go')]:
                if not getattr(self,key) and (folder/name).is_file():
                    setattr(self,key,str(folder/name))


@dataclass
class Record:
    query: str
    mapping: Mapping
    hit: str = ''
    identity: str = ''
    coverage: str = ''
    evalue: str = ''
    product: str = ''
    go: list = field(default_factory=list)
    domains: list = field(default_factory=list)
    accepted: bool = False
    edited: bool = False
    scores: list = field(default_factory=list)
    policy: str = ''
    ranking: list = field(default_factory=list)
    original_go: list | None = None
    interpro_go: list = field(default_factory=list)
    interpro_ids: list = field(default_factory=list)
    prior_method: str = ''
    search_method: str = 'DIAMOND'

    @property
    def method(self):
        return '+'.join(dict.fromkeys(x for x, active in [(self.prior_method,self.prior_method),
                                             (self.search_method,self.hit and not self.prior_method),
                                             ('PyHMMER',self.domains and not self.prior_method),
                                             ('InterProScan',self.interpro_ids or self.interpro_go),
                                             ('GO-'+self.policy.upper(),self.policy),
                                             ('manual',self.edited)] if active))
    @property
    def available(self):
        return bool(self.hit or self.domains or self.product or self.go or self.interpro_ids)


def check(cancel):
    if cancel():
        raise InterruptedError('Cancelled / 작업 취소')


def digest(path, cancel=lambda:False):
    h = hashlib.sha256()
    with open(path,'rb') as f:
        for block in iter(lambda:f.read(2**20), b''):
            check(cancel)
            h.update(block)
    return h.hexdigest()


def read_fasta(path):
    ident, parts = None, []
    with read_text(path) as src:
        for line in src:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if ident is not None:
                    yield ident, ''.join(parts)
                header = line[1:].strip().split(None,1)
                if not header:
                    raise ValueError('Missing FASTA ID / 빈 FASTA ID')
                ident, parts = header[0], []
            elif ident is None:
                raise ValueError('Expected protein FASTA / 단백질 FASTA 형식 확인')
            else:
                parts.append(line)
    if ident is not None:
        yield ident, ''.join(parts)


def binary():
    exe = 'diamond.exe' if os.name=='nt' else 'diamond'
    p = ROOT/'engines'/exe
    if p.is_file():
        return str(p)
    if system := shutil.which(exe):
        return system
    raise FileNotFoundError('DIAMOND engine missing / DIAMOND 실행 파일 없음')


def command(args, folder, cancel, exe=None):
    check(cancel)
    with open(folder/'search.log','w+',encoding='utf-8',errors='replace') as log:
        with subprocess.Popen([exe or binary(), *map(str,args)],cwd=folder,stdin=subprocess.DEVNULL,
                stdout=log,stderr=subprocess.STDOUT,
                creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0)) as p:
            while p.poll() is None:
                if cancel():
                    p.kill()
                    p.wait()
                    raise InterruptedError
                try:
                    p.wait(timeout=0.15)
                except subprocess.TimeoutExpired:
                    pass
        log.seek(0)
        message = log.read().strip()
        if p.returncode:
            raise RuntimeError(message[-1500:] or f'Search exit {p.returncode}')
        return message


def accession(value):
    bits = value.split('|')
    return bits[1] if len(bits)>=3 and bits[0] in ('sp','tr') else value


def swissprot(stream,wanted,cancel):
    """Read the first full name and explicit GO references of matched accessions."""
    result={}
    ids=set()
    go=set()
    name=''
    count=0
    for line in stream:
        tag=line[:2]
        if tag=='AC':
            ids.update(x.strip() for x in line[5:].split(';') if x.strip() in wanted)
        elif tag=='DE' and ids and not name:
            match=re.search(r'(?:RecName|SubName|AltName): Full=([^;]+)',line)
            if match:
                name=match[1].split(' {')[0].strip()
        elif tag=='DR' and ids and line.startswith('DR   GO; '):
            go.update(GO.findall(line))
        elif tag=='//':
            check(cancel)
            count+=1
            for acc in ids:
                result[acc]=(name,sorted(go))
            ids,go,name=set(),set(),''
            if len(result)==len(wanted):
                break
    if not count:
        raise ValueError('Invalid Swiss-Prot DAT / Swiss-Prot DAT 형식을 확인하세요.')
    return result


def align(c, work, cache, hashes, status, cancel, report, multi=False):
    version = command(['version'],work,cancel)
    report['diamond'] = version
    db = Path(c.db).resolve()
    if db.suffix.lower() != '.dmnd':
        status('index')
        key = hashlib.sha256((hashes['db']+version).encode()).hexdigest()
        db = cache/(key+'.dmnd')
        if not db.exists():
            report['reference_replacements'] = sanitise(c.db, work/'reference.fa')
            command(['makedb','--in','reference.fa','-d','reference','--threads',c.threads,'--quiet'],work,cancel)
            os.replace(work/'reference.dmnd',db)
    status('search')
    opts = (['--more-sensitive','--max-target-seqs','20','--evalue','1e-3',
             '--outfmt','6',*COLUMNS,'positive'] if multi else
            ['--sensitive','--max-target-seqs','1','--evalue','1e-5','--outfmt','6',*COLUMNS])
    report['options'] = opts
    cache_schema = '0.1.1'  # unchanged DIAMOND input and output formats
    key = hashlib.sha256(json.dumps([hashes['fasta'],hashes['db'],version,opts,cache_schema]).encode()).hexdigest()
    hits = cache/(key+'.hits')
    if not hits.exists():
        target=db
        if os.name=='nt':
            # Keep non-ASCII Windows account names out of DIAMOND's narrow argv.
            if db.parent==cache:
                target=Path('..')/db.name
            elif not str(db).isascii():
                target=Path('input.dmnd')
                try:
                    os.link(db,work/target)
                except OSError:
                    with db.open('rb') as src,(work/target).open('wb') as dest:
                        while chunk:=src.read(2**20):
                            check(cancel)
                            dest.write(chunk)
        command(['blastp','-q','query.fa','-d',target,'-o','hits.tsv','--threads',c.threads,
                 '--quiet',*opts],work,cancel)
        os.replace(work/'hits.tsv',hits)
    else:
        report['reused_hits'] = True
    report['hits_cache'] = hits.name
    return hits


def search(c, work, cache, hashes, records, status, cancel, report, imported=None):
    hits = imported or align(c,work,cache,hashes,status,cancel,report)
    with hits.open(encoding='utf-8') as f:
        for h in csv.DictReader(f,fieldnames=COLUMNS,delimiter='\t'):
            check(cancel)
            r = records[h['qseqid']]
            if r.hit:
                continue
            r.hit = h['sseqid']
            r.identity = h['pident']
            r.evalue = h['evalue']
            r.coverage = f"{100*(abs(int(h['qend'])-int(h['qstart']))+1)/int(h['qlen']):.1f}"
    status('metadata')
    wanted = {accession(r.hit) for r in records.values() if r.hit}
    metadata = {}
    if c.db and not c.db.lower().endswith(('.dmnd','.pin','.pal')):
        with read_text(c.db) as f:
            for line in f:
                if not line.startswith('>'):
                    continue
                check(cancel)
                h = line[1:].strip().split(None,1)
                if len(h)==2 and (acc:=accession(h[0])) in wanted:
                    metadata[acc] = (h[1].split(' OS=')[0],[])
    if c.meta.lower().endswith(('.dat','.dat.gz')):
        with read_text(c.meta) as f:
            for acc,(name,go) in swissprot(f,wanted,cancel).items():
                metadata[acc]=(name or metadata.get(acc,('',[]))[0],go)
    elif c.meta:
        with read_text(c.meta) as f:
            table = csv.DictReader(f, delimiter='\t')
            if not {'id','product'}.issubset(table.fieldnames or []):
                raise ValueError('TSV columns / 필수 열: id, product (optional: go)')
            seen = set()
            for row in table:
                check(cancel)
                acc = accession(row['id'])
                if acc not in wanted:
                    continue
                if acc in seen:
                    raise ValueError(f'Duplicate TSV ID / 중복 ID: {acc}')
                seen.add(acc)
                metadata[acc] = (row['product'] or metadata.get(acc,('',[]))[0],
                                 sorted(set(GO.findall(row.get('go') or ''))))
    for r in records.values():
        name, r.go = metadata.get(accession(r.hit),('',[]))
        r.product = name or r.product
    return hits


def top_with_support(c, work, cache, hashes, records, status, cancel, report):
    # The original single-target search alone populates the annotations.
    primary = search(c,work,cache,hashes,records,status,cancel,report)
    status('support_search')
    secondary = report['support_search'] = {}
    support = align(c,work,cache,hashes,status,cancel,secondary,True)
    report['alignment_sha256'] = digest(primary,cancel)
    secondary['alignment_sha256'] = digest(support,cancel)
    return primary,support


def domains(c, work, records, status, cancel, report):
    import pyhmmer
    report['pyhmmer'] = pyhmmer.__version__
    status('pfam')
    alphabet = pyhmmer.easel.Alphabet.amino()
    proteins = pyhmmer.easel.DigitalSequenceBlock(alphabet)
    for name, seq in read_fasta(work/'query.fa'):
        check(cancel)
        proteins.append(pyhmmer.easel.TextSequence(name=name,sequence=seq).digitize(alphabet))
    opener = gzip.open if c.pfam.lower().endswith('.gz') else open
    with opener(c.pfam,'rb') as f, pyhmmer.plan7.HMMFile(f) as profiles:
        for ix,hits in enumerate(pyhmmer.hmmer.hmmsearch(profiles,proteins,
                cpus=c.threads,bit_cutoffs='gathering'),1):
            check(cancel)
            if ix%100==0:
                status('pfam',ix)
            for hit in hits:
                if not hit.included:
                    continue
                acc = str(hits.query.accession or '').split('.')[0]
                if not re.fullmatch('PF[0-9]+',acc):
                    raise ValueError('Expected Pfam-A model accessions')
                records[hit.name].domains.append('Pfam:'+acc)


@contextmanager
def search_directory(cache):
    """Windows can still hold a child process's working directory after wait()."""
    work=tempfile.TemporaryDirectory(dir=cache)
    try:
        yield work.name
    finally:
        for wait in (0,.025,.05,.1,.2,.4,.8):
            if wait:
                time.sleep(wait)
            try:
                work.cleanup()
                break
            except PermissionError as exc:
                if getattr(exc,'winerror',None) not in (5,32) or wait==.8:
                    raise


def analyze(c, cache, status=lambda *args:None, cancel=lambda:False):
    if c.source not in ('diamond','blastp','external'):
        raise ValueError('Invalid search engine')
    if c.source!='diamond':
        if not (0<c.expect<1e100 and 1<=c.limit<=10000):
            raise ValueError('Invalid E-value or target count / 검색 조건 확인')
        if c.source=='external' and not c.external:
            raise ValueError('Select XML or TSV / 외부 검색 결과를 선택하세요.')
        if c.source=='blastp' and not c.db:
            raise ValueError('Select a protein reference / 참조 단백질을 선택하세요.')
    if c.source=='diamond' and c.db.lower().endswith(('.pin','.pal')):
        raise ValueError('Select BLAST+ / BLAST+를 선택하세요.')
    if not c.fasta or not (c.db or c.pfam or c.external):
        raise ValueError('Protein FASTA + reference DB or Pfam / 단백질과 참조 DB 또는 Pfam을 선택하세요.')
    status('check')
    if c.policy and (c.policy not in ('a','b','c','d') or not (c.db or c.external) or not c.obo or not c.pfam or
                     not c.pfam2go or not c.meta.lower().endswith(('.dat','.dat.gz'))):
        raise ValueError('GO A/B/C/D requires search results, Swiss-Prot DAT, Pfam-A, GO OBO and Pfam2GO. '
                         'For partial inputs, select Top hit in GO settings.\n'
                         'GO A/B/C/D에는 참조 단백질 DB, Swiss-Prot DAT, Pfam-A, GO OBO, Pfam2GO가 필요합니다. '
                         '일부 파일만 쓰려면 GO 설정에서 최상위 1개를 선택하세요.')
    if c.policy=='c' and c.taxid and not c.taxid.isdecimal():
        raise ValueError('NCBI TaxID must be numeric / NCBI TaxID는 숫자를 입력하세요.')
    paths = {k:v for k,v in asdict(c).items() if k in ('fasta','gff','db','meta','pfam','obo','pfam2go','external') and v}
    hashes = {k:digest(v,cancel) for k,v in paths.items()}
    for key,meta in c.library.items():
        if key in hashes and meta['sha256']!=hashes[key]:
            raise ValueError('Reference changed. Verify in Databases / 관리 DB 변경 감지. DB 관리에서 검사하세요: '+key)
    report = dict(version=__version__,config=asdict(c),sha256=hashes,time=datetime.now().isoformat())
    cache = Path(cache).resolve()
    cache.mkdir(exist_ok=True, parents=True)
    with search_directory(cache) as temp:
        work = Path(temp)
        report['query_replacements'] = sanitise(c.fasta,work/'query.fa')
        keys = {}
        for key,seq in read_fasta(work/'query.fa'):
            check(cancel)
            if key in keys or not seq:
                raise ValueError(f'Duplicate ID or empty sequence / 중복 ID 또는 빈 서열: {key}')
            keys[key]=None
        if not keys:
            raise ValueError('Empty FASTA / 빈 FASTA')
        status('map')
        mappings = map_ids(c.gff,keys)
        records = {k: Record(k,mappings[k]) for k in keys}
        if c.source!='diamond':
            from .search_io import normalize
            primary,hits=normalize(c,work,cache,hashes,status,cancel,report,records)
            if c.policy in ('','d'):
                search(c,work,cache,hashes,records,status,cancel,report,primary)
        elif c.policy=='d':
            primary,hits = top_with_support(c,work,cache,hashes,records,status,cancel,report)
        elif c.policy:
            hits = align(c,work,cache,hashes,status,cancel,report,True)
        elif c.db:
            search(c, work, cache, hashes, records,status,cancel,report)
        if c.pfam:
            domains(c, work, records,status,cancel,report)
        if c.policy=='d':
            from .representative import assess_top
            assess_top(primary,hits,records,c,report,status,cancel)
        elif c.policy=='c':
            from .representative import annotate
            annotate(hits,records,c,report,status,cancel)
        elif c.policy:
            from .go_score import score_hits
            score_hits(hits,records,c,report,status,cancel)
        check(cancel)
    return list(records.values()),report


def export(folder, records, report, go_results=None):
    """Commit the whole output folder at once. Never replace an input file."""
    src = report['config']['gff']
    base = Path(folder)
    dest = base / ('AnnoStudio_'+datetime.now().strftime('%Y%m%d_%H%M%S_%f'))
    with tempfile.TemporaryDirectory(dir=base) as tmp:
        stage = Path(tmp)/'results'
        stage.mkdir()
        n = 0
        if src:
            if digest(src)!=report['sha256']['gff']:
                raise ValueError('GFF3 changed since mapping / 원본 GFF3 변경 감지. 다시 분석하세요.')
            n = rewrite(src,stage/'annotated.gff3',records)
        with open(stage/'annotations.tsv','w',newline='',encoding='utf-8-sig') as f:
            writer = csv.writer(f,delimiter='\t')
            writer.writerow('id target mapping accepted hit identity_pct qcov_pct evalue product go domains method interpro ipr_go original_go'.split())
            for r in records:
                row = [r.query,r.mapping.target,r.mapping.state,int(r.accepted),r.hit,r.identity,
                       r.coverage,r.evalue,r.product,','.join(r.go),','.join(r.domains),r.method,','.join(r.interpro_ids),
                       ','.join(r.interpro_go),','.join(r.original_go if r.original_go is not None else r.go)]
                writer.writerow(["'"+x if isinstance(x,str) and x.startswith(('=','+','-','@')) else x for x in row])
        if report['config'].get('policy') in ('c','d'):
            from .representative import export_evidence
            export_evidence(stage,records,report['config']['policy'])
        elif report['config'].get('policy'):
            from .go_score import export_scores
            export_scores(stage/'go_scores.tsv',records)
        if go_results:
            report={**report,'go_tools':{k:v.info for k,v in go_results.items()}}
            from .go_tools import export_results
            export_results(stage, records, go_results)
        with open(stage/'analysis.json','w',encoding='utf-8') as f:
            json.dump({**report,'gff_rows_changed':n,'accepted':sum(r.accepted for r in records)},
                      f,ensure_ascii=False,indent=2)
        stage.rename(dest)
    return dest,n
