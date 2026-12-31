"""Versioned, local reference library. Connections only occur on explicit requests."""
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path
from contextlib import contextmanager
import gzip
import hashlib
import http.client
import json
import os
import re
import shutil
import ssl
import time
import urllib.parse
import urllib.request
import urllib.error
from xml.etree import ElementTree as ET

from . import __version__
from .projects import atomic

SWISS='https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/'
EBI='https://ftp.ebi.ac.uk/pub/databases/'
PFAM=EBI+'Pfam/current_release/'
GO='https://current.geneontology.org/ontology/'
NAMES={'db':'uniprot_sprot.fasta.gz','meta':'uniprot_sprot.dat.gz','pfam':'Pfam-A.hmm.gz',
       'obo':'go-basic.obo','pfam2go':'pfam2go'}
LABELS={'db':'Swiss-Prot FASTA','meta':'Swiss-Prot DAT','pfam':'Pfam-A HMM','obo':'GO Basic','pfam2go':'Pfam2GO'}
SIZES={'db':93867502,'meta':700446097,'pfam':658389433,'obo':32227785,'pfam2go':664318}
GROUPS=(('db','meta'),('pfam',),('obo',),('pfam2go',))
CHUNK=256*1024
# Exact GO releases verified when packaging Preview 3. Multipart ETags are not MD5s.
# New releases establish their local SHA-256 on the first successful transfer.
VERIFIED={
    'ba56b2d9b9a31c10888a94ab':'b08d45b268b8c24ccb2513dbbbc7d4df9f6521c099b413f79eb31e06e0fa3bcc',
    '9d289325ea85d9db84744d08':'30274dd59c468d70f985dc426abd3c6c43d516e7aff6ba6f00ea1eec242ddfeb',
}


def noop(*args):
    pass


def stop(cancel):
    if cancel():
        raise InterruptedError()


def safe_url(url):
    u=urllib.parse.urlsplit(url)
    if u.scheme!='https' or u.hostname not in ('ftp.uniprot.org','ftp.ebi.ac.uk','current.geneontology.org') or u.port not in (None,443) or u.username is not None:
        raise ValueError('Unexpected source / 공식 다운로드 주소를 확인하세요.')


class Redirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self,req,fp,code,msg,headers,newurl):
        safe_url(newurl)
        return super().redirect_request(req,fp,code,msg,headers,newurl)


class Client:
    def __init__(self):
        import certifi
        context=ssl.create_default_context()
        context.load_verify_locations(cafile=certifi.where())
        self.http=urllib.request.build_opener(Redirect(),urllib.request.HTTPSHandler(context=context))

    def get(self,url,headers):
        safe_url(url)
        req=urllib.request.Request(url,headers={'User-Agent':'AnnoStudio/'+__version__+' (desktop reference manager)',
                                                'Accept-Encoding':'identity',**headers})
        # The streaming path retries from its last completed block.
        attempts=3 if not headers or headers.get('Range')=='bytes=0-4095' else 1
        for i in range(attempts):
            try:
                return self.http.open(req,timeout=25)
            except (OSError,http.client.HTTPException) as e:
                if i+1==attempts or (
                        isinstance(e,urllib.error.HTTPError) and 400<=e.code<500):
                    raise
                time.sleep(.6*(i+1))


@dataclass(frozen=True)
class Asset:
    key: str
    release: str
    url: str
    size: int
    md5: str=''
    etag: str=''

    def __post_init__(self):
        if self.key not in NAMES or not self.release or not 0<self.size<=32*1024**3:
            raise ValueError('Invalid reference metadata / 배포 정보 오류')
        if self.md5 and not re.fullmatch('[0-9a-f]{32}',self.md5):
            raise ValueError('Invalid MD5 / 배포처 체크섬 오류')
        if not self.md5 and (not self.etag or self.etag.startswith('W/')):
            raise ValueError('Missing file identifier / 원격 파일 식별자가 없습니다.')
        safe_url(self.url)

    @property
    def token(self):
        # EBI and UniProt may serve the same bytes from different mirrors.
        return hashlib.sha256(json.dumps([self.key,self.release,self.size,self.md5 or self.etag]).encode()).hexdigest()[:24]


def meta(client,url):
    with client.get(url,{}) as res:
        b=res.read(2**20)
    if len(b)>=2**20 or b'<!DOCTYPE' in b or b'<!ENTITY' in b:
        raise ValueError('Invalid metadata / 배포 정보 형식 오류')
    return b


def sample(client,url):
    with client.get(url,{'Range':'bytes=0-4095'}) as r:
        if r.status==206:
            size=int(r.headers['Content-Range'].split('/')[-1])
        elif r.status==200:
            size=int(r.headers['Content-Length'])
        else:
            raise ValueError('Cannot determine file size / 파일 크기 확인 실패')
        return size,r.headers.get('ETag',''),r.read(4096)


def swiss(client,base):
    root=ET.fromstring(meta(client,base+'RELEASE.metalink'))
    rel=root.findtext('{*}version','').strip()
    by_name={node.get('name'):node for node in root.findall('.//{*}file')}
    for key in GROUPS[0]:
        node=by_name[NAMES[key]]
        md=node.findtext('.//{*}hash[@type="md5"]','').strip().lower()
        yield Asset(key,rel,base+NAMES[key],int(node.findtext('{*}size')),md)


def pfam(client):
    sums={p[-1].lstrip('*'):p[0] for line in meta(client,PFAM+'md5_checksums').decode().splitlines()
          if len(p:=line.split())==2}
    version=meta(client,PFAM+'Pfam.version.gz')
    if hashlib.md5(version).hexdigest()!=sums['Pfam.version.gz']:
        raise ValueError('Pfam release changed / Pfam 버전을 다시 확인하세요.')
    label=gzip.decompress(version).decode()
    release=re.search(r'Pfam release\s*:\s*([\d.]+)',label)
    if not release:
        raise ValueError('Invalid Pfam.version')
    url=PFAM+NAMES['pfam']
    size,etag,_=sample(client,url)
    return Asset('pfam',release[1],url,size,sums[NAMES['pfam']],etag)


def go_version(key,data):
    pattern=rb'data-version:\s*(?:releases/)?([0-9-]+)' if key=='obo' else rb'!version date:\s*([0-9/\-]+)'
    version=re.search(pattern,data)
    if not version:
        raise ValueError('Invalid GO release / GO 배포 날짜를 확인할 수 없습니다.')
    return version[1].decode().replace('/','-')


def catalog(keys,progress=noop,cancel=noop,client=None):
    client=client or Client()
    refs={}
    for group in GROUPS:
        if not set(group).intersection(keys):
            continue
        stop(cancel)
        k=group[0]
        progress('check',k,0,0)
        try:
            if k=='db':
                try:
                    pair=list(swiss(client,SWISS))
                except OSError:
                    pair=list(swiss(client,EBI+'uniprot/current_release/knowledgebase/complete/'))
                refs.update({x.key:x for x in pair})
            elif k=='pfam':
                refs[k]=pfam(client)
            else:
                url=GO+('external2go/' if k=='pfam2go' else '')+NAMES[k]
                size,etag,data=sample(client,url)
                refs[k]=Asset(k,go_version(k,data),url,size,etag=etag)
        except Exception as e:
            raise RuntimeError(f'{LABELS[k]} · {e}') from e
    stop(cancel)
    if not refs:
        raise ValueError('Select a database / DB를 선택하세요.')
    return refs


def location(root,a):
    return Path(root)/'AnnoStudio-library'/'files'/a.token/NAMES[a.key]


def partial(root,a):
    return location(root,a).with_suffix('.part')


def same_size(path,a):
    return path.is_file() and not path.is_symlink() and path.stat().st_size==a.size


def inspect_file(path,a,cancel=noop,progress=noop,expected=''):
    if not same_size(path,a):
        raise ValueError('File size mismatch / 파일 크기 불일치: '+str(path))
    sha=hashlib.sha256()
    md=hashlib.md5()
    n=0
    with path.open('rb') as f:
        while block:=f.read(2**20):
            stop(cancel)
            sha.update(block)
            md.update(block)
            n+=len(block)
            progress('verify',a.key,n,a.size)
    if (a.md5 and md.hexdigest()!=a.md5) or (expected and sha.hexdigest()!=expected):
        raise ValueError('Checksum mismatch / 체크섬 불일치: '+path.name)
    if a.key in ('obo','pfam2go'):
        with path.open('rb') as f:
            data=f.read(65536)
        if go_version(a.key,data)!=a.release or not (b'id: GO:' if a.key=='obo' else b'Pfam:PF') in data:
            raise ValueError('Invalid GO file / GO 파일 형식 또는 버전 불일치')
    else:
        with gzip.open(path,'rb') as f:
            header=f.read(4096)
        if not header.startswith({'db':b'>sp|','meta':b'ID   ','pfam':b'HMMER3'}[a.key]):
            raise ValueError('Invalid reference format / DB 형식 오류: '+path.name)
    return sha.hexdigest()


def stream(client,a,part,cancel,progress):
    start=part.stat().st_size if part.is_file() else 0
    if start==a.size:
        return
    headers={}
    if 0<start<a.size:
        headers['Range']=f'bytes={start}-'
        if a.etag:
            headers['If-Range']=a.etag
    else:
        start=0
    progress('download',a.key,start,a.size)
    with client.get(a.url,headers) as reply:
        if a.etag and reply.headers.get('ETag')!=a.etag:
            raise ValueError('Release changed. Check again / 배포본이 변경됐습니다. 버전을 다시 확인하세요.')
        if reply.status==200:
            start=0
        elif reply.status==206:
            if reply.headers.get('Content-Range')!=f'bytes {start}-{a.size-1}/{a.size}':
                raise ValueError('Invalid byte range / 이어받기 범위 오류')
        else:
            raise ValueError('Unexpected response / 다운로드 응답 오류')
        if int(reply.headers.get('Content-Length',a.size-start))!=a.size-start:
            raise ValueError('Size changed / 파일 크기가 변경됐습니다. 버전을 다시 확인하세요.')
        with part.open('ab' if start else 'wb') as f:
            n=start
            while True:
                stop(cancel)
                chunk=reply.read(CHUNK)
                if not chunk:break
                n+=len(chunk)
                if n>a.size:
                    raise ValueError('File larger than expected / 예상 크기 초과')
                f.write(chunk)
                progress('download',a.key,n,a.size)
            if n!=a.size:
                raise ConnectionError('Interrupted download / 다운로드 중단')


def fetch(a,root,client,cancel,progress,expected=''):
    dest=location(root,a)
    dest.parent.mkdir(parents=True,exist_ok=True)
    part=partial(root,a)
    if part.is_symlink() or dest.is_symlink() or not dest.resolve().is_relative_to(Path(root).resolve()):
        raise ValueError('Invalid destination / 저장 경로 확인')
    for i in range(3):
        stop(cancel)
        try:
            stream(client,a,part,cancel,progress)
            break
        except InterruptedError:
            raise
        except (OSError,http.client.HTTPException) as e:
            if i==2 or (isinstance(e,urllib.error.HTTPError) and 400<=e.code<500):
                raise
            for _ in range(10*(i+1)):
                stop(cancel)
                time.sleep(.1)
    try:
        sha=inspect_file(part,a,cancel,progress,expected)
    except InterruptedError:
        raise
    except (ValueError,gzip.BadGzipFile,EOFError):
        part.unlink(missing_ok=True)
        raise
    stop(cancel)
    os.replace(part,dest)
    return dest,sha


def metadata_path(root):
    return Path(root)/'AnnoStudio-library'/'sets'


def encode(data):
    return json.dumps(data,ensure_ascii=False,sort_keys=True,indent=2)


def title(record):
    assets=record['assets']
    return '  ·  '.join(f"{label} {assets[key]['release']}" for key,label in
          [('db','Swiss-Prot'),('pfam','Pfam'),('obo','GO'),('pfam2go','Pfam2GO')] if key in assets)


def saved(root):
    records=[]
    if not str(root).strip():return []
    for p in metadata_path(root).glob('*.json'):
        try:
            r=json.loads(p.read_text(encoding='utf-8'))
            if (r['id']!=p.stem or not isinstance(r['time'],str) or not r['assets']
                    or not isinstance(r['assets'],dict) or r['schema']!=1):continue
            if ('db' in r['assets'])!=('meta' in r['assets']):continue
            if 'db' in r['assets'] and r['assets']['db']['release']!=r['assets']['meta']['release']:continue
            for key in r['assets']:
                a=asset(r,key)
                if a.key!=key or not re.fullmatch('[a-f0-9]{64}',r['assets'][key]['sha256']):
                    raise ValueError('metadata')
            records.append(r)
        except (OSError,TypeError,KeyError,ValueError,AttributeError):
            continue
    return sorted(records,key=lambda r:r['time'],reverse=True)


def asset(record,key):
    return Asset(**{k:record['assets'][key][k] for k in Asset.__dataclass_fields__})


def paths(root,record):
    if not record:return {}
    return {k:str(location(root,asset(record,k))) for k in record['assets']}


def verify(root,record,progress=noop,cancel=noop):
    for key,path in paths(root,record).items():
        inspect_file(Path(path),asset(record,key),cancel,progress,record['assets'][key]['sha256'])
    stop(cancel)
    return record


@contextmanager
def exclusive(root):
    from PySide6.QtCore import QLockFile
    store=Path(root)/'AnnoStudio-library'
    store.mkdir(parents=True,exist_ok=True)
    if any(p.is_symlink() for p in (store,store/'files',store/'sets')):
        raise ValueError('Invalid library folder / 저장 폴더 확인')
    lock=QLockFile(str(store/'.install.lock'))
    lock.setStaleLockTime(0)
    if not lock.tryLock(0):
        raise RuntimeError('Another download is active / 다른 설치가 진행 중입니다.')
    try:
        yield
    finally:
        lock.unlock()


def install(root,refs,progress=noop,cancel=noop,client=None,source=None,retain=None):
    """Only commit a complete, verified set. A failed update never rewrites an active profile."""
    if not str(root).strip() or not refs:
        raise ValueError('Choose a destination and sources / 설치 위치와 자료를 선택하세요.')
    root=Path(root).expanduser().resolve()
    client=client or Client()
    assets={}
    online=0
    reused=0
    with exclusive(root):
        known={asset(r,k).token:d['sha256'] for r in saved(root) for k,d in r['assets'].items()}
        known.update(VERIFIED)
        for key,a in refs.items():
            if key!=a.key:
                raise ValueError('Invalid asset / DB 항목 오류')
            stop(cancel)
            dest=location(root,a)
            if dest.parent.is_symlink():
                raise ValueError('Invalid destination / 저장 경로 확인')
            part=partial(root,a)
            sha=None
            if (a.md5 or a.token in known) and same_size(dest,a):
                try:
                    sha=inspect_file(dest,a,cancel,progress,known.get(a.token,''))
                except (ValueError,gzip.BadGzipFile,EOFError):
                    pass
            if sha:
                reused+=1
            else:
                # Import a verified local copy without touching the original.
                local=Path((source or {}).get(key) or root/NAMES[key])
                use=bool(a.md5 or known.get(a.token)) and same_size(local,a) and local!=dest
                if use:
                    try:
                        sha=inspect_file(local,a,cancel,progress,known.get(a.token,''))
                    except (ValueError,gzip.BadGzipFile,EOFError):
                        use=False
                need=a.size if use else max(0,a.size-(part.stat().st_size if part.is_file() else 0))
                if shutil.disk_usage(root).free<need+32*1024**2:
                    raise OSError('Insufficient disk space / 여유 공간 부족: '+str(root))
                if use:
                    stop(cancel)
                    dest.parent.mkdir(parents=True,exist_ok=True)
                    if not dest.resolve().is_relative_to(root) or dest.is_symlink():
                        raise ValueError('Invalid library path / 저장 경로 확인')
                    def copy(temp):
                        with local.open('rb') as src,temp.open('wb') as out:
                            while chunk:=src.read(2**20):
                                stop(cancel)
                                out.write(chunk)
                                progress('copy',key,out.tell(),a.size)
                        inspect_file(temp,a,cancel,progress,sha)
                    atomic(dest,copy)
                    reused+=1
                else:
                    try:
                        _,sha=fetch(a,root,client,cancel,progress,known.get(a.token,''))
                    except InterruptedError:
                        raise
                    except Exception as e:
                        raise RuntimeError(f'{LABELS[key]} · {e}') from e
                    online+=1
            assets[key]=dict(**asdict(a),sha256=sha)
        if retain:
            for key,d in retain['assets'].items():
                if key not in assets:
                    a=asset(retain,key)
                    inspect_file(location(root,a),a,cancel,progress,d['sha256'])
                    assets[key]=d
        if ('db' in assets)!=('meta' in assets) or ('db' in assets and assets['db']['release']!=assets['meta']['release']):
            raise ValueError('Swiss-Prot version mismatch / Swiss-Prot 두 파일의 버전이 다릅니다.')
        stamp=hashlib.sha256(encode({k:(v['release'],v['sha256']) for k,v in assets.items()}).encode()).hexdigest()[:20]
        record=dict(id=stamp,time=datetime.now(timezone.utc).isoformat(timespec='seconds'),schema=1,assets=assets)
        dest=metadata_path(root)/(stamp+'.json')
        dest.parent.mkdir(exist_ok=True)
        stop(cancel)
        atomic(dest,lambda p:p.write_text(encode(record),encoding='utf-8'))
    return record,online,reused
