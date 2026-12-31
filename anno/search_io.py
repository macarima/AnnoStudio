"""Local BLAST+ and classic protein search imports. No server connections."""
import csv
import math
import os
from pathlib import Path
import re
import shutil
import tempfile
import xml.etree.ElementTree as ET
from . import engine


def executable(name, folder=''):
    leaf=name+('.exe' if os.name=='nt' else '')
    candidates=[Path(folder)/leaf] if folder else [
        engine.ROOT/'engines'/leaf,Path('/opt/homebrew/bin')/leaf,Path('/usr/local/bin')/leaf]
    for path in candidates:
        if path.is_file() and os.access(path,os.X_OK):
            return str(path.resolve())
    if not folder and (path:=shutil.which(leaf)):
        return path
    raise FileNotFoundError(f'{leaf} · BLAST+ bin 폴더를 지정하세요 / Select the installed BLAST+ bin folder')


def windows_path(directory):
    import ctypes
    short=ctypes.create_unicode_buffer(32768)
    length=ctypes.windll.kernel32.GetShortPathNameW(str(directory),short,len(short))
    return Path(short.value) if 0<length<len(short) else directory


def staging_bases(work):
    yield Path(tempfile.gettempdir())
    if os.environ.get('LOCALAPPDATA'):
        yield Path(os.environ['LOCALAPPDATA'])/'Temp'
    home=Path.home().resolve()
    for parent in work.resolve().parents:
        if parent.is_relative_to(home):
            yield parent
    yield home
    # Use only an existing Windows Temp, never create or reconfigure it.
    import ctypes
    buf=ctypes.create_unicode_buffer(32768)
    if 0<ctypes.windll.kernel32.GetWindowsDirectoryW(buf,len(buf))<len(buf):
        yield Path(buf.value)/'Temp'


def build_index(call,work):
    index=work/'index'
    index.mkdir()
    def build(prefix):
        # BLAST 2.17's Windows LMDB backend fails on non-ASCII paths.
        v4=os.name=='nt' and not (str(index).isascii() and str(prefix).isascii())
        opts=['-blastdb_version','4'] if v4 else []
        call('makeblastdb','-in','reference.fa','-dbtype','prot','-out',str(prefix/'proteins'),*opts)
    if os.name!='nt':
        return build(Path('index'))
    # makeblastdb reopens the absolute output as a space-separated DB list.
    path=windows_path(index)
    if not any(c.isspace() for c in str(path)):
        return build(path)
    # Short names can be disabled. Stage privately, then copy into the
    # unpublished work directory so the final rename stays on one volume.
    for base in staging_bases(work):
        if not base.is_absolute() or any(c.isspace() for c in str(base)):
            continue
        try:
            stage=tempfile.TemporaryDirectory(prefix='AnnoStudio-',dir=base)
        except OSError:
            continue
        with stage as tmp:
            build(Path(tmp))
            shutil.copytree(tmp,index,dirs_exist_ok=True)
        return
    raise OSError('BLAST+ could not create an index. Set TEMP to a writable folder without spaces. '
                  '/ BLAST+ 색인을 만들 수 없습니다. TEMP를 공백이 없고 쓰기 가능한 폴더로 지정하세요.')


def local(c,work,cache,hashes,status,cancel,report):
    def call(name,*args):
        return engine.command(args,work,cancel,executable(name,c.blast_bin))
    version=report['blastp']=call('blastp','-version')
    db=Path(c.db).resolve()
    if db.suffix.lower() in ('.pin','.pal'):
        db=db.with_suffix('')
    else:
        if db.suffix.lower()=='.dmnd':
            raise ValueError('BLAST+ needs a FASTA or .pin / FASTA 또는 BLAST DB를 선택하세요.')
        status('index')
        key=engine.hashlib.sha256((hashes['db']+version).encode()).hexdigest()
        folder=cache/('ncbi_'+key)
        if not folder.exists():
            report['reference_replacements']=engine.sanitise(c.db,work/'reference.fa')
            build_index(call,work)
            (work/'index').rename(folder)
        db=folder/'proteins'
        if os.name=='nt':
            db=Path(os.path.relpath(db,work))
    status('blast')
    opts=['-evalue',str(max(c.expect,1e-3) if c.policy else c.expect),'-max_target_seqs',str(c.limit),'-max_hsps','1',
          '-outfmt','6 '+' '.join(engine.COLUMNS+['positive'])]
    for key in ('word_size','threshold','window_size','matrix'):
        val=getattr(c,key)
        if val!='':
            opts.extend(['-'+key,str(val)])
    report['options']=opts
    # The NCBI database argument itself is parsed as a space-separated list.
    call('blastp','-query','query.fa','-db','"'+str(db)+'"','-out','blast.tsv','-num_threads',c.threads,*opts)
    return work/'blast.tsv'


def xml_rows(f,seq,info,cancel):
    seen=set()
    for _,el in ET.iterparse(f,events=('end',)):
        if el.tag=='BlastOutput_program':
            if el.text!='blastp':
                raise ValueError('Protein blastp XML only / blastp XML이 필요합니다.')
            info['program']=el.text
        elif el.tag=='BlastOutput_version':
            info['version']=el.text
        elif el.tag=='Iteration':
            engine.check(cancel)
            q=(el.findtext('Iteration_query-def') or '').split()
            q=q[0] if q else ''
            tag=el.findtext('Iteration_query-ID','')
            if q not in seq and not tag.startswith('Query_') and tag in seq:
                q=tag
            if q not in seq or q in seen or int(el.findtext('Iteration_query-len','0'))!=len(seq[q]):
                raise ValueError('XML query ID / length mismatch or duplicate · ID 중복 또는 서열 길이 불일치: '+q)
            seen.add(q)
            for hit in el.findall('Iteration_hits/Hit'):
                sid=hit.findtext('Hit_id','')
                title=hit.findtext('Hit_def','').strip()
                if sid.startswith('gnl|BL_ORD_ID|') or re.fullmatch(r'Subject_\d+',sid):
                    sid,_,title=title.partition(' ')
                h=hit.find('Hit_hsps/Hsp')
                if h is None:
                    raise ValueError('Missing HSP / 정렬 누락: '+q)
                def value(key):
                    return h.findtext('Hsp_'+key,'')
                length=int(value('align-len'))
                a,b=int(value('query-from')),int(value('query-to'))
                aligned=value('qseq').replace('-','').upper()
                if aligned and aligned!=seq[q][a-1:b]:
                    raise ValueError('Aligned sequence mismatch / 정렬 서열 불일치: '+q)
                yield [q,sid,str(round(100*int(value('identity'))/max(1,length),5)),str(length),
                    '','','%d'%a,'%d'%b,value('hit-from'),value('hit-to'),value('evalue'),
                    value('bit-score'),str(len(seq[q])),hit.findtext('Hit_len',''),value('positive')],title
            el.clear()
    if not info.get('program') or not seen:
        raise ValueError('Expected BLAST XML outfmt 5 / 기존 BLAST XML 형식을 선택하세요.')
    info['queries_in_xml']=len(seen)


def tab_rows(f):
    for i,line in enumerate(f,1):
        if not line.strip() or line.startswith('#'):
            continue
        row=line.rstrip('\r\n').split('\t')
        if row[:2]==engine.COLUMNS[:2]:
            if row not in [engine.COLUMNS[:12],engine.COLUMNS,engine.COLUMNS+['positive']]:
                raise ValueError('Unsupported TSV header / TSV 열 순서를 확인하세요.')
            continue
        if len(row) not in (12,14,15):
            raise ValueError(f'TSV line {i} · 12, 14, 15 columns / 열 수 오류')
        yield row,''


def normalize(c,work,cache,hashes,status,cancel,report,records):
    src=local(c,work,cache,hashes,status,cancel,report) if c.source=='blastp' else Path(c.external)
    status('import_hits')
    seq=dict(engine.read_fasta(work/'query.fa'))
    if c.source=='external':
        seq={q:s.rstrip('*') for q,s in seq.items()}
    info=report['hit_import']={'sha256':engine.digest(src,cancel),'selection':'highest bitscore, then lowest evalue, then file order'}
    groups={}
    with engine.read_text(src) as f:
        is_xml=f.read(512).lstrip('\ufeff \t\r\n').startswith('<')
        f.seek(0)
        stream=xml_rows(f,seq,info,cancel) if is_xml else tab_rows(f)
        info['format']='xml5' if is_xml else 'tsv'
        count=0
        for row,title in stream:
            engine.check(cancel)
            count+=1
            if count%10000==0:
                status('import_hits',count)
            q,s=row[:2]
            if q not in seq or not s or any(x.isspace() for x in s):
                raise ValueError('Unknown query or invalid hit / ID 확인: '+q)
            if len(row)==12:
                row.extend([str(len(seq[q])),''])
            if len(row)==14:
                row.append('')
            length=int(row[3])
            a,b,u,v=map(int,row[6:10])
            e,bits=float(row[10]),float(row[11])
            if not (0<=float(row[2])<=100 and length>0 and 1<=a<=b<=len(seq[q])==int(row[12])
                    and 1<=u<=v and (not row[13] or v<=int(row[13])) and 0<=e<math.inf
                    and 0<=bits<math.inf and max(b-a,v-u)<length):
                raise ValueError('Invalid alignment / 정렬 길이·좌표·점수를 확인하세요: '+q)
            if c.policy and (not row[13] or not row[14] or not 0<=int(row[14])<=length):
                raise ValueError('GO A–D requires XML or 15 TSV columns / GO A–D는 XML 또는 15열 TSV가 필요합니다.')
            if e>max(c.expect,0.001 if c.policy else 0):
                continue
            pool=groups.setdefault(q,{})
            rank=(-bits,e,count)
            acc=engine.accession(s)
            if acc not in pool or rank<pool[acc][0]:
                pool[acc]=(rank,row,title)
            if len(pool)>20:
                del pool[max(pool,key=lambda k:pool[k][0])]
    if c.source=='external' and count==0 and not is_xml:
        raise ValueError('Empty search results / 빈 검색 결과')
    info.update(alignments=count,queries_with_hits=len(groups),queries_total=len(seq))
    primary,support=work/'primary.tsv',work/'support.tsv'
    source='NCBI-BLAST+' if c.source=='blastp' else ('external-XML' if is_xml else 'external-TSV')
    if is_xml and 'diamond' in info.get('version','').lower():
        source='DIAMOND-XML'
    elif is_xml:
        source='BLASTp-XML'
    with primary.open('w',encoding='utf8',newline='') as p,support.open('w',encoding='utf8',newline='') as t:
        out,aux=csv.writer(p,delimiter='\t'),csv.writer(t,delimiter='\t')
        for q,pool in groups.items():
            found=False
            for i,(_,row,title) in enumerate(sorted(pool.values())):
                if i<20 and float(row[10])<=1e-3:
                    aux.writerow(row)
                if not found and float(row[10])<=c.expect:
                    found=True
                    out.writerow(row[:14])
                    if c.policy in ('','d'):
                        records[q].product=title.split(' OS=')[0]
            records[q].search_method=source
    with primary.open(encoding='utf-8') as selected:
        info['selected_hits']=sum(1 for _ in selected)
    if c.policy:
        report['support_origin']='same search, up to 20 distinct hits'
    return primary,support


def export_fasta(src,parent,limit=0,cancel=lambda:False):
    from .go_tools import sequences
    from datetime import datetime
    seq=sequences(src,cancel)
    dest=Path(parent)/('Protein_'+datetime.now().strftime('%Y%m%d_%H%M%S_%f'))
    size=limit or len(seq)
    with tempfile.TemporaryDirectory(dir=parent) as tmp:
        folder=Path(tmp)/'data'
        folder.mkdir()
        with (folder/'ids.tsv').open('w',encoding='utf8',newline='') as m:
            writer=csv.writer(m,delimiter='\t')
            writer.writerow(['original_id','export_id','part','length','md5'])
            it=iter(seq.items())
            for i in range(0,len(seq),size):
                name=f'proteins_{i//size+1:04d}.faa'
                with (folder/name).open('w',encoding='utf8',newline='\n') as out:
                    for _ in range(min(size,len(seq)-i)):
                        engine.check(cancel)
                        q,s=next(it)
                        if not re.fullmatch('[ACDEFGHIKLMNPQRSTVWYBJZUOX]+',s):
                            raise ValueError('Invalid residue / 허용되지 않는 아미노산: '+q)
                        writer.writerow([q,q,name,len(s),engine.hashlib.md5(s.encode()).hexdigest()])
                        out.write(f'>{q}\n{s}\n')
        folder.rename(dest)
    return dest,len(seq)
