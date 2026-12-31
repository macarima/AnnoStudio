"""Portable reviews. Data-only JSON and embedded inputs, never deserialize code or use archive paths."""
from dataclasses import asdict
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import os
import zipfile
from . import engine, go_tools, go_score, representative
from .gff import Mapping


def atomic(target,write):
    target=Path(target)
    with TemporaryDirectory(dir=target.parent) as temp:
        tmp=Path(temp)/('output'+target.suffix)
        write(tmp)
        if not tmp.is_file() or not tmp.stat().st_size:
            raise OSError('Empty output / 저장 실패')
        os.replace(tmp,target)
    return target


def save(target,records,report,results,original=None,view=None,cancel=lambda:False):
    def write(path):
        with zipfile.ZipFile(path,'w',zipfile.ZIP_DEFLATED,compresslevel=3) as z:
            info=dict(format=1,report=report,view=view or {},tables=list(results),undo=original is not None)
            for key in ('fasta','gff','obo'):
                src=report['config'].get(key)
                if src:
                    if engine.digest(src,cancel)!=report['sha256'][key]:
                        raise ValueError('Input changed / 입력 파일 변경: '+key)
                    z.write(src,'data/'+key)
            z.writestr('project.json',json.dumps(info,ensure_ascii=False))
            for name,rows in [('records',records),('previous',original)]:
                if rows is None:
                    continue
                with z.open(name,'w',force_zip64=True) as stream:
                    for r in rows:
                        engine.check(cancel)
                        stream.write((json.dumps(asdict(r),ensure_ascii=False)+'\n').encode())
            for name,obj in results.items():
                engine.check(cancel)
                z.writestr(name,json.dumps(vars(obj),ensure_ascii=False))
        engine.check(cancel)
    return atomic(target,write)


def record(d):
    m=d['mapping']
    d['mapping']=Mapping(m['state'],m['target'],tuple(m['rows']))
    policy=d['policy']
    score={'c':representative.Support,'d':representative.TopSupport}.get(policy,go_score.Evidence)
    rank=representative.ObservedHit if policy=='d' else representative.Candidate
    d['scores']=[score(**row) for row in d['scores']]
    d['ranking']=[rank(**row) for row in d['ranking']]
    return engine.Record(**d)


def load(path,cancel=lambda:False):
    tmp=TemporaryDirectory(prefix='AnnoStudio_')
    try:
        with zipfile.ZipFile(path) as z:
            if len(z.infolist())>12 or sum(i.file_size for i in z.infolist())>8*2**30:
                raise ValueError('Project size limit / 프로젝트 크기 제한')
            info=json.loads(z.read('project.json'))
            if info['format']!=1 or not set(info['tables'])<={'interpro','slim','enrichment'}:
                raise ValueError('Unsupported project / 지원하지 않는 프로젝트')
            report=info['report']
            cfg=report['config']
            for key in ('fasta','gff','obo'):
                if cfg.get(key):
                    dest=Path(tmp.name)/(key+{'fasta':'.faa','gff':'.gff3','obo':'.obo'}[key]+
                        ('.gz' if cfg[key].lower().endswith('.gz') else ''))
                    with z.open('data/'+key) as src,dest.open('wb') as out:
                        for block in iter(lambda:src.read(2**20),b''):
                            engine.check(cancel)
                            out.write(block)
                    if engine.digest(dest,cancel)!=report['sha256'][key]:
                        raise ValueError('Project checksum / 프로젝트 무결성 오류: '+key)
                    cfg[key]=str(dest)
            cfg['blast_bin']=''
            def read(name):
                rows=[]
                with z.open(name) as f:
                    for line in f:
                        engine.check(cancel)
                        rows.append(record(json.loads(line)))
                return rows
            rows=read('records')
            old=read('previous') if info['undo'] else None
            ids=[r.query for r in rows]
            if not ids or ids!=[q for q,s in engine.read_fasta(cfg['fasta'])] or (old is not None and [r.query for r in old]!=ids):
                raise ValueError('Mismatched project IDs / 프로젝트 ID 불일치')
            results={k:go_tools.Result(**json.loads(z.read(k))) for k in info['tables']}
            return rows,report,results,old,info['view'],tmp
    except Exception:
        tmp.cleanup()
        raise
