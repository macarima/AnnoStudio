"""Offline checks for the exact paths used by the desktop installer."""
import gzip
import hashlib
import io
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from types import SimpleNamespace

from anno import library as lib


class Response(io.BytesIO):
    def __init__(self,data,etag,start=0):
        super().__init__(data[start:])
        self.status=206 if start else 200
        self.headers={'Content-Length':str(len(data)-start),'ETag':etag,
                      'Content-Range':f'bytes {start}-{len(data)-1}/{len(data)}'}


class Server:
    def __init__(self):
        self.files={}
        self.requests=[]
        self.ignore_range=False

    def add(self,key,data,release='2026-01-01'):
        url=lib.GO+lib.NAMES[key]
        md5='' if key in ('obo','pfam2go') else hashlib.md5(data).hexdigest()
        tag='"'+release+'"'
        self.files[url]=(data,tag)
        return lib.Asset(key,release,url,len(data),md5,tag)

    def get(self,url,headers):
        self.requests.append(headers)
        start=int(headers['Range'][6:-1]) if 'Range' in headers and not self.ignore_range else 0
        return Response(*self.files[url],start)


class LibraryTests(unittest.TestCase):
    def setUp(self):
        folder=tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root=Path(folder.name)/'한글 DB'
        self.server=Server()
        self.go=b'format-version: 1.2\ndata-version: releases/2026-01-01\n[Term]\nid: GO:0000001\n'+b'! line\n'*70000
        self.a=self.server.add('obo',self.go)

    def install(self,*assets,**opts):
        return lib.install(self.root,{a.key:a for a in assets},client=self.server,**opts)

    def test_pause_resume_and_reuse(self):
        flag=[]
        with self.assertRaises(InterruptedError):
            self.install(self.a,progress=lambda *a:flag.append(a) if a[0]=='download' and a[2]>0 else None,
                         cancel=lambda:bool(flag))
        self.assertEqual(lib.saved(self.root),[])
        self.assertEqual(lib.partial(self.root,self.a).stat().st_size,lib.CHUNK)
        record,downloaded,_=self.install(self.a)
        self.assertEqual(downloaded,1)
        self.assertEqual(self.server.requests[-1],{'Range':f'bytes={lib.CHUNK}-','If-Range':self.a.etag})
        self.assertEqual(lib.verify(self.root,record),record)
        self.assertEqual(self.install(self.a)[1:],(0,1))
        self.assertEqual(len(self.server.requests),2)

    def test_ignored_range_restarts(self):
        p=lib.partial(self.root,self.a)
        p.parent.mkdir(parents=True)
        p.write_bytes(b'partial')
        self.server.ignore_range=True
        self.install(self.a)
        self.assertEqual(lib.location(self.root,self.a).read_bytes(),self.go)

    def test_checksum_recovery(self):
        record=self.install(self.a)[0]
        p=lib.location(self.root,self.a)
        p.write_bytes(self.go[:-1]+b'?')
        with self.assertRaisesRegex(ValueError,'Checksum'):
            lib.verify(self.root,record)
        self.server.files[self.a.url]=(p.read_bytes(),self.a.etag)
        with self.assertRaisesRegex(RuntimeError,'Checksum'):
            self.install(self.a)
        self.server.files[self.a.url]=(self.go,self.a.etag)
        self.assertEqual(self.install(self.a)[1:],(1,0))
        lib.verify(self.root,record)

    def test_old_set_survives_bad_updates(self):
        old=self.install(self.a)[0]
        a=self.server.add('pfam',gzip.compress(b'HMMER3/f'))
        data,tag=self.server.files[a.url]
        self.server.files[a.url]=(data[:-1]+b'X',tag)
        with self.assertRaisesRegex(RuntimeError,'Checksum'):
            self.install(a,retain=old)
        self.assertEqual(lib.saved(self.root),[old])
        self.server.files[a.url]=(data,'"new-release"')
        with self.assertRaisesRegex(RuntimeError,'Release changed'):
            self.install(a,retain=old)
        self.server.files[a.url]=(data,tag)
        updated=self.install(a,retain=old)[0]
        self.assertEqual(len(lib.saved(self.root)),2)
        self.assertEqual(set(lib.paths(self.root,updated)),{'obo','pfam'})
        lib.verify(self.root,old)
        lib.verify(self.root,updated)

    def test_local_import_swiss_pair(self):
        db=self.server.add('db',gzip.compress(b'>sp|Q001|DEMO\nATGC'))
        meta=self.server.add('meta',gzip.compress(b'ID   DEMO'))
        self.root.mkdir()
        for a in (db,meta):
            (self.root/lib.NAMES[a.key]).write_bytes(self.server.files[a.url][0])
        record,online,reused=self.install(db,meta)
        self.assertEqual((online,reused),(0,2))
        self.assertFalse(self.server.requests)
        self.assertEqual(lib.saved(self.root),[record])
        with self.assertRaisesRegex(ValueError,'Swiss-Prot'):
            self.install(db)
        self.assertEqual(lib.saved(self.root),[record])

    def test_space_and_lock(self):
        with patch.object(lib.shutil,'disk_usage',return_value=SimpleNamespace(free=0)):
            with self.assertRaisesRegex(OSError,'space'):
                self.install(self.a)
        with lib.exclusive(self.root):
            with self.assertRaisesRegex(RuntimeError,'active'):
                self.install(self.a)
        self.assertFalse(self.server.requests)

    def test_invalid_manifest_and_url(self):
        for url in ('http://ftp.ebi.ac.uk','https://ftp.ebi.ac.uk.invalid/', 'file:///x'):
            with self.assertRaises(ValueError):
                lib.safe_url(url)
        record=self.install(self.a)[0]
        del record['time']
        (lib.metadata_path(self.root)/(record['id']+'.json')).write_text(lib.encode(record))
        self.assertFalse(lib.saved(self.root))
